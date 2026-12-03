"""Scientific and numerical validation of one finished TURBOMOLE stage (spec 5.2 step 6).

A zero exit code or an existing ``.cosmo`` file is never enough. A stage is valid only if the
native completion markers, SCF (and geometry) convergence, the post-run electronic state,
the final COSMO file and the chemical identity all check out. Every failure carries a
category so transient and persistent problems can be told apart.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from pathlib import Path

from pcb_leaching.structures.identity import check_identity
from pcb_leaching.turbomole.cosmofile import check_cosmo, parse_cosmo
from pcb_leaching.turbomole.native import (
    NativeFormatError,
    parse_coord,
    read_convergence_file,
    summarize_control,
    summarize_ridft_output,
)

# <S^2> deviation from S(S+1) above which spin contamination is reported (not a failure).
SPIN_CONTAMINATION_WARN = 0.1
VERSION_MARKER = "TURBOMOLE rev."


@dataclass
class StageValidation:
    valid: bool
    category: str  # "ok" or the first failure category
    problems: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    energy_hartree: float | None = None
    cosmo_file: str | None = None
    cosmo_sha256: str | None = None
    final_coord_sha256: str | None = None
    turbomole_version: str | None = None
    ssquare: float | None = None
    identity: dict = field(default_factory=dict)
    cosmo_summary: dict = field(default_factory=dict)

    def to_dict(self) -> dict:
        return asdict(self)


def _read(path: Path) -> str | None:
    try:
        return path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None


def turbomole_version(text: str) -> str | None:
    for line in text.splitlines():
        if VERSION_MARKER in line:
            return " ".join(line.split(VERSION_MARKER, 1)[1].split()[:1])
    return None


def validate_stage(
    workdir: Path,
    *,
    job: dict,
    seed_atoms,
    return_codes: list[int | None],
) -> StageValidation:
    """``job`` is the prepared ``job.json`` content."""
    from pcb_leaching.provenance import sha256_file  # local import keeps module light

    v = StageValidation(valid=True, category="ok")

    def fail(category: str, message: str) -> None:
        if v.valid:
            v.category = category
        v.valid = False
        v.problems.append(message)

    interrupted = any(rc is None for rc in return_codes)
    if interrupted:
        fail("process_interrupted", "a program was stopped (timeout or interruption)")

    optimize = job["mode"] == "optimize"
    out_name = job["stdout"]
    out_text = _read(workdir / out_name) or ""
    if optimize:
        last = _read(workdir / "job.last") or ""
        # jobex copies the failing ridft message into GEO_OPT_FAILED when it quits on an SCF
        # failure, so read both.
        po = summarize_ridft_output(last + "\n" + (_read(workdir / "GEO_OPT_FAILED") or ""))
        version_text = last
    else:
        po = summarize_ridft_output(out_text)
        version_text = out_text
    v.turbomole_version = turbomole_version(version_text)
    # An SCF failure is reported before the generic exit status: jobex exits nonzero when it
    # quits on a non-converged SCF, and the category decides whether the SCF rescue ladder
    # applies on retry.
    if po.errors:
        fail("scf_failed", "; ".join(po.errors))
    if not interrupted and any(rc != 0 for rc in return_codes):
        fail("process_failed", f"nonzero exit status {return_codes}")
    if optimize:
        conv_text = None
        for name in ("converged", "not.converged"):
            conv_text = _read(workdir / name) or conv_text
        state = read_convergence_file(conv_text or "")
        if state is not True:
            fail("geometry_not_converged", "jobex did not report '$convergence reached'")
        if (workdir / "GEO_OPT_FAILED").exists():
            fail("geometry_not_converged", "GEO_OPT_FAILED written by jobex")
    if not po.scf_converged:
        fail("scf_not_converged", "no 'convergence criteria satisfied' in the final SCF output")
    if not optimize and not po.finished:
        fail("process_failed", "ridft did not finish ('ridft : all done' missing)")

    control_text = _read(workdir / "control")
    if control_text is None:
        fail("missing_output", "control file missing after run")
        return v
    cs = summarize_control(control_text)
    occ = cs.occupation
    target = job["electrons"]
    if target["multiplicity"] == 1:
        ok = occ.scheme == "closed" and occ.closed == target["alpha"]
    else:
        ok = occ.scheme == "uhf" and occ.alpha == target["alpha"] and occ.beta == target["beta"]
    if not ok:
        fail(
            "electronic_state_changed",
            f"post-run occupation {occ} does not match target multiplicity "
            f"{target['multiplicity']} (alpha {target['alpha']}, beta {target['beta']})",
        )
    if cs.charge_from_ridft is not None and abs(cs.charge_from_ridft - job["charge"]) > 1e-3:
        fail("charge_mismatch", f"ridft charge {cs.charge_from_ridft} vs {job['charge']}")
    v.ssquare = cs.ssquare
    if target["multiplicity"] > 1 and cs.ssquare is not None:
        s = (target["multiplicity"] - 1) / 2
        dev = cs.ssquare - s * (s + 1)
        if abs(dev) > SPIN_CONTAMINATION_WARN:
            v.warnings.append(f"spin contamination: <S^2>={cs.ssquare:.3f} vs {s * (s + 1):.3f}")

    try:
        final_atoms = parse_coord(_read(workdir / "coord") or "")
        v.final_coord_sha256 = sha256_file(workdir / "coord")
    except NativeFormatError as exc:
        fail("missing_output", f"final coord unreadable: {exc}")
        return v

    cosmo_path = workdir / job["cosmo_out"]
    if not cosmo_path.is_file():
        fail("missing_output", f"{job['cosmo_out']} not written")
    else:
        try:
            cf = parse_cosmo(cosmo_path.read_text(encoding="utf-8", errors="replace"))
        except NativeFormatError as exc:
            fail("cosmo_invalid", f"{job['cosmo_out']}: {exc}")
        else:
            checks = check_cosmo(
                cf,
                expected_elements=[a.element for a in final_atoms],
                expected_charge=job["charge"],
                expected_coords=[a.xyz for a in final_atoms],
                require_fine=job["require_fine_cavity"],
                expected_basis=job["basis_label"],
                expected_functional=job["functional"],
            )
            for c in checks:
                if not c.ok:
                    fail("cosmo_invalid", f"{c.name}: {c.detail}")
            v.cosmo_file = job["cosmo_out"]
            v.cosmo_sha256 = sha256_file(cosmo_path)
            v.energy_hartree = cf.energies.get("Total energy [a.u.]")
            v.cosmo_summary = {
                "cavity_version": cf.cavity_version,
                "segments": len(cf.segments),
                "area_bohr2": cf.number("area"),
                "volume_bohr3": cf.number("volume"),
                "screening_charge": cf.screening,
                "energies_hartree": cf.energies,
            }
    if v.energy_hartree is None or not math.isfinite(v.energy_hartree):
        fail("missing_output", "no total energy in the COSMO file")
    if cs.last_energy is not None and v.energy_hartree is not None:
        if abs(cs.last_energy - v.energy_hartree) > 1e-6:
            v.warnings.append(
                f"control $energy {cs.last_energy} differs from COSMO total energy "
                f"{v.energy_hartree}"
            )

    ident = check_identity(
        kind=job["identity"]["kind"],
        seed_atoms=seed_atoms,
        final_atoms=final_atoms,
        bonds=[tuple(b) for b in job["identity"]["bonds"]],
        metal_index=job["identity"]["metal_index"],
        donors=job["identity"]["donors"],
        seed_shape=job["identity"]["seed_shape"],
    )
    v.identity = {"ok": ident.ok, "problems": ident.problems, **ident.info}
    for p in ident.problems:
        fail("identity_changed", p)
    if ident.info.get("shape_changed"):
        v.warnings.append(
            f"coordination polyhedron changed from {job['identity']['seed_shape']} to "
            f"{ident.info.get('closest_ideal_shape')} (composition and donor count retained)"
        )
    return v
