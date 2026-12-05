"""Extract native COSMOtherm results into CSV datasets (spec Sections 9 and 11).

Re-extraction never starts COSMOtherm and is idempotent. Chemical potentials come from the
.out file (manual Example 4-2) and are cross-checked against the ``ctab`` table of the .tab
file when a table with ``Compound`` and ``Mu`` columns is found. Derived quantities use only
pairs with the same species, level and temperature:

* ``transfer_gibbs_energies.csv``: Mu(medium) - Mu(pure water reference) (spec 9.4);
* ``composition_effects.csv``: Mu(B) - Mu(A) (water) and Mu(C) - Mu(B) (peroxide) (spec 9.5);
* ``benchmarks.csv``: Mu(project file) - Mu(COSMObase file) in water (spec 5.5.4);
* ``solvent_rankings.csv``, ``ranking_robustness.csv``, ``ranking_verdicts.csv``: solvent
  rankings per metal species form and their agreement across forms (spec 13.2).

Further datasets: activity coefficients (neutral species only usable), native salt screening
with a check that mu(solv) equals sum(nu_i * Mu_i) from the affinity job, salt transfer
relative to water, sigma profiles and potentials, and every native warning/note classified by
the registry's warning rules (``native_messages.csv``). Every row carries ``scope``:
``diagnostic`` for qualification runs or unverified files, which must never enter production
rankings.
"""

from __future__ import annotations

import csv
import json
import math
import re
from pathlib import Path

from pcb_leaching.cosmotherm.adapters import read_gamma, read_pot, read_salts
from pcb_leaching.cosmotherm.outfile import parse_out
from pcb_leaching.cosmotherm.planner import BACKEND
from pcb_leaching.cosmotherm.registry import CosmothermRegistry, classify_message
from pcb_leaching.cosmotherm.tabfile import parse_tab
from pcb_leaching.errors import PcbLeachingError
from pcb_leaching.execution.manifest import Manifest
from pcb_leaching.library.loader import Library
from pcb_leaching.thermodynamics.rankings import analyse, forms_from_rows

MU_PROPERTY = "Chemical potential of the compound in the mixture"
REFERENCE_STATE = "pseudo-chemical potential (mu - RT ln x), mole-fraction scale"
OUT_HALF_ULP = 0.5e-5  # .out prints five decimals (manual Example 4-2)
SALT_RECON_TOL_KJ = 2e-5  # mu(solv) has 8 decimals, ctab Mu 5 decimals


def _half_ulp(text: str) -> float:
    """Half a unit in the last printed decimal of a table cell (exponent forms included)."""
    core = text.strip("[]")
    mant, _, exp = core.upper().replace("D", "E").partition("E")
    decimals = len(mant.split(".", 1)[1]) if "." in mant else 0
    return 0.5 * 10 ** (-decimals) * 10 ** (int(exp) if exp else 0)


def _tab_mu(tab_path: Path, n_mixtures: int) -> tuple[list[dict] | None, str]:
    """Mu per mixture from the native ctab tables ("Property  job N : Mixture - compound
    properties", column ``mu``; fixture probe_wat_bp_tzvp). Tables are matched by job number,
    never by position."""
    if not tab_path.is_file():
        return None, "no .tab file"
    tab = parse_tab(tab_path)
    by_job: dict[int, object] = {}
    for b in tab.blocks:
        if "compound properties" not in b.meta.get("property", "").lower():
            continue
        if b.job_index is None or b.job_index in by_job:
            return None, "compound-property table without a unique job number"
        by_job[b.job_index] = b
    out: list[dict] = []
    for n in range(1, n_mixtures + 1):
        b = by_job.get(n)
        if b is None:
            return None, f"no compound-property table for job {n}"
        mu_cols = [i for i, h in enumerate(b.header) if h.lower() == "mu"]
        if len(mu_cols) != 1 or "Compound" not in b.header:
            return None, f"job {n}: expected one 'mu' and one 'Compound' column"
        ci, mi = b.column("Compound"), mu_cols[0]
        vals: dict[str, tuple[float, float]] = {}
        for row in b.rows:
            if row[mi].value is None:
                return None, f"non-numeric mu for {row[ci].text}"
            vals[row[ci].text] = (row[mi].value, _half_ulp(row[mi].text))
        out.append(vals)
    return out, "ok"


def read_prf(path: Path) -> dict[str, list[tuple[float, float]]]:
    """Sections of a native .prf file: ``# Sigma profile (s [e/nm^2], p(s)) for <cosmo path>``
    followed by two numeric columns (fixture probe_wat_bp_tzvp). Keyed by the COSMO path."""
    sections: dict[str, list[tuple[float, float]]] = {}
    current: list[tuple[float, float]] | None = None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("#"):
            m = re.match(r"#\s*Sigma profile \(s \[e/nm\^2\], p\(s\)\) for (.+?)\s*$", line)
            if not m:
                raise ValueError(f"unexpected .prf header: {line!r}")
            current = sections.setdefault(m.group(1), [])
            continue
        f = line.split()
        if not f:
            continue
        if current is None or len(f) != 2:
            raise ValueError(f"unexpected .prf line: {line!r}")
        current.append((float(f[0]), float(f[1])))
    return sections


def _tab_props(tab_path: Path) -> dict[str, dict[str, float | None]]:
    """Area (nm^2) and Volume (nm^3) per compound from the native ctab table."""
    out: dict[str, dict[str, float | None]] = {}
    if not tab_path.is_file():
        return out
    for b in parse_tab(tab_path).blocks:
        if "compound properties" in b.meta.get("property", "").lower() and "Area" in b.header:
            ci, ai = b.column("Compound"), b.column("Area")
            vi = b.column("Volume") if "Volume" in b.header else None
            for row in b.rows:
                out[row[ci].text] = {
                    "area": row[ai].value,
                    "volume": row[vi].value if vi is not None else None,
                }
    return out


def _tab_area_nm2(tab_path: Path) -> dict[str, float]:
    return {c: v["area"] for c, v in _tab_props(tab_path).items() if v["area"] is not None}


def scope_of(meta: dict) -> str:
    unverified = any(f["readiness_at_plan"] != "validated" for f in meta["files"])
    return "diagnostic" if meta["purpose"] != "production" or unverified else "production"


PRF_AREA_REL_TOL = 0.005  # p(s) is printed with three decimals on a 61-point grid


def _profiles(adir: Path, meta: dict, job_id: str, scope: str) -> tuple[list[dict], str | None]:
    """Sigma profiles from the native .prf, checked against the compound areas in .tab.

    Natively (fixture probe_wat_bp_tzvp, UNIT=SI): s in e/nm^2 on a 0.1 grid from -3 to 3, and
    sum p(s) equals the molecular area in Angstrom^2 (43.068 vs Area 0.43070 nm^2), so p(s) is
    the surface area (Angstrom^2) in each 0.1 e/nm^2 bin.
    """
    prf = adir / "job.prf"
    if not prf.is_file():
        return [], "no .prf file"
    sections = read_prf(prf)
    areas = _tab_area_nm2(adir / "job.tab")
    rows: list[dict] = []
    problems: list[str] = []
    for f in meta["files"]:
        comp = f["compound"]
        # A conformer set (Milestone 5) has one native profile per conformer file. Each is
        # checked against that file's own surface area: the .tab Area of the compound is the
        # conformer-weighted average and fits none of them.
        parts = [(c["path"], c["sha256"], Path(c["path"]).name) for c in f.get("conformers", [])]
        for path, sha, conformer in parts or [(f["path"], f["sha256"], None)]:
            label = f"{comp} ({conformer})" if conformer else comp
            sec = sections.get(path)
            if sec is None:
                problems.append(f"{label}: no profile for {path}")
                continue
            total = sum(p for _, p in sec)
            ref_a2 = _cosmo_area_a2(Path(path)) if conformer else None
            area = areas.get(comp) if conformer is None else None
            if conformer and ref_a2 is None:
                problems.append(f"{label}: no area in the COSMO file")
            elif conformer and abs(total - ref_a2) > PRF_AREA_REL_TOL * ref_a2:
                problems.append(f"{label}: sum p(s) {total:.3f} vs COSMO area {ref_a2:.3f} A^2")
            elif not conformer and area is None:
                problems.append(f"{comp}: no Area in .tab")
            elif not conformer and abs(total - 100 * area) > PRF_AREA_REL_TOL * 100 * area:
                problems.append(f"{comp}: sum p(s) {total:.3f} vs area {100 * area:.3f} A^2")
            for sig, p in sec:
                rows.append(
                    {
                        "job_id": job_id,
                        "level": meta["level"],
                        "compound": comp,
                        "species_id": f["species_id"],
                        "file_origin": f["origin"],
                        "cosmo_sha256": sha,
                        "conformer": conformer,
                        "sigma_e_per_nm2": sig,
                        "p_area_A2_per_bin": p,
                        "bin_width_e_per_nm2": 0.1,
                        "scope": scope,
                    }
                )
    return rows, "; ".join(problems) or None


BOHR2_TO_A2 = 0.529177210903**2


def _cosmo_area_a2(path: Path) -> float | None:
    """Surface area of a native COSMO file in Angstrom^2 (``$cosmo_data area=`` is in bohr^2:
    mal_c0 436.65 bohr^2 = 122.28 A^2, its native profile sum)."""
    try:
        m = re.search(r"\barea=\s*([0-9.]+)", path.read_text("utf-8", errors="replace"))
    except OSError:
        return None
    return float(m.group(1)) * BOHR2_TO_A2 if m else None


def _write(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".csv.tmp")
    cols: list[str] = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r[k]) for k in cols})
    tmp.replace(path)


_MSG_COMPOUND = (
    re.compile(r"for molecule\s+([a-z0-9_]+)"),
    re.compile(r"(?:not parameterized|wrong charge)\s*:\s*([a-z0-9_]+)"),
)


def _messages(adir: Path, meta: dict, job_id: str, registry: CosmothermRegistry) -> list[dict]:
    out_path = adir / "job.out"
    if not out_path.is_file():
        return []
    out = parse_out(out_path)
    rows = []
    for text in sorted(set(out.warnings + out.notes)):
        rule = classify_message(registry, text)
        if (
            rule is not None
            and rule.qualification == "harmless"
            and rule.id == "gas_energy_estimated"
        ):
            continue  # one line per compound; documented in the registry
        comp = None
        for rx in _MSG_COMPOUND:
            if (m := rx.search(text)) and m.group(1) not in ("compound", "elements"):
                comp = m.group(1)
                break
        if comp is None and (mc := re.search(r"(?:in|molecule) compound (\d+)", text)):
            idx = int(mc.group(1)) - 1
            comp = meta["files"][idx]["compound"] if idx < len(meta["files"]) else None
        rows.append(
            {
                "job_id": job_id,
                "level": meta["level"],
                "kind": meta["kind"],
                "compound": comp,
                "rule": rule.id if rule else "unclassified",
                "qualification": rule.qualification if rule else "review",
                "message": text,
            }
        )
    return rows


def extract(
    run_dir: Path,
    manifest: Manifest,
    lib: Library,
    run_name: str,
    registry: CosmothermRegistry | None = None,
) -> dict:
    from pcb_leaching.cosmotherm.registry import load_cosmotherm_registry

    registry = registry or load_cosmotherm_registry()
    jobs = manifest.jobs(BACKEND)
    mu_rows: list[dict] = []
    profiles: list[dict] = []
    profile_problems: list[dict] = []
    failures: list[dict] = []
    gamma_rows: list[dict] = []
    salt_rows: list[dict] = []
    pot_rows: list[dict] = []
    messages: list[dict] = []
    adapter_problems: list[dict] = []
    bench_props: dict[str, dict] = {}
    bench_geometry: dict[str, dict] = {}
    for j in jobs:
        if j.status != "completed":
            failures.append(
                {"job_id": j.job_id, "kind": j.kind, "status": j.status, "reason": j.reason}
            )
            continue
        meta = json.loads((run_dir / j.workdir / "metadata.json").read_text("utf-8"))
        meta.setdefault("kind", j.kind)
        adir = run_dir / j.result["attempt_dir"]
        messages.extend(_messages(adir, meta, j.job_id, registry))
        if j.kind == "benchmark":
            bench_props[j.job_id] = _tab_props(adir / "job.tab")
            bench_geometry[j.job_id] = _geometry_match(meta)
        try:
            if j.kind == "gamma":
                gamma_rows.extend(_gamma(adir, meta, j.job_id, lib))
            if j.kind == "salt":
                salt_rows.extend(_salts(adir, meta, j.job_id))
            if meta["expect"].get("sigma_potential"):
                pot_rows.extend(_pot(adir, meta, j.job_id))
        except ValueError as exc:
            adapter_problems.append({"job_id": j.job_id, "problem": str(exc)})
        if meta["expect"].get("sigma_profile"):
            adir = run_dir / j.result["attempt_dir"]
            try:
                prof_rows, prof_problem = _profiles(adir, meta, j.job_id, scope_of(meta))
            except ValueError as exc:
                prof_rows, prof_problem = [], str(exc)
            profiles.extend(prof_rows)
            if prof_problem:
                profile_problems.append({"job_id": j.job_id, "problem": prof_problem})
        mus = j.result.get("mu_kj_mol")
        if not mus:
            continue
        tab_mus, tab_note = _tab_mu(adir / "job.tab", len(mus))
        medium = meta.get("medium") or {}
        files = {f["compound"]: f for f in meta["files"]}
        scope = scope_of(meta)
        fractions = medium.get("mole_fractions") or {"wat": 1.0}
        for idx, mix in enumerate(mus):
            temp = meta["expect"]["mixtures"][idx]["T_K"]
            tab_mu = tab_mus[idx] if tab_mus is not None else None
            for comp, value in mix.items():
                f = files[comp]
                sid = f["species_id"]
                if tab_mu is None:
                    check = f"not checked: {tab_note}"
                elif comp not in tab_mu:
                    check = "compound missing in .tab"
                elif abs(tab_mu[comp][0] - value) <= tab_mu[comp][1] + OUT_HALF_ULP + 1e-12:
                    check = "agree"
                else:
                    check = f"DISAGREE (.tab {tab_mu[comp][0]})"
                x = fractions.get(comp, 0.0) if f["origin"] == "project" else 0.0
                mu_rows.append(
                    {
                        "run_id": run_name,
                        "job_id": j.job_id,
                        "job_kind": j.kind,
                        "attempt_dir": j.result["attempt_dir"],
                        "scope": scope,
                        "level": meta["level"],
                        "medium_id": medium.get("id", "probe_water@298.15K"),
                        "medium_status": medium.get("status", "reported"),
                        "formulation_id": medium.get("formulation_id"),
                        "variant": medium.get("variant"),
                        "temperature_k": temp,
                        "compound": comp,
                        "species_id": sid,
                        "file_origin": f["origin"],
                        "charge": lib.species[sid].charge if sid in lib.species else None,
                        "mole_fraction": x,
                        "concentration": "infinite_dilution" if x == 0 else "finite",
                        "native_property": MU_PROPERTY,
                        "native_value": value,
                        "native_unit": "kJ/mol",
                        "property": "mu_pseudo",
                        "value": value,
                        "unit": "kJ/mol",
                        "reference_state": REFERENCE_STATE,
                        "readiness_at_plan": f["readiness_at_plan"],
                        "validity_scope": f.get("validated_scope"),
                        "tab_crosscheck": check,
                        "warnings": len(j.result.get("warnings", [])),
                    }
                )
    out_dir = run_dir / "cosmo-rs" / "extracted"
    _write(out_dir / "chemical_potentials.csv", mu_rows)
    transfer, effects, bench = _derived(mu_rows)
    _judge_benchmarks(bench, bench_props, profiles, registry, bench_geometry)
    _write(out_dir / "transfer_gibbs_energies.csv", transfer)
    _write(out_dir / "composition_effects.csv", effects)
    _write(out_dir / "benchmarks.csv", bench)
    _write(out_dir / "failures.csv", failures)
    _write(out_dir / "sigma_profiles.csv", profiles)
    _write(out_dir / "activity_coefficients.csv", gamma_rows)
    _reconstruct_salts(salt_rows, mu_rows)
    _write(out_dir / "salt_affinities.csv", salt_rows)
    salt_transfer = _salt_transfer(salt_rows)
    _write(out_dir / "salt_transfer_gibbs_energies.csv", salt_transfer)
    _write(out_dir / "sigma_potentials.csv", pot_rows)
    _write(out_dir / "native_messages.csv", messages)
    rankings, rank_pairs, rank_verdicts = analyse(forms_from_rows(transfer, salt_transfer, lib))
    _write(out_dir / "solvent_rankings.csv", rankings)
    _write(out_dir / "ranking_robustness.csv", rank_pairs)
    _write(out_dir / "ranking_verdicts.csv", rank_verdicts)
    disagree = [r for r in mu_rows if r["tab_crosscheck"].startswith("DISAGREE")]
    report = {
        "chemical_potentials": len(mu_rows),
        "transfer": len(transfer),
        "composition_effects": len(effects),
        "benchmarks": {r["species_id"] + "@" + r["level"]: r["verdict"] for r in bench},
        "failures": len(failures),
        "sigma_profiles": len({(r["job_id"], r["compound"]) for r in profiles}),
        "sigma_profile_problems": profile_problems,
        "tab_crosscheck": {
            "agree": sum(r["tab_crosscheck"] == "agree" for r in mu_rows),
            "disagree": len(disagree),
            "not_checked": sum(r["tab_crosscheck"].startswith("not checked") for r in mu_rows),
        },
        "activity_coefficients": len(gamma_rows),
        "salt_affinities": len(salt_rows),
        "salt_transfer": len(salt_transfer),
        "salt_reconstruction": {
            "agree": sum(r["reconstruction_check"] == "agree" for r in salt_rows),
            "disagree": sum(r["reconstruction_check"].startswith("DISAGREE") for r in salt_rows),
            "not_checked": sum(r["reconstruction_check"].startswith("not") for r in salt_rows),
        },
        "sigma_potentials": len({r["job_id"] for r in pot_rows}),
        "ranking_verdicts": {
            f"{v['level']}/{v['descriptor']}/{v['temperature_k']}/{v['metal']}": v["verdict"]
            for v in rank_verdicts
        },
        "adapter_problems": adapter_problems,
        "messages": _count_messages(messages),
        "scope": sorted({r["scope"] for r in mu_rows}),
    }
    (out_dir / "extraction_report.json").write_text(json.dumps(report, indent=1) + "\n", "utf-8")
    return report


def _derived(rows: list[dict]) -> tuple[list[dict], list[dict], list[dict]]:
    affinity = [r for r in rows if r["job_kind"] == "affinity" and r["file_origin"] == "project"]
    key = {(r["level"], r["medium_id"], r["species_id"]): r for r in affinity}
    refs = {
        (r["level"], r["temperature_k"], r["species_id"]): r
        for r in affinity
        if r["medium_id"].startswith("ref_water@")
    }
    transfer: list[dict] = []
    effects: list[dict] = []
    for r in affinity:
        if r["medium_id"].startswith("ref_water@"):
            continue
        ref = refs.get((r["level"], r["temperature_k"], r["species_id"]))
        if ref is None:
            continue
        both_dilute = r["concentration"] == ref["concentration"] == "infinite_dilution"
        transfer.append(
            {
                "level": r["level"],
                "species_id": r["species_id"],
                "charge": r["charge"],
                "medium_id": r["medium_id"],
                "medium_status": r["medium_status"],
                "reference_medium_id": ref["medium_id"],
                "temperature_k": r["temperature_k"],
                "delta_tr_mu_kj_mol": r["value"] - ref["value"],
                "convention": REFERENCE_STATE,
                "note": None
                if both_dilute and r["charge"] == 0
                else (
                    "single-ion value; convention dependent"
                    if both_dilute
                    else "species is a solvent constituent at finite x; not an infinite-"
                    "dilution transfer"
                ),
                "scope": "diagnostic" if "diagnostic" in (r["scope"], ref["scope"]) else r["scope"],
                "source_jobs": f"{r['job_id']};{ref['job_id']}",
            }
        )
    for (level, medium, sid), c in key.items():
        if not medium.endswith(".reported"):
            continue
        fid = medium[: -len(".reported")]
        a = key.get((level, f"{fid}.A_dry", sid))
        b = key.get((level, f"{fid}.B_water", sid))
        for name, hi, lo in (("water_effect", b, a), ("peroxide_effect", c, b)):
            if hi is None or lo is None:
                continue
            effects.append(
                {
                    "level": level,
                    "formulation_id": fid,
                    "species_id": sid,
                    "effect": name,
                    "from_medium": lo["medium_id"],
                    "to_medium": hi["medium_id"],
                    "temperature_k": hi["temperature_k"],
                    "delta_mu_kj_mol": hi["value"] - lo["value"],
                    "solute_state": "infinite_dilution"
                    if hi["concentration"] == lo["concentration"] == "infinite_dilution"
                    else "finite in at least one medium",
                    "scope": "diagnostic"
                    if "diagnostic" in (hi["scope"], lo["scope"])
                    else hi["scope"],
                }
            )
    bench: list[dict] = []
    bjobs: dict[str, dict[str, dict]] = {}
    for r in rows:
        if r["job_kind"] == "benchmark":
            bjobs.setdefault(r["job_id"], {})[r["compound"]] = r
    for jid, comps in sorted(bjobs.items()):
        refs_ = [c for c in comps if c.startswith("ref_")]
        for rc in refs_:
            sid = rc[len("ref_") :]
            if sid not in comps:
                continue
            p, q = comps[sid], comps[rc]
            bench.append(
                {
                    "job_id": jid,
                    "level": p["level"],
                    "species_id": sid,
                    "temperature_k": p["temperature_k"],
                    "mu_project_kj_mol": p["value"],
                    "mu_cosmobase_kj_mol": q["value"],
                    "delta_kj_mol": p["value"] - q["value"],
                    "comparison": "protocol equivalence, project vs COSMObase file",
                }
            )
    return transfer, effects, bench


# --- property adapters --------------------------------------------------------------------------


def _medium(meta: dict) -> dict:
    return meta.get("medium") or {}


def _gamma(adir: Path, meta: dict, job_id: str, lib: Library) -> list[dict]:
    values = read_gamma(adir / "job.tab", 1)
    medium = _medium(meta)
    fractions = medium.get("mole_fractions", {})
    files = {f["compound"]: f for f in meta["files"]}
    if set(values) != set(files):
        raise ValueError(f"ln(gamma) compounds {sorted(values)} != input {sorted(files)}")
    rows = []
    for comp, lng in values.items():
        sid = files[comp]["species_id"]
        charge = lib.species[sid].charge if sid in lib.species else None
        x = fractions.get(comp, 0.0)
        if charge:
            ref, usable = (
                "infinite dilution in the solvent (manual 2.3.2): 0 by construction",
                False,
            )
        else:
            ref = "pure compound (manual 2.3.2)"
            usable = True
        rows.append(
            {
                "job_id": job_id,
                "scope": scope_of(meta),
                "level": meta["level"],
                "medium_id": medium.get("id"),
                "medium_status": medium.get("status"),
                "temperature_k": medium.get("temperature_k"),
                "compound": comp,
                "species_id": sid,
                "charge": charge,
                "mole_fraction": x,
                "concentration": "infinite_dilution" if x == 0 else "finite",
                "ln_gamma": lng,
                "activity": (x * math.exp(lng)) if (usable and x > 0 and lng is not None) else None,
                "reference_state": ref,
                "usable": usable,
            }
        )
    return rows


def _salts(adir: Path, meta: dict, job_id: str) -> list[dict]:
    got = read_salts(adir / "job.tab")
    medium = _medium(meta)
    rows = []
    for n, planned in enumerate(meta["expect"].get("salts", []), start=1):
        r = got.get(n)
        if r is None or r.components != planned["components"]:
            raise ValueError(f"salt job {n}: expected {planned['salt_id']}")
        v = r.values
        rows.append(
            {
                "job_id": job_id,
                "scope": scope_of(meta),
                "level": meta["level"],
                "medium_id": medium.get("id"),
                "medium_kind": medium.get("kind"),
                "medium_status": medium.get("status"),
                "temperature_k": medium.get("temperature_k"),
                "salt_id": planned["salt_id"],
                "native_name": r.native_name,
                "components": ";".join(f"{c}:{k}" for c, k in sorted(r.components.items())),
                "shared_with_solvent": ";".join(planned.get("shared_with_solvent", [])),
                "mu_self_kj_mol": v["mu(self)"],
                "mu_solv_kj_mol": v["mu(solv)"],
                "dg_fus_kj_mol": v["DG_fus"],
                "log10_x_solub_native": v["log10(x_solub)"],
                "miscible_flag": v["log10(x_solub)"] == 0.0,
                "w_solub_native": v["w_solub"],
                "convention": "per formula unit; mu(solv) = sum nu_i Mu_i (pseudo-chemical "
                "potentials; a shared solvent ion enters at its finite-x Mu, without RT ln x); "
                "mu(self) = pure liquid stoichiometric salt; DG_fus = 0",
                "note": "log10(x_solub) is not a solid solubility (DG_fus = 0); 0 means miscible",
            }
        )
    return rows


def _reconstruct_salts(salt_rows: list[dict], mu_rows: list[dict]) -> None:
    """Check native mu(solv) against sum(nu_i * Mu_i) from the same medium's affinity job."""
    mu = {
        (r["level"], r["medium_id"], r["compound"]): r["value"]
        for r in mu_rows
        if r["job_kind"] == "affinity" and r["file_origin"] == "project"
    }
    for r in salt_rows:
        comps = dict(c.split(":") for c in r["components"].split(";"))
        terms = [mu.get((r["level"], r["medium_id"], c)) for c in comps]
        if any(t is None for t in terms):
            r["mu_solv_reconstructed_kj_mol"] = None
            r["reconstruction_check"] = "not checked: affinity values missing"
            continue
        recon = sum(int(k) * t for k, t in zip(comps.values(), terms, strict=True))
        r["mu_solv_reconstructed_kj_mol"] = recon
        diff = abs(recon - r["mu_solv_kj_mol"])
        tol = SALT_RECON_TOL_KJ * sum(int(k) for k in comps.values()) + 1e-12
        r["reconstruction_check"] = "agree" if diff <= tol else f"DISAGREE ({diff:.2e})"


def _salt_transfer(salt_rows: list[dict]) -> list[dict]:
    ref = {
        (r["level"], r["temperature_k"], r["salt_id"]): r
        for r in salt_rows
        if r["medium_kind"] == "reference"
    }
    out = []
    for r in salt_rows:
        if r["medium_kind"] == "reference":
            continue
        w = ref.get((r["level"], r["temperature_k"], r["salt_id"]))
        if w is None:
            continue
        out.append(
            {
                "level": r["level"],
                "salt_id": r["salt_id"],
                "medium_id": r["medium_id"],
                "medium_status": r["medium_status"],
                "reference_medium_id": w["medium_id"],
                "temperature_k": r["temperature_k"],
                "delta_tr_mu_salt_kj_mol": r["mu_solv_kj_mol"] - w["mu_solv_kj_mol"],
                "per": "formula unit (one metal atom)",
                "convention": r["convention"],
                "shared_with_solvent": r["shared_with_solvent"],
                "scope": "diagnostic" if "diagnostic" in (r["scope"], w["scope"]) else r["scope"],
                "source_jobs": f"{r['job_id']};{w['job_id']}",
            }
        )
    return out


def _pot(adir: Path, meta: dict, job_id: str) -> list[dict]:
    settings, pts = read_pot(adir / "job.pot")
    medium = _medium(meta)
    t = medium.get("temperature_k")
    m = re.search(r"T=\s*([0-9.]+)\s*K", settings)
    if t is None or m is None or abs(float(m.group(1)) - t) > 0.01:
        raise ValueError(f".pot settings {settings!r} do not match T={t}")
    return [
        {
            "job_id": job_id,
            "scope": scope_of(meta),
            "level": meta["level"],
            "medium_id": medium.get("id"),
            "medium_status": medium.get("status"),
            "temperature_k": t,
            "sigma_e_per_nm2": s,
            "mu_sigma_kj_per_mol_nm2": v,
            "note": "FINE potentials exclude vdW; COSMOtherm advises TZVP potentials"
            if "FINE" in meta["level"]
            else None,
        }
        for s, v in pts
    ]


def _count_messages(rows: list[dict]) -> dict:
    """Per level: rule -> qualification, compounds named, and jobs affected."""
    out: dict[str, dict[str, dict]] = {}
    for r in rows:
        d = out.setdefault(r["level"], {}).setdefault(
            r["rule"], {"qualification": r["qualification"], "compounds": set(), "jobs": 0}
        )
        d["jobs"] += 1
        if r["compound"]:
            d["compounds"].add(r["compound"])
    return {
        lv: {k: {**v, "compounds": sorted(v["compounds"])} for k, v in sorted(rules.items())}
        for lv, rules in sorted(out.items())
    }


BOHR_A = 0.529177210903


def _distance_signature(path: Path) -> tuple[list[str], dict[tuple[str, str], list[float]]]:
    """Elements and sorted interatomic distances (angstrom) per element pair: independent of
    orientation, position and atom order. ``$coord_rad`` is read as bohr (native files)."""
    from pcb_leaching.turbomole.cosmofile import parse_cosmo

    atoms = parse_cosmo(path.read_text("utf-8", errors="replace")).atoms
    dist: dict[tuple[str, str], list[float]] = {}
    for i, a in enumerate(atoms):
        for b in atoms[i + 1 :]:
            key = tuple(sorted((a.element.lower(), b.element.lower())))
            d = BOHR_A * math.dist((a.x, a.y, a.z), (b.x, b.y, b.z))
            dist.setdefault(key, []).append(d)  # type: ignore[arg-type]
    return sorted(a.element.lower() for a in atoms), {k: sorted(v) for k, v in dist.items()}


def _geometry_match(meta: dict) -> dict:
    """Compare the project and COSMObase geometries of a benchmark pair (spec 5.5.4)."""
    files = {f["compound"]: f for f in meta.get("files", [])}
    pair = (meta.get("expect") or {}).get("pair") or []
    if len(pair) != 2 or any(c not in files for c in pair):
        return {"max_dev_a": None, "note": "benchmark pair not found in metadata"}
    try:
        e1, d1 = _distance_signature(Path(files[pair[0]]["path"]))
        e2, d2 = _distance_signature(Path(files[pair[1]]["path"]))
    except (OSError, ValueError, PcbLeachingError) as exc:  # unreadable or malformed file
        return {"max_dev_a": None, "note": f"geometry not readable: {exc}"}
    if e1 != e2 or d1.keys() != d2.keys():
        return {"max_dev_a": math.inf, "note": "different atoms"}
    # Same element multiset, so every element pair has the same number of distances.
    devs = [abs(x - y) for k in d1 for x, y in zip(d1[k], d2[k], strict=True)]
    return {"max_dev_a": max(devs, default=0.0), "note": ""}


def _judge_benchmarks(
    bench: list[dict],
    props: dict[str, dict],
    profiles: list[dict],
    registry: CosmothermRegistry,
    geometry: dict[str, dict] | None = None,
) -> None:
    """Judge COSMObase comparisons. With ``geometry`` (job id -> ``_geometry_match`` result),
    only pairs with matching geometry are protocol-equivalence benchmarks with a pass/fail
    verdict; the others are scientific sensitivity comparisons (spec 5.5.4) and are reported
    without a verdict. Without it, every pair is judged as a benchmark."""
    tol = registry.data.benchmark_tolerances
    prof: dict[tuple[str, str], dict[float, float]] = {}
    for r in profiles:
        if r.get("conformer"):
            continue  # a conformer set has no single profile to compare
        prof.setdefault((r["job_id"], r["compound"]), {})[r["sigma_e_per_nm2"]] = r[
            "p_area_A2_per_bin"
        ]
    for b in bench:
        sid, jid = b["species_id"], b["job_id"]
        pp, rp = props.get(jid, {}).get(sid, {}), props.get(jid, {}).get(f"ref_{sid}", {})
        checks: dict[str, bool | None] = {}

        def rel(a, c):
            return None if a is None or c is None or c == 0 else abs(a - c) / abs(c)

        b["area_rel_diff"] = rel(pp.get("area"), rp.get("area"))
        b["volume_rel_diff"] = rel(pp.get("volume"), rp.get("volume"))
        p1, p2 = prof.get((jid, sid)), prof.get((jid, f"ref_{sid}"))
        if p1 and p2 and set(p1) == set(p2) and rp.get("area"):
            b["sigma_profile_l1_rel_area"] = sum(abs(p1[k] - p2[k]) for k in p1) / (
                100 * rp["area"]
            )
        else:
            b["sigma_profile_l1_rel_area"] = None
        if tol is None:
            b["verdict"] = "no tolerances set"
            continue
        if geometry is not None:
            g = geometry.get(jid) or {"max_dev_a": None, "note": "geometry not checked"}
            dev = g["max_dev_a"]
            b["geometry_max_dev_a"] = dev
            if dev is None:
                b["comparison"] = "COSMObase comparison, geometry not established"
                b["verdict"] = f"incomplete: geometry ({g['note']})"
                continue
            if dev > tol.geometry_max_dev_a:
                b["comparison"] = (
                    "scientific sensitivity comparison, project vs COSMObase geometry "
                    f"({g['note'] or f'max distance difference {dev:.3g} A'})"
                )
                b["tolerances"] = ""
                b["verdict"] = "not applicable: geometry differs"
                continue
            b["comparison"] = (
                "protocol equivalence, project vs COSMObase file "
                f"(geometry matched, max distance difference {dev:.2g} A)"
            )
        checks["mu"] = abs(b["delta_kj_mol"]) <= tol.mu_abs_kj_mol
        checks["area"] = None if b["area_rel_diff"] is None else b["area_rel_diff"] <= tol.area_rel
        checks["volume"] = (
            None if b["volume_rel_diff"] is None else b["volume_rel_diff"] <= tol.volume_rel
        )
        checks["sigma_profile"] = (
            None
            if b["sigma_profile_l1_rel_area"] is None
            else b["sigma_profile_l1_rel_area"] <= tol.sigma_profile_l1_rel_area
        )
        missing = [k for k, v in checks.items() if v is None]
        failed = [k for k, v in checks.items() if v is False]
        b["tolerances"] = (
            f"|dMu|<={tol.mu_abs_kj_mol} kJ/mol; area,volume rel<={tol.area_rel},"
            f"{tol.volume_rel}; sigma L1/area<={tol.sigma_profile_l1_rel_area} ({tol.decided})"
        )
        b["verdict"] = (
            f"fail: {','.join(failed)}"
            if failed
            else f"incomplete: {','.join(missing)}"
            if missing
            else "pass"
        )
