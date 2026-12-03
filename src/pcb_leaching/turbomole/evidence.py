"""Harvest native reference evidence from existing TURBOMOLE/TmoleX job directories.

A reference job is any directory that contains a native ``control`` file. For each one the
harvester records the effective settings (functional, grid, RI, basis/auxiliary/ECP names,
COSMO settings and radii), the module call, the completion markers, the electronic state
reported by the program and the integrity of any ``.cosmo`` file. Basis, auxiliary and ECP
blocks written by the native tools are stored by content hash, with conflicts reported.

The harvester reads files only. It never runs a program and never modifies the source
directories. Reference jobs are evidence about the native protocol and the installed basis
data; they are *not* published to the COSMO library (spec Sections 5.4 and 5.5.2).

Standard library only, so it also runs where the package dependencies are not installed.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass, field
from pathlib import Path

from pcb_leaching.turbomole.cosmofile import check_cosmo, parse_cosmo
from pcb_leaching.turbomole.native import (
    BasisBlock,
    NativeFormatError,
    group_map,
    group_settings,
    parse_atom_assignments,
    parse_basis_file,
    parse_coord,
    parse_job_start,
    read_convergence_file,
    summarize_control,
    summarize_ridft_output,
)

EVIDENCE_SCHEMA = 1
# Files whose hashes identify a reference job's inputs and outputs.
HASHED_FILES = ("control", "basis", "auxbasis", "coord", "job.start", "energy")
SKIP_DIRS = {".git", "__pycache__", "temp"}


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def block_digest(kind: str, element: str, name: str, body: str) -> str:
    """Content address of a basis/ECP block, including its identity.

    The identity is part of the digest because identical bodies occur under different names
    (for Ag the def-ecp and def2-ecp blocks are the same ECP).
    """
    return sha256_text(f"{kind}\n{element}\n{name}\n{body}")


def sha256_path(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _read(path: Path) -> str | None:
    try:
        return path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None


# --- vendor job templates --------------------------------------------------------------------


@dataclass
class TemplateStep:
    name: str
    level_of_theory: str
    basis: str
    functional: str | None
    gridsize: str | None
    dispersion: str | None
    ri: str | None
    multiplicity: str | None
    scf_max_iterations: str | None
    scf_energy: str | None
    cosmo: dict[str, str]
    cosmo_enabled: bool
    job_type: dict[str, str]
    semi_empirical: dict[str, str]


@dataclass
class TemplateEvidence:
    path: str
    sha256: str
    steps: list[TemplateStep]


def _text(node: ET.Element | None, tag: str) -> str | None:
    if node is None:
        return None
    child = node.find(tag)
    return child.text.strip() if child is not None and child.text else None


def parse_template(path: Path) -> TemplateEvidence:
    """Read a TmoleX job template (``<templatelist>``) as found in a project directory."""
    root = ET.parse(path).getroot()  # local vendor file; no external entities are resolved
    if root.tag != "templatelist":
        raise NativeFormatError(f"{path}: not a TmoleX templatelist")
    steps = []
    for jt in root.findall("jobtemplate"):
        dft = jt.find("dftSettings")
        scf = jt.find("scfConvergenceParameter")
        cosmo = jt.find("cosmo")
        job = jt.find("jobType")
        semi = jt.find("semiEmpiricSettings")
        steps.append(
            TemplateStep(
                name=_text(jt, "name") or "",
                level_of_theory=_text(jt, "levelOfTheory") or "",
                basis=_text(jt, "basis") or "",
                functional=_text(dft, "functional"),
                gridsize=_text(dft, "gridsize"),
                dispersion=_text(dft, "disp"),
                ri=_text(jt, "ri"),
                multiplicity=_text(jt, "multiplicity"),
                scf_max_iterations=_text(scf, "maxIterations"),
                scf_energy=_text(scf, "energy"),
                cosmo=dict(cosmo.attrib) if cosmo is not None else {},
                cosmo_enabled=bool(cosmo is not None and (cosmo.text or "").strip() == "on"),
                job_type=dict(job.attrib) if job is not None else {},
                semi_empirical=(
                    {c.tag: (c.text or "").strip() for c in semi} if semi is not None else {}
                ),
            )
        )
    return TemplateEvidence(str(path), sha256_path(path), steps)


# --- reference jobs --------------------------------------------------------------------------


@dataclass
class JobEvidence:
    path: str
    title: str | None
    subtitle: str | None
    elements: list[str]
    n_atoms: int
    charge: float | None
    assignments: dict[str, dict[str, str]]  # element -> {basis, jbas, ecp}
    ecp_ncore: dict[str, int]
    cosmo_radii: dict[str, float]
    cosmo_settings: dict[str, str]
    cosmo_isorad: bool
    dft: dict[str, str]
    ri: dict[str, str]
    scf: dict[str, str]
    turpac: list[str]
    jobex_call: str | None
    module_directory: str | None
    opt_converged: bool | None
    status_markers: list[str]
    program_output: dict | None
    occupation: dict
    ssquare: float | None
    charge_from_ridft: float | None
    energy: float | None
    cosmo_files: dict[str, dict]
    file_hashes: dict[str, str]
    role: str = "job"  # "job", or "tmolex_input" for a template-job parent directory
    source_dir: Path | None = field(default=None, repr=False)
    blocks: list[dict] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)

    @property
    def stage_key(self) -> str:
        basis = sorted({a.get("basis", "") for a in self.assignments.values()})
        kind = "turpac" if self.turpac else ("fine" if self.cosmo_isorad else "cosmo")
        if not self.cosmo_settings and not self.turpac:
            kind = "gas"
        return f"{kind}:{'/'.join(basis)}"


def _strip_element(value: str) -> str:
    parts = value.split()
    return " ".join(parts[1:]) if len(parts) > 1 else value


def harvest_job(job_dir: Path, root: Path) -> JobEvidence:
    control_text = _read(job_dir / "control") or ""
    summary = summarize_control(control_text)
    gm = group_map(summary.groups)
    problems: list[str] = []

    elements: list[str] = []
    try:
        coord_text = _read(job_dir / "coord")
        atoms = parse_coord(coord_text) if coord_text else []
        elements = [a.element for a in atoms]
    except NativeFormatError as exc:
        atoms = []
        problems.append(f"coord: {exc}")

    assignments: dict[str, dict[str, str]] = {}
    if "atoms" in gm:
        for a in parse_atom_assignments(gm["atoms"]):
            assignments[a.element] = {k: _strip_element(v) for k, v in a.settings.items()}
    radii: dict[str, float] = {}
    if "cosmo_atoms" in gm:
        for a in parse_atom_assignments(gm["cosmo_atoms"]):
            if "radius" in a.settings:
                r = float(a.settings["radius"])
                if a.element in radii and radii[a.element] != r:
                    problems.append(f"element {a.element} has several COSMO radii")
                radii[a.element] = r

    blocks: list[BasisBlock] = []
    for name in ("basis", "auxbasis"):
        text = _read(job_dir / name)
        if text:
            try:
                blocks.extend(parse_basis_file(text))
            except NativeFormatError as exc:
                problems.append(f"{name}: {exc}")
    ncore = {b.element: b.ncore for b in blocks if b.kind == "ecp" and b.ncore is not None}

    dft = group_settings(gm["dft"]) if "dft" in gm else {}
    ri = {k: (gm[k].args or "on") for k in ("rij", "marij", "ricore") if k in gm}
    scf = {
        k: gm[k].args for k in ("scfconv", "scfiterlimit", "scfdamp", "scforbitalshift") if k in gm
    }
    turpac = [ln.strip() for ln in gm["turpac"].body if ln.strip()] if "turpac" in gm else []

    start = parse_job_start(_read(job_dir / "job.start") or "")
    markers = sorted(
        p.name
        for p in job_dir.iterdir()
        if p.name
        in {"GEO_OPT_CONVERGED", "GEO_OPT_FAILED", "converged", "not.converged", "error.output"}
    )
    opt = None
    for name in ("converged", "not.converged"):
        text = _read(job_dir / name)
        if text is not None:
            opt = read_convergence_file(text)
    out_text = None
    for name in ("ridft.out", "job.last"):
        out_text = _read(job_dir / name)
        if out_text:
            break
    err = _read(job_dir / "error.output") or ""
    program = None
    if out_text or err:
        po = summarize_ridft_output((out_text or "") + "\n" + err)
        program = asdict(po)

    cosmo_files: dict[str, dict] = {}
    for p in sorted(job_dir.glob("*.cosmo")):
        try:
            cf = parse_cosmo(p.read_text(encoding="utf-8", errors="replace"))
            checks = check_cosmo(
                cf,
                expected_elements=elements or None,
                expected_charge=round(summary.eht_charge)
                if summary.eht_charge is not None
                else None,
            )
            cosmo_files[p.name] = {
                "sha256": sha256_path(p),
                "program": cf.program,
                "cavity_version": cf.cavity_version,
                "functional": cf.functional,
                "basis": cf.basis,
                "epsilon": cf.epsilon,
                "segments": len(cf.segments),
                "screening": cf.screening,
                "failed_checks": [f"{c.name}: {c.detail}" for c in checks if not c.ok],
            }
        except NativeFormatError as exc:
            cosmo_files[p.name] = {"sha256": sha256_path(p), "error": str(exc)}

    hashes = {n: sha256_path(job_dir / n) for n in HASHED_FILES if (job_dir / n).is_file()}
    is_parent = any(p.is_dir() and p.name.startswith("job_") for p in job_dir.iterdir())
    return JobEvidence(
        role="tmolex_input" if is_parent else "job",
        source_dir=job_dir,
        path=str(job_dir.relative_to(root)) if job_dir != root else ".",
        title=summary.title,
        subtitle=gm["subtitle"].body[0].strip()
        if "subtitle" in gm and gm["subtitle"].body
        else None,
        elements=elements,
        n_atoms=len(elements),
        charge=summary.eht_charge,
        assignments=assignments,
        ecp_ncore=ncore,
        cosmo_radii=radii,
        cosmo_settings=group_settings(gm["cosmo"]) if "cosmo" in gm else {},
        cosmo_isorad="cosmo_isorad" in gm,
        dft=dft,
        ri=ri,
        scf=scf,
        turpac=turpac,
        jobex_call=start.get("jobex_call"),
        module_directory=start.get("module_directory"),
        opt_converged=opt,
        status_markers=markers,
        program_output=program,
        occupation=asdict(summary.occupation),
        ssquare=summary.ssquare,
        charge_from_ridft=summary.charge_from_ridft,
        energy=summary.last_energy,
        cosmo_files=cosmo_files,
        file_hashes=hashes,
        blocks=[
            {
                "kind": b.kind,
                "element": b.element,
                "name": b.name,
                "sha256": block_digest(b.kind, b.element, b.name, b.body),
            }
            for b in blocks
        ],
        problems=problems,
    )


# --- whole harvest ---------------------------------------------------------------------------


@dataclass
class Harvest:
    roots: list[str]
    templates: list[TemplateEvidence]
    jobs: list[JobEvidence]
    block_store: dict[str, BasisBlock]  # sha256 -> block
    conflicts: list[str]

    def block_index(self) -> dict[tuple[str, str, str], str]:
        """(kind, element, name) -> sha256, only for unambiguous entries."""
        index: dict[tuple[str, str, str], set[str]] = {}
        for digest, b in self.block_store.items():
            index.setdefault((b.kind, b.element, b.name), set()).add(digest)
        return {k: next(iter(v)) for k, v in index.items() if len(v) == 1}

    def radii(self) -> dict[str, set[float]]:
        out: dict[str, set[float]] = {}
        for j in self.jobs:
            for el, r in j.cosmo_radii.items():
                out.setdefault(el, set()).add(r)
        return out

    def summary(self) -> dict:
        idx = self.block_index()
        coverage: dict[str, dict[str, list[str]]] = {}
        for kind, el, name in sorted(idx):
            coverage.setdefault(kind, {}).setdefault(name, []).append(el)
        ncore: dict[str, dict[str, int]] = {}
        for digest in idx.values():
            b = self.block_store[digest]
            if b.kind == "ecp":
                ncore.setdefault(b.name, {})[b.element] = b.ncore or 0
        return {
            "schema": EVIDENCE_SCHEMA,
            "roots": self.roots,
            "templates": [
                {"path": t.path, "sha256": t.sha256, "steps": [s.name for s in t.steps]}
                for t in self.templates
            ],
            "jobs": len(self.jobs),
            "stage_kinds": sorted({j.stage_key for j in self.jobs}),
            "block_coverage": coverage,
            "ecp_ncore": ncore,
            "cosmo_radii": {k: sorted(v) for k, v in sorted(self.radii().items())},
            "module_directories": sorted(
                {j.module_directory for j in self.jobs if j.module_directory}
            ),
            "jobex_calls": sorted({j.jobex_call for j in self.jobs if j.jobex_call}),
            "conflicts": self.conflicts,
        }


def _job_dirs(root: Path):
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS)
        if "control" in filenames:
            yield Path(dirpath)


def harvest(roots: list[Path], labels: list[str] | None = None) -> Harvest:
    """Harvest every job directory below ``roots``.

    ``labels`` replaces the absolute root paths in the record (for example ``~/<TmoleX project>``),
    so the evidence file stays meaningful on another machine.
    """
    if labels is not None and len(labels) != len(roots):
        raise ValueError("labels must match roots")
    templates: list[TemplateEvidence] = []
    jobs: list[JobEvidence] = []
    store: dict[str, BasisBlock] = {}
    conflicts: list[str] = []
    seen_templates: set[str] = set()
    for root in roots:
        root = root.resolve()
        if not root.is_dir():
            raise NativeFormatError(f"reference directory not found: {root}")
        for xml in sorted(root.rglob("*.xml")):
            try:
                t = parse_template(xml)
            except (NativeFormatError, ET.ParseError):
                continue
            if t.sha256 not in seen_templates:
                seen_templates.add(t.sha256)
                t.path = str(Path(root.name) / xml.relative_to(root))
                templates.append(t)
        for job_dir in _job_dirs(root):
            job = harvest_job(job_dir, root)
            job.path = str(Path(root.name) / job.path)
            jobs.append(job)
            for name in ("basis", "auxbasis"):
                text = _read(job_dir / name)
                if not text:
                    continue
                try:
                    for b in parse_basis_file(text):
                        store.setdefault(block_digest(b.kind, b.element, b.name, b.body), b)
                except NativeFormatError:
                    pass
    seen: dict[tuple[str, str, str], set[str]] = {}
    for digest, b in store.items():
        seen.setdefault((b.kind, b.element, b.name), set()).add(digest)
    for key, digests in sorted(seen.items()):
        if len(digests) > 1:
            conflicts.append(f"{key[0]} {key[1]} {key[2]}: {len(digests)} different contents")
    shown = labels if labels is not None else [str(r) for r in roots]
    return Harvest(shown, templates, jobs, store, conflicts)


def write_harvest(h: Harvest, store: Path, name: str) -> Path:
    """Write ``<store>/<name>/evidence.json`` and add blocks to ``<store>/blocks``.

    Blocks are content-addressed, so several harvests share one block store.
    """
    if not name or "/" in name or "\\" in name or name in (".", "..", "blocks"):
        raise ValueError(f"invalid evidence name {name!r}")
    out_dir = store / name
    out_dir.mkdir(parents=True, exist_ok=True)
    blocks_dir = store / "blocks"
    blocks_dir.mkdir(exist_ok=True)
    for digest, b in h.block_store.items():
        path = blocks_dir / f"{digest}.txt"
        if not path.exists():
            path.write_text(b.body, encoding="utf-8", newline="\n")
    data = {
        "summary": h.summary(),
        "blocks": {
            d: {"kind": b.kind, "element": b.element, "name": b.name, "ncore": b.ncore}
            for d, b in sorted(h.block_store.items())
        },
        "templates": [asdict(t) for t in h.templates],
        "jobs": [
            {**{k: v for k, v in asdict(j).items() if k != "source_dir"}, "stage_key": j.stage_key}
            for j in h.jobs
        ],
    }
    controls_dir = store / "controls"
    controls_dir.mkdir(exist_ok=True)
    for job in h.jobs:
        digest = job.file_hashes.get("control")
        if digest and job.source_dir is not None:
            path = controls_dir / f"{digest}.txt"
            if not path.exists():
                shutil.copyfile(job.source_dir / "control", path)
    target = out_dir / "evidence.json"
    tmp = target.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, target)
    return target
