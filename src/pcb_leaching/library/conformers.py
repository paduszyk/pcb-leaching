"""Conformer ensembles published for production (Milestone 5, user decision 2026-12-05).

A species can be represented at one level by a set of conformer COSMO files (for example
from COSMOconf) instead of the single TURBOMOLE-published file. The sets are recorded in
``library/conformers/<level>/manifest.json``, kept apart from the TURBOMOLE manifest so that
publishing never overwrites them. ``apply_ensembles`` swaps a species' readiness entry for its
set: the set's digest becomes the entry's ``cosmo_sha256``, so qualification, the
compatibility matrix and the pre-run gate treat the set like one file, and a set always starts
unverified. A one-file set is a replacement structure; its digest is the file's own hash.
"""

from __future__ import annotations

import json
import re
from datetime import UTC, datetime
from pathlib import Path

from pcb_leaching.errors import PcbLeachingError
from pcb_leaching.provenance import sha256_bytes, sha256_file

CONFORMER_DIR = "conformers"


def ensemble_sha256(paths) -> str:
    """Digest of a conformer set in block order; for one file, the file's own SHA-256."""
    paths = [Path(p) for p in paths]
    if len(paths) == 1:
        return sha256_file(paths[0])
    text = "\n".join(f"{p.name}:{sha256_file(p)}" for p in paths)
    return sha256_bytes(text.encode("utf-8"))


def conformer_files(folder: Path, species_id: str) -> list[Path]:
    """``<species>_c<k>.cosmo`` files in numeric order."""
    found = []
    for p in folder.glob(f"{species_id}_c*.cosmo"):
        tail = p.stem[len(species_id) + 2 :]
        if tail.isdigit():
            found.append((int(tail), p))
    return [p for _, p in sorted(found)]


def _cosmo_header(text: str) -> tuple[str, list[str], dict[str, str], dict[str, int], float]:
    """$info line, $cosmo settings, radius per element, element counts, total screening charge."""
    info = re.search(r"\$info\n(.*)", text)
    cosmo = re.search(r"\$cosmo\n(.*?)\$cosmo_data", text, re.S)
    coord = text.split("$coord_rad")[1].split("$")[0] if "$coord_rad" in text else ""
    radii: dict[str, str] = {}
    counts: dict[str, int] = {}
    for line in coord.strip().splitlines()[1:]:
        f = line.split()
        if len(f) >= 6:
            el = f[4].capitalize()
            radii[el] = f[5]
            counts[el] = counts.get(el, 0) + 1
    charge = 0.0
    if "$segment_information" in text:
        for line in text.split("$segment_information")[1].splitlines():
            f = line.split()
            if len(f) >= 9 and not line.lstrip().startswith("#"):
                charge += float(f[5])
    if not info or not cosmo:
        raise PcbLeachingError("COSMO file lacks $info or $cosmo")
    return info.group(1).strip(), cosmo.group(1).split(), radii, counts, charge


def _formula_counts(formula: str) -> dict[str, int]:
    return {el: int(n or 1) for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula)}


def check_ensemble(reference: Path, entry: dict, paths: list[Path]) -> list[str]:
    """Problems that keep a set from standing in for the reference file at its level: the
    same program line, COSMO settings and radii, the species' formula, and a screening
    charge equal to minus the formal charge."""
    problems: list[str] = []
    if not paths:
        return ["no conformer files"]
    ref = _cosmo_header(reference.read_text("utf-8", errors="replace"))
    want = _formula_counts(entry.get("formula", ""))
    charge = entry.get("charge")
    for p in paths:
        try:
            h = _cosmo_header(p.read_text("utf-8", errors="replace"))
        except (OSError, PcbLeachingError) as exc:
            problems.append(f"{p.name}: {exc}")
            continue
        if h[0] != ref[0]:
            problems.append(f"{p.name}: program line {h[0]!r} differs from {ref[0]!r}")
        if h[1] != ref[1]:
            problems.append(f"{p.name}: $cosmo settings differ from the library file")
        if h[2] != ref[2]:
            problems.append(f"{p.name}: radii {h[2]} differ from {ref[2]}")
        if want and h[3] != want:
            problems.append(f"{p.name}: atoms {h[3]} do not match formula {entry.get('formula')}")
        if charge is not None and abs(h[4] + charge) > 0.05:
            problems.append(f"{p.name}: screening charge {h[4]:+.3f} for formal charge {charge}")
    return problems


def manifest_path(library_dir: Path, level: str) -> Path:
    return library_dir / CONFORMER_DIR / level / "manifest.json"


def add_ensemble(
    library_dir: Path, level: str, species_id: str, folder: Path, entry: dict, source: str
) -> dict:
    """Check and record a conformer set for ``species_id`` at ``level``; returns the record."""
    paths = conformer_files(folder, species_id)
    reference = library_dir / "cosmo" / level / entry["cosmo_file"]
    problems = check_ensemble(reference, entry, paths)
    if problems:
        raise PcbLeachingError(f"{species_id}: " + "; ".join(problems))
    rel = []
    for p in paths:
        try:
            rel.append(p.resolve().relative_to(library_dir.resolve()).as_posix())
        except ValueError as exc:
            raise PcbLeachingError(f"{p} is not inside the library folder") from exc
    record = {
        "species_id": species_id,
        "level": level,
        "conformers": rel,
        "conformer_sha256": [sha256_file(p) for p in paths],
        "cosmo_sha256": ensemble_sha256(paths),
        "kind": "conformer_set" if len(paths) > 1 else "replacement_structure",
        "source": source,
        "replaces": {"cosmo_file": entry["cosmo_file"], "cosmo_sha256": entry["cosmo_sha256"]},
        "checks": "program line, $cosmo settings, radii, formula and screening charge match",
        "published": datetime.now(UTC).isoformat(timespec="seconds"),
    }
    mp = manifest_path(library_dir, level)
    data = json.loads(mp.read_text("utf-8")) if mp.is_file() else {"schema": 1, "level": level}
    data.setdefault("entries", {})[species_id] = record
    mp.parent.mkdir(parents=True, exist_ok=True)
    tmp = mp.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, indent=1, sort_keys=True) + "\n", "utf-8")
    tmp.replace(mp)
    return record


def apply_ensembles(readiness: dict[str, dict[str, dict]], library_dir: Path) -> dict:
    """Replace readiness entries by published conformer sets (before the qualification
    overlay). A set whose files are missing or changed reads as stale."""
    root = library_dir / CONFORMER_DIR
    if not root.is_dir():
        return readiness
    for mp in sorted(root.glob("*/manifest.json")):
        data = json.loads(mp.read_text("utf-8"))
        level = data.get("level", mp.parent.name)
        for sid, rec in data.get("entries", {}).items():
            base = readiness.get(level, {}).get(sid, {})
            paths = [library_dir / p for p in rec["conformers"]]
            status = "unverified"
            if not all(p.is_file() for p in paths):
                status = "not_calculated"
            elif [sha256_file(p) for p in paths] != rec["conformer_sha256"]:
                status = "stale"
            readiness.setdefault(level, {})[sid] = {
                **base,
                "cosmo_file": rec["conformers"][0],
                "cosmo_sha256": rec["cosmo_sha256"],
                "conformers": rec["conformers"] if len(paths) > 1 else [],
                "ensemble": {k: rec[k] for k in ("kind", "source", "replaces", "published")},
                "readiness": status,
            }
    return readiness
