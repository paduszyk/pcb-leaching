"""Metal exposure of published COSMO surfaces (metal-radius extension, step R3).

For every published metal species and level, the share of the COSMO surface (area) and of the
summed |screening charge| that belongs to segments assigned to the metal atom. A species whose
metal is fully covered by its ligands has a share of zero, and its COSMO-RS results cannot
depend on the metal radius (or on metal-specific COSMO-RS parameters); a species with an exposed
metal can. Read only: published files are not changed.
"""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

from pcb_leaching.library.loader import Library
from pcb_leaching.turbomole.cosmofile import parse_cosmo

# Area share below which a metal counts as covered (segments of a fully covered metal are
# absent; a few tiny residual segments can remain where ligand spheres meet).
COVERED_BELOW_PERCENT = 0.5


@dataclass(frozen=True)
class Exposure:
    level: str
    species_id: str
    metal: str
    oxidation_state: int | None
    charge: int
    collection: str
    metal_radius_a: float | None
    total_area_a2: float
    metal_area_a2: float
    metal_area_percent: float
    metal_abs_charge_percent: float
    metal_segments: int
    class_: str
    cosmo_sha256: str


def exposure_of(text: str, metal: str) -> tuple[float, float, float, int, float | None]:
    cf = parse_cosmo(text)
    idx = {a.index for a in cf.atoms if a.element.lower() == metal.lower()}
    radius = next((a.radius for a in cf.atoms if a.index in idx), None)
    total = sum(s.area for s in cf.segments)
    m_area = sum(s.area for s in cf.segments if s.atom in idx)
    q_tot = sum(abs(s.charge) for s in cf.segments)
    q_m = sum(abs(s.charge) for s in cf.segments if s.atom in idx)
    n = sum(1 for s in cf.segments if s.atom in idx)
    return total, m_area, (100.0 * q_m / q_tot if q_tot else 0.0), n, radius


def metal_exposure(library_dir: Path, lib: Library, levels: list[str]) -> list[Exposure]:
    rows: list[Exposure] = []
    for level in levels:
        mpath = library_dir / "cosmo" / level / "manifest.json"
        if not mpath.is_file():
            continue
        entries = json.loads(mpath.read_text(encoding="utf-8")).get("entries", {})
        for sid, e in sorted(entries.items()):
            sp = lib.species.get(sid)
            if sp is None or not sp.metal:
                continue
            path = library_dir / "cosmo" / level / e["cosmo_file"]
            total, m_area, q_pct, n, radius = exposure_of(
                path.read_text(encoding="utf-8"), sp.metal
            )
            pct = 100.0 * m_area / total if total else 0.0
            rows.append(
                Exposure(
                    level=level,
                    species_id=sid,
                    metal=sp.metal,
                    oxidation_state=sp.oxidation_state,
                    charge=sp.charge,
                    collection=sp.collection,
                    metal_radius_a=radius,
                    total_area_a2=round(total, 3),
                    metal_area_a2=round(m_area, 3),
                    metal_area_percent=round(pct, 3),
                    metal_abs_charge_percent=round(q_pct, 3),
                    metal_segments=n,
                    class_="covered" if pct < COVERED_BELOW_PERCENT else "exposed",
                    cosmo_sha256=e.get("cosmo_sha256", ""),
                )
            )
    return rows


def write_csv(rows: list[Exposure], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [f if f != "class_" else "class" for f in Exposure.__dataclass_fields__]
    tmp = path.with_suffix(".csv.tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            d = asdict(r)
            d["class"] = d.pop("class_")
            w.writerow(d)
    tmp.replace(path)
