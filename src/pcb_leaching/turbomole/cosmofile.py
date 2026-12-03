"""Reader and static checks for TURBOMOLE ``.cosmo`` files (conductor-limit COSMO output).

Section names and layout follow native ridft 2026 output (``$info``, ``$cosmo``,
``$cosmo_data``, ``$coord_rad``, ``$coord_car``, ``$screening_charge``, ``$cosmo_energy``,
``$segment_information``). Checks are consistency checks against the file's own totals and
the expected molecule; they are not a COSMO-RS compatibility test (spec Section 5.5.3).
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

from pcb_leaching.turbomole.native import (
    BOHR_ANGSTROM,
    NativeFormatError,
    group_map,
    group_settings,
    parse_datagroups,
)

REQUIRED_SECTIONS = (
    "info",
    "cosmo",
    "cosmo_data",
    "coord_rad",
    "screening_charge",
    "cosmo_energy",
    "segment_information",
)


@dataclass(frozen=True)
class CosmoAtom:
    index: int
    element: str
    x: float  # as written in $coord_rad (bohr in observed native files)
    y: float
    z: float
    radius: float  # angstrom


@dataclass(frozen=True)
class Segment:
    n: int
    atom: int
    x: float
    y: float
    z: float
    charge: float
    area: float
    sigma: float
    potential: float


@dataclass
class CosmoFile:
    info: str
    program: str | None
    cavity_version: str | None
    functional: str | None
    basis: str | None
    settings: dict[str, str]
    data: dict[str, str]
    atoms: list[CosmoAtom]
    car_atoms: list[tuple[str, float, float, float]]  # element, x, y, z in angstrom
    screening: dict[str, float]
    energies: dict[str, float]
    segments: list[Segment] = field(repr=False)

    @property
    def is_fine_cavity(self) -> bool:
        return bool(self.cavity_version and self.cavity_version.startswith("fine"))

    @property
    def epsilon(self) -> str | None:
        return self.settings.get("epsilon")

    def number(self, key: str) -> float | None:
        v = self.data.get(key)
        try:
            return float(v) if v is not None else None
        except ValueError:
            return None


def _float(v: str) -> float:
    return float(v.replace("D", "E").replace("d", "e"))


def parse_cosmo(text: str) -> CosmoFile:
    groups = parse_datagroups(text)
    gm = group_map(groups)
    missing = [s for s in REQUIRED_SECTIONS if s not in gm]
    if missing:
        raise NativeFormatError(
            f"COSMO file lacks section(s): {', '.join('$' + m for m in missing)}"
        )
    info = " ".join(ln.strip() for ln in gm["info"].body if ln.strip())
    fields = [f.strip() for f in info.split(";")]
    program = fields[0].split(":", 1)[1].strip() if fields and ":" in fields[0] else None
    cav = next((f.split(":", 1)[1].strip() for f in fields if f.startswith("cav. vers.")), None)
    functional = fields[-2] if len(fields) >= 2 else None
    basis = fields[-1] if fields else None

    atoms: list[CosmoAtom] = []
    for line in gm["coord_rad"].body:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        p = line.split()
        if len(p) < 6:
            raise NativeFormatError(f"malformed $coord_rad line {line!r}")
        atoms.append(
            CosmoAtom(
                int(p[0]), p[4][:1].upper() + p[4][1:].lower(), *map(_float, p[1:4]), _float(p[5])
            )
        )
    car: list[tuple[str, float, float, float]] = []
    if "coord_car" in gm:
        for line in gm["coord_car"].body:
            p = line.split()
            if len(p) >= 8 and p[4] == "COSM":
                car.append((p[7], _float(p[1]), _float(p[2]), _float(p[3])))

    screening = {}
    for line in gm["screening_charge"].body:
        m = re.match(r"^\s*(\w+)\s*=\s*(\S+)", line)
        if m:
            screening[m.group(1)] = _float(m.group(2))
    energies = {}
    for line in gm["cosmo_energy"].body:
        m = re.match(r"^\s*(.+?)\s*=\s*([-+]?\d+\.\d+(?:[EeDd][-+]?\d+)?)", line)
        if m:
            energies[m.group(1).strip()] = _float(m.group(2))
    segments: list[Segment] = []
    for line in gm["segment_information"].body:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        p = line.split()
        if len(p) != 9:
            raise NativeFormatError(f"malformed segment line {line!r}")
        segments.append(Segment(int(p[0]), int(p[1]), *map(_float, p[2:])))
    data = {}
    for line in gm["cosmo_data"].body:
        m = re.match(r"^\s*([\w ]+?)\s*=\s*(\S+)", line)
        if m:
            data[m.group(1).strip()] = m.group(2)
    return CosmoFile(
        info=info,
        program=program,
        cavity_version=cav,
        functional=functional,
        basis=basis,
        settings=group_settings(gm["cosmo"]),
        data=data,
        atoms=atoms,
        car_atoms=car,
        screening=screening,
        energies=energies,
        segments=segments,
    )


# --- checks ----------------------------------------------------------------------------------

# Units observed in native ridft 2026 files: segment areas are in A^2 (as the segment header
# says), while ``area`` and ``volume`` in $cosmo_data are in bohr^2 and bohr^3. For a bare ion
# the summed segment area equals 4*pi*R^2 in A^2 and ``area`` equals the same value in bohr^2,
# which fixes the convention. The totals are printed with two decimals, so the summed segment
# area must agree within 0.01 bohr^2 plus a relative 1e-4 margin. The
# Gauss-law check uses 0.01 e: in the reference ion set the |total + charge| deviation is
# below 2e-5 e, so this is loose enough for numerical noise and strict enough to catch a sign
# or charge-state error.
AREA_ABS_TOL = 0.01
AREA_REL_TOL = 1e-4
CHARGE_SUM_TOL = 1e-3
GAUSS_TOL = 0.01
COORD_TOL_ANGSTROM = 1e-3


@dataclass(frozen=True)
class CosmoCheck:
    name: str
    ok: bool
    detail: str


def check_cosmo(
    cf: CosmoFile,
    *,
    expected_elements: list[str] | None = None,
    expected_charge: int | None = None,
    expected_coords: list[tuple[float, float, float]] | None = None,
    require_fine: bool | None = None,
    expected_basis: str | None = None,
    expected_functional: str | None = None,
) -> list[CosmoCheck]:
    checks: list[CosmoCheck] = []

    def add(name: str, ok: bool, detail: str) -> None:
        checks.append(CosmoCheck(name, ok, detail))

    add("conductor_limit", cf.epsilon == "infinity", f"epsilon={cf.epsilon}")
    nps = cf.number("nps")
    add(
        "segment_count",
        nps is not None and int(nps) == len(cf.segments) and len(cf.segments) > 0,
        f"nps={nps}, segments={len(cf.segments)}",
    )
    finite = all(
        math.isfinite(v)
        for s in cf.segments
        for v in (s.x, s.y, s.z, s.charge, s.area, s.sigma, s.potential)
    )
    add("finite_values", finite, "all segment values finite" if finite else "non-finite value")
    n_atoms = len(cf.atoms)
    bad_ref = [s.n for s in cf.segments if not 1 <= s.atom <= n_atoms]
    add("segment_atoms", not bad_ref, f"{len(bad_ref)} segment(s) reference unknown atoms")
    nonpos = sum(1 for s in cf.segments if s.area <= 0)
    add("positive_areas", nonpos == 0, f"{nonpos} non-positive segment area(s)")
    area = cf.number("area")
    total_area = sum(s.area for s in cf.segments) / BOHR_ANGSTROM**2  # -> bohr^2
    if area is not None:
        tol = AREA_ABS_TOL + AREA_REL_TOL * area
        add(
            "area_sum",
            abs(total_area - area) <= tol,
            f"sum={total_area:.4f} bohr^2 vs area={area} bohr^2 (tol {tol:.4f})",
        )
    else:
        add("area_sum", False, "no area in $cosmo_data")
    vol = cf.number("volume")
    add("volume", vol is not None and vol > 0, f"volume={vol}")
    total = cf.screening.get("total")
    q_sum = sum(s.charge for s in cf.segments)
    if total is not None:
        add(
            "charge_sum",
            abs(q_sum - total) <= CHARGE_SUM_TOL,
            f"sum of corrected segment charges {q_sum:.6f} vs total {total:.6f}",
        )
    else:
        add("charge_sum", False, "no total screening charge")
    if expected_charge is not None and total is not None:
        add(
            "gauss_law",
            abs(total + expected_charge) <= GAUSS_TOL,
            f"total screening charge {total:.6f} for molecular charge {expected_charge:+d}",
        )
    if expected_elements is not None:
        got = [a.element for a in cf.atoms]
        add("atom_identity", got == expected_elements, f"{got} vs expected {expected_elements}")
    if expected_coords is not None:
        if len(expected_coords) != n_atoms:
            add("coordinates", False, "atom count differs from final geometry")
        else:
            dev = max(
                math.dist((a.x * BOHR_ANGSTROM, a.y * BOHR_ANGSTROM, a.z * BOHR_ANGSTROM), c)
                for a, c in zip(cf.atoms, expected_coords, strict=True)
            )
            add(
                "coordinates",
                dev <= COORD_TOL_ANGSTROM,
                f"max deviation {dev:.2e} A from final geometry ($coord_rad read as bohr)",
            )
    if require_fine is not None:
        add(
            "cavity_version",
            cf.is_fine_cavity == require_fine,
            f"cav. vers. {cf.cavity_version!r} (FINE required: {require_fine})",
        )
    if expected_basis is not None:
        add("basis", cf.basis == expected_basis, f"{cf.basis!r} vs {expected_basis!r}")
    if expected_functional is not None:
        add(
            "functional",
            cf.functional == expected_functional,
            f"{cf.functional!r} vs {expected_functional!r}",
        )
    return checks
