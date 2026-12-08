"""Coordination-polyhedron seeds for metal-chloride-water complexes (spec 4.2, 4.5, 5.1).

A seed is the metal at the origin with donor atoms on the unit vectors of an idealized
polyhedron, scaled by a documented initial metal-ligand distance. Water binds through O with
its H atoms pointing away from the metal (M-O-H angles equal, water plane containing the
M-O axis); the rotation about M-O is chosen deterministically to maximize the shortest
non-bonded contact. Distinct ligand arrangements (cis/trans, fac/mer, axial/equatorial) are
separate candidates. Seeds are starting points, not optimized structures.

Oxalate (``ox``) is built as an O,O'-chelate on a pair of cis sites (L-M-L below 115 deg): a
planar five-membered M-O-C-C-O ring in the plane of the two donor vectors, outer C=O pointing
away from the metal. Other organic chelates (optional collections) are not generated yet and
are reported as blocked.
"""

from __future__ import annotations

import csv
import itertools
import math
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources

from pcb_leaching.errors import DefinitionError
from pcb_leaching.structures.geometry import (
    Vec,
    add,
    angle_deg,
    min_distance,
    perpendicular,
    rotate,
    scale,
    unit,
)
from pcb_leaching.turbomole.native import Atom

WATER_OH = 0.97
WATER_HOH = 104.5
# Jahn-Teller elongation used for "elongated octahedral" Cu(II) seeds: axial/equatorial
# distance ratio. Typical Cu(II) aqua/chloro structures have ~2.3 A axial vs ~1.97 A
# equatorial bonds; 1.17 is a seed value, not a fitted parameter.
JT_ELONGATION = 1.17
# Oxalate seed bond lengths (A): coordinated C-O, C-C, free C=O; typical metal-oxalate values.
OX_CO_BOUND, OX_CC, OX_CO_FREE = 1.28, 1.55, 1.23
OX_MAX_BITE = 115.0  # largest L-M-L angle (deg) accepted for an oxalate chelate pair
CHELATES = {"ox": 2}  # ligand id -> donor sites per ligand (seeded chelates only)


def _sph(theta: float, phi: float) -> Vec:
    t, p = math.radians(theta), math.radians(phi)
    return (math.sin(t) * math.cos(p), math.sin(t) * math.sin(p), math.cos(t))


def _ring(n: int, theta: float, phase: float = 0.0) -> list[Vec]:
    return [_sph(theta, phase + 360.0 * k / n) for k in range(n)]


def _tetrahedral() -> list[Vec]:
    s = 1 / math.sqrt(3)
    return [(s, s, s), (s, -s, -s), (-s, s, -s), (-s, -s, s)]


def _flattened_tetrahedral(trans_angle: float = 130.0) -> list[Vec]:
    # D2d: two pairs in perpendicular planes; L-M-L within a pair = trans_angle.
    h = trans_angle / 2
    return [_sph(h, 0), _sph(h, 180), _sph(180 - h, 90), _sph(180 - h, 270)]


# Shape key -> (description, unit vectors, axial site indices for elongation)
SHAPES: dict[str, tuple[str, list[Vec], tuple[int, ...]]] = {
    "one": ("one-coordinate", [(0.0, 0.0, 1.0)], ()),
    "lin": ("linear, 180 deg", [(0.0, 0.0, 1.0), (0.0, 0.0, -1.0)], ()),
    "bent": ("bent, 100 deg", [_sph(50, 0), _sph(50, 180)], ()),
    "tp": ("trigonal planar, 120 deg", _ring(3, 90), ()),
    "tshape": ("T-shaped, 90/180 deg", [(1.0, 0, 0), (-1.0, 0, 0), (0, 1.0, 0)], ()),
    # Lone-pair (5s2/6s2) pyramid: L-M-L about 95 deg.
    "tpyr": ("trigonal pyramidal, L-M-L 95 deg", _ring(3, 180 - 63.0), ()),
    "td": ("tetrahedral, 109.5 deg", _tetrahedral(), ()),
    "dtd": ("flattened (D2d) tetrahedral, trans 130 deg", _flattened_tetrahedral(), ()),
    "sqpl": ("square planar, 90/180 deg", _ring(4, 90), ()),
    "seesaw": (
        "seesaw (trigonal bipyramid without one equatorial site)",
        [(0, 0, 1.0), (0, 0, -1.0), _sph(90, 0), _sph(90, 120)],
        (),
    ),
    # Hemidirected: all donors in one hemisphere, opposite a stereochemically active pair.
    "hemi4": ("hemidirected, donors at 105 deg from the lone-pair axis", _ring(4, 105), ()),
    "hemi6": (
        "hemidirected, five donors at 100 deg plus one opposite the lone pair",
        [*_ring(5, 100), (0.0, 0.0, -1.0)],
        (),
    ),
    "tbp": ("trigonal bipyramidal", [(0, 0, 1.0), (0, 0, -1.0), *_ring(3, 90)], (0, 1)),
    "sqpy": ("square pyramidal", [(0, 0, 1.0), *_ring(4, 90)], (0,)),
    "oct": ("octahedral, 90/180 deg", [(0, 0, 1.0), (0, 0, -1.0), *_ring(4, 90)], (0, 1)),
    "eoct": (
        f"elongated octahedral (axial x{JT_ELONGATION})",
        [(0, 0, 1.0), (0, 0, -1.0), *_ring(4, 90)],
        (0, 1),
    ),
}

# Starting-geometry label (species.csv) -> shape keys. Every label in the curated core
# inventory must be listed; unknown labels are an error, not a silent default.
LABEL_SHAPES: dict[str, tuple[str, ...]] = {
    "one-coordinate": ("one",),
    "one-coordinate diagnostic": ("one",),
    "linear one-coordinate seed": ("one",),
    "linear": ("lin",),
    "bent": ("bent",),
    "bent/linear": ("bent", "lin"),
    "trigonal": ("tp",),
    "trigonal planar": ("tp",),
    "T-shaped/trigonal seed": ("tshape", "tp"),
    "trigonal pyramidal": ("tpyr",),
    "tetrahedral": ("td",),
    "distorted tetrahedral / square planar": ("dtd", "sqpl"),
    "square planar / distorted tetrahedral": ("sqpl", "dtd"),
    "tetrahedral / square planar": ("td", "sqpl"),
    "square planar": ("sqpl",),
    "cis/trans square planar": ("sqpl",),
    "seesaw/distorted": ("seesaw",),
    "hemidirected": ("hemi4",),
    "hemidirected / distorted tetrahedral": ("hemi4", "dtd"),
    "hemidirected / octahedral": ("hemi6", "oct"),
    "trigonal bipyramidal / square pyramidal": ("tbp", "sqpy"),
    "octahedral": ("oct",),
    "cis/trans octahedral": ("oct",),
    "fac/mer octahedral": ("oct",),
    "distorted octahedral": ("oct",),
    "elongated octahedral": ("eoct",),
    "cis/trans elongated octahedral": ("eoct",),
}


@dataclass(frozen=True)
class DistanceEntry:
    metal_state: str
    ligand: str
    distance: float
    source: str


@lru_cache(maxsize=1)
def distance_table() -> dict[tuple[str, str], DistanceEntry]:
    text = (
        resources.files("pcb_leaching.definitions")
        .joinpath("metal_ligand_distances.csv")
        .read_text("utf-8")
    )
    table = {}
    for row in csv.DictReader(text.splitlines()):
        e = DistanceEntry(
            row["metal_state"], row["ligand"], float(row["distance_a"]), row["source"]
        )
        table[(e.metal_state, e.ligand)] = e
    return table


def _arrangements(n_sites: int, ligands: list[str], vectors: list[Vec], axial: tuple[int, ...]):
    """Distinct assignments of ligand types to sites, deduplicated by geometric signature."""
    seen: dict[tuple, tuple[str, ...]] = {}
    for combo in itertools.permutations(range(n_sites)):
        assign = [""] * n_sites
        for site, lig in zip(combo, ligands, strict=True):
            assign[site] = lig
        key = tuple(assign)
        if key in seen.values():
            continue
        sig = []
        for i, j in itertools.combinations(range(n_sites), 2):
            pair = tuple(sorted((assign[i], assign[j])))
            sig.append((pair, round(angle_deg(vectors[i], vectors[j]))))
        sig += [(("axial", assign[i]), 0) for i in axial]
        signature = tuple(sorted(sig))
        if signature not in seen:
            seen[signature] = key
    return list(seen.values())


def _isomer_name(shape: str, assign: tuple[str, ...], vectors: list[Vec]) -> str:
    kinds = sorted(set(assign))
    if len(kinds) < 2:
        return ""
    minority = min(kinds, key=lambda k: (assign.count(k), k))
    sites = [i for i, k in enumerate(assign) if k == minority]
    if shape in ("oct", "eoct", "sqpl", "hemi4") and len(sites) == 2:
        a = angle_deg(vectors[sites[0]], vectors[sites[1]])
        return "trans" if a > 140 else "cis"
    if shape in ("oct", "eoct") and len(sites) == 3:
        angles = [angle_deg(vectors[i], vectors[j]) for i, j in itertools.combinations(sites, 2)]
        return "mer" if max(angles) > 150 else "fac"
    if shape in ("tbp", "sqpy", "seesaw") and len(sites) == 1:
        return "ax" if abs(vectors[sites[0]][2]) > 0.99 else "eq"
    return ""


def _axial_tag(shape: str, assign: tuple[str, ...], axial: tuple[int, ...]) -> str:
    """For elongated octahedra: how many minority ligands sit on the long axis."""
    kinds = sorted(set(assign))
    if shape != "eoct" or len(kinds) < 2:
        return ""
    minority = min(kinds, key=lambda k: (assign.count(k), k))
    return f"{sum(1 for i in axial if assign[i] == minority)}ax"


@dataclass(frozen=True)
class ComplexSeed:
    geometry_id: str
    shape: str
    description: str
    atoms: list[Atom]
    donor_sites: list[tuple[int, str, float]]  # (atom index, ligand id, seed M-L distance)
    ligand_atoms: dict[int, list[int]]  # donor index -> all atom indices of that ligand
    min_contact: float


def _chelate_pairs(sites: list[int], vectors: list[Vec]) -> list[tuple[int, int]] | None:
    """Pair chelate sites into cis pairs (first matching in index order), or None."""
    if not sites:
        return []
    first = sites[0]
    for other in sites[1:]:
        if angle_deg(vectors[first], vectors[other]) < OX_MAX_BITE:
            rest = _chelate_pairs([s for s in sites[1:] if s != other], vectors)
            if rest is not None:
                return [(first, other), *rest]
    return None


def _oxalate_backbone(p1: Vec, p2: Vec) -> list[tuple[str, Vec]]:
    """C1, C2, O3 (on C1), O4 (on C2) for an oxalate bound through O at p1 and p2."""
    mid = scale(add(p1, p2), 0.5)
    e = unit((p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]))
    w = unit(mid)  # in the chelate plane, perpendicular to e, pointing away from the metal
    half = math.dist(p1, p2) / 2
    h = math.sqrt(max(OX_CO_BOUND**2 - (half - OX_CC / 2) ** 2, 0.25))
    c1 = add(mid, add(scale(e, -OX_CC / 2), scale(w, h)))
    c2 = add(mid, add(scale(e, OX_CC / 2), scale(w, h)))

    def outer(c: Vec, o: Vec, toward: Vec) -> Vec:
        b = unit(add(unit((o[0] - c[0], o[1] - c[1], o[2] - c[2])), toward))
        return add(c, scale(b, -OX_CO_FREE))

    return [
        ("C", c1),
        ("C", c2),
        ("O", outer(c1, p1, e)),
        ("O", outer(c2, p2, scale(e, -1.0))),
    ]


def _water_hydrogens(o: Vec, metal: Vec, phi: float) -> tuple[Vec, Vec]:
    axis = unit((o[0] - metal[0], o[1] - metal[1], o[2] - metal[2]))
    half = math.radians(WATER_HOH / 2)
    p = rotate(perpendicular(axis), axis, phi)
    h1 = add(o, scale(add(scale(axis, math.cos(half)), scale(p, math.sin(half))), WATER_OH))
    h2 = add(o, scale(add(scale(axis, math.cos(half)), scale(p, -math.sin(half))), WATER_OH))
    return h1, h2


def build_complex_seeds(
    metal_symbol: str, metal_state: str, ligands: dict[str, int], label: str
) -> list[ComplexSeed]:
    """All seeds for one complex: each shape for its label times each distinct arrangement."""
    unsupported = sorted(set(ligands) - {"cl", "wat", *CHELATES})
    if unsupported:
        raise DefinitionError(
            f"no seed generator for ligand(s) {unsupported}; organic chelates are not yet built"
        )
    if label not in LABEL_SHAPES:
        raise DefinitionError(f"unknown starting-geometry label {label!r}")
    lig_list = sorted(
        itertools.chain.from_iterable([k] * (n * CHELATES.get(k, 1)) for k, n in ligands.items())
    )
    table = distance_table()
    seeds = []
    for shape in LABEL_SHAPES[label]:
        desc, vectors, axial = SHAPES[shape]
        if len(vectors) != len(lig_list):
            raise DefinitionError(
                f"shape {shape} has {len(vectors)} sites but {label!r} complex has "
                f"{len(lig_list)} donors"
            )
        elongated = axial if shape == "eoct" else ()
        for assign in _arrangements(len(vectors), lig_list, vectors, elongated):
            pairs = _chelate_pairs([i for i, k in enumerate(assign) if k in CHELATES], vectors)
            if pairs is None:
                continue  # chelate sites not pairwise cis in this arrangement
            atoms = [Atom(metal_symbol, 0.0, 0.0, 0.0)]
            donors: list[tuple[int, str, float]] = []
            members: dict[int, list[int]] = {}
            waters: list[tuple[int, Vec]] = []
            for site, lig in enumerate(assign):
                entry = table.get((metal_state, lig))
                if entry is None:
                    raise DefinitionError(f"no seed distance for {metal_state}-{lig}")
                d = entry.distance * (JT_ELONGATION if site in elongated else 1.0)
                pos = scale(vectors[site], d)
                idx = len(atoms)
                atoms.append(Atom("Cl" if lig == "cl" else "O", *pos))
                donors.append((idx, lig, d))
                members[idx] = [idx]
                if lig == "wat":
                    waters.append((idx, pos))
            for a, b in pairs:
                ia, ib = a + 1, b + 1  # donor atom index = site index + 1 (metal first)
                ring = [ia, ib]
                for el, xyz in _oxalate_backbone(atoms[ia].xyz, atoms[ib].xyz):
                    ring.append(len(atoms))
                    atoms.append(Atom(el, *xyz))
                members[ia] = members[ib] = ring
            # Place water hydrogens one by one, choosing the rotation that keeps the
            # shortest contact largest (deterministic grid of 12 angles).
            for o_idx, o_pos in waters:
                best = None
                for k in range(12):
                    h1, h2 = _water_hydrogens(o_pos, (0.0, 0.0, 0.0), 15.0 * k)
                    trial = atoms + [Atom("H", *h1), Atom("H", *h2)]
                    own = {
                        (o_idx, len(atoms)),
                        (o_idx, len(atoms) + 1),
                        (len(atoms), len(atoms) + 1),
                    }
                    own |= {(0, j) for j in range(1, len(trial))}
                    md = min_distance(trial, own)
                    if best is None or md > best[0] + 1e-9:
                        best = (md, h1, h2)
                assert best is not None
                members[o_idx] += [len(atoms), len(atoms) + 1]
                atoms += [Atom("H", *best[1]), Atom("H", *best[2])]
            ignore = {(0, j) for j in range(1, len(atoms))}
            for ms in members.values():
                ignore |= {tuple(sorted(p)) for p in itertools.combinations(ms, 2)}
            iso = "-".join(
                t
                for t in (_isomer_name(shape, assign, vectors), _axial_tag(shape, assign, axial))
                if t
            )
            gid = shape if not iso else f"{shape}-{iso}"
            if any(s.geometry_id == gid for s in seeds):
                # Remaining unnamed arrangements are numbered in deterministic order.
                k = 2
                while any(s.geometry_id == f"{gid}-{k}" for s in seeds):
                    k += 1
                gid = f"{gid}-{k}"
            seeds.append(
                ComplexSeed(
                    geometry_id=gid,
                    shape=shape,
                    description=desc + (f", {iso}" if iso else ""),
                    atoms=atoms,
                    donor_sites=donors,
                    ligand_atoms=members,
                    min_contact=min_distance(atoms, ignore) if len(atoms) > 2 else math.inf,
                )
            )
    return seeds
