"""Chemical-identity checks between a seed and an optimized geometry (spec 5.2 step 6).

Checks are distance based and deliberately simple: they detect lost ligands, broken or new
covalent bonds (including proton transfer) and a changed donor count. A change of polyhedron
(for example tetrahedral to square planar) keeps the species identity and is reported as
information, not as failure.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field

from pcb_leaching.structures.complexes import SHAPES
from pcb_leaching.structures.geometry import angle_deg, covalent_bonds, sub
from pcb_leaching.turbomole.native import Atom

# A donor further than this factor times its seed distance counts as dissociated. Seeds are
# rounded typical distances; optimized gas-phase/COSMO bonds can be ~10-20 % longer, a lost
# ligand is far beyond that.
LIGAND_LOSS_FACTOR = 1.35
# Shapes that differ only in bond lengths have the same angle set.
_ANGLE_FAMILY = {"eoct": "oct"}


@dataclass
class IdentityResult:
    ok: bool
    problems: list[str] = field(default_factory=list)
    info: dict = field(default_factory=dict)


def _closest_shape(angles: list[float], n: int) -> tuple[str | None, float | None]:
    best: tuple[str | None, float | None] = (None, None)
    for key, (_desc, vectors, _ax) in SHAPES.items():
        if key in _ANGLE_FAMILY or len(vectors) != n or n < 2:
            continue
        ref = sorted(angle_deg(a, b) for a, b in itertools.combinations(vectors, 2))
        rms = math.sqrt(
            sum((x - y) ** 2 for x, y in zip(sorted(angles), ref, strict=True)) / len(ref)
        )
        if best[1] is None or rms < best[1]:
            best = (key, rms)
    return best


def check_identity(
    *,
    kind: str,
    seed_atoms: list[Atom],
    final_atoms: list[Atom],
    bonds: list[tuple[int, int]],
    metal_index: int | None = None,
    donors: list[dict] | None = None,
    seed_shape: str | None = None,
) -> IdentityResult:
    res = IdentityResult(True)
    if [a.element for a in seed_atoms] != [a.element for a in final_atoms]:
        res.ok = False
        res.problems.append("atom order or elements differ from the seed")
        return res
    if kind == "monatomic":
        return res
    skip = {metal_index} if metal_index is not None else set()
    found = covalent_bonds(final_atoms, skip=skip)
    expected = {tuple(sorted(b)) for b in bonds}
    lost, new = expected - found, found - expected
    if lost or new:
        res.ok = False
        fmt = lambda bs: ", ".join(  # noqa: E731
            f"{final_atoms[i].element}{i + 1}-{final_atoms[j].element}{j + 1}"
            for i, j in sorted(bs)
        )
        if lost:
            res.problems.append(f"covalent bonds broken: {fmt(lost)}")
        if new:
            res.problems.append(f"new covalent bonds (e.g. proton transfer): {fmt(new)}")
    if kind == "complex" and metal_index is not None and donors:
        m = final_atoms[metal_index].xyz
        distances = []
        for d in donors:
            r = math.dist(m, final_atoms[d["atom"]].xyz)
            distances.append(r)
            if r > LIGAND_LOSS_FACTOR * d["seed_distance"]:
                res.ok = False
                res.problems.append(
                    f"ligand {d['ligand']} on atom {d['atom'] + 1} dissociated: M-L {r:.2f} A "
                    f"vs seed {d['seed_distance']:.2f} A"
                )
        donor_idx = {d["atom"] for d in donors}
        intruders = [
            i
            for i, a in enumerate(final_atoms)
            if i != metal_index
            and i not in donor_idx
            and a.element != "H"
            and math.dist(m, a.xyz) < min(distances or [math.inf])
        ]
        if intruders:
            res.ok = False
            res.problems.append(
                "non-donor atom(s) closer to the metal than a donor: "
                + ", ".join(f"{final_atoms[i].element}{i + 1}" for i in intruders)
            )
        vecs = [sub(final_atoms[d["atom"]].xyz, m) for d in donors]
        angles = [angle_deg(a, b) for a, b in itertools.combinations(vecs, 2)]
        shape, rms = _closest_shape(angles, len(vecs))
        res.info = {
            "metal_ligand_distances_a": [round(x, 4) for x in distances],
            "ligand_metal_ligand_angles_deg": [round(x, 2) for x in sorted(angles)],
            "closest_ideal_shape": shape,
            "shape_rms_deg": round(rms, 2) if rms is not None else None,
            "seed_shape": seed_shape,
        }
        base = (seed_shape or "").split("-")[0]
        family = _ANGLE_FAMILY.get(base, base)
        if family and shape and family != shape and len(vecs) > 1:
            res.info["shape_changed"] = True
    return res
