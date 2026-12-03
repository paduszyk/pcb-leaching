"""Reproducible starting geometries for the ordinary molecular species (spec 4.2-4.3).

Each seed is built from an explicit internal-coordinate table with textbook bond lengths and
angles (rounded; C-H 1.09, O-H 0.97, N-H 1.02, C-C 1.52, C-O 1.21/1.34, carboxylate C-O
1.26 A). They are starting points for optimization, not optimized or reference structures.
Torsions are chosen as stated; flexible species (choline, malonic acid, glycine) get one
representative seed only. Additional torsional seeds are a later, explicit extension.

Without RDKit the package stays self-contained; RDKit is not used here.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from pcb_leaching.structures.geometry import zmatrix
from pcb_leaching.turbomole.native import Atom


@dataclass(frozen=True)
class MoleculeSeed:
    atoms: list[Atom]
    bonds: list[tuple[int, int]]
    note: str


def _seed(rows, note: str) -> MoleculeSeed:
    atoms, bonds = zmatrix(rows)
    return MoleculeSeed(atoms, bonds, note)


def _water() -> MoleculeSeed:
    return _seed([("O",), ("H", 0, 0.97), ("H", 0, 0.97, 1, 104.5)], "C2v water")


def _h2o2() -> MoleculeSeed:
    return _seed(
        [
            ("O",),
            ("O", 0, 1.45),
            ("H", 0, 0.97, 1, 100.0),
            ("H", 1, 0.97, 0, 100.0, 2, 112.0),
        ],
        "nonplanar H2O2, H-O-O-H dihedral 112 deg",
    )


def _hydroxide() -> MoleculeSeed:
    return _seed([("O",), ("H", 0, 0.97)], "OH-")


def _hydronium() -> MoleculeSeed:
    return _seed(
        [
            ("O",),
            ("H", 0, 0.98),
            ("H", 0, 0.98, 1, 112.0),
            ("H", 0, 0.98, 1, 112.0, 2, 125.0),
        ],
        "pyramidal H3O+",
    )


def _formic_acid() -> MoleculeSeed:
    return _seed(
        [
            ("C",),
            ("O", 0, 1.21),
            ("O", 0, 1.34, 1, 125.0),
            ("H", 0, 1.09, 1, 123.0, 2, 180.0),
            ("H", 2, 0.97, 0, 107.0, 1, 0.0),
        ],
        "planar Z-formic acid (O=C-O-H syn)",
    )


def _formate() -> MoleculeSeed:
    return _seed(
        [("C",), ("O", 0, 1.26), ("O", 0, 1.26, 1, 128.0), ("H", 0, 1.10, 1, 116.0, 2, 180.0)],
        "planar formate",
    )


def _oxalic(protons: int) -> MoleculeSeed:
    co_h, co_x = 1.34, 1.26
    rows: list[tuple] = [
        ("C",),
        ("C", 0, 1.54),
        ("O", 0, 1.21 if protons >= 1 else co_x, 1, 122.0),
        ("O", 0, co_h if protons >= 1 else co_x, 1, 112.0 if protons >= 1 else 116.0, 2, 180.0),
        ("O", 1, 1.21 if protons == 2 else co_x, 0, 122.0 if protons == 2 else 116.0, 2, 180.0),
        ("O", 1, co_h if protons == 2 else co_x, 0, 112.0 if protons == 2 else 116.0, 2, 0.0),
    ]
    if protons >= 1:
        rows.append(("H", 3, 0.97, 0, 107.0, 2, 0.0))
    if protons == 2:
        rows.append(("H", 5, 0.97, 1, 107.0, 4, 0.0))
    names = {2: "oxalic acid", 1: "hydrogen oxalate", 0: "oxalate"}
    return _seed(rows, f"planar trans {names[protons]}")


def _malonic(protons: int) -> MoleculeSeed:
    # C0 central CH2; carboxyl groups on C1 and C2, rotated out of the C-C-C plane.
    def carboxyl(c: int, other: int, dih: float, acid: bool) -> list[tuple]:
        return [
            ("O", c, 1.21 if acid else 1.26, 0, 124.0 if acid else 117.0, other, dih),
            ("O", c, 1.34 if acid else 1.26, 0, 112.0 if acid else 117.0, other, dih + 180.0),
        ]

    rows: list[tuple] = [
        ("C",),
        ("C", 0, 1.52),
        ("C", 0, 1.52, 1, 110.0),
        ("H", 0, 1.09, 1, 109.5, 2, 120.0),
        ("H", 0, 1.09, 1, 109.5, 2, -120.0),
    ]
    rows += carboxyl(1, 2, 90.0, protons >= 1)  # atoms 5 (C=O), 6 (O-H)
    rows += carboxyl(2, 1, 90.0, protons == 2)  # atoms 7, 8
    if protons >= 1:
        rows.append(("H", 6, 0.97, 1, 107.0, 5, 0.0))
    if protons == 2:
        rows.append(("H", 8, 0.97, 2, 107.0, 7, 0.0))
    names = {2: "malonic acid", 1: "hydrogen malonate", 0: "malonate"}
    return _seed(rows, f"{names[protons]}, carboxyl planes perpendicular to C-C-C (one seed)")


def _glycine(amine_h: int, carboxyl_h: bool) -> MoleculeSeed:
    rows: list[tuple] = [
        ("N",),
        ("C", 0, 1.47),
        ("C", 1, 1.52, 0, 111.0),
        ("O", 2, 1.21 if carboxyl_h else 1.26, 1, 124.0 if carboxyl_h else 117.0, 0, 0.0),
        ("O", 2, 1.34 if carboxyl_h else 1.26, 1, 112.0 if carboxyl_h else 117.0, 0, 180.0),
        ("H", 1, 1.09, 0, 109.5, 2, 120.0),
        ("H", 1, 1.09, 0, 109.5, 2, -120.0),
    ]
    dihedrals = {2: (120.0, -120.0), 3: (60.0, 180.0, -60.0)}[amine_h]
    for d in dihedrals:
        rows.append(("H", 0, 1.02, 1, 109.5, 2, d))
    if carboxyl_h:
        rows.append(("H", 4, 0.97, 2, 107.0, 3, 0.0))
    return _seed(rows, f"glycine form with NH{amine_h}, {'COOH' if carboxyl_h else 'COO-'}")


def _choline() -> MoleculeSeed:
    rows: list[tuple] = [
        ("N",),
        ("C", 0, 1.50),  # 1 CH2 (N side)
        ("C", 1, 1.52, 0, 115.0),  # 2 CH2 (O side)
        ("O", 2, 1.41, 1, 111.0, 0, 60.0),  # 3 gauche N-C-C-O
        ("H", 3, 0.97, 2, 108.0, 1, 180.0),  # 4
    ]
    methyls = []
    for dih in (180.0, 60.0, -60.0):
        rows.append(("C", 0, 1.50, 1, 109.5, 2, dih))
        methyls.append(len(rows) - 1)
    for c in methyls:
        for dih in (60.0, 180.0, -60.0):
            rows.append(("H", c, 1.09, 0, 109.5, 1, dih))
    for c, ref, other in ((1, 0, 2), (2, 1, 3)):
        for dih in (120.0, -120.0):
            rows.append(("H", c, 1.09, ref, 109.5, other, dih))
    return _seed(rows, "choline cation, gauche N-C-C-O (60 deg), staggered methyls")


SEEDS: dict[str, Callable[[], MoleculeSeed]] = {
    "wat": _water,
    "h2o2": _h2o2,
    "oh": _hydroxide,
    "h3o": _hydronium,
    "for": _formic_acid,
    "form": _formate,
    "oxa": lambda: _oxalic(2),
    "hoxa": lambda: _oxalic(1),
    "ox": lambda: _oxalic(0),
    "mal": lambda: _malonic(2),
    "hmal": lambda: _malonic(1),
    "mal2": lambda: _malonic(0),
    "gly": lambda: _glycine(2, True),
    "glyzw": lambda: _glycine(3, False),
    "glym": lambda: _glycine(2, False),
    "glyp": lambda: _glycine(3, True),
    "ch": _choline,
}
