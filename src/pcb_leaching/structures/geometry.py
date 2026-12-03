"""Small vector helpers, XYZ I/O, internal-coordinate construction and connectivity."""

from __future__ import annotations

import math
from collections.abc import Sequence

from pcb_leaching.turbomole.native import Atom

Vec = tuple[float, float, float]

# Single-bond covalent radii (A), P. Pyykko and M. Atsumi, Chem. Eur. J. 15 (2009) 186-197.
# Used only to perceive organic connectivity and to flag clashes, never to judge metal-ligand
# bonding (spec 4.2).
COVALENT_RADII = {
    "H": 0.32,
    "C": 0.75,
    "N": 0.71,
    "O": 0.63,
    "Cl": 0.99,
    "Na": 1.55,
    "Al": 1.26,
    "Fe": 1.16,
    "Ni": 1.10,
    "Cu": 1.12,
    "Ag": 1.28,
    "Sn": 1.40,
    "Au": 1.24,
    "Pb": 1.44,
}
BOND_SCALE = 1.25


def add(a: Vec, b: Vec) -> Vec:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a: Vec, b: Vec) -> Vec:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def scale(a: Vec, s: float) -> Vec:
    return (a[0] * s, a[1] * s, a[2] * s)


def dot(a: Vec, b: Vec) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a: Vec, b: Vec) -> Vec:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(a: Vec) -> float:
    return math.sqrt(dot(a, a))


def unit(a: Vec) -> Vec:
    n = norm(a)
    if n == 0:
        raise ValueError("zero vector")
    return scale(a, 1.0 / n)


def angle_deg(a: Vec, b: Vec) -> float:
    c = max(-1.0, min(1.0, dot(unit(a), unit(b))))
    return math.degrees(math.acos(c))


def rotate(v: Vec, axis: Vec, degrees: float) -> Vec:
    """Rodrigues rotation of ``v`` about ``axis``."""
    k = unit(axis)
    t = math.radians(degrees)
    c, s = math.cos(t), math.sin(t)
    return add(add(scale(v, c), scale(cross(k, v), s)), scale(k, dot(k, v) * (1 - c)))


def perpendicular(v: Vec) -> Vec:
    """A deterministic unit vector perpendicular to ``v``."""
    ref = (0.0, 0.0, 1.0) if abs(unit(v)[2]) < 0.9 else (1.0, 0.0, 0.0)
    return unit(cross(v, ref))


def place(a: Vec, b: Vec, c: Vec, bond: float, angle: float, dihedral: float) -> Vec:
    """Natural-extension reference frame: new atom bonded to ``a`` at ``bond`` A, with angle
    new-a-b = ``angle`` and dihedral new-a-b-c = ``dihedral`` (degrees)."""
    bc = unit(sub(b, c)) if norm(sub(b, c)) > 1e-9 else perpendicular(sub(a, b))
    ab = unit(sub(a, b))
    n = cross(bc, ab)
    if norm(n) < 1e-9:
        n = perpendicular(ab)
    n = unit(n)
    m = cross(n, ab)
    th, ph = math.radians(angle), math.radians(dihedral)
    d2 = (
        -bond * math.cos(th),
        bond * math.sin(th) * math.cos(ph),
        bond * math.sin(th) * math.sin(ph),
    )
    return add(a, add(add(scale(ab, d2[0]), scale(m, d2[1])), scale(n, d2[2])))


def zmatrix(rows: Sequence[tuple]) -> tuple[list[Atom], list[tuple[int, int]]]:
    """Build Cartesian atoms from rows ``(symbol, a, bond, b, angle, c, dihedral)``.

    Indices are 0-based references to earlier rows; trailing entries may be omitted for the
    first three atoms. Returns atoms and the bonds implied by the ``a`` references.
    """
    pos: list[Vec] = []
    atoms: list[Atom] = []
    bonds: list[tuple[int, int]] = []
    for i, row in enumerate(rows):
        sym = row[0]
        if i == 0:
            p: Vec = (0.0, 0.0, 0.0)
        elif i == 1:
            p = (0.0, 0.0, float(row[2]))
            bonds.append((row[1], i))
        elif i == 2:
            a, bond, b, ang = row[1], row[2], row[3], row[4]
            p = place(pos[a], pos[b], add(pos[b], (1.0, 0.0, 0.0)), bond, ang, 0.0)
            bonds.append((a, i))
        else:
            a, bond, b, ang, c, dih = row[1:7]
            p = place(pos[a], pos[b], pos[c], bond, ang, dih)
            bonds.append((a, i))
        pos.append(p)
        atoms.append(Atom(sym, *p))
    return atoms, bonds


def centered(atoms: list[Atom], index: int | None = None) -> list[Atom]:
    """Translate so that atom ``index`` (or the centroid) is at the origin."""
    if index is not None:
        o = atoms[index].xyz
    else:
        n = len(atoms)
        o = (sum(a.x for a in atoms) / n, sum(a.y for a in atoms) / n, sum(a.z for a in atoms) / n)
    return [Atom(a.element, *sub(a.xyz, o)) for a in atoms]


def covalent_bonds(atoms: list[Atom], *, skip: set[int] | None = None) -> set[tuple[int, int]]:
    """Distance-based bonds among atoms not in ``skip`` (0-based, i < j)."""
    skip = skip or set()
    out = set()
    for i in range(len(atoms)):
        if i in skip:
            continue
        for j in range(i + 1, len(atoms)):
            if j in skip:
                continue
            ri = COVALENT_RADII.get(atoms[i].element)
            rj = COVALENT_RADII.get(atoms[j].element)
            if ri is None or rj is None:
                continue
            if math.dist(atoms[i].xyz, atoms[j].xyz) <= BOND_SCALE * (ri + rj):
                out.add((i, j))
    return out


def min_distance(atoms: list[Atom], pairs_to_ignore: set[tuple[int, int]] | None = None) -> float:
    pairs_to_ignore = pairs_to_ignore or set()
    best = math.inf
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            if (i, j) in pairs_to_ignore:
                continue
            best = min(best, math.dist(atoms[i].xyz, atoms[j].xyz))
    return best


def to_xyz(atoms: list[Atom], comment: str = "") -> str:
    lines = [str(len(atoms)), comment.replace("\n", " ")]
    lines += [f"{a.element:2s} {a.x:14.8f} {a.y:14.8f} {a.z:14.8f}" for a in atoms]
    return "\n".join(lines) + "\n"


def from_xyz(text: str) -> list[Atom]:
    lines = text.splitlines()
    if not lines:
        raise ValueError("empty XYZ")
    n = int(lines[0].split()[0])
    atoms = []
    for line in lines[2 : 2 + n]:
        p = line.split()
        atoms.append(
            Atom(p[0][:1].upper() + p[0][1:].lower(), float(p[1]), float(p[2]), float(p[3]))
        )
    if len(atoms) != n:
        raise ValueError(f"XYZ declares {n} atoms but lists {len(atoms)}")
    return atoms
