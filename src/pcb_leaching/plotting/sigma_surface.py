"""Render sigma-surfaces straight from COSMO files.

Points on the molecular cavity (union of the atomic COSMO spheres) are coloured by a
Gaussian-weighted average of the segment screening charge densities, so the picture matches
the calculation that COSMO-RS used. The look follows COSMOview: blue for negative sigma
(positive molecular surface), green near zero, red for positive sigma (negative surface).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

BOHR_TO_ANGSTROM = 0.529177


def read_cosmo(path: str | Path) -> tuple[list[tuple[np.ndarray, str, float]], np.ndarray]:
    """Atoms (xyz in angstrom, element, COSMO radius) and segments (x, y, z, sigma in e/nm2)."""
    lines = Path(path).read_text().splitlines()
    start = next(k for k, line in enumerate(lines) if line.startswith("$coord_rad"))
    atoms = []
    for line in lines[start + 2 :]:
        if line.startswith("$"):
            break
        p = line.split()
        atoms.append((np.array(list(map(float, p[1:4]))) * BOHR_TO_ANGSTROM, p[4], float(p[5])))
    start = next(k for k, line in enumerate(lines) if line.startswith("$segment_information"))
    segments = []
    for line in lines[start + 1 :]:
        if line.startswith("#") or not line.strip():
            continue
        if line.startswith("$"):
            break
        p = line.split()
        xyz = [float(v) * BOHR_TO_ANGSTROM for v in p[2:5]]
        segments.append([*xyz, float(p[7]) * 100])  # charge/area in e/A2 -> e/nm2
    return atoms, np.array(segments)


def _fibonacci_sphere(n: int) -> np.ndarray:
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    theta = np.pi * (1 + 5**0.5) * k
    return np.c_[np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)]


def surface(atoms, segments: np.ndarray, density: float = 60, width: float = 0.6):
    """Points, outward normals and sigma on the outer cavity surface."""
    xyz = np.array([a[0] for a in atoms])
    rad = np.array([a[2] for a in atoms])
    points, normals = [], []
    for centre, r in zip(xyz, rad, strict=True):
        u = _fibonacci_sphere(max(int(density * np.pi * r * r), 200))
        p = centre + u * r
        gap = np.linalg.norm(p[:, None, :] - xyz[None], axis=2) - rad[None]
        keep = (gap >= -1e-6).all(axis=1)  # not buried inside another sphere
        points.append(p[keep])
        normals.append(u[keep])
    pts, nrm = np.vstack(points), np.vstack(normals)
    d = np.linalg.norm(pts[:, None, :] - segments[None, :, :3], axis=2)
    w = np.exp(-((d / width) ** 2))
    sigma = (w * segments[None, :, 3]).sum(1) / w.sum(1)
    return pts, nrm, sigma


def _rotate(p: np.ndarray, ax: float, ay: float) -> np.ndarray:
    rx = np.array([[1, 0, 0], [0, np.cos(ax), -np.sin(ax)], [0, np.sin(ax), np.cos(ax)]])
    ry = np.array([[np.cos(ay), 0, np.sin(ay)], [0, 1, 0], [-np.sin(ay), 0, np.cos(ay)]])
    return p @ (ry @ rx).T


def draw(ax, path, angles=(0.4, 0.6), cmap=None, norm=None, scale=None, dens=60):
    """Draw the sigma-surface of one COSMO file into a matplotlib axis (Lambert shading)."""
    atoms, segments = read_cosmo(path)
    pts, nrm, sigma = surface(atoms, segments, dens)
    pts = _rotate(pts - pts.mean(0), *angles)
    nrm = _rotate(nrm, *angles)
    light = np.array([-0.4, 0.5, 0.75])
    light /= np.linalg.norm(light)
    shade = 0.55 + 0.45 * np.clip(nrm @ light, 0, 1)
    order = np.argsort(pts[:, 2])
    colour = np.clip(cmap(norm(sigma))[:, :3] * shade[:, None], 0, 1)
    ax.scatter(pts[order, 0], pts[order, 1], c=colour[order], s=scale or 6, linewidths=0)
    ax.set_aspect("equal")
    ax.axis("off")
    return pts
