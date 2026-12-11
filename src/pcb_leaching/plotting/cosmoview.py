"""Physical scale of sigma-surface images exported from COSMOview.

COSMOview zooms every molecule to fill its window, so the exported PNGs do not share a scale.
``image_scale`` recovers it: the COSMO cavity is approximated by the union of atomic spheres
(radii from ``$coord_rad``), projected in many random orientations, and the orientation and
scale whose silhouette best matches the PNG's opaque pixels are kept.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from pcb_leaching.plotting.sigma_surface import read_cosmo


def _random_rotations(n: int, seed: int = 1) -> np.ndarray:
    """n uniformly distributed rotation matrices (plus the identity first)."""
    q = np.random.default_rng(seed).normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1)[:, None]
    w, x, y, z = q.T
    r = np.stack(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    ).transpose(2, 0, 1)
    return np.concatenate([np.eye(3)[None], r])


def _silhouette(xy, r, scale, off, shape):
    yy, xx = np.mgrid[0 : shape[0], 0 : shape[1]]
    m = np.zeros(shape, bool)
    for (x, y), ri in zip(xy, r, strict=True):
        m |= (xx - off[0] - x * scale) ** 2 + (yy - off[1] + y * scale) ** 2 <= (ri * scale) ** 2
    return m


def image_scale(cosmo: str | Path, png: str | Path, n: int = 3000, ds: int = 4) -> dict:
    """Pixels per angstrom of a COSMOview PNG and the overlap (IoU) of the best match."""
    atoms, _ = read_cosmo(cosmo)
    p = np.array([a[0] for a in atoms])
    r = np.array([a[2] for a in atoms])
    p -= p.mean(0)
    mask = plt.imread(png)[::ds, ::ds, 3] > 0
    ys, xs = np.nonzero(mask)
    w, h = np.ptp(xs), np.ptp(ys)
    best = (-1.0, 0.0)
    for rot in _random_rotations(n):
        q = p @ rot.T
        lo = (q[:, :2] - r[:, None]).min(0)
        hi = (q[:, :2] + r[:, None]).max(0)
        sx, sy = w / (hi[0] - lo[0]), h / (hi[1] - lo[1])
        if abs(sx / sy - 1) > 0.08:  # aspect ratio does not match this view
            continue
        s = (sx + sy) / 2
        sil = _silhouette(q[:, :2], r, s, (xs.min() - lo[0] * s, ys.min() + hi[1] * s), mask.shape)
        iou = (sil & mask).sum() / (sil | mask).sum()
        if iou > best[0]:
            best = (iou, s * ds)
    return {"px_per_angstrom": float(best[1]), "iou": float(best[0])}
