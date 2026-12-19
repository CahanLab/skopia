"""Expression along an axis, and genes that follow a template.

Pure: arrays in, arrays and dicts out. The adaptor resolves which cells and
which x values a plot uses (a drawn line, a numeric ``.obs`` column, an
embedding dimension, the labels of a column) and calls these.

A plot's x axis is cut into *points*. Each point is a set of cells: a sliding
window of cells ordered by x, a bin of x, or one label. ``Points.W`` is the
cells × points membership matrix, so a profile is ``W.T @ X / n`` and every
series (a split of the cells) reuses the same points.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def project_onto_polyline(points: np.ndarray, coords: np.ndarray,
                          closed: bool = False) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Each cell's nearest point on a drawn line.

    Returns ``(positions, distances, signed)``: position along the line by
    arc length (0 at the first point, 1 at the last), distance to it, and the
    distance with a sign. For an open line the left side of the direction of
    drawing is positive; for a closed shape outside is positive and inside
    negative. A closed shape is closed here (its last point joined to its
    first) whether or not the drawing repeats the first point.

    A loop over segments, vectorised over cells: the adaptor's earlier loop
    over cells and segments took seconds on tens of thousands of cells. Ties
    keep the first segment, as that loop did.
    """
    pts = np.asarray(points, dtype=np.float64).reshape(-1, 2)
    xy = np.asarray(coords, dtype=np.float64).reshape(-1, 2)
    n = len(xy)
    if len(pts) < 2:
        return np.zeros(n), np.full(n, np.nan), np.full(n, np.nan)
    if closed and not np.allclose(pts[0], pts[-1]):
        pts = np.vstack([pts, pts[:1]])
    seg = np.sqrt(np.sum(np.diff(pts, axis=0) ** 2, axis=1))
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    total = cum[-1]
    best = np.full(n, np.inf)
    pos = np.zeros(n)
    side = np.zeros(n)
    for j in range(len(pts) - 1):
        p1 = pts[j]
        v = pts[j + 1] - p1
        l2 = float(v @ v)
        rel = xy - p1
        t = np.zeros(n) if l2 < 1e-12 else np.clip(rel @ v / l2, 0.0, 1.0)
        d = np.sqrt(np.sum((rel - t[:, None] * v) ** 2, axis=1))
        take = d < best
        best = np.where(take, d, best)
        pos = np.where(take, (cum[j] + t * seg[j]) / total if total > 1e-12 else 0.0, pos)
        cross = v[0] * rel[:, 1] - v[1] * rel[:, 0]
        side = np.where(take, np.sign(cross), side)
    if closed:
        side = np.where(_inside(pts, xy), -1.0, 1.0)
    return pos, best, best * side


def _inside(ring: np.ndarray, xy: np.ndarray) -> np.ndarray:
    """Ray casting: True for cells inside the closed ring (last point = first)."""
    inside = np.zeros(len(xy), dtype=bool)
    x, y = xy[:, 0], xy[:, 1]
    for (x1, y1), (x2, y2) in zip(ring[:-1], ring[1:]):
        crosses = (y1 > y) != (y2 > y)
        with np.errstate(divide='ignore', invalid='ignore'):
            at = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
        inside ^= crosses & (x < at)
    return inside
