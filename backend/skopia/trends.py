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


# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------

BINNINGS = ('window', 'bins')
BIN_SPACINGS = ('width', 'cells')
SET_VALUES = ('genes', 'score', 'both')
LAYOUTS = ('auto', 'by_split', 'by_row')
Y_SCALES = ('minmax', 'zscore', 'values')
BANDS = ('none', 'sem', 'sd')
MATCH_METHODS = ('pearson', 'spearman')
MATCH_DIRECTIONS = ('similar', 'opposite', 'both')

# The plot's params, one place. config.yaml figures.expression_trend, the
# route models and the frontend's TREND_DEFAULTS must equal these (tests).
# The gene-set scoring keys are Display's defaults, as for the heatmap.
DEFAULTS: dict = {
    'binning': 'window',          # window | bins (continuous x; groups ignore it)
    'n_points': 50,               # windows along x
    'window_fraction': 0.1,       # cells per window, as a fraction of the plotted cells
    'n_bins': 20,
    'bin_spacing': 'width',       # width (equal x) | cells (equal cell counts)
    'min_cells': 10,              # a point with fewer cells in a series is a gap
    'split_by': None,             # label columns whose combinations are series
    'set_values': 'both',         # genes | score | both
    'layout': 'auto',             # auto | by_split | by_row
    'y_scale': 'minmax',          # minmax | zscore | values
    'band': 'none',               # none | sem | sd
    'show_cells': False,
    'background': '#16213e',
    'gene_set_scoring_method': 'mean',
    'gene_set_per_gene_norm': 'zscore_mad',
    'gene_set_per_gene_clip': 1.0,
    'gene_set_aggregation': 'mean',
}
PARAM_KEYS = tuple(DEFAULTS)


# ---------------------------------------------------------------------------
# Points along x
# ---------------------------------------------------------------------------

@dataclass
class Points:
    """The points of an axis: ``W`` is cells × points membership (0/1), ``x``
    each point's position (median of its cells; NaN for labels), ``lo`` /
    ``hi`` the x its cells span, ``labels`` the label of each point on a
    groups axis (None on a continuous one)."""
    W: 'sp.csr_matrix'
    x: np.ndarray
    lo: np.ndarray
    hi: np.ndarray
    labels: list[str] | None = None

    @property
    def n_cells(self) -> np.ndarray:
        return np.asarray(self.W.sum(axis=0)).ravel().astype(np.int64)


def _membership(n: int, members: list[np.ndarray]) -> 'sp.csr_matrix':
    import scipy.sparse as sp  # noqa: PLC0415
    rows = np.concatenate(members) if members else np.zeros(0, dtype=np.int64)
    cols = np.concatenate([np.full(len(m), k, dtype=np.int64) for k, m in enumerate(members)]) if members else rows
    return sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, len(members)))


def _continuous(x: np.ndarray, members: list[np.ndarray]) -> Points:
    return Points(W=_membership(len(x), members),
                  x=np.array([np.median(x[m]) for m in members]),
                  lo=np.array([x[m].min() for m in members]),
                  hi=np.array([x[m].max() for m in members]))


def window_points(x: np.ndarray, n_points: int, fraction: float) -> Points:
    """Sliding windows of cells ordered by x: each holds ``fraction`` of the
    cells with a position, and the windows start evenly spaced in rank, so a
    dense stretch of x gets more points. Windows that would repeat (fewer
    cells than points) are kept once."""
    x = np.asarray(x, dtype=np.float64)
    valid = np.flatnonzero(np.isfinite(x))
    order = valid[np.argsort(x[valid], kind='stable')]
    n = len(order)
    if n == 0:
        return _continuous(x, [])
    size = int(min(n, max(1, round(fraction * n))))
    starts = np.unique(np.round(np.linspace(0, n - size, max(1, int(n_points)))).astype(np.int64))
    return _continuous(x, [order[s:s + size] for s in starts])


def bin_points(x: np.ndarray, n_bins: int, spacing: str) -> Points:
    """Bins of x: equal width (empty bins dropped, the top edge inclusive) or
    equal numbers of cells (by rank, so sizes differ by at most one)."""
    x = np.asarray(x, dtype=np.float64)
    valid = np.flatnonzero(np.isfinite(x))
    n_bins = max(1, int(n_bins))
    if len(valid) == 0:
        return _continuous(x, [])
    if spacing == 'cells':
        order = valid[np.argsort(x[valid], kind='stable')]
        members = [m for m in np.array_split(order, min(n_bins, len(order))) if len(m)]
        return _continuous(x, members)
    lo, hi = float(x[valid].min()), float(x[valid].max())
    if hi - lo <= 0:
        return _continuous(x, [valid])
    edges = np.linspace(lo, hi, n_bins + 1)
    idx = np.clip(np.searchsorted(edges, x[valid], side='right') - 1, 0, n_bins - 1)
    members = [valid[idx == b] for b in range(n_bins)]
    return _continuous(x, [m for m in members if len(m)])


def group_points(labels: np.ndarray, order: list[str]) -> Points:
    """One point per label of ``order`` that has cells, in that order; a
    cell whose label is not listed belongs to no point."""
    labels = np.asarray(labels).astype(str)
    members, kept = [], []
    for label in dict.fromkeys(str(o) for o in order):
        m = np.flatnonzero(labels == label)
        if len(m):
            members.append(m)
            kept.append(label)
    k = len(members)
    return Points(W=_membership(len(labels), members), x=np.full(k, np.nan), lo=np.full(k, np.nan),
                  hi=np.full(k, np.nan), labels=kept)


def point_means(W, X) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Mean and standard deviation (ddof 1) of each point's cells, points ×
    features, and each point's cell count. NaN mean for an empty point, NaN
    sd under two cells."""
    import scipy.sparse as sp  # noqa: PLC0415
    n = np.asarray(W.sum(axis=0)).ravel().astype(np.float64)
    Wt = W.T.tocsr()
    if sp.issparse(X):
        X = X.tocsr().astype(np.float64)
        S = np.asarray((Wt @ X).todense())
        S2 = np.asarray((Wt @ X.multiply(X)).todense())
    else:
        X = np.asarray(X, dtype=np.float64)
        S = np.asarray(Wt @ X)
        S2 = np.asarray(Wt @ (X * X))
    with np.errstate(invalid='ignore', divide='ignore'):
        mean = S / n[:, None]
        var = (S2 - S * S / n[:, None]) / (n[:, None] - 1)
    mean[n == 0] = np.nan
    sd = np.sqrt(np.clip(var, 0.0, None))
    sd[n < 2] = np.nan
    return mean, sd, n.astype(np.int64)


def scale_series(values: np.ndarray, mode: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Each row on the plot's y scale, with the affine map that put it there
    (``scaled = values * slope + offset``), so bands follow their line.
    ``minmax``: 0..1 (a flat row sits at 0.5); ``zscore``: mean 0, sd 1 over
    the row's points (a flat row is 0); ``values``: unchanged."""
    v = np.asarray(values, dtype=np.float64)
    rows = v.shape[0]
    slope, offset = np.ones(rows), np.zeros(rows)
    if mode not in Y_SCALES:
        raise ValueError(f"y_scale must be one of {', '.join(Y_SCALES)}, got {mode!r}")
    if mode != 'values':
        for i in range(rows):
            finite = v[i][np.isfinite(v[i])]
            if not len(finite):
                continue
            if mode == 'minmax':
                lo, hi = finite.min(), finite.max()
                slope[i], offset[i] = ((1 / (hi - lo), -lo / (hi - lo)) if hi > lo else (0.0, 0.5))
            else:
                mu, sd = finite.mean(), finite.std()
                slope[i], offset[i] = ((1 / sd, -mu / sd) if sd > 0 else (0.0, 0.0))
    with np.errstate(invalid='ignore'):
        return v * slope[:, None] + offset[:, None], slope, offset
