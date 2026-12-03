"""Tight clusters: only the cells a clustering can be trusted on.

Leiden gives every cell a label. In a population with continuous structure
(limb mesenchymal progenitors, say) most of its boundaries fall where nothing
separates the cells, so they move with the resolution and the seed, and the
markers of each cluster are diluted by the cells near them. This module labels
only the cells whose assignment survives that movement and leaves the rest
unassigned.

The method is the resampling idea of tight clustering (Tseng & Wong 2005) and
of the Allen Institute's core / intermediate cells (Tasic et al. 2016, 2018),
carried out on the kNN graph the dataset already has:

1. Cluster the graph several times with Leiden, over a range of resolutions
   and with a different seed each time.
2. Score each cell by its *stability*: the probability that a short random
   walk from it ends in the cell's own cluster, averaged over the partitions.
   A cell deep inside a group that every partition keeps whole scores near 1;
   a cell near a boundary of any partition, or in a region the partitions cut
   differently, scores lower.
3. Keep the cells at or above a threshold and join them along the graph's
   edges that most partitions do not cut. Each connected group of at least
   ``min_size`` cells is a tight cluster.

Alternatives were tried on two simulations and on E11.5 limb mesenchyme
before this was chosen (docs/measurements/2026-12-02-tight-clusters.md): kNN
density, HDBSCAN in PCA space, strict consensus (cells never separated) and
extreme points of a diffusion map each failed on at least one of them.
``benchmarks/tight_clusters/run.py`` reproduces the numbers quoted below.

Pure: a sparse graph in, arrays and plain dicts out.
"""
from __future__ import annotations

from typing import Any, Callable

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

#: Steps of the random walk the stability score follows. One step is the share
#: of a cell's neighbours in its own cluster, which only separates the outermost
#: layer of a cluster from the rest; three reaches a few layers in. On the two
#: simulations the score told end-state from transitional cells with AUC 0.76
#: and 0.80 at one step, 0.89 and 0.92 at three, and no better at five or
#: eight, which only kept fewer cells (78% to 56%, and 46% to 29%).
WALK_STEPS = 3
#: An edge joins two kept cells when at least this share of the partitions put
#: its ends in one cluster.
MIN_EDGE_AGREEMENT = 0.5
#: Thresholds the result reports tight clusters and coverage for, so a second run can
#: be dialled from the first.
CURVE_THRESHOLDS = (0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95)

Report = Callable[[float, str], None]


def _check(resolution_min: float, resolution_max: float, n_partitions: int,
           threshold: float, min_size: int) -> None:
    if not (resolution_min > 0 and resolution_max >= resolution_min):
        raise ValueError(
            "resolution_min must be above 0 and resolution_max at least resolution_min, "
            f"got {resolution_min} and {resolution_max}")
    if int(n_partitions) < 2:
        raise ValueError(f"n_partitions must be at least 2, got {n_partitions}")
    if not 0 < threshold <= 1:
        raise ValueError(f"threshold must be above 0 and at most 1, got {threshold}")
    if int(min_size) < 1:
        raise ValueError(f"min_size must be at least 1, got {min_size}")


def _undirected(connectivities: Any) -> sparse.csr_matrix:
    """The graph as a symmetric CSR without self loops. A squidpy kNN graph is
    directed; Leiden and the walk both read it as undirected."""
    g = sparse.csr_matrix(connectivities, dtype=np.float64)
    if g.shape[0] != g.shape[1]:
        raise ValueError(f"The graph must be square, got shape {g.shape}")
    if g.nnz and g.data.min() < 0:
        raise ValueError("The graph has negative weights; tight clusters needs a connectivity graph.")
    g = g.maximum(g.T).tolil()
    g.setdiag(0)
    g = g.tocsr()
    g.eliminate_zeros()
    return g


def _partitions(g: sparse.csr_matrix, resolutions: np.ndarray, seed: int,
                report: Report | None) -> np.ndarray:
    """One Leiden partition per resolution (modularity with a resolution
    parameter and edge weights: what ``sc.tl.leiden`` optimises)."""
    import igraph as ig  # noqa: PLC0415
    import leidenalg  # noqa: PLC0415

    upper = sparse.triu(g, k=1).tocoo()
    graph = ig.Graph(n=g.shape[0], edges=np.column_stack([upper.row, upper.col]).tolist(), directed=False)
    graph.es['weight'] = upper.data.tolist()
    out = np.empty((len(resolutions), g.shape[0]), dtype=np.int32)
    for i, res in enumerate(resolutions):
        part = leidenalg.find_partition(
            graph, leidenalg.RBConfigurationVertexPartition, weights='weight',
            resolution_parameter=float(res), seed=int(seed) + i, n_iterations=2)
        out[i] = part.membership
        if report is not None:
            report((i + 1) / (len(resolutions) + 1),
                   f"Partition {i + 1} of {len(resolutions)} (resolution {res:.2f}, {len(set(part.membership))} clusters)")
    return out


def _stability(g: sparse.csr_matrix, partitions: np.ndarray) -> tuple[np.ndarray, sparse.csr_matrix]:
    """(per-cell stability, per-edge agreement) over the partitions."""
    n = g.shape[0]
    degree = np.asarray(g.sum(axis=1)).ravel()
    walk = sparse.diags(1.0 / degree) @ g
    coo = g.tocoo()
    together = np.zeros(coo.nnz)
    score = np.zeros(n)
    rows = np.arange(n)
    for labels in partitions:
        member = sparse.csr_matrix((np.ones(n), (rows, labels)), shape=(n, int(labels.max()) + 1))
        reach = member
        for _ in range(WALK_STEPS):
            reach = walk @ reach
        score += np.asarray(reach[rows, labels]).ravel()
        together += labels[coo.row] == labels[coo.col]
    r = len(partitions)
    agreement = sparse.csr_matrix((together / r, (coo.row, coo.col)), shape=g.shape)
    # Rounding can leave 1.0000000002.
    return np.clip(score / r, 0.0, 1.0), agreement


def _tight(g: sparse.csr_matrix, score: np.ndarray, agreement: sparse.csr_matrix,
           threshold: float, min_size: int) -> np.ndarray:
    """Labels 0..K-1 by decreasing size, -1 for the cells left out."""
    keep = score >= threshold
    labels = np.full(len(score), -1, dtype=np.int64)
    if not keep.any():
        return labels
    trusted = g.multiply(agreement >= MIN_EDGE_AGREEMENT).tocsr()[keep][:, keep]
    _, comp = connected_components(trusted, directed=False)
    sizes = np.bincount(comp)
    big = np.where(sizes >= min_size)[0]
    order = big[np.argsort(-sizes[big], kind='stable')]
    rank = np.full(len(sizes), -1, dtype=np.int64)
    rank[order] = np.arange(len(order))
    labels[np.where(keep)[0]] = rank[comp]
    return labels


def _table(labels: np.ndarray, score: np.ndarray, partitions: np.ndarray) -> list[dict[str, Any]]:
    """Per tight cluster: size, mean stability, and the tight cluster most partitions group it
    with (``nearest``) and how often (``nearest_agreement``): 0 means no
    partition ever put the two in one cluster."""
    k = int(labels.max()) + 1 if (labels >= 0).any() else 0
    if k == 0:
        return []
    # each tight cluster's majority cluster in each partition
    majority = np.array([[np.bincount(part[labels == c]).argmax() for part in partitions] for c in range(k)])
    same = (majority[:, None, :] == majority[None, :, :]).mean(axis=2)
    np.fill_diagonal(same, -1.0)
    rows = []
    for c in range(k):
        nearest = int(np.argmax(same[c])) if k > 1 else None
        rows.append({
            'cluster': c,
            'n_cells': int((labels == c).sum()),
            'mean_stability': float(score[labels == c].mean()),
            'nearest': nearest,
            'nearest_agreement': float(same[c, nearest]) if nearest is not None else 0.0,
        })
    return rows


def tight_clusters(
    connectivities: Any,
    *,
    resolution_min: float = 0.5,
    resolution_max: float = 1.0,
    n_partitions: int = 10,
    threshold: float = 0.9,
    min_size: int = 30,
    seed: int = 0,
    report: Report | None = None,
) -> dict[str, Any]:
    """Tight clusters of a connectivity graph.

    Args:
        connectivities: cells × cells sparse graph (a scanpy or squidpy
            connectivity matrix). Cells without an edge are outside the run.
        resolution_min, resolution_max: the Leiden resolutions the ensemble
            spans, evenly spaced. The range is the granularity dial: tight clusters are
            cells that stay with their cluster at every resolution in it, so a
            higher top resolution gives more and smaller tight clusters. The top is
            scanpy's default resolution and not higher because Leiden splits
            a homogeneous group at random once the resolution passes the
            data's structure, and then nothing in the group is stable: two
            clean 250-cell groups gave no tight cluster at all over 0.5 to 1.5, and
            two complete ones over 0.5 to 1.0.
        n_partitions: how many partitions, each with its own seed.
        threshold: stability a cell needs to be kept. At 0.9 the tight clusters of
            both simulations were the true end states (ARI 1.00 among kept
            end-state cells) with 45% and 57% of the transitional cells left
            out; on real progenitor data it is strict (16% of 9,186 E11.5
            limb mesenchyme cells kept, in 8 tight clusters). ``curve`` in the result
            says what other thresholds would give.
        min_size: tight clusters smaller than this are dropped (their cells unassigned).
        seed: seed of the first partition.
        report: ``report(fraction, message)`` progress callback.

    Returns:
        ``labels`` (int array, -1 unassigned, tight clusters numbered by decreasing
        size), ``score`` (stability per cell, NaN for cells without edges),
        ``n_tight_clusters``, ``n_cells`` (cells in the run), ``n_assigned``,
        ``clusters`` (per-cluster table), ``curve`` (tight clusters and fraction assigned at
        each of ``CURVE_THRESHOLDS``, plus the run's own threshold),
        ``resolutions`` and ``clusters_per_partition``.
    """
    _check(resolution_min, resolution_max, n_partitions, threshold, min_size)
    full = _undirected(connectivities)
    connected = np.diff(full.indptr) > 0
    if not connected.any():
        raise ValueError("The graph has no edges, so there is nothing to cluster.")
    idx = np.where(connected)[0]
    g = full[idx][:, idx]

    resolutions = np.linspace(float(resolution_min), float(resolution_max), int(n_partitions))
    partitions = _partitions(g, resolutions, seed, report)
    score, agreement = _stability(g, partitions)
    sub = _tight(g, score, agreement, threshold, int(min_size))

    thresholds = sorted(set(CURVE_THRESHOLDS) | {float(threshold)})
    curve = []
    for t in thresholds:
        at = sub if t == threshold else _tight(g, score, agreement, t, int(min_size))
        curve.append({
            'threshold': float(t),
            'n_tight_clusters': int(at.max()) + 1 if (at >= 0).any() else 0,
            'fraction': float((at >= 0).mean()),
        })

    labels = np.full(full.shape[0], -1, dtype=np.int64)
    labels[idx] = sub
    full_score = np.full(full.shape[0], np.nan)
    full_score[idx] = score
    if report is not None:
        report(1.0, "Tight clusters called")
    return {
        'labels': labels,
        'score': full_score,
        'n_tight_clusters': int(sub.max()) + 1 if (sub >= 0).any() else 0,
        'n_cells': int(len(idx)),
        'n_assigned': int((sub >= 0).sum()),
        'clusters': _table(sub, score, partitions),
        'curve': curve,
        'resolutions': [float(r) for r in resolutions],
        'clusters_per_partition': [int(p.max()) + 1 for p in partitions],
    }
