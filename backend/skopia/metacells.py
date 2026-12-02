"""Metacells: groups of highly similar cells whose profiles are aggregated.

A metacell stands in for the handful of cells that make it up. Summing their
counts removes most of the dropout and sampling noise of a single cell while
keeping far more of the heterogeneity than a cluster average does, and the
smaller dataset is quicker to work with (Baran et al. 2019; Bilous et al.
2022; reviewed in Bilous et al. 2024).

Two ways of grouping, one way of aggregating:

``partition_graph``
    Unsupervised, SuperCell's method (Bilous et al. 2022): walktrap community
    detection on the kNN graph the dataset already has, with its merge tree cut
    at n / gamma groups. ``within`` builds the metacells separately inside each
    label (per sample, per cell type), which the review recommends over
    splitting mixed metacells afterwards.

``partition_labels``
    Supervised: one group per observed combination of labels (sample × cell
    type, say). This is a pseudobulk.

``aggregate``
    Sum (raw counts, for any downstream analysis) or mean (normalized values,
    for display) of the member cells.

Pure: arrays in, arrays out.
"""
from __future__ import annotations

from typing import Any, Callable, Sequence

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

#: Cells per metacell when nothing about the data says otherwise: SuperCell
#: 2.0's default (``SCimplify_for_Seurat(gamma = 20)``).
DEFAULT_GAMMA = 20
#: The range SuperCell's own code calls "suggested" (it warns above it) and
#: the review found downstream results consistent across.
GAMMA_RANGE = (10, 50)
#: Total counts a metacell should reach: Metacell-2's default target.
TARGET_COUNTS = 160_000
#: A suggestion never leaves fewer metacells than this. The review asks for
#: at least ten times the number of fine cell types.
MIN_METACELLS = 50
#: Walktrap is roughly quadratic (9k cells: 2 s; 50k: 95 s, measured), so a
#: connected component above this many cells is first cut into Leiden blocks
#: and each block is partitioned on its own. SuperCell's answer to the same
#: problem is to sample 20,000 cells and map the rest to the nearest
#: metacell, which needs the embedding; blocks need only the graph.
MAX_BLOCK = 20_000
#: Length of walktrap's random walks: igraph's default, which SuperCell uses.
WALK_STEPS = 4

Report = Callable[[float, str], None]


def suggest_gamma(n_cells: int, median_counts: float | None) -> dict[str, Any]:
    """Cells per metacell for this dataset, and why.

    With counts: enough cells to reach ``TARGET_COUNTS`` per metacell, kept
    inside ``GAMMA_RANGE``. Without: ``DEFAULT_GAMMA``. Either way no larger
    than leaves ``MIN_METACELLS`` metacells, and never under 2.
    """
    if median_counts is not None and np.isfinite(median_counts) and median_counts > 0:
        gamma = int(np.clip(round(TARGET_COUNTS / float(median_counts)), *GAMMA_RANGE))
        basis = 'depth'
    else:
        gamma = DEFAULT_GAMMA
        basis = 'default'
    cap = max(2, int(n_cells) // MIN_METACELLS)
    capped = gamma > cap
    return {
        'gamma': min(gamma, cap),
        'basis': basis,
        'capped_by_size': bool(capped),
        'median_counts': None if basis == 'default' else float(median_counts),
        'target_counts': TARGET_COUNTS,
        'range': list(GAMMA_RANGE),
    }


# --- partitioning -----------------------------------------------------------

def _undirected(connectivities: Any) -> sparse.csr_matrix:
    g = sparse.csr_matrix(connectivities, dtype=np.float64)
    if g.shape[0] != g.shape[1]:
        raise ValueError(f"The graph must be square, got shape {g.shape}")
    g = g.maximum(g.T).tolil()
    g.setdiag(0)
    g = g.tocsr()
    g.eliminate_zeros()
    return g


def _igraph(g: sparse.csr_matrix):
    import igraph as ig  # noqa: PLC0415

    upper = sparse.triu(g, k=1).tocoo()
    graph = ig.Graph(n=g.shape[0], edges=np.column_stack([upper.row, upper.col]).tolist(), directed=False)
    graph.es['weight'] = upper.data.tolist()
    return graph


def _walktrap(g: sparse.csr_matrix, n_groups: int) -> np.ndarray:
    """Walktrap on a connected graph, its tree cut at ``n_groups``."""
    n = g.shape[0]
    if n_groups <= 1 or n <= 1:
        return np.zeros(n, dtype=np.int64)
    if n_groups >= n:
        return np.arange(n, dtype=np.int64)
    tree = _igraph(g).community_walktrap(weights='weight', steps=WALK_STEPS)
    return np.asarray(tree.as_clustering(int(n_groups)).membership, dtype=np.int64)


def _blocks(g: sparse.csr_matrix, max_block: int, seed: int) -> np.ndarray:
    """Leiden blocks of a connected graph too large for walktrap, raising the
    resolution until it splits. A block still too large is handled by the
    caller's recursion."""
    import leidenalg  # noqa: PLC0415

    graph = _igraph(g)
    resolution = 1.0
    for _ in range(4):
        part = leidenalg.find_partition(
            graph, leidenalg.RBConfigurationVertexPartition, weights='weight',
            resolution_parameter=resolution, seed=int(seed), n_iterations=2)
        labels = np.asarray(part.membership, dtype=np.int64)
        if labels.max() > 0 and np.bincount(labels).max() < g.shape[0]:
            return labels
        resolution *= 4.0
    return np.zeros(g.shape[0], dtype=np.int64)


def _partition(g: sparse.csr_matrix, gamma: float, max_block: int, seed: int,
               progress: Callable[[int, str], None]) -> np.ndarray:
    """Labels 0..M-1 for every node of ``g``."""
    n = g.shape[0]
    labels = np.empty(n, dtype=np.int64)
    n_comp, comp = connected_components(g, directed=False)
    offset = 0
    for c in range(n_comp):
        idx = np.where(comp == c)[0]
        size = len(idx)
        target = max(1, int(round(size / gamma)))
        if size == 1 or target == 1:
            sub = np.zeros(size, dtype=np.int64)
            progress(size, '')
        elif size > max_block:
            sg = g[idx][:, idx]
            blocks = _blocks(sg, max_block, seed)
            if blocks.max() == 0:
                # Leiden would not split it: walktrap the whole thing, slowly.
                sub = _walktrap(sg, target)
                progress(size, '')
            else:
                sub = np.empty(size, dtype=np.int64)
                inner = 0
                n_blocks = int(blocks.max()) + 1
                for b in range(n_blocks):
                    bidx = np.where(blocks == b)[0]
                    part = _partition(
                        sg[bidx][:, bidx], gamma, max_block, seed,
                        lambda done, _m, b=b: progress(done, f"block {b + 1} of {n_blocks}"))
                    sub[bidx] = part + inner
                    inner += int(part.max()) + 1
        else:
            sub = _walktrap(g[idx][:, idx], target)
            progress(size, '')
        labels[idx] = sub + offset
        offset += int(sub.max()) + 1
    return labels


def partition_graph(
    connectivities: Any,
    gamma: float = DEFAULT_GAMMA,
    *,
    within: np.ndarray | None = None,
    max_block: int = MAX_BLOCK,
    seed: int = 0,
    report: Report | None = None,
) -> np.ndarray:
    """Metacell membership (0..M-1) for every cell of a connectivity graph.

    Args:
        connectivities: cells × cells sparse graph, read as undirected.
        gamma: graining level, the mean number of cells per metacell. Each
            connected piece of the graph gets round(size / gamma) metacells
            (at least one), so the total is close to n / gamma.
        within: one label per cell; edges between cells of different labels
            are ignored, so no metacell mixes labels.
        max_block: pieces above this many cells are cut into Leiden blocks
            before walktrap.
        seed: seed for the block step (walktrap itself is deterministic).
        report: ``report(fraction, message)`` progress callback.

    A cell with no (remaining) edge is a metacell of its own.
    """
    if not gamma > 1:
        raise ValueError(f"gamma must be above 1 (cells per metacell), got {gamma}")
    g = _undirected(connectivities)
    n = g.shape[0]
    if within is not None:
        within = np.asarray(within)
        if within.shape[0] != n:
            raise ValueError("within must give one label per cell of the graph")
        coo = g.tocoo()
        same = within[coo.row] == within[coo.col]
        g = sparse.csr_matrix((coo.data[same], (coo.row[same], coo.col[same])), shape=g.shape)

    done = 0

    def progress(cells: int, message: str) -> None:
        nonlocal done
        done += cells
        if report is not None:
            report(min(1.0, done / max(n, 1)), f"Grouping cells ({message})" if message else "Grouping cells")

    labels = _partition(g, float(gamma), int(max_block), int(seed), progress)
    # Number the metacells in order of their first cell, so the ids do not
    # depend on how the graph happened to fall into pieces.
    _, first = np.unique(labels, return_index=True)
    order = np.argsort(first)
    rank = np.empty(len(order), dtype=np.int64)
    rank[order] = np.arange(len(order))
    return rank[labels]


def partition_labels(
    columns: Sequence[np.ndarray],
    orders: Sequence[Sequence[str] | None] | None = None,
) -> tuple[np.ndarray, list[tuple[str, ...]]]:
    """One group per observed combination of the columns' labels.

    Returns (membership, combinations): combinations are in the order of the
    first column's labels, then the second's, and so on (each column's order
    from ``orders`` when given, else sorted).
    """
    if not columns:
        raise ValueError("Grouping by annotation needs at least one column")
    n = len(columns[0])
    codes = []
    cats: list[list[str]] = []
    for i, col in enumerate(columns):
        values = np.asarray(col).astype(str)
        if len(values) != n:
            raise ValueError("Every grouping column must give one label per cell")
        order = list(orders[i]) if orders is not None and orders[i] is not None else None
        present = set(values.tolist())
        levels = [c for c in order if c in present] if order is not None else []
        levels += sorted(present - set(levels))
        lookup = {c: j for j, c in enumerate(levels)}
        codes.append(np.array([lookup[v] for v in values], dtype=np.int64))
        cats.append(levels)
    key = np.zeros(n, dtype=np.int64)
    for code, levels in zip(codes, cats):
        key = key * len(levels) + code
    uniq, labels = np.unique(key, return_inverse=True)
    combos = []
    for k in uniq:
        parts = []
        for levels in reversed(cats):
            parts.append(levels[int(k % len(levels))])
            k //= len(levels)
        combos.append(tuple(reversed(parts)))
    return labels.astype(np.int64), combos


# --- aggregation ------------------------------------------------------------

def _indicator(labels: np.ndarray, n_groups: int | None = None) -> sparse.csr_matrix:
    labels = np.asarray(labels, dtype=np.int64)
    n_groups = int(labels.max()) + 1 if n_groups is None else int(n_groups)
    return sparse.csr_matrix(
        (np.ones(len(labels)), (labels, np.arange(len(labels)))), shape=(n_groups, len(labels)))


def aggregate(X: Any, labels: np.ndarray, how: str = 'sum') -> sparse.csr_matrix:
    """Groups × features: the sum or the mean of each group's rows of ``X``."""
    if how not in ('sum', 'mean'):
        raise ValueError(f"how must be 'sum' or 'mean', got {how!r}")
    member = _indicator(labels)
    if how == 'mean':
        sizes = np.asarray(member.sum(axis=1)).ravel()
        member = sparse.diags(1.0 / sizes) @ member
    out = member @ (X if sparse.issparse(X) else sparse.csr_matrix(np.asarray(X, dtype=np.float64)))
    return sparse.csr_matrix(out)


def majority(codes: np.ndarray, labels: np.ndarray, n_categories: int) -> tuple[np.ndarray, np.ndarray]:
    """Per group, the most common category code and its share of the group's
    cells that have one (``codes`` < 0 is missing). A group with no value gets
    code -1 and purity NaN."""
    codes = np.asarray(codes, dtype=np.int64)
    labels = np.asarray(labels, dtype=np.int64)
    n_groups = int(labels.max()) + 1
    have = codes >= 0
    table = sparse.csr_matrix(
        (np.ones(int(have.sum())), (labels[have], codes[have])), shape=(n_groups, max(int(n_categories), 1))
    ).toarray()
    total = table.sum(axis=1)
    top = table.argmax(axis=1).astype(np.int64)
    with np.errstate(invalid='ignore', divide='ignore'):
        purity = table.max(axis=1) / total
    top[total == 0] = -1
    return top, purity


def group_means(values: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """Per group, the mean of each column over the cells that have a value
    (NaN where none does). ``values`` is cells × columns, or one column."""
    vals = np.asarray(values, dtype=np.float64)
    one = vals.ndim == 1
    if one:
        vals = vals[:, None]
    member = _indicator(labels)
    ok = np.isfinite(vals)
    sums = member @ np.where(ok, vals, 0.0)
    counts = member @ ok.astype(np.float64)
    with np.errstate(invalid='ignore', divide='ignore'):
        out = sums / counts
    out[counts == 0] = np.nan
    return out[:, 0] if one else out


def size_summary(labels: np.ndarray) -> dict[str, Any]:
    sizes = np.bincount(np.asarray(labels, dtype=np.int64))
    return {
        'n_metacells': int(len(sizes)),
        'n_cells': int(sizes.sum()),
        'n_singletons': int((sizes == 1).sum()),
        'min': int(sizes.min()),
        'median': float(np.median(sizes)),
        'mean': float(sizes.mean()),
        'max': int(sizes.max()),
    }
