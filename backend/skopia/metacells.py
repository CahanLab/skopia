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

Groups made from labels differ in size by orders of magnitude, and a profile
summed over 5 cells is not comparable with one summed over 5,000: it has
fewer counts, so fewer genes detected and noisier values, and it reflects
fewer cells' worth of biological variation. ``balance_groups`` gives every
group the same number of cells (a uniform random draw, never a draw by
depth: a cell's depth follows its type, its cycle phase and its quality, so
choosing cells by depth chooses atypical cells). ``thin_counts`` then takes
care of depth where it belongs, on the summed counts.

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


# --- balancing ----------------------------------------------------------------

def balance_plan(
    sizes: Sequence[int],
    min_cells: int = 1,
    cells_per_group: int | str | None = None,
) -> dict[str, Any]:
    """Which groups a balanced run keeps and how many cells each gives.

    ``min_cells`` leaves out groups with fewer cells. ``cells_per_group``
    makes the kept groups equal: ``'min'`` is the smallest group that passed
    the floor; a number also leaves out every group that cannot supply it,
    since a group kept whole below it would not be equal. None uses every
    cell of every kept group.
    """
    sizes = np.asarray(sizes, dtype=np.int64)
    if isinstance(min_cells, bool) or int(min_cells) != min_cells or min_cells < 1:
        raise ValueError(f"min_cells must be a whole number of at least 1, got {min_cells!r}")
    floor = int(min_cells)
    n: int | None = None
    if cells_per_group is not None and cells_per_group != 'min':
        if (isinstance(cells_per_group, (str, bool)) or int(cells_per_group) != cells_per_group
                or cells_per_group < 1):
            raise ValueError(
                f"cells_per_group must be 'min' or a whole number of at least 1, got {cells_per_group!r}")
        n = int(cells_per_group)
        floor = max(floor, n)
    keep = sizes >= floor
    if not keep.any():
        largest = int(sizes.max()) if len(sizes) else 0
        raise ValueError(
            f"No group has {floor:,} cells (the largest has {largest:,}), so nothing would be left.")
    if cells_per_group == 'min':
        n = int(sizes[keep].min())
    return {
        'keep': keep,
        'cells_per_group': n,
        'n_groups': int(len(sizes)),
        'n_kept': int(keep.sum()),
        'n_cells': int(sizes.sum()),
        'n_cells_used': int(keep.sum()) * n if n is not None else int(sizes[keep].sum()),
    }


def balance_groups(
    labels: np.ndarray,
    min_cells: int = 1,
    cells_per_group: int | str | None = None,
    seed: int = 0,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Apply ``balance_plan`` to a membership vector.

    Returns (membership, kept, plan): the kept groups renumbered 0.. in
    their original order with -1 for every cell left out, and the original
    indices of the kept groups. Cells are drawn uniformly without
    replacement, group by group from one generator, so a seed fixes them.
    """
    labels = np.asarray(labels, dtype=np.int64)
    plan = balance_plan(np.bincount(labels), min_cells, cells_per_group)
    kept = np.flatnonzero(plan['keep'])
    renumber = np.full(len(plan['keep']), -1, dtype=np.int64)
    renumber[kept] = np.arange(len(kept))
    out = renumber[labels]
    n = plan['cells_per_group']
    if n is not None:
        rng = np.random.default_rng(seed)
        order = np.argsort(out, kind='stable')
        bounds = np.searchsorted(out[order], np.arange(len(kept) + 1))
        for g in range(len(kept)):
            members = order[bounds[g]:bounds[g + 1]]
            if len(members) > n:
                drop = rng.choice(len(members), size=len(members) - n, replace=False)
                out[members[drop]] = -1
    return out, kept, plan


#: numpy's multivariate hypergeometric refuses a population of 1e9 or more.
_DRAW_LIMIT = 1_000_000_000
#: The deepest total a profile can be thinned to: far enough under the limit
#: that the pre-thinning in ``_draw_counts`` lands between the two.
MAX_DEPTH_TARGET = 900_000_000


def _draw_counts(counts: np.ndarray, goal: int, rng: np.random.Generator) -> np.ndarray:
    """``goal`` of the counts, chosen uniformly without replacement."""
    total = int(counts.sum())
    if total >= _DRAW_LIMIT:
        # Keep each count with one probability first, to a total numpy will
        # take. A uniform subset of a uniform subset is uniform, so the draw
        # below is as exact as it is for a shallow profile.
        aim = (goal + _DRAW_LIMIT) / 2
        while True:
            kept = rng.binomial(counts, aim / total)
            if goal <= int(kept.sum()) < _DRAW_LIMIT:
                counts = kept
                break
    return rng.multivariate_hypergeometric(counts, goal, method='marginals')


def depth_refusal(totals: np.ndarray, goal: float | None = None) -> str | None:
    """Why profiles with these totals cannot be thinned to ``goal`` (default
    the smallest), or None when they can."""
    totals = np.asarray(totals, dtype=np.float64)
    goal = float(totals.min()) if goal is None else float(goal)
    if (totals > goal).any() and goal > MAX_DEPTH_TARGET:
        return (f"Matching depth draws counts exactly, which works up to {MAX_DEPTH_TARGET:,} counts per "
                f"profile; the shallowest here has {goal:,.0f}.")
    return None


def thin_counts(X: Any, target: float | None = None, seed: int = 0) -> tuple[sparse.csr_matrix, float]:
    """Bring every row's total down to ``target`` (default: the smallest
    row total) by removing counts at random, and return (matrix, target).

    Each row is a draw without replacement of ``target`` of its counts (a
    multivariate hypergeometric), which is what sequencing that profile to
    ``target`` reads would have given: every count is equally likely to
    stay, so the composition is kept in expectation and the totals come out
    exactly equal. Rows at or under the target are returned unchanged.
    """
    out = sparse.csr_matrix(X, dtype=np.float64, copy=True)
    out.eliminate_zeros()
    if out.nnz and not np.array_equal(out.data, np.round(out.data)):
        raise ValueError("Matching depth removes counts one at a time, so it needs whole numbers (raw counts).")
    totals = np.asarray(out.sum(axis=1)).ravel()
    goal = float(totals.min()) if target is None else float(target)
    if not goal >= 1:
        raise ValueError("Matching depth needs every profile to hold at least one count.")
    deeper = np.flatnonzero(totals > goal)
    refusal = depth_refusal(totals, goal)
    if refusal:
        raise ValueError(refusal)
    rng = np.random.default_rng(seed)
    for i in deeper:
        lo, hi = out.indptr[i], out.indptr[i + 1]
        out.data[lo:hi] = _draw_counts(out.data[lo:hi].astype(np.int64), int(goal), rng)
    out.eliminate_zeros()
    return out, goal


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
