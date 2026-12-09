"""fastMNN: batch correction by mutual nearest neighbors in a shared PCA space.

A port of ``batchelor::fastMNN`` (Haghverdi et al. 2018; Lun's "Further MNN
algorithm development", 2018; described for users in the OSCA book, Amezquita
et al. 2020), written from the batchelor source at version 1.29.1. The steps,
and the batchelor function each one follows:

1. **Cosine normalization** (``cosineNorm``): each cell's log-expression over
   the chosen genes is divided by its L2 norm, so batches normalized
   separately sit on one scale.
2. **Multi-batch PCA** (``multiBatchPCA``): genes are centered on the mean of
   the batch means, and each cell is weighted by 1 / sqrt(cells in its batch)
   when the axes are found, so every batch contributes equally and the
   largest does not define them. All cells are then projected, unweighted.
3. **Merging** (``.fast_mnn_core``), one pair of cell sets at a time along a
   merge tree. The *left* set is the reference and the *right* set is moved
   onto it:

   a. each side is flattened along the batch vectors the other side's
      earlier merges removed, so a direction already treated as batch is not
      matched on again;
   b. mutual nearest neighbors are found between the two sides (``k`` each
      way);
   c. the batch vector is the mean, over the right-side cells in a pair, of
      each one's mean difference to its partners;
   d. both sides are flattened along that vector: every cell of a side gets
      the side's mean position along it. This is what the variance lost
      (``lost_var``) measures, per original batch, and it is how fastMNN
      avoids "kissing", where pairs form only on the facing surfaces of two
      populations and the correction stops short;
   e. the per-cell differences are recomputed on the flattened coordinates
      and each right-side cell is moved by a tricube-weighted average of the
      differences of its ``k`` nearest paired cells (bandwidth ``ndist``
      times the distance to the middle one).

The merge order matters because every merge needs populations the two sides
share. :func:`grouped_merge_tree` builds the order Pijuan-Sala et al. (2019)
used for a developmental time course: samples of one stage are merged first,
largest first, then the stages in a given order (theirs was latest to
earliest, so each stage meets the neighbouring one it shares most with).

Where this differs from batchelor:

* The nearest-neighbor search is exact (brute force), as batchelor's default
  ``KmknnParam`` is exact; there is no approximate option.
* The PCA is ARPACK on the implicitly centered and weighted matrix, where
  batchelor's default is IRLBA. Both converge to the same axes; component
  signs are arbitrary in either.
* ``auto_merge`` flattens each candidate pair afresh. batchelor's
  ``.count_mnn_pairs`` keeps flattening one side cumulatively as it loops
  over the candidates, which looks unintended.
* ``restrict``, ``weights`` and ``correct.all`` are not offered, and the
  low-rank ``reconstructed`` expression is not returned.

Not checked against a run of the R package: the tests compare the vectorized
steps with a literal transcription of the R code kept in the test file.

Pure: arrays in, arrays and plain dicts out.
"""
from __future__ import annotations

from typing import Any, Callable, Sequence

import numpy as np
from scipy import sparse

#: batchelor's defaults.
DEFAULT_K = 20
DEFAULT_D = 50
DEFAULT_NDIST = 3.0
#: Variance lost above this share is what the batchelor documentation calls
#: "cause for closer examination" (a rule of thumb, not a test).
LOST_VAR_CONCERN = 0.10

Report = Callable[[float, str], None]
#: A merge tree: a batch label, or a list of trees merged left to right.
Tree = Any


# --------------------------------------------------------------------------
# Input preparation
# --------------------------------------------------------------------------

def cosine_normalize(X):
    """Divide each cell (row) by its L2 norm. A cell of all zeros stays zero
    (batchelor floors the norm at 1e-8 for the same reason)."""
    if sparse.issparse(X):
        X = X.tocsr().astype(np.float64)
        l2 = np.sqrt(np.asarray(X.multiply(X).sum(axis=1)).ravel())
        return sparse.diags(1.0 / np.maximum(l2, 1e-8)) @ X
    X = np.asarray(X, dtype=np.float64)
    l2 = np.sqrt((X * X).sum(axis=1))
    return X / np.maximum(l2, 1e-8)[:, None]


def multi_batch_pca(X, codes: np.ndarray, d: int = DEFAULT_D, seed: int = 0) -> dict[str, Any]:
    """PCA in which every batch weighs the same (``multiBatchPCA``).

    Args:
        X: cells x genes, sparse or dense.
        codes: batch of each cell, integers 0..B-1.
        d: components; must be below min(cells, genes).

    Returns:
        ``scores`` (cells x d, unweighted projection of the centered cells),
        ``rotation`` (genes x d), ``centers`` (genes), ``var_explained`` (d)
        and ``var_total``, the last two as batchelor reports them: variance
        per batch, averaged over batches.
    """
    from scipy.sparse.linalg import LinearOperator, svds  # noqa: PLC0415

    codes = np.asarray(codes)
    n, g = X.shape
    n_batches = int(codes.max()) + 1
    sizes = np.bincount(codes, minlength=n_batches).astype(np.float64)
    if d < 1 or d >= min(n, g):
        raise ValueError(f"d must be between 1 and {min(n, g) - 1} for {n} cells and {g} genes, got {d}.")
    X = X.tocsr().astype(np.float64) if sparse.issparse(X) else np.asarray(X, dtype=np.float64)

    # Mean of the batch means, not of the cells: centering on the cell mean
    # would put the origin inside the largest batch.
    averager = sparse.csr_matrix((1.0 / sizes[codes], (codes, np.arange(n))), shape=(n_batches, n))
    batch_means = averager @ X
    if sparse.issparse(batch_means):
        batch_means = batch_means.toarray()
    centers = np.asarray(batch_means).mean(axis=0)
    w = 1.0 / np.sqrt(sizes[codes])

    # The weighted, centered matrix is never formed: a sparse matrix minus
    # its gene means is dense.
    def matvec(v):
        v = np.asarray(v).ravel()
        return w * (np.asarray(X @ v).ravel() - centers @ v)

    def rmatvec(u):
        wu = w * np.asarray(u).ravel()
        return np.asarray(X.T @ wu).ravel() - centers * wu.sum()

    op = LinearOperator((n, g), matvec=matvec, rmatvec=rmatvec, dtype=np.float64)
    v0 = np.random.default_rng(seed).standard_normal(min(n, g))
    _, s, vt = svds(op, k=d, v0=v0)
    order = np.argsort(-s)
    s, rotation = s[order], vt[order].T
    # A component's sign is arbitrary; fix it so a re-run gives the same
    # embedding: the largest loading is positive.
    top = np.abs(rotation).argmax(axis=0)
    rotation = rotation * np.sign(rotation[top, np.arange(d)])

    scores = np.asarray(X @ rotation) - centers @ rotation
    if sparse.issparse(X):
        row_sq = np.asarray(X.multiply(X).sum(axis=1)).ravel()
    else:
        row_sq = (X * X).sum(axis=1)
    centered_sq = row_sq - 2.0 * np.asarray(X @ centers).ravel() + centers @ centers
    return {
        'scores': scores,
        'rotation': rotation,
        'centers': centers,
        'var_explained': s ** 2 / n_batches,
        'var_total': float((w ** 2 * centered_sq).sum() / n_batches),
    }


# --------------------------------------------------------------------------
# Merge order
# --------------------------------------------------------------------------

def binarize_tree(tree: Tree) -> Tree:
    """Turn a merge order into nested pairs, as batchelor's ``.binarize_tree``.

    A list of more than two children is a progressive merge (the first two,
    then each next one onto the result); a list of one is its child.
    """
    if not isinstance(tree, (list, tuple)):
        return tree
    children = [binarize_tree(t) for t in tree]
    if not children:
        raise ValueError("The merge order has an empty group.")
    current = children[0]
    for nxt in children[1:]:
        current = [current, nxt]
    return current


def tree_leaves(tree: Tree) -> list[Any]:
    if not isinstance(tree, (list, tuple)):
        return [tree]
    return [leaf for t in tree for leaf in tree_leaves(t)]


def grouped_merge_tree(
    sizes: dict[str, int],
    group_of: dict[str, str] | None = None,
    group_order: Sequence[str] | None = None,
    batch_order: Sequence[str] | None = None,
) -> Tree:
    """The merge order for batches, optionally nested in groups.

    Without groups: ``batch_order`` as given (default: the order of
    ``sizes``), a progressive merge whose first batch is the first reference.

    With groups (a developmental stage, say, when the batches are samples):
    the batches of one group are merged first, then the groups in
    ``group_order`` (default: order of first appearance). Inside a group the
    batches go by ``batch_order`` when given, otherwise by decreasing cell
    number, the Pijuan-Sala et al. (2019) rule: the largest sample is the one
    most likely to hold every population of its stage.
    """
    labels = list(sizes)
    if batch_order is not None:
        order = [str(b) for b in batch_order]
        if sorted(order) != sorted(labels):
            raise ValueError("The merge order must name every batch exactly once.")
        rank = {b: i for i, b in enumerate(order)}
    else:
        order, rank = labels, None

    if not group_of:
        return list(order)

    missing = [b for b in labels if b not in group_of]
    if missing:
        raise ValueError(f"No group for batch {missing[0]!r}.")
    seen: list[str] = []
    for b in labels:
        if group_of[b] not in seen:
            seen.append(group_of[b])
    if group_order is not None:
        groups = [str(g) for g in group_order]
        if sorted(groups) != sorted(seen):
            raise ValueError("The group order must name every group exactly once.")
    else:
        groups = seen

    tree = []
    for grp in groups:
        members = [b for b in labels if group_of[b] == grp]
        if rank is not None:
            members.sort(key=lambda b: rank[b])
        else:
            # Stable, so batches of equal size keep the order they came in.
            members.sort(key=lambda b: -sizes[b])
        tree.append(members if len(members) > 1 else members[0])
    return tree


def batch_problems(sizes: dict[str, int], k: int = DEFAULT_K) -> list[str]:
    """Why these batches cannot be merged, in words; empty when they can."""
    problems = []
    if len(sizes) < 2:
        problems.append("Integration needs at least two batches.")
    small = [f"{b} ({n:,})" for b, n in sizes.items() if n < k]
    if small:
        shown = ', '.join(small[:6]) + (f" and {len(small) - 6} more" if len(small) > 6 else '')
        problems.append(
            f"{len(small)} batch{'es have' if len(small) > 1 else ' has'} fewer than k = {k} cells: {shown}. "
            "With fewer cells than k every cell of the batch is a nearest neighbor of every cell on the "
            "other side, so the pairs carry no information, and in the PCA so few cells weigh as much as "
            "a whole batch. Leave those cells out with the cell mask, pool them with another batch, or lower k.")
    return problems


# --------------------------------------------------------------------------
# One merge
# --------------------------------------------------------------------------

def _knn(query: np.ndarray, ref: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
    """Exact k nearest rows of ``ref`` for each row of ``query``: distances
    and indices, nearest first."""
    from sklearn.neighbors import NearestNeighbors  # noqa: PLC0415

    nn = NearestNeighbors(n_neighbors=k, algorithm='brute', metric='euclidean').fit(ref)
    return nn.kneighbors(query)


def _choose_k(k: int, prop_k: float | None, n: int) -> int:
    if prop_k is None:
        return min(k, n)
    return int(min(n, max(k, round(prop_k * n))))


def find_mutual_nn(left: np.ndarray, right: np.ndarray, k1: int, k2: int) -> tuple[np.ndarray, np.ndarray]:
    """Pairs (i in left, j in right) where i is among the ``k1`` nearest left
    cells of j and j is among the ``k2`` nearest right cells of i. Sorted by
    left index, then right."""
    n_left, n_right = left.shape[0], right.shape[0]
    _, in_left = _knn(right, left, min(k1, n_left))      # for each right cell
    _, in_right = _knn(left, right, min(k2, n_right))    # for each left cell
    a = sparse.csr_matrix(
        (np.ones(in_right.size, dtype=bool), (np.repeat(np.arange(n_left), in_right.shape[1]), in_right.ravel())),
        shape=(n_left, n_right))
    b = sparse.csr_matrix(
        (np.ones(in_left.size, dtype=bool), (in_left.ravel(), np.repeat(np.arange(n_right), in_left.shape[1]))),
        shape=(n_left, n_right))
    mutual = a.multiply(b).tocoo()
    order = np.lexsort((mutual.col, mutual.row))
    return mutual.row[order].astype(np.int64), mutual.col[order].astype(np.int64)


def _average_correction(left: np.ndarray, m1: np.ndarray, right: np.ndarray, m2: np.ndarray):
    """For each right-side cell in a pair, the mean of (partner - cell) over
    its partners. Returns the vectors and the cells they belong to."""
    cells, inverse, counts = np.unique(m2, return_inverse=True, return_counts=True)
    mean_over_pairs = sparse.csr_matrix(
        (1.0 / counts[inverse], (inverse, np.arange(m2.size))), shape=(cells.size, m2.size))
    return mean_over_pairs @ (left[m1] - right[m2]), cells


def _batch_magnitude(vectors: np.ndarray, overall: np.ndarray) -> float:
    """Length of the mean vector over the root-mean-square length of the
    vectors: near 1 when they agree in direction, near 0 when they do not."""
    mean_sq = float((vectors ** 2).mean(axis=0).sum())
    if mean_sq == 0:
        return 0.0
    return float(np.sqrt((overall ** 2).sum() / mean_sq))


def _flatten_along(data: np.ndarray, vec: np.ndarray) -> np.ndarray:
    """Give every cell the mean position along ``vec``, removing the set's
    spread in that direction and nothing else."""
    norm = np.sqrt((vec ** 2).sum())
    if norm == 0:
        return data
    unit = vec / norm
    loc = data @ unit
    return data + np.outer(loc.mean() - loc, unit)


def _per_batch_variance(data: np.ndarray, origin: np.ndarray, batches: Sequence[int]) -> np.ndarray:
    """Total variance (summed over components) of each original batch's cells."""
    out = np.zeros(len(batches))
    for i, b in enumerate(batches):
        rows = data[origin == b]
        out[i] = rows.var(axis=0, ddof=1).sum() if rows.shape[0] > 1 else np.nan
    return out


def _tricube_correction(data: np.ndarray, vectors: np.ndarray, paired: np.ndarray,
                        k: int, ndist: float) -> np.ndarray:
    """Move every cell by a tricube-weighted mean of the vectors of its
    ``k`` nearest paired cells."""
    k = min(k, paired.size)
    dist, idx = _knn(data, data[paired], k)
    middle = int(np.ceil(k / 2)) - 1
    bandwidth = np.maximum(dist[:, middle] * ndist, 1e-8)
    rel = np.minimum(dist / bandwidth[:, None], 1.0)
    weight = (1.0 - rel ** 3) ** 3
    total = weight.sum(axis=1)
    # Every neighbor at the bandwidth (ndist <= 1, or one paired cell): the
    # tricube weights are all zero, and batchelor returns NaN. Weigh them
    # equally instead.
    flat = total <= 0
    weight[flat] = 1.0
    total[flat] = k
    weight /= total[:, None]
    out = data.copy()
    for j in range(k):
        out += vectors[idx[:, j]] * weight[:, j][:, None]
    return out


class _Node:
    """A set of cells already merged: their coordinates, which rows of the
    input they are, the batch of each, and the batch vectors removed so far."""

    __slots__ = ('data', 'cells', 'origin', 'batches', 'extras')

    def __init__(self, data, cells, origin, batches, extras):
        self.data, self.cells, self.origin, self.batches, self.extras = data, cells, origin, batches, extras


def _orthogonalize(data: np.ndarray, vectors: Sequence[np.ndarray]) -> np.ndarray:
    for vec in vectors:
        data = _flatten_along(data, vec)
    return data


def _merge(left: _Node, right: _Node, n_batches: int, k: int, prop_k: float | None,
           ndist: float, min_batch_skip: float) -> tuple[_Node, dict[str, Any]]:
    left_old = _per_batch_variance(left.data, left.origin, left.batches)
    right_old = _per_batch_variance(right.data, right.origin, right.batches)

    right_data = _orthogonalize(right.data, left.extras)
    left_data = _orthogonalize(left.data, right.extras)

    m1, m2 = find_mutual_nn(left_data, right_data,
                            _choose_k(k, prop_k, left_data.shape[0]),
                            _choose_k(k, prop_k, right_data.shape[0]))
    vectors, _ = _average_correction(left_data, m1, right_data, m2)
    overall = vectors.mean(axis=0)
    magnitude = _batch_magnitude(vectors, overall)
    skipped = bool(magnitude < min_batch_skip)

    extras = list(left.extras) + list(right.extras)
    if not skipped:
        left_data = _flatten_along(left_data, overall)
        right_data = _flatten_along(right_data, overall)
    left_new = _per_batch_variance(left_data, left.origin, left.batches)
    right_new = _per_batch_variance(right_data, right.origin, right.batches)
    if not skipped:
        extras.append(overall)
        vectors, paired = _average_correction(left_data, m1, right_data, m2)
        right_data = _tricube_correction(right_data, vectors, paired,
                                         _choose_k(k, prop_k, right_data.shape[0]), ndist)

    lost = np.zeros(n_batches)
    with np.errstate(invalid='ignore', divide='ignore'):
        lost[list(left.batches)] = 1.0 - left_new / left_old
        lost[list(right.batches)] = 1.0 - right_new / right_old
    info = {
        'left': list(left.batches), 'right': list(right.batches),
        'n_pairs': int(m1.size),
        'n_left_cells': int(left_data.shape[0]), 'n_right_cells': int(right_data.shape[0]),
        'batch_size': magnitude, 'skipped': skipped, 'lost_var': lost,
    }
    merged = _Node(
        np.vstack([left_data, right_data]),
        np.concatenate([left.cells, right.cells]),
        np.concatenate([left.origin, right.origin]),
        list(left.batches) + list(right.batches),
        extras)
    return merged, info


def _count_pairs(a: _Node, b: _Node, k: int, prop_k: float | None) -> int:
    b_data = _orthogonalize(b.data, a.extras)
    a_data = _orthogonalize(a.data, b.extras)
    m1, _ = find_mutual_nn(a_data, b_data, _choose_k(k, prop_k, a_data.shape[0]),
                           _choose_k(k, prop_k, b_data.shape[0]))
    return int(m1.size)


# --------------------------------------------------------------------------
# The whole correction
# --------------------------------------------------------------------------

def reduced_mnn(
    pcs: np.ndarray,
    codes: np.ndarray,
    merge_order: Tree | None = None,
    *,
    auto_merge: bool = False,
    k: int = DEFAULT_K,
    prop_k: float | None = None,
    ndist: float = DEFAULT_NDIST,
    min_batch_skip: float = 0.0,
    report: Report | None = None,
) -> dict[str, Any]:
    """Correct coordinates already in a shared low-dimensional space
    (batchelor's ``reducedMNN`` / ``.fast_mnn_core``).

    Args:
        pcs: cells x components.
        codes: batch of each cell, integers 0..B-1.
        merge_order: a tree over the batch codes (see :func:`binarize_tree`);
            None merges them progressively in code order.
        auto_merge: ignore ``merge_order`` and merge, at each step, the two
            sets with the most mutual nearest neighbors.

    Returns:
        ``corrected`` (cells x components, in the input's cell order),
        ``merges`` (one dict per merge, in the order performed: ``left`` and
        ``right`` batch codes, ``n_pairs``, ``batch_size``, ``skipped``,
        ``lost_var`` per batch code) and ``tree`` (the nested pairs merged).
    """
    pcs = np.asarray(pcs, dtype=np.float64)
    codes = np.asarray(codes)
    n_batches = int(codes.max()) + 1
    if n_batches < 2:
        raise ValueError("Integration needs at least two batches.")
    if k < 1:
        raise ValueError("k must be at least 1.")
    if prop_k is not None and not 0 < prop_k < 1:
        raise ValueError("prop_k must be between 0 and 1.")
    if ndist <= 0:
        raise ValueError("ndist must be positive.")

    def leaf(b: int) -> _Node:
        rows = np.where(codes == b)[0]
        if rows.size == 0:
            raise ValueError(f"Batch {b} has no cells.")
        return _Node(pcs[rows], rows, np.full(rows.size, b), [b], [])

    merges: list[dict[str, Any]] = []
    n_merges = n_batches - 1

    def step(left: _Node, right: _Node) -> _Node:
        merged, info = _merge(left, right, n_batches, k, prop_k, ndist, min_batch_skip)
        merges.append(info)
        if report is not None:
            report(len(merges) / n_merges, f'Merged {len(merges)} of {n_merges}')
        return merged

    if auto_merge:
        nodes = [leaf(b) for b in range(n_batches)]
        trees: list[Tree] = list(range(n_batches))
        counts = np.zeros((n_batches, n_batches), dtype=np.int64)
        for i in range(n_batches):
            for j in range(i):
                counts[i, j] = _count_pairs(nodes[i], nodes[j], k, prop_k)
        while len(nodes) > 1:
            # batchelor takes the first maximum in column-major order of the
            # lower triangle; the later set is the reference.
            flat = int(np.argmax(counts.T))
            j, i = divmod(flat, counts.shape[0])
            merged = step(nodes[i], nodes[j])
            tree = [trees[i], trees[j]]
            keep = [x for x in range(len(nodes)) if x not in (i, j)]
            nodes = [nodes[x] for x in keep]
            trees = [trees[x] for x in keep]
            counts = counts[np.ix_(keep, keep)]
            new_row = np.array([_count_pairs(merged, other, k, prop_k) for other in nodes], dtype=np.int64)
            counts = np.pad(counts, ((0, 1), (0, 1)))
            counts[-1, :-1] = new_row
            nodes.append(merged)
            trees.append(tree)
        final, tree = nodes[0], trees[0]
    else:
        tree = binarize_tree(list(range(n_batches)) if merge_order is None else merge_order)
        leaves = tree_leaves(tree)
        if sorted(leaves) != list(range(n_batches)):
            raise ValueError("The merge order must name every batch exactly once.")

        def resolve(node: Tree) -> _Node:
            if not isinstance(node, list):
                return leaf(int(node))
            # batchelor's .get_next_merge finishes the right subtree before
            # the left; the result is the same either way, the order of the
            # merge records is not.
            right = resolve(node[1])
            left = resolve(node[0])
            return step(left, right)

        final = resolve(tree)

    corrected = np.empty_like(pcs)
    corrected[final.cells] = final.data
    return {'corrected': corrected, 'merges': merges, 'tree': tree}


def fastmnn(
    X,
    batch: Sequence[Any],
    *,
    merge_order: Tree | None = None,
    auto_merge: bool = False,
    k: int = DEFAULT_K,
    prop_k: float | None = None,
    d: int = DEFAULT_D,
    ndist: float = DEFAULT_NDIST,
    cos_norm: bool = True,
    min_batch_skip: float = 0.0,
    seed: int = 0,
    report: Report | None = None,
) -> dict[str, Any]:
    """fastMNN on a log-expression matrix.

    Args:
        X: cells x genes log-expression, sparse or dense, already cut to the
            genes to use (highly variable genes, usually).
        batch: the batch label of each cell.
        merge_order: batch labels in merge order, flat or nested (see
            :func:`binarize_tree` and :func:`grouped_merge_tree`). None is the
            order of first appearance in ``batch``.
        auto_merge: merge the most similar sets first instead.
        k: nearest neighbors searched each way for mutual pairs.
        prop_k: if set, each side uses max(k, prop_k x its cells) neighbors.
        d: principal components.
        ndist: tricube bandwidth, in multiples of the distance to the middle
            neighbor.
        cos_norm: cosine-normalize the cells first.
        min_batch_skip: skip a merge's correction when its batch vectors
            agree less than this (0 never skips).
        seed: seeds the PCA's starting vector.

    Returns:
        ``corrected`` (cells x d, input cell order), ``batches`` (labels, in
        the order used for every per-batch value), ``batch_sizes``,
        ``merges`` (per merge: ``left`` / ``right`` labels, ``n_pairs``,
        ``batch_size``, ``skipped``, ``lost_var`` as {label: share}),
        ``tree`` (labels, nested pairs as merged), ``rotation``,
        ``var_explained`` (ratio per component) and ``d``.
    """
    labels_in = np.asarray([str(b) for b in batch], dtype=object)
    if labels_in.size != X.shape[0]:
        raise ValueError("One batch label per cell is needed.")
    batches: list[str] = list(dict.fromkeys(labels_in.tolist()))
    index = {b: i for i, b in enumerate(batches)}
    codes = np.fromiter((index[b] for b in labels_in), dtype=np.int64, count=labels_in.size)
    sizes = {b: int(n) for b, n in zip(batches, np.bincount(codes, minlength=len(batches)))}
    problems = batch_problems(sizes, k)
    if problems:
        raise ValueError(' '.join(problems))

    def to_codes(tree: Tree) -> Tree:
        if isinstance(tree, (list, tuple)):
            return [to_codes(t) for t in tree]
        if str(tree) not in index:
            raise ValueError(f"The merge order names {tree!r}, which is not a batch.")
        return index[str(tree)]

    def to_labels(tree: Tree) -> Tree:
        return [to_labels(t) for t in tree] if isinstance(tree, list) else batches[int(tree)]

    order_codes = None if merge_order is None else to_codes(merge_order)

    if report is not None:
        report(0.02, 'Normalizing')
    if cos_norm:
        X = cosine_normalize(X)
    if report is not None:
        report(0.05, f'PCA across {len(batches)} batches')
    pca = multi_batch_pca(X, codes, d=d, seed=seed)

    def merge_report(fraction: float, message: str) -> None:
        if report is not None:
            report(0.25 + 0.75 * fraction, message)

    out = reduced_mnn(pca['scores'], codes, order_codes, auto_merge=auto_merge, k=k, prop_k=prop_k,
                      ndist=ndist, min_batch_skip=min_batch_skip, report=merge_report)
    merges = []
    for m in out['merges']:
        merges.append({
            'left': [batches[b] for b in m['left']],
            'right': [batches[b] for b in m['right']],
            'n_pairs': m['n_pairs'],
            'n_left_cells': m['n_left_cells'],
            'n_right_cells': m['n_right_cells'],
            'batch_size': m['batch_size'],
            'skipped': m['skipped'],
            'lost_var': {batches[b]: float(v) for b, v in enumerate(m['lost_var'])},
        })
    return {
        'corrected': out['corrected'],
        'batches': batches,
        'batch_sizes': sizes,
        'merges': merges,
        'tree': to_labels(out['tree']),
        'rotation': pca['rotation'],
        'var_explained': pca['var_explained'] / pca['var_total'] if pca['var_total'] > 0 else pca['var_explained'],
        'd': int(d),
    }


def max_lost_var(merges: Sequence[dict[str, Any]]) -> dict[str, float]:
    """Each batch's largest loss over the merges it took part in."""
    worst: dict[str, float] = {}
    for m in merges:
        for b, v in m['lost_var'].items():
            if v is not None and np.isfinite(v):
                worst[b] = max(worst.get(b, 0.0), float(v))
    return worst
