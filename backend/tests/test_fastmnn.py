"""fastMNN (pure module): multi-batch PCA, mutual nearest neighbors, the
merge tree, and the correction itself.

batchelor is an R package and is not available to the suite, so the merge is
checked against ``_literal_*`` below: a loop-for-loop transcription of
``.fast_mnn_core`` and its helpers from the batchelor source (1.29.1), with
none of the module's vectorization.
"""
from __future__ import annotations

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist

from skopia import fastmnn as fm


# --------------------------------------------------------------------------
# Data
# --------------------------------------------------------------------------

def _expression(seed: int = 0, n_genes: int = 120, sizes=((150, 150, 150), (120, 120, 0), (90, 0, 90)),
                shift: float = 1.0):
    """Three cell types over 120 genes in three batches. Each batch adds its
    own offset to every gene; the second batch has no type 2 and the third no
    type 1, so a correct merge must leave those unmatched."""
    rng = np.random.default_rng(seed)
    programs = rng.gamma(2.0, 1.0, size=(3, n_genes))
    programs[0, :40] += 4
    programs[1, 40:80] += 4
    programs[2, 80:] += 4
    rows, batch, kind = [], [], []
    for b, per_type in enumerate(sizes):
        offset = rng.normal(0, shift, size=n_genes) if b else np.zeros(n_genes)
        for t, n in enumerate(per_type):
            if n == 0:
                continue
            rows.append(np.clip(programs[t] + offset + rng.normal(0, 0.6, size=(n, n_genes)), 0, None))
            batch += [f'b{b}'] * n
            kind += [t] * n
    X = np.log1p(np.vstack(rows)).astype(np.float32)
    return X, np.array(batch), np.array(kind)


def _pcs(seed: int = 0, sizes=(80, 60, 70), d: int = 8, shift: float = 4.0):
    """Coordinates already in a low-dimensional space: two populations per
    batch, each batch displaced along its own direction."""
    rng = np.random.default_rng(seed)
    centers = np.zeros((2, d))
    centers[1, 0] = 6.0
    parts, codes = [], []
    for b, n in enumerate(sizes):
        which = rng.integers(0, 2, size=n)
        offset = np.zeros(d)
        if b:
            offset[b] = shift
        parts.append(centers[which] + offset + rng.normal(size=(n, d)))
        codes += [b] * n
    return np.vstack(parts), np.array(codes)


# --------------------------------------------------------------------------
# A literal transcription of batchelor's R
# --------------------------------------------------------------------------

def _literal_knn(query, ref, k):
    dist = cdist(query, ref)
    idx = np.argsort(dist, axis=1, kind='stable')[:, :k]
    return np.take_along_axis(dist, idx, axis=1), idx


def _literal_mutual(left, right, k1, k2):
    _, in_left = _literal_knn(right, left, min(k1, len(left)))
    _, in_right = _literal_knn(left, right, min(k2, len(right)))
    first, second = [], []
    for i in range(len(left)):
        for j in in_right[i]:
            if i in in_left[j]:
                first.append(i)
                second.append(int(j))
    return np.array(first), np.array(second)


def _literal_average(ref, mnn1, cur, mnn2):
    cells = sorted(set(mnn2.tolist()))
    out = np.zeros((len(cells), ref.shape[1]))
    for row, cell in enumerate(cells):
        vecs = [ref[a] - cur[b] for a, b in zip(mnn1, mnn2) if b == cell]
        out[row] = np.mean(vecs, axis=0)
    return out, np.array(cells)


def _literal_center(mat, vec):
    vec = vec / np.sqrt(np.sum(vec ** 2))
    loc = mat @ vec
    return mat + np.outer(loc.mean() - loc, vec)


def _literal_var(data, origin, index):
    return np.array([np.var(data[origin == b], axis=0, ddof=1).sum() for b in index])


def _literal_tricube(cur, correction, in_mnn, k, ndist):
    safe_k = min(k, len(in_mnn))
    dist, idx = _literal_knn(cur, cur[in_mnn], safe_k)
    middle = int(np.ceil(safe_k / 2))            # 1-based in R
    out = cur.copy()
    for cell in range(len(cur)):
        bandwidth = max(1e-8, dist[cell, middle - 1] * ndist)
        rel = np.minimum(dist[cell] / bandwidth, 1.0)
        tricube = (1 - rel ** 3) ** 3
        weight = tricube / tricube.sum()
        for j in range(safe_k):
            out[cell] += correction[idx[cell, j]] * weight[j]
    return out


def _literal_progressive(pcs, codes, order, k=20, ndist=3.0):
    """.fast_mnn_core for a progressive merge of ``order``."""
    n_batches = len(order)
    left = {'data': pcs[codes == order[0]], 'index': [order[0]],
            'origin': np.full((codes == order[0]).sum(), order[0]), 'extras': [],
            'cells': np.where(codes == order[0])[0]}
    lost = np.zeros((n_batches - 1, n_batches))
    for step, b in enumerate(order[1:]):
        right = {'data': pcs[codes == b], 'index': [b], 'origin': np.full((codes == b).sum(), b),
                 'extras': [], 'cells': np.where(codes == b)[0]}
        left_old = _literal_var(left['data'], left['origin'], left['index'])
        right_old = _literal_var(right['data'], right['origin'], right['index'])
        rdata, ldata = right['data'], left['data']
        for vec in left['extras']:
            rdata = _literal_center(rdata, vec)
        for vec in right['extras']:
            ldata = _literal_center(ldata, vec)
        m1, m2 = _literal_mutual(ldata, rdata, k, k)
        ave, _ = _literal_average(ldata, m1, rdata, m2)
        overall = ave.mean(axis=0)
        ldata = _literal_center(ldata, overall)
        rdata = _literal_center(rdata, overall)
        lost[step, left['index']] = 1 - _literal_var(ldata, left['origin'], left['index']) / left_old
        lost[step, right['index']] = 1 - _literal_var(rdata, right['origin'], right['index']) / right_old
        re_ave, second = _literal_average(ldata, m1, rdata, m2)
        rdata = _literal_tricube(rdata, re_ave, second, k, ndist)
        left = {'data': np.vstack([ldata, rdata]), 'index': left['index'] + [b],
                'origin': np.concatenate([left['origin'], right['origin']]),
                'extras': left['extras'] + right['extras'] + [overall],
                'cells': np.concatenate([left['cells'], right['cells']])}
    corrected = np.empty_like(pcs)
    corrected[left['cells']] = left['data']
    return corrected, lost


# --------------------------------------------------------------------------
# Preparation
# --------------------------------------------------------------------------

def test_cosine_normalize_gives_unit_rows_and_keeps_an_empty_cell_at_zero():
    X = np.array([[3.0, 4.0, 0.0], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]])
    for arg in (X, csr_matrix(X)):
        out = fm.cosine_normalize(arg)
        out = out.toarray() if hasattr(out, 'toarray') else out
        assert np.allclose(np.sqrt((out ** 2).sum(axis=1)), [1.0, 0.0, 1.0])
        assert np.allclose(out[0], [0.6, 0.8, 0.0])
        assert np.isfinite(out).all()


def _reference_pca(X, codes, d):
    """multiBatchPCA as its documentation defines it, formed densely."""
    n_batches = codes.max() + 1
    sizes = np.bincount(codes)
    centers = np.mean([X[codes == b].mean(axis=0) for b in range(n_batches)], axis=0)
    centered = X - centers
    scaled = centered / np.sqrt(sizes[codes])[:, None]
    _, s, vt = np.linalg.svd(scaled, full_matrices=False)
    return centered @ vt[:d].T, vt[:d].T, s[:d] ** 2 / n_batches, (scaled ** 2).sum() / n_batches, centers


@pytest.mark.parametrize('as_sparse', [False, True])
def test_multi_batch_pca_matches_its_dense_definition(as_sparse):
    X, batch, _ = _expression()
    codes = np.unique(batch, return_inverse=True)[1]
    X = X.astype(np.float64)
    scores, rotation, var, total, centers = _reference_pca(X, codes, d=10)

    got = fm.multi_batch_pca(csr_matrix(X) if as_sparse else X, codes, d=10)

    sign = np.sign((got['rotation'] * rotation).sum(axis=0))
    assert np.allclose(got['rotation'] * sign, rotation, atol=1e-6)
    assert np.allclose(got['scores'] * sign, scores, atol=1e-6)
    assert np.allclose(got['centers'], centers)
    assert np.allclose(got['var_explained'], var)
    assert got['var_total'] == pytest.approx(total)
    # The sign rule: each component's largest loading is positive.
    top = np.abs(got['rotation']).argmax(axis=0)
    assert (got['rotation'][top, np.arange(10)] > 0).all()


def test_a_batch_with_more_cells_does_not_pull_the_axes():
    """Every batch weighs the same, so the same batch sequenced five times
    over gives the same axes."""
    X, batch, _ = _expression()
    codes = np.unique(batch, return_inverse=True)[1]
    first = np.where(codes == 0)[0]
    X5 = np.vstack([X] + [X[first]] * 4)
    codes5 = np.concatenate([codes, np.zeros(first.size * 4, dtype=codes.dtype)])

    a = fm.multi_batch_pca(X, codes, d=6)
    b = fm.multi_batch_pca(X5, codes5, d=6)

    assert np.allclose(a['rotation'], b['rotation'], atol=1e-6)
    assert np.allclose(a['var_explained'], b['var_explained'])
    assert np.allclose(a['scores'], b['scores'][:X.shape[0]], atol=1e-6)


def test_multi_batch_pca_refuses_more_components_than_the_data_has():
    X, batch, _ = _expression()
    codes = np.unique(batch, return_inverse=True)[1]
    with pytest.raises(ValueError, match='d must be between 1 and 119'):
        fm.multi_batch_pca(X, codes, d=120)


# --------------------------------------------------------------------------
# Mutual nearest neighbors
# --------------------------------------------------------------------------

def test_mutual_nearest_neighbors_match_a_brute_force_search():
    rng = np.random.default_rng(1)
    left, right = rng.normal(size=(70, 5)), rng.normal(size=(40, 5)) + 0.5
    for k1, k2 in ((5, 5), (3, 9), (200, 2)):
        m1, m2 = fm.find_mutual_nn(left, right, k1, k2)
        e1, e2 = _literal_mutual(left, right, k1, k2)
        assert sorted(zip(m1.tolist(), m2.tolist())) == sorted(zip(e1.tolist(), e2.tolist()))
        assert m1.size > 0


# --------------------------------------------------------------------------
# Merge order
# --------------------------------------------------------------------------

def test_merge_orders_become_nested_pairs_the_way_batchelor_builds_them():
    assert fm.binarize_tree(['a', 'b', 'c', 'd']) == [[['a', 'b'], 'c'], 'd']
    assert fm.binarize_tree([['a', 'b', 'c'], ['d', 'e']]) == [[['a', 'b'], 'c'], ['d', 'e']]
    assert fm.binarize_tree([['a'], ['b', 'c']]) == ['a', ['b', 'c']]
    assert fm.binarize_tree('a') == 'a'
    assert fm.tree_leaves([[['a', 'b'], 'c'], ['d', 'e']]) == ['a', 'b', 'c', 'd', 'e']
    with pytest.raises(ValueError, match='empty group'):
        fm.binarize_tree(['a', []])


def test_grouped_order_merges_a_stage_first_largest_sample_first():
    sizes = {'s1': 100, 's2': 300, 's3': 50, 's4': 200, 's5': 80}
    stage = {'s1': 'E7.0', 's2': 'E7.0', 's3': 'E7.5', 's4': 'E8.0', 's5': 'E8.0'}

    tree = fm.grouped_merge_tree(sizes, stage, group_order=['E8.0', 'E7.5', 'E7.0'])

    assert tree == [['s4', 's5'], 's3', ['s2', 's1']]
    # A given batch order overrides size within each stage.
    assert fm.grouped_merge_tree(sizes, stage, ['E7.0', 'E7.5', 'E8.0'],
                                 batch_order=['s1', 's2', 's3', 's5', 's4']) == [['s1', 's2'], 's3', ['s5', 's4']]
    # No group order: the order the groups first appear in.
    assert fm.grouped_merge_tree(sizes, stage) == [['s2', 's1'], 's3', ['s4', 's5']]
    # No groups: the batch order as given.
    assert fm.grouped_merge_tree(sizes) == ['s1', 's2', 's3', 's4', 's5']
    assert fm.grouped_merge_tree(sizes, batch_order=['s5', 's4', 's3', 's2', 's1']) == ['s5', 's4', 's3', 's2', 's1']


def test_grouped_order_refuses_an_incomplete_order():
    sizes = {'s1': 100, 's2': 300}
    with pytest.raises(ValueError, match='every batch exactly once'):
        fm.grouped_merge_tree(sizes, batch_order=['s1'])
    with pytest.raises(ValueError, match='every group exactly once'):
        fm.grouped_merge_tree(sizes, {'s1': 'a', 's2': 'b'}, group_order=['a'])
    with pytest.raises(ValueError, match="No group for batch 's2'"):
        fm.grouped_merge_tree(sizes, {'s1': 'a'})


def test_batches_smaller_than_k_are_named():
    assert fm.batch_problems({'a': 100, 'b': 60}, k=20) == []
    (problem,) = fm.batch_problems({'a': 100, 'b': 12, 'c': 19}, k=20)
    assert '2 batches have fewer than k = 20 cells: b (12), c (19)' in problem
    assert fm.batch_problems({'a': 100}, k=20) == ['Integration needs at least two batches.']


# --------------------------------------------------------------------------
# The merge
# --------------------------------------------------------------------------

def test_two_batches_match_the_literal_transcription():
    pcs, codes = _pcs(sizes=(80, 60))

    out = fm.reduced_mnn(pcs, codes, k=10)
    expected, lost = _literal_progressive(pcs, codes, [0, 1], k=10)

    assert np.allclose(out['corrected'], expected, atol=1e-9)
    (merge,) = out['merges']
    assert merge['left'] == [0] and merge['right'] == [1]
    assert np.allclose(merge['lost_var'], lost[0])
    assert merge['n_pairs'] > 0 and not merge['skipped']
    assert out['tree'] == [0, 1]


def test_three_batches_match_the_literal_transcription_in_any_order():
    """The third merge flattens the incoming batch along the first merge's
    batch vector before pairing, which only a three-batch run exercises."""
    pcs, codes = _pcs()
    for order in ([0, 1, 2], [2, 0, 1]):
        out = fm.reduced_mnn(pcs, codes, order, k=10)
        expected, lost = _literal_progressive(pcs, codes, order, k=10)

        assert np.allclose(out['corrected'], expected, atol=1e-9)
        assert [m['left'] for m in out['merges']] == [order[:1], order[:2]]
        assert [m['right'] for m in out['merges']] == [[order[1]], [order[2]]]
        assert np.allclose(np.array([m['lost_var'] for m in out['merges']]), lost)
        # A batch not yet merged has lost nothing.
        assert out['merges'][0]['lost_var'][order[2]] == 0


def test_the_cells_come_back_in_the_order_they_went_in():
    pcs, codes = _pcs()
    rng = np.random.default_rng(3)
    perm = rng.permutation(len(codes))

    straight = fm.reduced_mnn(pcs, codes, k=10)['corrected']
    shuffled = fm.reduced_mnn(pcs[perm], codes[perm], k=10)['corrected']

    assert np.allclose(shuffled, straight[perm], atol=1e-8)


def test_the_batch_offset_is_removed_and_the_populations_kept_apart():
    pcs, codes = _pcs()
    population = (pcs[:, 0] > 3).astype(int)        # the two centers are 6 apart on the first axis
    out = fm.reduced_mnn(pcs, codes, k=15)
    corrected = out['corrected']

    for pop in (0, 1):
        means = np.array([corrected[(codes == b) & (population == pop)].mean(axis=0) for b in range(3)])
        before = np.array([pcs[(codes == b) & (population == pop)].mean(axis=0) for b in range(3)])
        # About 35 cells a group in 8 dimensions with unit noise: two group
        # means differ by 0.7 from sampling alone.
        assert np.linalg.norm(before[1] - before[0]) > 3.5
        assert np.linalg.norm(means[1] - means[0]) < 1.0
        assert np.linalg.norm(means[2] - means[0]) < 1.0
    gap = np.linalg.norm(corrected[population == 0].mean(axis=0) - corrected[population == 1].mean(axis=0))
    assert gap > 5
    # A displacement the same for every pair: the vectors agree, and little
    # of either batch's own variance lies along it.
    for merge in out['merges']:
        assert merge['batch_size'] > 0.7
        assert max(merge['lost_var']) < 0.15


def test_a_nested_order_merges_the_right_hand_group_first_and_names_its_sets():
    pcs, codes = _pcs(sizes=(60, 60, 60, 60))
    out = fm.reduced_mnn(pcs, codes, [[0, 1], [2, 3]], k=10)

    assert out['tree'] == [[0, 1], [2, 3]]
    assert [(m['left'], m['right']) for m in out['merges']] == [([2], [3]), ([0], [1]), ([0, 1], [2, 3])]
    assert out['corrected'].shape == pcs.shape and np.isfinite(out['corrected']).all()
    with pytest.raises(ValueError, match='every batch exactly once'):
        fm.reduced_mnn(pcs, codes, [[0, 1], [2]], k=10)


def test_a_merge_below_the_skip_threshold_leaves_both_sides_untouched():
    pcs, codes = _pcs(sizes=(80, 60))
    out = fm.reduced_mnn(pcs, codes, k=10, min_batch_skip=2.0)

    (merge,) = out['merges']
    assert merge['skipped']
    assert np.allclose(out['corrected'], pcs)
    assert np.allclose(merge['lost_var'], 0)


def test_auto_merge_starts_with_the_two_sets_sharing_the_most_pairs():
    """Batches 1 and 2 hold the same two populations; batch 0 holds only one
    of them, so it shares fewer mutual neighbors with either."""
    rng = np.random.default_rng(5)
    d = 6
    far = np.zeros(d)
    far[0] = 8.0
    b0 = rng.normal(size=(40, d))
    b1 = np.vstack([rng.normal(size=(60, d)), far + rng.normal(size=(60, d))]) + 0.3
    b2 = np.vstack([rng.normal(size=(60, d)), far + rng.normal(size=(60, d))]) - 0.3
    pcs = np.vstack([b0, b1, b2])
    codes = np.array([0] * 40 + [1] * 120 + [2] * 120)

    out = fm.reduced_mnn(pcs, codes, auto_merge=True, k=10)

    first, second = out['merges']
    assert sorted(first['left'] + first['right']) == [1, 2]
    assert first['left'] == [2] and first['right'] == [1]      # batchelor: the later set is the reference
    assert sorted(second['left'] + second['right']) == [0, 1, 2]
    assert out['tree'] in ([[2, 1], 0], [0, [2, 1]])
    assert np.isfinite(out['corrected']).all()


def test_progress_is_reported_once_per_merge():
    pcs, codes = _pcs()
    seen = []
    fm.reduced_mnn(pcs, codes, k=10, report=lambda f, m: seen.append((f, m)))
    assert [f for f, _ in seen] == [0.5, 1.0]
    assert seen[-1][1] == 'Merged 2 of 2'


def test_bad_parameters_are_refused():
    pcs, codes = _pcs()
    with pytest.raises(ValueError, match='at least two batches'):
        fm.reduced_mnn(pcs, np.zeros(len(codes), dtype=int))
    with pytest.raises(ValueError, match='k must be at least 1'):
        fm.reduced_mnn(pcs, codes, k=0)
    with pytest.raises(ValueError, match='prop_k must be between 0 and 1'):
        fm.reduced_mnn(pcs, codes, prop_k=1.5)
    with pytest.raises(ValueError, match='ndist must be positive'):
        fm.reduced_mnn(pcs, codes, ndist=0)


def test_one_paired_cell_does_not_give_missing_values():
    """A single paired cell puts every weight at the bandwidth, where the
    tricube is zero; batchelor's 0 / 0 is replaced by equal weights."""
    data = np.arange(12, dtype=float).reshape(6, 2)
    moved = fm._tricube_correction(data, np.array([[1.0, -1.0]]), np.array([2]), k=20, ndist=1.0)
    assert np.allclose(moved, data + [1.0, -1.0])


# --------------------------------------------------------------------------
# From expression
# --------------------------------------------------------------------------

def _mixing(coords, batch, k=20):
    """Mean share of a cell's k nearest neighbors that come from another batch."""
    _, idx = _literal_knn(coords, coords, k + 1)
    return float(np.mean(batch[idx[:, 1:]] != batch[:, None]))


def test_expression_from_three_batches_is_integrated_by_cell_type():
    X, batch, kind = _expression()
    codes = np.unique(batch, return_inverse=True)[1]
    uncorrected = fm.multi_batch_pca(fm.cosine_normalize(X), codes, d=10)['scores']

    out = fm.fastmnn(csr_matrix(X), batch, d=10)

    assert out['corrected'].shape == (X.shape[0], 10)
    assert out['batches'] == ['b0', 'b1', 'b2']
    assert out['batch_sizes'] == {'b0': 450, 'b1': 240, 'b2': 180}
    assert out['tree'] == [['b0', 'b1'], 'b2']
    assert [(m['left'], m['right']) for m in out['merges']] == [(['b0'], ['b1']), (['b0', 'b1'], ['b2'])]
    assert set(out['merges'][0]['lost_var']) == {'b0', 'b1', 'b2'}
    assert out['merges'][0]['lost_var']['b2'] == 0
    assert out['rotation'].shape == (X.shape[1], 10)
    assert 0 < out['var_explained'][0] < 1 and (np.diff(out['var_explained']) <= 1e-12).all()

    # Batches mix where they share a type ...
    shared = kind == 0
    assert _mixing(uncorrected[shared], batch[shared]) < 0.05
    assert _mixing(out['corrected'][shared], batch[shared]) > 0.4
    # ... and no cell's neighbors are of another type, including the types a
    # batch lacks.
    _, idx = _literal_knn(out['corrected'], out['corrected'], 16)
    assert np.mean(kind[idx[:, 1:]] == kind[:, None]) > 0.99


def test_expression_run_is_the_same_twice_and_follows_a_named_order():
    X, batch, _ = _expression()
    a = fm.fastmnn(X, batch, d=10, merge_order=['b2', 'b0', 'b1'])
    b = fm.fastmnn(X, batch, d=10, merge_order=['b2', 'b0', 'b1'])

    assert np.array_equal(a['corrected'], b['corrected'])
    assert a['tree'] == [['b2', 'b0'], 'b1']
    assert a['batches'] == ['b0', 'b1', 'b2']          # per-batch values keep the input's order
    with pytest.raises(ValueError, match="names 'zz', which is not a batch"):
        fm.fastmnn(X, batch, d=10, merge_order=['b0', 'b1', 'zz'])
    with pytest.raises(ValueError, match='every batch exactly once'):
        fm.fastmnn(X, batch, d=10, merge_order=['b0', 'b1'])


def test_expression_run_refuses_a_batch_smaller_than_k():
    X, batch, _ = _expression()
    batch = batch.astype(object)
    batch[:5] = 'tiny'
    with pytest.raises(ValueError, match=r'fewer than k = 20 cells: tiny \(5\)'):
        fm.fastmnn(X, batch, d=10)


def test_max_lost_var_takes_each_batch_at_its_worst_merge():
    merges = [{'lost_var': {'a': 0.01, 'b': 0.2, 'c': 0.0}}, {'lost_var': {'a': 0.05, 'b': 0.1, 'c': float('nan')}}]
    assert fm.max_lost_var(merges) == {'a': 0.05, 'b': 0.2, 'c': 0.0}
