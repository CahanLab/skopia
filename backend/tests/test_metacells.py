"""Metacells (pure module): partition cells on a kNN graph or by labels,
then aggregate their profiles."""
from __future__ import annotations

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from sklearn.neighbors import kneighbors_graph

from skopia import metacells as mc


def _points(n_per: int = 200, groups: int = 3, d: int = 15, seed: int = 0):
    rng = np.random.default_rng(seed)
    centers = np.zeros((groups, d))
    for g in range(groups):
        centers[g, g] = 8.0
    X = np.vstack([c + rng.normal(size=(n_per, d)) for c in centers])
    return X, np.repeat(np.arange(groups), n_per)


def _graph(X: np.ndarray, k: int = 15) -> csr_matrix:
    g = kneighbors_graph(X, k, mode='connectivity', include_self=False)
    return csr_matrix(g.maximum(g.T), dtype=np.float32)


# ---------- suggestion ----------

def test_gamma_follows_depth_within_the_published_range():
    # 160,000 counts per metacell (Metacell-2's target), kept inside 10-50 (SuperCell's range)
    assert mc.suggest_gamma(50_000, 8_000)['gamma'] == 20
    assert mc.suggest_gamma(50_000, 500)['gamma'] == 50
    assert mc.suggest_gamma(50_000, 40_000)['gamma'] == 10
    assert mc.suggest_gamma(50_000, 8_000)['basis'] == 'depth'


def test_gamma_without_counts_is_the_supercell_default():
    out = mc.suggest_gamma(50_000, None)
    assert out['gamma'] == mc.DEFAULT_GAMMA == 20 and out['basis'] == 'default'


def test_gamma_is_capped_so_a_small_dataset_keeps_enough_metacells():
    out = mc.suggest_gamma(700, 2_000)
    assert out['gamma'] == 700 // mc.MIN_METACELLS and out['capped_by_size'] is True
    assert mc.suggest_gamma(60, 2_000)['gamma'] == 2


# ---------- partition on a graph ----------

def test_graph_partition_makes_about_n_over_gamma_groups_that_do_not_mix_blobs():
    X, truth = _points()
    labels = mc.partition_graph(_graph(X), gamma=20)
    n = int(labels.max()) + 1
    assert labels.shape == (600,) and labels.min() == 0
    assert set(labels.tolist()) == set(range(n))
    assert 24 <= n <= 36
    for m in range(n):
        assert len(set(truth[labels == m].tolist())) == 1


def test_graph_partition_is_deterministic():
    X, _ = _points()
    g = _graph(X)
    assert np.array_equal(mc.partition_graph(g, gamma=20), mc.partition_graph(g, gamma=20))


def test_within_keeps_metacells_inside_their_label():
    X, _ = _points(groups=1, n_per=400)
    sample = np.arange(400) % 2  # two samples spread through one blob
    free = mc.partition_graph(_graph(X), gamma=20)
    mixed = sum(len(set(sample[free == m].tolist())) > 1 for m in range(int(free.max()) + 1))
    assert mixed > 0
    kept = mc.partition_graph(_graph(X), gamma=20, within=sample)
    for m in range(int(kept.max()) + 1):
        assert len(set(sample[kept == m].tolist())) == 1


def test_cells_without_edges_become_their_own_metacell():
    X, _ = _points()
    g = _graph(X).tolil()
    g[7, :] = 0
    g[:, 7] = 0
    labels = mc.partition_graph(csr_matrix(g), gamma=20)
    assert (labels == labels[7]).sum() == 1


def test_large_components_are_split_into_blocks_first():
    X, truth = _points(n_per=300)
    seen = []
    labels = mc.partition_graph(_graph(X), gamma=20, max_block=250, report=lambda f, m: seen.append(m))
    n = int(labels.max()) + 1
    assert 35 <= n <= 60
    for m in range(n):
        assert len(set(truth[labels == m].tolist())) == 1
    assert any('block' in m for m in seen)


def test_gamma_one_or_less_is_refused():
    X, _ = _points()
    with pytest.raises(ValueError, match='gamma'):
        mc.partition_graph(_graph(X), gamma=1)


# ---------- partition by labels ----------

def test_label_partition_is_one_group_per_observed_combination():
    a = np.array(['s1', 's1', 's2', 's2', 's2', 's1'])
    b = np.array(['T', 'B', 'T', 'T', 'B', 'T'])
    labels, combos = mc.partition_labels([a, b])
    assert combos == [('s1', 'B'), ('s1', 'T'), ('s2', 'B'), ('s2', 'T')]
    assert labels.tolist() == [1, 0, 3, 3, 2, 1]


def test_label_partition_follows_a_given_category_order():
    a = np.array(['late', 'early', 'late'])
    labels, combos = mc.partition_labels([a], orders=[['early', 'late']])
    assert combos == [('early',), ('late',)] and labels.tolist() == [1, 0, 1]


# ---------- aggregation ----------

def test_sum_and_mean_aggregate_rows_by_group():
    X = csr_matrix(np.array([[1, 0, 2], [3, 0, 0], [0, 5, 1], [1, 1, 1]], dtype=np.float32))
    labels = np.array([0, 0, 1, 1])
    s = mc.aggregate(X, labels, how='sum')
    assert s.shape == (2, 3)
    assert np.array_equal(np.asarray(s.todense()), [[4, 0, 2], [1, 6, 2]])
    m = mc.aggregate(X, labels, how='mean')
    assert np.allclose(np.asarray(m.todense()), [[2, 0, 1], [0.5, 3, 1]])
    with pytest.raises(ValueError, match='how'):
        mc.aggregate(X, labels, how='median')


def test_aggregate_accepts_a_dense_matrix():
    X = np.array([[1.0, 2.0], [3.0, 4.0]])
    assert np.allclose(np.asarray(mc.aggregate(X, np.array([0, 0]), how='mean').todense()), [[2, 3]])


def test_majority_label_and_purity():
    codes = np.array([0, 0, 1, 1, 1, -1])
    labels = np.array([0, 0, 0, 1, 1, 1])
    top, purity = mc.majority(codes, labels, n_categories=2)
    assert top.tolist() == [0, 1]
    assert np.allclose(purity, [2 / 3, 1.0])   # missing values are not counted


def test_group_means_ignore_nan():
    vals = np.array([[1.0, np.nan], [3.0, 4.0], [np.nan, np.nan]])
    out = mc.group_means(vals, np.array([0, 0, 1]))
    assert np.allclose(out[0], [2.0, 4.0])
    assert np.isnan(out[1]).all()


def test_size_summary():
    out = mc.size_summary(np.array([0, 0, 0, 1, 2, 2]))
    assert out['n_metacells'] == 3 and out['n_singletons'] == 1
    assert out['min'] == 1 and out['max'] == 3 and out['median'] == 2


# ---------- balanced groups ----------

def _uneven():
    """Group 0: 50 cells, group 1: 8, group 2: 20, interleaved."""
    rng = np.random.default_rng(0)
    return rng.permutation(np.repeat([0, 1, 2], [50, 8, 20]))


def test_plan_without_options_keeps_every_cell():
    plan = mc.balance_plan([50, 8, 20])
    assert plan['keep'].tolist() == [True, True, True]
    assert plan['cells_per_group'] is None
    assert (plan['n_groups'], plan['n_kept'], plan['n_cells'], plan['n_cells_used']) == (3, 3, 78, 78)


def test_plan_min_cells_leaves_small_groups_out():
    plan = mc.balance_plan([50, 8, 20], min_cells=10)
    assert plan['keep'].tolist() == [True, False, True]
    assert plan['cells_per_group'] is None and plan['n_cells_used'] == 70


def test_plan_min_is_the_smallest_group_that_passes_the_floor():
    assert mc.balance_plan([50, 8, 20], cells_per_group='min')['cells_per_group'] == 8
    plan = mc.balance_plan([50, 8, 20], min_cells=10, cells_per_group='min')
    assert plan['cells_per_group'] == 20 and plan['n_kept'] == 2 and plan['n_cells_used'] == 40


def test_plan_a_given_number_leaves_out_groups_that_cannot_supply_it():
    # equal groups is the contract, so a group under n cannot stay
    plan = mc.balance_plan([50, 8, 20], cells_per_group=15)
    assert plan['keep'].tolist() == [True, False, True]
    assert plan['cells_per_group'] == 15 and plan['n_cells_used'] == 30


def test_plan_refuses_what_leaves_nothing_or_makes_no_sense():
    with pytest.raises(ValueError, match='largest'):
        mc.balance_plan([50, 8, 20], cells_per_group=51)
    with pytest.raises(ValueError, match='largest'):
        mc.balance_plan([50, 8, 20], min_cells=60)
    with pytest.raises(ValueError, match='min_cells'):
        mc.balance_plan([50, 8, 20], min_cells=0)
    with pytest.raises(ValueError, match='cells_per_group'):
        mc.balance_plan([50, 8, 20], cells_per_group=0)
    with pytest.raises(ValueError, match='cells_per_group'):
        mc.balance_plan([50, 8, 20], cells_per_group='median')


def test_balance_samples_each_kept_group_to_the_same_size():
    labels = _uneven()
    out, kept, plan = mc.balance_groups(labels, min_cells=10, cells_per_group='min', seed=3)
    assert kept.tolist() == [0, 2] and plan['cells_per_group'] == 20
    # kept groups are renumbered in their original order; everything else is -1
    assert np.bincount(out[out >= 0]).tolist() == [20, 20]
    assert set(labels[out == 0]) == {0} and set(labels[out == 1]) == {2}
    assert (out[labels == 1] == -1).all()
    assert (out[labels == 2] == 1).all()          # a group already at n keeps every cell


def test_balance_is_reproducible_and_the_seed_matters():
    labels = _uneven()
    a, _, _ = mc.balance_groups(labels, cells_per_group=8, seed=1)
    b, _, _ = mc.balance_groups(labels, cells_per_group=8, seed=1)
    c, _, _ = mc.balance_groups(labels, cells_per_group=8, seed=2)
    assert (a == b).all() and (a != c).any()


def test_balance_draws_uniformly_within_a_group():
    labels = np.zeros(40, dtype=np.int64)
    picks = np.zeros(40)
    for seed in range(400):
        out, _, _ = mc.balance_groups(labels, cells_per_group=10, seed=seed)
        picks += out == 0
    assert picks.sum() == 4000
    assert picks.min() > 60 and picks.max() < 140     # each cell expected 100 times


def test_balance_without_options_returns_the_labels():
    labels = _uneven()
    out, kept, _ = mc.balance_groups(labels)
    assert (out == labels).all() and kept.tolist() == [0, 1, 2]


# ---------- depth matching ----------

def _pseudobulks():
    rng = np.random.default_rng(0)
    lam = rng.gamma(2.0, 1.0, size=(3, 300))
    return csr_matrix(rng.poisson(lam * np.array([[40.0], [10.0], [100.0]])).astype(np.float32))


def test_thinning_brings_every_profile_to_the_smallest_total():
    X = _pseudobulks()
    totals = np.asarray(X.sum(axis=1)).ravel()
    out, target = mc.thin_counts(X, seed=0)
    assert target == totals.min()
    assert np.asarray(out.sum(axis=1)).ravel().tolist() == [target] * 3
    assert (out.toarray() <= X.toarray()).all()                 # counts are only removed
    assert (out.toarray() == np.round(out.toarray())).all()
    assert (out[1].toarray() == X[1].toarray()).all()           # the shallowest is untouched


def test_thinning_keeps_the_composition_in_expectation():
    # every count is equally likely to stay, so the mean over draws is the
    # original profile rescaled; one draw differs by sampling noise only
    X = _pseudobulks()
    before = X[2].toarray().ravel() / X[2].sum()
    draws = []
    for seed in range(200):
        out, target = mc.thin_counts(X, seed=seed)
        draws.append(out[2].toarray().ravel() / target)
    assert np.abs(np.mean(draws, axis=0) - before).max() < 5e-4
    assert np.corrcoef(before, np.mean(draws, axis=0))[0, 1] > 0.999


def test_thinning_to_a_given_total_leaves_shallower_profiles_alone():
    X = _pseudobulks()
    totals = np.asarray(X.sum(axis=1)).ravel()
    target = float(np.sort(totals)[1])
    out, used = mc.thin_counts(X, target=target, seed=0)
    assert used == target
    assert np.asarray(out.sum(axis=1)).ravel().tolist() == [min(t, target) for t in totals]


def test_thinning_is_reproducible():
    X = _pseudobulks()
    a, _ = mc.thin_counts(X, seed=5)
    b, _ = mc.thin_counts(X, seed=5)
    c, _ = mc.thin_counts(X, seed=6)
    assert (a != b).nnz == 0 and (a != c).nnz > 0


def test_thinning_refuses_values_that_are_not_counts():
    with pytest.raises(ValueError, match='whole numbers'):
        mc.thin_counts(csr_matrix(np.array([[0.5, 2.0], [1.0, 1.0]])))


def test_thinning_a_profile_too_deep_for_numpy_is_still_exact():
    # numpy's multivariate hypergeometric refuses a total of 1e9 or more;
    # an atlas-size pseudobulk can hold that many counts
    rng = np.random.default_rng(0)
    deep = rng.poisson(rng.gamma(2.0, 1.0, size=400) * 2_000_000).astype(np.float64)
    shallow = rng.poisson(rng.gamma(2.0, 1.0, size=400) * 2_000).astype(np.float64)
    X = csr_matrix(np.vstack([deep, shallow]))
    assert deep.sum() > 1.5e9
    out, target = mc.thin_counts(X, seed=0)
    assert target == shallow.sum()
    got = out[0].toarray().ravel()
    assert got.sum() == target and (got <= deep).all()
    assert np.corrcoef(got, deep)[0, 1] > 0.999


def test_thinning_refuses_a_target_numpy_cannot_draw():
    X = csr_matrix(np.array([[4e8] * 4, [3e8] * 4]))
    with pytest.raises(ValueError, match='900,000,000'):
        mc.thin_counts(X)
