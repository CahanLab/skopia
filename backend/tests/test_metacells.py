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
