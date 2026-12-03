"""Tight clusters (pure module): cells an ensemble of Leiden partitions keeps
with their cluster, grouped; the cells partitions disagree about stay out."""
from __future__ import annotations

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from sklearn.neighbors import kneighbors_graph

from skopia import tight_clusters as cc


def _points(seed: int = 0, d: int = 20, n_blob: int = 250, n_between: int = 60, sep: float = 6.0):
    """Three blobs and a thin scatter of cells between each pair of them (the
    'transitional' cells), in 20 dimensions with unit noise in every one.

    The dimension matters: a 2-D kNN graph is lattice-like, Leiden shatters a
    2-D blob at any resolution, and a 1-D chain of bridge cells is then the
    most stable thing in the graph. A PCA space is nothing like that.
    """
    rng = np.random.default_rng(seed)
    corners = np.zeros((3, d))
    corners[0, 0] = corners[1, 1] = corners[2, 2] = sep
    blobs = [c + rng.normal(size=(n_blob, d)) for c in corners]
    bridges = []
    for i, j in ((0, 1), (1, 2), (0, 2)):
        t = rng.uniform(0.25, 0.75, size=(n_between, 1))
        bridges.append(corners[i] * (1 - t) + corners[j] * t + rng.normal(size=(n_between, d)))
    X = np.vstack(blobs + bridges)
    truth = np.array([0] * n_blob + [1] * n_blob + [2] * n_blob + [-1] * (3 * n_between))
    return X, truth


def _graph(X: np.ndarray, k: int = 15) -> csr_matrix:
    g = kneighbors_graph(X, k, mode='connectivity', include_self=False)
    return csr_matrix(g.maximum(g.T), dtype=np.float32)


def _run(**kw):
    X, truth = _points()
    return cc.tight_clusters(_graph(X), **kw), truth


def test_blobs_become_cores_and_bridge_cells_stay_out():
    out, truth = _run()
    labels = out['labels']
    assert out['n_tight_clusters'] == 3
    blob = truth >= 0
    # each blob lands in one tight cluster, and no tight cluster holds two blobs
    for b in range(3):
        got = labels[(truth == b) & (labels >= 0)]
        assert len(got) > 150
        assert len(set(got.tolist())) == 1
    assert len({int(labels[(truth == b) & (labels >= 0)][0]) for b in range(3)}) == 3
    # the scattered cells are mostly left unassigned, the blob cells mostly kept
    assert (labels[~blob] < 0).mean() > 0.8
    assert (labels[blob] >= 0).mean() > 0.8


def test_score_is_a_probability_and_lower_between_the_blobs():
    out, truth = _run()
    score = out['score']
    assert np.all((score >= 0) & (score <= 1))
    assert score[truth >= 0].mean() > score[truth < 0].mean() + 0.1


def test_cores_are_numbered_by_size_and_the_table_matches_the_labels():
    out, _ = _run()
    labels = out['labels']
    sizes = [int((labels == k).sum()) for k in range(out['n_tight_clusters'])]
    assert sizes == sorted(sizes, reverse=True)
    assert [row['n_cells'] for row in out['clusters']] == sizes
    for row in out['clusters']:
        assert 0 < row['mean_stability'] <= 1
        assert 0 <= row['nearest_agreement'] <= 1
        assert row['nearest'] != row['cluster']


def test_same_seed_same_answer():
    a, _ = _run(seed=3)
    b, _ = _run(seed=3)
    assert np.array_equal(a['labels'], b['labels'])
    assert np.allclose(a['score'], b['score'])


def test_a_stricter_threshold_keeps_fewer_cells():
    loose, _ = _run(threshold=0.6)
    strict, _ = _run(threshold=0.97)
    assert (strict['labels'] >= 0).sum() < (loose['labels'] >= 0).sum()


def test_curve_reports_cores_and_fraction_per_threshold_and_matches_the_run():
    out, _ = _run(threshold=0.9)
    curve = out['curve']
    assert [row['threshold'] for row in curve] == list(cc.CURVE_THRESHOLDS)
    fractions = [row['fraction'] for row in curve]
    assert fractions == sorted(fractions, reverse=True)
    at = next(row for row in curve if row['threshold'] == 0.9)
    assert at['n_tight_clusters'] == out['n_tight_clusters']
    assert at['fraction'] == pytest.approx(float((out['labels'] >= 0).mean()))


def test_min_size_drops_small_tight_clusters():
    X, _ = _points()
    rng = np.random.default_rng(1)
    far = np.zeros(X.shape[1])
    far[3] = 30.0
    X = np.vstack([X, far + rng.normal(size=(15, X.shape[1]))])
    g = _graph(X)
    keep = cc.tight_clusters(g, min_size=10)
    drop = cc.tight_clusters(g, min_size=30)
    assert keep['n_tight_clusters'] == 4
    assert drop['n_tight_clusters'] == 3
    assert (drop['labels'][-15:] < 0).all()


def test_cells_without_edges_have_no_score_and_no_tight_cluster():
    X, _ = _points()
    g = _graph(X).tolil()
    g[5, :] = 0
    g[:, 5] = 0
    out = cc.tight_clusters(csr_matrix(g))
    assert np.isnan(out['score'][5])
    assert out['labels'][5] == -1
    assert out['n_cells'] == X.shape[0] - 1


def test_an_asymmetric_graph_is_read_as_undirected():
    X, _ = _points()
    directed = csr_matrix(kneighbors_graph(X, 15, mode='connectivity', include_self=False), dtype=np.float32)
    out = cc.tight_clusters(directed)
    assert out['n_tight_clusters'] == 3


def test_progress_is_reported_per_partition():
    X, _ = _points()
    seen = []
    cc.tight_clusters(_graph(X), n_partitions=4, report=lambda f, m: seen.append((f, m)))
    assert len(seen) >= 4
    assert all(0 <= f <= 1 for f, _ in seen)
    assert [f for f, _ in seen] == sorted(f for f, _ in seen)


@pytest.mark.parametrize('kw, message', [
    ({'resolution_min': 2.0, 'resolution_max': 1.0}, 'resolution'),
    ({'resolution_min': 0.0}, 'resolution'),
    ({'n_partitions': 1}, 'n_partitions'),
    ({'threshold': 0.0}, 'threshold'),
    ({'threshold': 1.5}, 'threshold'),
    ({'min_size': 0}, 'min_size'),
])
def test_bad_parameters_are_refused(kw, message):
    X, _ = _points()
    with pytest.raises(ValueError, match=message):
        cc.tight_clusters(_graph(X), **kw)


def test_a_graph_with_no_edges_is_refused():
    with pytest.raises(ValueError, match='no edges'):
        cc.tight_clusters(csr_matrix((20, 20), dtype=np.float32))
