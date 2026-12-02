"""Core clusters through the adaptor and the route: what lands in .obs / .uns,
how a cell mask or a named subset scopes it, and what crosses the API."""
from __future__ import annotations

import json
import time
import warnings

import anndata
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from fastapi.testclient import TestClient
from scipy.sparse import csr_matrix

from skopia.adaptor import DataAdaptor
from skopia.api import routes
from skopia.main import app

N_BLOB, N_BETWEEN = 250, 60


def _adata(seed: int = 0):
    """Three blobs and scattered cells between them in 20 dimensions
    (see test_core_clusters._points), with a scanpy kNN graph."""
    rng = np.random.default_rng(seed)
    d, sep = 20, 6.0
    corners = np.zeros((3, d))
    corners[0, 0] = corners[1, 1] = corners[2, 2] = sep
    blobs = [c + rng.normal(size=(N_BLOB, d)) for c in corners]
    bridges = []
    for i, j in ((0, 1), (1, 2), (0, 2)):
        t = rng.uniform(0.25, 0.75, size=(N_BETWEEN, 1))
        bridges.append(corners[i] * (1 - t) + corners[j] * t + rng.normal(size=(N_BETWEEN, d)))
    X = np.vstack(blobs + bridges).astype(np.float32)
    ad = anndata.AnnData(X=csr_matrix(np.abs(X)))
    ad.var_names = [f'g{i}' for i in range(d)]
    ad.obs_names = [f'c{i}' for i in range(X.shape[0])]
    ad.obs['truth'] = pd.Categorical(['a'] * N_BLOB + ['b'] * N_BLOB + ['c'] * N_BLOB + ['between'] * (3 * N_BETWEEN))
    ad.obsm['X_pca'] = X
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sc.pp.neighbors(ad, n_neighbors=15, use_rep='X_pca')
    return ad


def _adaptor():
    return DataAdaptor("x.h5ad", adata=_adata())


def _run(a, **kw):
    compute_fn, apply_fn = a.prepare_core_clusters(**kw)
    return apply_fn(compute_fn())


def test_writes_labels_stability_and_a_record():
    a = _adaptor()
    out = _run(a)
    assert out['key_added'] == 'core' and out['score_column'] == 'core_stability'
    assert out['n_cores'] == 3
    col = a.adata.obs['core']
    assert isinstance(col.dtype, pd.CategoricalDtype)
    assert list(col.cat.categories) == ['C1', 'C2', 'C3', 'unassigned']
    truth = a.adata.obs['truth'].astype(str).to_numpy()
    labels = col.astype(str).to_numpy()
    assert (labels[truth == 'between'] == 'unassigned').mean() > 0.9
    for blob in 'abc':
        got = set(labels[(truth == blob) & (labels != 'unassigned')])
        assert len(got) == 1
    score = a.adata.obs['core_stability']
    assert score.dtype.kind == 'f' and score.between(0, 1).all()
    assert len(a.adata.uns['core_colors']) == 4
    assert a.adata.uns['core_colors'][-1] == '#808080'
    # no core is drawn in a grey that reads as unassigned
    assert not {'#7f7f7f', '#c7c7c7', '#808080'} & set(a.adata.uns['core_colors'][:-1])
    rec = json.loads(a.adata.uns['skopia_core_clusters']['core'])
    assert rec['params']['threshold'] == 0.9 and rec['n_cores'] == 3
    assert [row['name'] for row in rec['cores']] == ['C1', 'C2', 'C3']
    assert rec['cores'][0]['nearest_name'] in ('C2', 'C3')
    json.dumps(out, allow_nan=False)
    assert out['fraction_assigned'] == pytest.approx((labels != 'unassigned').mean())
    assert a._action_history[-1]['action'] == 'core_clusters'
    assert a._action_history[-1]['params']['key_added'] == 'core'


def test_core_results_lists_stored_runs():
    a = _adaptor()
    assert a.core_cluster_results() == []
    _run(a)
    _run(a, key_added='strict', threshold=0.95)
    got = {r['key']: r for r in a.core_cluster_results()}
    assert set(got) == {'core', 'strict'}
    assert got['strict']['params']['threshold'] == 0.95


def test_a_cell_mask_leaves_the_other_cells_unassigned_and_unscored():
    a = _adaptor()
    active = list(range(2 * N_BLOB))  # blobs a and b only
    out = _run(a, active_cell_indices=active)
    assert out['n_cells'] == 2 * N_BLOB
    labels = a.adata.obs['core'].astype(str).to_numpy()
    assert (labels[2 * N_BLOB:] == 'unassigned').all()
    assert a.adata.obs['core_stability'].iloc[2 * N_BLOB:].isna().all()
    assert out['n_cores'] == 2


def test_a_named_subset_writes_its_own_columns_and_is_recorded():
    a = _adaptor()
    _run(a)
    before = a.adata.obs['core'].copy()
    a.create_cell_subset('ab', list(range(2 * N_BLOB)))
    out = _run(a, cell_subset='ab')
    assert out['key_added'] == 'core_ab' and out['score_column'] == 'core_ab_stability'
    assert a.adata.obs['core'].equals(before)
    assert (a.adata.obs['core_ab'].astype(str).to_numpy()[2 * N_BLOB:] == 'unassigned').all()
    summary = next(s for s in a.list_cell_subsets() if s['name'] == 'ab')
    assert summary['derived']['core'] == ['core_ab']
    # even when the browser names the default graph outright
    out = _run(a, cell_subset='ab', graph_key='connectivities')
    assert out['key_added'] == 'core_ab'


def test_deleting_the_subset_with_its_results_removes_the_core_columns():
    a = _adaptor()
    a.create_cell_subset('ab', list(range(2 * N_BLOB)))
    _run(a, cell_subset='ab')
    a.delete_cell_subset('ab', drop_derived=True)
    assert 'core_ab' not in a.adata.obs.columns
    assert 'core_ab_stability' not in a.adata.obs.columns
    assert 'core_ab' not in a.adata.uns.get('skopia_core_clusters', {})
    assert 'core_ab_colors' not in a.adata.uns


def test_a_named_graph_names_the_column_after_itself():
    a = _adaptor()
    a.adata.obsp['spatial_connectivities'] = a.adata.obsp['connectivities'].copy()
    out = _run(a, graph_key='spatial_connectivities')
    assert out['key_added'] == 'core_spatial'
    assert 'core' not in a.adata.obs.columns


def test_renaming_the_label_column_carries_the_record():
    a = _adaptor()
    a.create_cell_subset('ab', list(range(2 * N_BLOB)))
    _run(a, cell_subset='ab')
    a.rename_obs_column('core_ab', 'ab_states')
    assert 'ab_states' in a.adata.uns['skopia_core_clusters']
    assert 'core_ab' not in a.adata.uns['skopia_core_clusters']
    summary = next(s for s in a.list_cell_subsets() if s['name'] == 'ab')
    assert summary['derived']['core'] == ['ab_states']
    a.delete_cell_subset('ab', drop_derived=True)
    assert 'ab_states' not in a.adata.obs.columns
    assert 'core_ab_stability' not in a.adata.obs.columns


def test_no_core_is_a_result_not_an_error_and_says_what_to_change():
    a = _adaptor()
    out = _run(a, threshold=1.0, min_size=5000)
    assert out['n_cores'] == 0 and out['n_assigned'] == 0
    assert list(a.adata.obs['core'].cat.categories) == ['unassigned']
    assert 'top resolution' in out['note']
    assert 'note' not in _run(a)


def test_resolutions_past_the_structure_leave_nothing_stable():
    """Why the default range stops at 1.0: above it Leiden splits these two
    homogeneous groups at random, and no cell keeps its cluster."""
    a = _adaptor()
    two = list(range(2 * N_BLOB))
    assert _run(a, active_cell_indices=two)['n_cores'] == 2
    assert _run(a, active_cell_indices=two, resolution_max=1.5, key_added='wide')['n_cores'] == 0


def test_bad_input_is_refused_before_any_work():
    a = _adaptor()
    with pytest.raises(ValueError, match='resolution'):
        a.prepare_core_clusters(resolution_min=2, resolution_max=1)
    with pytest.raises(ValueError, match='threshold'):
        a.prepare_core_clusters(threshold=0)
    with pytest.raises(ValueError, match='not found'):
        a.prepare_core_clusters(graph_key='nope_connectivities')
    with pytest.raises(ValueError, match='Column name'):
        a.prepare_core_clusters(key_added='  ')
    del a.adata.obsp['connectivities']
    with pytest.raises(ValueError, match='[Nn]eighbors'):
        a.prepare_core_clusters()


def test_cells_changing_under_a_running_job_is_reported():
    a = _adaptor()
    compute_fn, apply_fn = a.prepare_core_clusters()
    result = compute_fn()
    a.adata = a.adata[:100].copy()
    with pytest.raises(ValueError, match='changed'):
        apply_fn(result)


def test_defaults_agree_between_adaptor_route_and_module():
    import inspect

    from skopia import core_clusters as cc
    module = inspect.signature(cc.core_clusters).parameters
    adaptor = inspect.signature(DataAdaptor.prepare_core_clusters).parameters
    request = routes.CoreClustersRequest()
    for name in ('resolution_min', 'resolution_max', 'n_partitions', 'threshold', 'min_size', 'seed'):
        assert adaptor[name].default == module[name].default == getattr(request, name), name
    assert adaptor['key_added'].default == request.key_added == 'core'


def test_route_runs_as_a_task_and_reports_the_result():
    a = _adaptor()
    routes.set_adaptor(a, slot='primary')
    try:
        c = TestClient(app)
        res = c.post('/api/scanpy/core_clusters', json={'threshold': 0.9})
        assert res.status_code == 202
        task_id = res.json()['task_id']
        for _ in range(200):
            status = c.get(f'/api/tasks/{task_id}').json()
            if status['status'] != 'running':
                break
            time.sleep(0.05)
        assert status['status'] == 'completed', status
        assert status['result']['n_cores'] == 3
        assert 'core' in a.adata.obs.columns
        bad = c.post('/api/scanpy/core_clusters', json={'threshold': 7})
        assert bad.status_code == 400
        listed = c.get('/api/scanpy/core_clusters/results').json()['results']
        assert [r['key'] for r in listed] == ['core']
    finally:
        routes.remove_adaptor('primary')
