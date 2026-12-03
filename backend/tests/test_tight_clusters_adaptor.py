"""Tight clusters through the adaptor and the route: what lands in .obs / .uns,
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
    (see test_tight_clusters._points), with a scanpy kNN graph."""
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
    compute_fn, apply_fn = a.prepare_tight_clusters(**kw)
    return apply_fn(compute_fn())


def test_writes_labels_stability_and_a_record():
    a = _adaptor()
    out = _run(a)
    assert out['key_added'] == 'tight' and out['score_column'] == 'tight_stability'
    assert out['n_tight_clusters'] == 3
    col = a.adata.obs['tight']
    assert isinstance(col.dtype, pd.CategoricalDtype)
    assert list(col.cat.categories) == ['C1', 'C2', 'C3', 'unassigned']
    truth = a.adata.obs['truth'].astype(str).to_numpy()
    labels = col.astype(str).to_numpy()
    assert (labels[truth == 'between'] == 'unassigned').mean() > 0.9
    for blob in 'abc':
        got = set(labels[(truth == blob) & (labels != 'unassigned')])
        assert len(got) == 1
    score = a.adata.obs['tight_stability']
    assert score.dtype.kind == 'f' and score.between(0, 1).all()
    assert len(a.adata.uns['tight_colors']) == 4
    assert a.adata.uns['tight_colors'][-1] == '#808080'
    # no tight cluster is drawn in a grey that reads as unassigned
    assert not {'#7f7f7f', '#c7c7c7', '#808080'} & set(a.adata.uns['tight_colors'][:-1])
    rec = json.loads(a.adata.uns['skopia_tight_clusters']['tight'])
    assert rec['params']['threshold'] == 0.9 and rec['n_tight_clusters'] == 3
    assert [row['name'] for row in rec['clusters']] == ['C1', 'C2', 'C3']
    assert rec['clusters'][0]['nearest_name'] in ('C2', 'C3')
    json.dumps(out, allow_nan=False)
    assert out['fraction_assigned'] == pytest.approx((labels != 'unassigned').mean())
    assert a._action_history[-1]['action'] == 'tight_clusters'
    assert a._action_history[-1]['params']['key_added'] == 'tight'


def test_tight_cluster_results_lists_stored_runs():
    a = _adaptor()
    assert a.tight_cluster_results() == []
    _run(a)
    _run(a, key_added='strict', threshold=0.95)
    got = {r['key']: r for r in a.tight_cluster_results()}
    assert set(got) == {'tight', 'strict'}
    assert got['strict']['params']['threshold'] == 0.95


def test_a_cell_mask_leaves_the_other_cells_unassigned_and_unscored():
    a = _adaptor()
    active = list(range(2 * N_BLOB))  # blobs a and b only
    out = _run(a, active_cell_indices=active)
    assert out['n_cells'] == 2 * N_BLOB
    labels = a.adata.obs['tight'].astype(str).to_numpy()
    assert (labels[2 * N_BLOB:] == 'unassigned').all()
    assert a.adata.obs['tight_stability'].iloc[2 * N_BLOB:].isna().all()
    assert out['n_tight_clusters'] == 2


def test_a_named_subset_writes_its_own_columns_and_is_recorded():
    a = _adaptor()
    _run(a)
    before = a.adata.obs['tight'].copy()
    a.create_cell_subset('ab', list(range(2 * N_BLOB)))
    out = _run(a, cell_subset='ab')
    assert out['key_added'] == 'tight_ab' and out['score_column'] == 'tight_ab_stability'
    assert a.adata.obs['tight'].equals(before)
    assert (a.adata.obs['tight_ab'].astype(str).to_numpy()[2 * N_BLOB:] == 'unassigned').all()
    summary = next(s for s in a.list_cell_subsets() if s['name'] == 'ab')
    assert summary['derived']['tight'] == ['tight_ab']
    # even when the browser names the default graph outright
    out = _run(a, cell_subset='ab', graph_key='connectivities')
    assert out['key_added'] == 'tight_ab'


def test_deleting_the_subset_with_its_results_removes_the_tight_cluster_columns():
    a = _adaptor()
    a.create_cell_subset('ab', list(range(2 * N_BLOB)))
    _run(a, cell_subset='ab')
    a.delete_cell_subset('ab', drop_derived=True)
    assert 'tight_ab' not in a.adata.obs.columns
    assert 'tight_ab_stability' not in a.adata.obs.columns
    assert 'tight_ab' not in a.adata.uns.get('skopia_tight_clusters', {})
    assert 'tight_ab_colors' not in a.adata.uns


def test_a_named_graph_names_the_column_after_itself():
    a = _adaptor()
    a.adata.obsp['spatial_connectivities'] = a.adata.obsp['connectivities'].copy()
    out = _run(a, graph_key='spatial_connectivities')
    assert out['key_added'] == 'tight_spatial'
    assert 'tight' not in a.adata.obs.columns


def test_renaming_the_label_column_carries_the_record():
    a = _adaptor()
    a.create_cell_subset('ab', list(range(2 * N_BLOB)))
    _run(a, cell_subset='ab')
    a.rename_obs_column('tight_ab', 'ab_states')
    assert 'ab_states' in a.adata.uns['skopia_tight_clusters']
    assert 'tight_ab' not in a.adata.uns['skopia_tight_clusters']
    summary = next(s for s in a.list_cell_subsets() if s['name'] == 'ab')
    assert summary['derived']['tight'] == ['ab_states']
    a.delete_cell_subset('ab', drop_derived=True)
    assert 'ab_states' not in a.adata.obs.columns
    assert 'tight_ab_stability' not in a.adata.obs.columns


def test_no_tight_cluster_is_a_result_not_an_error_and_says_what_to_change():
    a = _adaptor()
    out = _run(a, threshold=1.0, min_size=5000)
    assert out['n_tight_clusters'] == 0 and out['n_assigned'] == 0
    assert list(a.adata.obs['tight'].cat.categories) == ['unassigned']
    assert 'top resolution' in out['note']
    assert 'note' not in _run(a)


def test_resolutions_past_the_structure_leave_nothing_stable():
    """Why the default range stops at 1.0: above it Leiden splits these two
    homogeneous groups at random, and no cell keeps its cluster."""
    a = _adaptor()
    two = list(range(2 * N_BLOB))
    assert _run(a, active_cell_indices=two)['n_tight_clusters'] == 2
    assert _run(a, active_cell_indices=two, resolution_max=1.5, key_added='wide')['n_tight_clusters'] == 0


def test_bad_input_is_refused_before_any_work():
    a = _adaptor()
    with pytest.raises(ValueError, match='resolution'):
        a.prepare_tight_clusters(resolution_min=2, resolution_max=1)
    with pytest.raises(ValueError, match='threshold'):
        a.prepare_tight_clusters(threshold=0)
    with pytest.raises(ValueError, match='not found'):
        a.prepare_tight_clusters(graph_key='nope_connectivities')
    with pytest.raises(ValueError, match='Column name'):
        a.prepare_tight_clusters(key_added='  ')
    del a.adata.obsp['connectivities']
    with pytest.raises(ValueError, match='[Nn]eighbors'):
        a.prepare_tight_clusters()


def test_cells_changing_under_a_running_job_is_reported():
    a = _adaptor()
    compute_fn, apply_fn = a.prepare_tight_clusters()
    result = compute_fn()
    a.adata = a.adata[:100].copy()
    with pytest.raises(ValueError, match='changed'):
        apply_fn(result)


def test_defaults_agree_between_adaptor_route_and_module():
    import inspect

    from skopia import tight_clusters as cc
    module = inspect.signature(cc.tight_clusters).parameters
    adaptor = inspect.signature(DataAdaptor.prepare_tight_clusters).parameters
    request = routes.TightClustersRequest()
    for name in ('resolution_min', 'resolution_max', 'n_partitions', 'threshold', 'min_size', 'seed'):
        assert adaptor[name].default == module[name].default == getattr(request, name), name
    assert adaptor['key_added'].default == request.key_added == 'tight'


def test_route_runs_as_a_task_and_reports_the_result():
    a = _adaptor()
    routes.set_adaptor(a, slot='primary')
    try:
        c = TestClient(app)
        res = c.post('/api/scanpy/tight_clusters', json={'threshold': 0.9})
        assert res.status_code == 202
        task_id = res.json()['task_id']
        for _ in range(200):
            status = c.get(f'/api/tasks/{task_id}').json()
            if status['status'] != 'running':
                break
            time.sleep(0.05)
        assert status['status'] == 'completed', status
        assert status['result']['n_tight_clusters'] == 3
        assert 'tight' in a.adata.obs.columns
        bad = c.post('/api/scanpy/tight_clusters', json={'threshold': 7})
        assert bad.status_code == 400
        listed = c.get('/api/scanpy/tight_clusters/results').json()['results']
        assert [r['key'] for r in listed] == ['tight']
    finally:
        routes.remove_adaptor('primary')


def _as_saved_before_the_rename(ad):
    """The tool was called Core clusters for a day (2026-12-02, never
    released): its runs sat under ``skopia_core_clusters`` with ``n_cores`` /
    ``cores`` fields, and a subset recorded them under the step ``core``."""
    def old_fields(record):
        record['n_cores'] = record.pop('n_tight_clusters')
        record['cores'] = record.pop('clusters')
        for point in record['curve']:
            point['n_cores'] = point.pop('n_tight_clusters')
        return record

    runs = ad.uns.pop('skopia_tight_clusters')
    ad.uns['skopia_core_clusters'] = {k: json.dumps(old_fields(json.loads(v))) for k, v in runs.items()}
    registry = {k: dict(v) for k, v in ad.uns['skopia_cell_subsets'].items()}
    for entry in registry.values():
        derived = dict(entry['derived'])
        derived['core'] = derived.pop('tight')
        entry['derived'] = derived
    ad.uns['skopia_cell_subsets'] = registry
    return ad


def test_a_file_from_before_the_rename_keeps_its_runs_and_its_subset_record():
    a = _adaptor()
    _run(a, key_added='core')          # the old default column name stays a column
    a.create_cell_subset('ab', list(range(2 * N_BLOB)))
    _run(a, cell_subset='ab', key_added='core_ab')
    want_runs = a.tight_cluster_results()
    want_derived = next(s for s in a.list_cell_subsets() if s['name'] == 'ab')['derived']
    assert want_derived['tight'] == ['core_ab']

    b = DataAdaptor("x.h5ad", adata=_as_saved_before_the_rename(a.adata.copy()))

    assert 'skopia_core_clusters' not in b.adata.uns
    assert b.tight_cluster_results() == want_runs
    got = next(s for s in b.list_cell_subsets() if s['name'] == 'ab')['derived']
    assert got == want_derived
    # and the cascade delete still finds the subset's run
    b.delete_cell_subset('ab', drop_derived=True)
    assert 'core_ab' not in b.adata.obs.columns and 'core' in b.adata.obs.columns


def test_a_run_made_after_the_rename_wins_over_a_legacy_record_of_the_same_column():
    a = _adaptor()
    _run(a)
    ad = a.adata.copy()
    ad.uns['skopia_core_clusters'] = {'tight': json.dumps({'key': 'tight', 'n_cores': 99, 'cores': [], 'curve': []}),
                                      'old': json.dumps({'key': 'old', 'n_cores': 1, 'cores': [], 'curve': []})}
    b = DataAdaptor("x.h5ad", adata=ad)
    store = b.adata.uns['skopia_tight_clusters']
    assert json.loads(store['tight'])['n_tight_clusters'] == a.tight_cluster_results()[0]['n_tight_clusters']
    assert json.loads(store['old'])['n_tight_clusters'] == 1
