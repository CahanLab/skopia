"""Metacells through the adaptor and the route: the new dataset's contents,
what is written back to the source, and what crosses the API."""
from __future__ import annotations

import inspect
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

from skopia import metacells as mc
from skopia.adaptor import DataAdaptor
from skopia.api import routes
from skopia.main import app

N_PER, GROUPS, GENES = 200, 3, 40


def _adata(seed: int = 0, counts_layer: bool = True):
    """Three cell types of 200 cells from two samples: Poisson counts whose
    rates differ by type, a counts layer, log-normalized X, PCA and a kNN graph."""
    rng = np.random.default_rng(seed)
    rates = rng.gamma(2.0, 1.0, size=(GROUPS, GENES)) + 0.2
    truth = np.repeat(np.arange(GROUPS), N_PER)
    counts = rng.poisson(rates[truth] * 3).astype(np.float32)
    ad = anndata.AnnData(X=csr_matrix(counts))
    ad.var_names = [f'g{i}' for i in range(GENES)]
    ad.obs_names = [f'c{i}' for i in range(len(truth))]
    ad.obs['celltype'] = pd.Categorical([f't{k}' for k in truth], categories=['t0', 't1', 't2'])
    ad.obs['sample'] = pd.Categorical(np.where(np.arange(len(truth)) % 2 == 0, 's1', 's2'))
    ad.obs['depth'] = np.asarray(counts.sum(axis=1)).ravel()
    ad.obs['flag'] = truth == 0
    ad.uns['celltype_colors'] = ['#ff0000', '#00ff00', '#0000ff']
    if counts_layer:
        ad.layers['counts'] = ad.X.copy()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sc.pp.normalize_total(ad, target_sum=1e4)
        sc.pp.log1p(ad)
        sc.pp.pca(ad, n_comps=10)
        sc.pp.neighbors(ad, n_neighbors=15)
    ad.obsm['X_umap'] = ad.obsm['X_pca'][:, :2].copy()
    return ad


def _adaptor(**kw):
    return DataAdaptor("cells.h5ad", adata=_adata(**kw))


def _run(a, **kw):
    compute_fn, finish = a.prepare_metacells(**kw)
    return finish(compute_fn())


# ---------- defaults ----------

def test_defaults_suggest_gamma_from_depth_and_name_the_counts_source():
    a = _adaptor()
    d = a.metacell_defaults()
    assert d['n_cells'] == 600 and d['counts_source'] == 'counts'
    expect = mc.suggest_gamma(600, float(np.median(a.adata.obs['depth'])))
    assert d['suggested']['gamma'] == expect['gamma'] == 12
    assert d['suggested']['capped_by_size'] is True
    assert d['has_graph'] is True and d['aggregation'] == 'sum'
    json.dumps(d, allow_nan=False)


def test_defaults_without_counts_fall_back_to_mean():
    a = _adaptor(counts_layer=False)
    d = a.metacell_defaults()
    assert d['counts_source'] is None and d['aggregation'] == 'mean'
    assert d['suggested']['basis'] == 'default'


# ---------- by similarity ----------

def test_similarity_builds_a_dataset_of_summed_counts():
    a = _adaptor()
    summary, m = _run(a, gamma=20)
    n = summary['n_metacells']
    assert 24 <= n <= 36 and m.n_obs == n and m.n_vars == GENES
    assert list(m.var_names) == list(a.adata.var_names)
    assert summary['aggregation'] == 'sum' and summary['source_matrix'] == 'counts'
    # sums of the member cells' raw counts, in X and in the counts layer
    ids = a.adata.obs['metacell'].to_numpy()
    raw = a.adata.layers['counts']
    for j in (0, n - 1):
        expect = np.asarray(raw[ids == j].sum(axis=0)).ravel()
        assert np.allclose(np.asarray(m.X[j].todense()).ravel(), expect)
        assert np.allclose(np.asarray(m.layers['counts'][j].todense()).ravel(), expect)
    assert m.X.sum() == pytest.approx(raw.sum())
    assert list(m.obs_names[:2]) == ['mc_0', 'mc_1']
    assert m.obs['metacell_id'].tolist() == list(range(n))
    assert m.obs['n_cells'].sum() == 600
    assert summary['sizes']['median'] == float(np.median(m.obs['n_cells']))


def test_similarity_carries_labels_purity_numbers_and_embeddings():
    a = _adaptor()
    summary, m = _run(a, gamma=20, purity_columns=['celltype'])
    ids = a.adata.obs['metacell'].to_numpy().astype(int)
    ct = m.obs['celltype']
    assert isinstance(ct.dtype, pd.CategoricalDtype) and list(ct.cat.categories) == ['t0', 't1', 't2']
    assert m.uns['celltype_colors'] == ['#ff0000', '#00ff00', '#0000ff']
    for j in range(m.n_obs):
        members = a.adata.obs['celltype'].to_numpy()[ids == j]
        top = pd.Series(members).value_counts()
        assert ct.iloc[j] == top.index[0]
        assert m.obs['celltype_purity'].iloc[j] == pytest.approx(top.iloc[0] / len(members))
    assert summary['purity']['celltype'] == pytest.approx(float(m.obs['celltype_purity'].mean()))
    assert summary['purity']['celltype'] > 0.95
    assert 'sample_purity' not in m.obs.columns
    # numeric columns are per-cell means; booleans become the share of True
    assert m.obs['depth'].iloc[0] == pytest.approx(a.adata.obs['depth'].to_numpy()[ids == 0].mean())
    assert m.obs['flag'].iloc[0] == pytest.approx(a.adata.obs['flag'].to_numpy()[ids == 0].mean())
    for key in ('X_pca', 'X_umap'):
        assert m.obsm[key].shape == (m.n_obs, a.adata.obsm[key].shape[1])
        assert np.allclose(m.obsm[key][0], a.adata.obsm[key][ids == 0].mean(axis=0), atol=1e-5)
    rec = m.uns['skopia_metacells']
    assert rec['source'] == 'cells.h5ad' and rec['mode'] == 'similarity' and rec['gamma'] == 20
    assert 'neighbors' not in m.uns and len(m.obsp) == 0


def test_the_source_gets_the_membership_and_a_history_step():
    a = _adaptor()
    summary, m = _run(a, gamma=20)
    col = a.adata.obs['metacell']
    assert col.dtype.kind == 'f' and col.notna().all()
    assert set(col.astype(int)) == set(range(m.n_obs))
    assert summary['key_added'] == 'metacell'
    step = a._action_history[-1]
    assert step['action'] == 'metacells' and step['params']['gamma'] == 20
    assert step['result']['n_metacells'] == m.n_obs


def test_gamma_defaults_to_the_suggestion():
    a = _adaptor()
    summary, _ = _run(a)
    assert summary['gamma'] == a.metacell_defaults()['suggested']['gamma']
    assert summary['gamma_source'] == 'suggested'


def test_within_keeps_metacells_inside_a_sample():
    a = _adaptor()
    summary, m = _run(a, gamma=20, within=['sample'])
    ids = a.adata.obs['metacell'].to_numpy().astype(int)
    sample = a.adata.obs['sample'].astype(str).to_numpy()
    for j in range(m.n_obs):
        assert len(set(sample[ids == j])) == 1
    assert (m.obs['sample_purity'] == 1.0).all()
    assert summary['within'] == ['sample']


def test_a_cell_mask_builds_metacells_from_those_cells_only():
    a = _adaptor()
    active = list(range(N_PER))  # type t0 only
    summary, m = _run(a, gamma=20, active_cell_indices=active)
    assert summary['n_cells'] == N_PER and m.obs['n_cells'].sum() == N_PER
    assert (m.obs['celltype'] == 't0').all()
    col = a.adata.obs['metacell']
    assert col.iloc[:N_PER].notna().all() and col.iloc[N_PER:].isna().all()


def test_mean_aggregates_the_current_matrix():
    a = _adaptor()
    summary, m = _run(a, gamma=20, aggregation='mean')
    ids = a.adata.obs['metacell'].to_numpy().astype(int)
    expect = np.asarray(a.adata.X[ids == 0].mean(axis=0)).ravel()
    assert np.allclose(np.asarray(m.X[0].todense()).ravel(), expect, atol=1e-5)
    assert 'counts' not in m.layers
    assert summary['aggregation'] == 'mean' and summary['source_matrix'] == 'X'


def test_sum_refuses_a_matrix_that_is_not_counts():
    a = _adaptor(counts_layer=False)
    with pytest.raises(ValueError, match='raw counts'):
        a.prepare_metacells(gamma=20, aggregation='sum')
    # auto falls back to the mean rather than failing
    summary, _ = _run(a, gamma=20)
    assert summary['aggregation'] == 'mean'


# ---------- by annotation ----------

def test_annotation_mode_is_one_metacell_per_combination():
    a = _adaptor()
    summary, m = _run(a, mode='annotation', group_by=['celltype', 'sample'])
    assert m.n_obs == 6 and summary['n_metacells'] == 6
    assert list(zip(m.obs['celltype'], m.obs['sample'])) == [
        ('t0', 's1'), ('t0', 's2'), ('t1', 's1'), ('t1', 's2'), ('t2', 's1'), ('t2', 's2')]
    assert list(m.obs_names) == ['t0 | s1', 't0 | s2', 't1 | s1', 't1 | s2', 't2 | s1', 't2 | s2']
    assert (m.obs['n_cells'] == 100).all()
    assert (m.obs['celltype_purity'] == 1.0).all()
    sel = ((a.adata.obs['celltype'] == 't1') & (a.adata.obs['sample'] == 's2')).to_numpy()
    assert np.allclose(np.asarray(m.X[3].todense()).ravel(), np.asarray(a.adata.layers['counts'][sel].sum(axis=0)).ravel())
    assert summary['gamma'] is None and summary['group_by'] == ['celltype', 'sample']


def test_annotation_mode_needs_no_graph():
    a = _adaptor()
    del a.adata.obsp['connectivities']
    _, m = _run(a, mode='annotation', group_by=['celltype'])
    assert m.n_obs == 3
    with pytest.raises(ValueError, match='[Nn]eighbors'):
        a.prepare_metacells()


# ---------- validation ----------

def test_bad_input_is_refused_before_any_work():
    a = _adaptor()
    with pytest.raises(ValueError, match='mode'):
        a.prepare_metacells(mode='magic')
    with pytest.raises(ValueError, match='group_by'):
        a.prepare_metacells(mode='annotation')
    with pytest.raises(ValueError, match="'nope'"):
        a.prepare_metacells(mode='annotation', group_by=['nope'])
    with pytest.raises(ValueError, match='not a label column'):
        a.prepare_metacells(mode='annotation', group_by=['depth'])
    with pytest.raises(ValueError, match='gamma'):
        a.prepare_metacells(gamma=1)
    with pytest.raises(ValueError, match='aggregation'):
        a.prepare_metacells(aggregation='median')
    with pytest.raises(ValueError, match='layer'):
        a.prepare_metacells(layer='nope')
    with pytest.raises(ValueError, match='not found'):
        a.prepare_metacells(graph_key='nope_connectivities')


def test_cells_changing_under_a_running_job_is_reported():
    a = _adaptor()
    compute_fn, finish = a.prepare_metacells(gamma=20)
    result = compute_fn()
    a.adata = a.adata[:100].copy()
    with pytest.raises(ValueError, match='changed'):
        finish(result)


def test_the_metacell_dataset_is_an_ordinary_dataset(tmp_path):
    """Normalize → log1p → PCA → neighbors → Leiden run on it, and it survives an h5ad round trip."""
    a = _adaptor()
    _, m = _run(a, gamma=10, purity_columns=['celltype'])
    b = DataAdaptor("cells_metacells.h5ad", adata=m)
    b.run_normalize_total()
    b.run_log1p()
    b.run_pca(n_comps=5)
    b.run_neighbors(n_neighbors=5)
    out = b.run_leiden(resolution=0.5)
    assert out['n_clusters'] >= 2
    path = tmp_path / 'm.h5ad'
    m.write_h5ad(path)
    back = anndata.read_h5ad(path)
    assert back.n_obs == m.n_obs and back.uns['skopia_metacells']['mode'] == 'similarity'


def test_defaults_agree_between_adaptor_and_route():
    adaptor = inspect.signature(DataAdaptor.prepare_metacells).parameters
    request = routes.MetacellsRequest(slot='x')
    for name in ('mode', 'gamma', 'group_by', 'within', 'purity_columns', 'graph_key', 'aggregation', 'layer',
                 'key_added', 'seed'):
        assert adaptor[name].default == getattr(request, name), name


# ---------- routes ----------

def test_route_loads_the_metacells_into_the_named_slot():
    a = _adaptor()
    routes.set_adaptor(a, slot='primary')
    try:
        c = TestClient(app)
        d = c.post('/api/metacells/defaults', json={}).json()
        assert c.post('/api/metacells/defaults', json={'active_cell_indices': list(range(100))}).json()['n_cells'] == 100
        assert d['suggested']['gamma'] == 12
        assert c.post('/api/metacells', json={'gamma': 20}).status_code == 400   # no slot named
        assert c.post('/api/metacells', json={'gamma': 1, 'slot': 'slot3'}).status_code == 400
        res = c.post('/api/metacells', json={'gamma': 20, 'slot': 'slot3'})
        assert res.status_code == 202
        task_id = res.json()['task_id']
        for _ in range(300):
            st = c.get(f'/api/tasks/{task_id}').json()
            if st['status'] != 'running':
                break
            time.sleep(0.05)
        assert st['status'] == 'completed', st
        out = st['result']
        assert out['slot'] == 'slot3' and out['metacells']['n_metacells'] == out['n_cells']
        assert out['filename'] == 'cells_metacells.h5ad'
        loaded = c.get('/api/datasets').json()
        assert loaded['slot3']['n_cells'] == out['n_cells']
        assert 'metacell' in routes.get_adaptor('primary').adata.obs.columns
        schema = c.get('/api/schema?dataset=slot3').json()
        assert 'X_umap' in schema['embeddings']
    finally:
        routes.remove_adaptor('primary')
        if 'slot3' in routes._adaptors:
            routes.remove_adaptor('slot3')
