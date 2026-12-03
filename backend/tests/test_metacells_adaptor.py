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


# ---------- balanced groups ----------

SIZES = {'big': 300, 'mid': 250, 'small': 40, 'tiny': 10}


def _uneven(sizes=SIZES):
    """The same cells with a label column whose groups hold 300, 250, 40 and 10 cells."""
    a = _adaptor()
    rng = np.random.default_rng(1)
    a.adata.obs['grp'] = pd.Categorical(
        rng.permutation(np.repeat(list(sizes), list(sizes.values()))), categories=list(sizes))
    return a


def test_groups_under_ten_cells_are_left_out_unless_the_floor_is_lowered():
    # Patrick's call (2026-12-03): the floor defaults to 10, so the smallest
    # group that sets "same number of cells" is never a stray cell or two
    sizes = {'big': 300, 'mid': 250, 'small': 41, 'tiny': 9}
    a = _uneven(sizes)
    summary, m = _run(a, mode='annotation', group_by=['grp'])
    assert list(m.obs_names) == ['big', 'mid', 'small']
    assert summary['balance']['min_cells'] == 10
    assert summary['balance']['left_out'] == [{'name': 'tiny', 'n_cells': 9}]
    assert a._action_history[-1]['params']['min_cells'] == 10
    g = a.metacell_groups(group_by=['grp'])
    assert (g['n_kept'], g['n_left_out']) == (3, 1)
    assert a.metacell_groups(group_by=['grp'], cells_per_group='min')['cells_per_group'] == 41
    _, every = _run(a, mode='annotation', group_by=['grp'], min_cells=1)
    assert list(every.obs_names) == list(sizes) and every.obs['n_cells'].tolist() == [300, 250, 41, 9]
    # by similarity the floor does not apply: a metacell's size comes from gamma
    _, sim = _run(a, gamma=20)
    assert 'min_cells' not in a._action_history[-1]['params'] and sim.n_obs > 3


def _members(a, i):
    return (a.adata.obs['metacell'] == i).to_numpy()


def test_equal_cells_defaults_to_the_smallest_group():
    a = _uneven()
    summary, m = _run(a, mode='annotation', group_by=['grp'], cells_per_group='min')
    assert list(m.obs_names) == list(SIZES)
    assert m.obs['n_cells'].tolist() == [10, 10, 10, 10]
    assert m.obs['n_cells_available'].tolist() == [300, 250, 40, 10]
    assert summary['n_cells'] == 40 and summary['n_cells_available'] == 600
    assert summary['balance']['cells_per_group'] == 10 and summary['balance']['n_left_out'] == 0
    # the source says which cells went in: each profile is the sum of exactly those
    col = a.adata.obs['metacell']
    assert int(col.notna().sum()) == 40
    for i, name in enumerate(SIZES):
        sel = _members(a, i)
        assert sel.sum() == 10 and (a.adata.obs['grp'][sel] == name).all()
        assert np.allclose(np.asarray(m.X[i].todense()).ravel(),
                           np.asarray(a.adata.layers['counts'][sel].sum(axis=0)).ravel())
        # everything carried over describes the sampled cells, not the whole group
        assert np.isclose(m.obs['depth'].iloc[i], a.adata.obs['depth'][sel].mean())
        assert np.allclose(m.obsm['X_umap'][i], a.adata.obsm['X_umap'][sel].mean(axis=0), atol=1e-5)


def test_min_cells_leaves_small_groups_out_and_says_which():
    a = _uneven()
    summary, m = _run(a, mode='annotation', group_by=['grp'], min_cells=20)
    assert list(m.obs_names) == ['big', 'mid', 'small']
    assert m.obs['n_cells'].tolist() == [300, 250, 40]
    assert 'n_cells_available' not in m.obs.columns      # nothing was sampled
    assert summary['balance']['left_out'] == [{'name': 'tiny', 'n_cells': 10}]
    assert summary['balance']['n_left_out'] == 1 and summary['n_cells'] == 590
    assert a.adata.obs['metacell'][(a.adata.obs['grp'] == 'tiny').to_numpy()].isna().all()
    assert m.uns['skopia_metacells']['groups_left_out'] == ['tiny']


def test_the_floor_sets_what_min_means():
    a = _uneven()
    summary, m = _run(a, mode='annotation', group_by=['grp'], min_cells=20, cells_per_group='min')
    assert m.obs['n_cells'].tolist() == [40, 40, 40]
    assert summary['balance']['cells_per_group'] == 40


def test_a_given_number_of_cells_leaves_out_groups_that_cannot_supply_it():
    a = _uneven()
    summary, m = _run(a, mode='annotation', group_by=['grp'], cells_per_group=100)
    assert list(m.obs_names) == ['big', 'mid'] and m.obs['n_cells'].tolist() == [100, 100]
    assert [g['name'] for g in summary['balance']['left_out']] == ['small', 'tiny']


def test_equal_cells_counts_groups_inside_the_cell_mask():
    a = _uneven()
    mask = np.flatnonzero((a.adata.obs['grp'] != 'tiny').to_numpy())[::2].tolist()
    summary, m = _run(a, mode='annotation', group_by=['grp'], cells_per_group='min', active_cell_indices=mask)
    assert list(m.obs_names) == ['big', 'mid', 'small']
    smallest = int((a.adata.obs['grp'].iloc[mask] == 'small').sum())
    assert m.obs['n_cells'].tolist() == [smallest] * 3
    assert a.adata.obs['metacell'].notna().to_numpy().nonzero()[0].tolist() == sorted(
        set(a.adata.obs['metacell'].notna().to_numpy().nonzero()[0].tolist()) & set(mask))


def test_the_sample_follows_the_seed_and_the_record_can_replay_it():
    a = _uneven()
    _run(a, mode='annotation', group_by=['grp'], cells_per_group='min', seed=4)
    first = a.adata.obs['metacell'].notna().to_numpy()
    step = a._action_history[-1]
    # the record holds the number that was used, not the word that asked for it
    assert step['params']['cells_per_group'] == 10 and step['params']['seed'] == 4
    assert step['params']['min_cells'] == 10 and 'match_depth' not in step['params']
    _run(a, **step['params'])
    assert (a.adata.obs['metacell'].notna().to_numpy() == first).all()
    _run(a, mode='annotation', group_by=['grp'], cells_per_group='min', seed=5)
    assert (a.adata.obs['metacell'].notna().to_numpy() != first).any()


def test_plain_annotation_run_records_the_floor_and_nothing_else_new():
    a = _uneven()
    summary, m = _run(a, mode='annotation', group_by=['grp'])
    # the floor is always written down: a record without it predates the
    # default of 10 and means every group was kept
    assert a._action_history[-1]['params'] == {
        'mode': 'annotation', 'aggregation': 'sum', 'layer': 'counts', 'key_added': 'metacell', 'group_by': ['grp'],
        'min_cells': 10}
    assert summary['balance'] == {'min_cells': 10, 'cells_per_group': None, 'n_groups': 4, 'n_kept': 4,
                                  'n_left_out': 0, 'left_out': []}
    assert summary['depth_target'] is None
    assert 'n_cells_available' not in m.obs.columns and 'n_counts_summed' not in m.obs.columns


def test_match_depth_thins_every_profile_to_the_shallowest():
    a = _uneven()
    _, plain = _run(a, mode='annotation', group_by=['grp'], cells_per_group='min', seed=2)
    summed = np.asarray(plain.X.sum(axis=1)).ravel()
    summary, m = _run(a, mode='annotation', group_by=['grp'], cells_per_group='min', seed=2, match_depth=True)
    totals = np.asarray(m.X.sum(axis=1)).ravel()
    assert totals.tolist() == [summed.min()] * 4
    assert summary['depth_target'] == summed.min() and summary['median_counts'] == summed.min()
    assert np.allclose(m.obs['n_counts_summed'], summed)
    assert (m.layers['counts'] != m.X).nnz == 0
    assert (m.X.toarray() <= plain.X.toarray()).all()
    assert m.uns['skopia_metacells']['depth_target'] == summed.min()
    assert a._action_history[-1]['params']['match_depth'] is True


def test_totals_above_float32_precision_are_exact():
    # X is float32, and a float32 sum is only exact up to 2**24 (16.8 million):
    # a pseudobulk of a few thousand cells is past that
    a = _uneven()
    a.adata.layers['counts'] = a.adata.layers['counts'] * 301
    exact = np.asarray(a.adata.layers['counts'].astype(np.float64).sum(axis=1)).ravel()
    summary, m = _run(a, mode='annotation', group_by=['grp'], min_cells=20, match_depth=True)
    want = [exact[_members(a, i)].sum() for i in range(3)]
    assert max(want) > 2 ** 24
    assert m.obs['n_counts_summed'].tolist() == want
    assert summary['depth_target'] == min(want) == a.metacell_groups(
        group_by=['grp'], min_cells=20, match_depth=True)['depth']['target']
    assert np.asarray(m.X.astype(np.float64).sum(axis=1)).ravel().tolist() == [min(want)] * 3
    assert summary['median_counts'] == min(want)


def test_a_depth_too_great_to_match_is_said_in_the_preview(monkeypatch):
    a = _uneven()
    monkeypatch.setattr(mc, 'MAX_DEPTH_TARGET', 100)
    g = a.metacell_groups(group_by=['grp'], match_depth=True)
    assert 'works up to 100 counts' in g['error'] and g['depth']['target'] > 100
    compute_fn, finish = a.prepare_metacells(mode='annotation', group_by=['grp'], match_depth=True)
    with pytest.raises(ValueError, match='works up to 100 counts'):
        finish(compute_fn())
    assert 'metacell' not in a.adata.obs.columns


def test_match_depth_without_equal_cells_still_equalizes_the_totals():
    a = _uneven()
    summary, m = _run(a, mode='annotation', group_by=['grp'], match_depth=True)
    assert m.obs['n_cells'].tolist() == [300, 250, 40, 10]
    assert len(set(np.asarray(m.X.sum(axis=1)).ravel().tolist())) == 1


def test_the_written_record_says_what_was_balanced():
    from skopia import codegen
    a = _uneven()
    _run(a, mode='annotation', group_by=['grp'], min_cells=20, cells_per_group='min', match_depth=True, seed=7)
    t = codegen.translate(a.analysis_record.steps[-1])
    code = '\n'.join(t.code)
    assert 'cells_per_group=40' in code and 'match_depth=True' in code and 'seed=7' in code
    compile(code, '<metacells>', 'exec')
    for said in ('40 cells drawn at random from each', 'fewer than 20 cells left out', 'thinned to the shallowest'):
        assert said in t.summary, t.summary
    _run(a, mode='annotation', group_by=['grp'], min_cells=1)
    plain = codegen.translate(a.analysis_record.steps[-1])
    assert 'drawn at random' not in plain.summary and 'left out' not in plain.summary and 'thinned' not in plain.summary
    assert 'min_cells=1' in '\n'.join(plain.code)


def test_a_record_from_before_the_floor_replays_with_every_group():
    # v0.8.0 recorded an annotation run without min_cells and kept every
    # group; exported as is, it would now drop the groups under 10 cells
    import dataclasses

    from skopia import codegen
    a = _uneven()
    _run(a, mode='annotation', group_by=['grp'])
    step = a.analysis_record.steps[-1]
    old = dataclasses.replace(step, params={k: v for k, v in step.params.items() if k != 'min_cells'})
    assert 'min_cells=1' in '\n'.join(codegen.translate(old).code)
    assert 'min_cells=10' in '\n'.join(codegen.translate(step).code)
    _run(a, gamma=20)
    assert 'min_cells' not in '\n'.join(codegen.translate(a.analysis_record.steps[-1]).code)


def test_balance_options_are_refused_where_they_cannot_apply():
    a = _uneven()
    with pytest.raises(ValueError, match='by annotation'):
        a.prepare_metacells(cells_per_group='min')
    with pytest.raises(ValueError, match='by annotation'):
        a.prepare_metacells(match_depth=True)
    with pytest.raises(ValueError, match='raw counts'):
        a.prepare_metacells(mode='annotation', group_by=['grp'], aggregation='mean', match_depth=True)
    with pytest.raises(ValueError, match='largest has 300'):
        a.prepare_metacells(mode='annotation', group_by=['grp'], cells_per_group=301)
    with pytest.raises(ValueError, match='cells_per_group'):
        a.prepare_metacells(mode='annotation', group_by=['grp'], cells_per_group='median')
    assert 'metacell' not in a.adata.obs.columns


def test_the_group_preview_is_the_run():
    a = _uneven()
    kw = dict(group_by=['grp'], min_cells=20, cells_per_group='min', seed=3)
    g = a.metacell_groups(**kw, match_depth=True)
    summary, m = _run(a, mode='annotation', **kw, match_depth=True)
    assert g['error'] is None
    assert (g['n_groups'], g['n_kept'], g['n_left_out']) == (4, 3, 1)
    assert g['cells_per_group'] == summary['balance']['cells_per_group'] == 40
    assert g['n_cells_used'] == summary['n_cells'] == 120 and g['n_cells'] == 600
    assert g['left_out'] == summary['balance']['left_out']
    assert g['sizes'] == {'min': 10, 'median': 145.0, 'max': 300}
    assert g['smallest'][:2] == [{'name': 'tiny', 'n_cells': 10}, {'name': 'small', 'n_cells': 40}]
    assert g['depth']['target'] == summary['depth_target']
    assert g['depth']['max'] == float(m.obs['n_counts_summed'].max())
    json.dumps(g)


def test_the_group_preview_reports_an_impossible_plan_with_the_sizes():
    a = _uneven()
    g = a.metacell_groups(group_by=['grp'], cells_per_group=500)
    assert 'largest has 300' in g['error']
    assert g['sizes']['max'] == 300 and g['n_groups'] == 4 and g['n_kept'] is None
    assert a.metacell_groups(group_by=['grp'])['depth'] is None
    with pytest.raises(ValueError, match="'nope'"):
        a.metacell_groups(group_by=['nope'])
    with pytest.raises(ValueError, match='group_by'):
        a.metacell_groups(group_by=[])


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
                 'key_added', 'seed', 'min_cells', 'cells_per_group', 'match_depth'):
        assert adaptor[name].default == getattr(request, name), name
    assert adaptor['min_cells'].default == 10
    groups = inspect.signature(DataAdaptor.metacell_groups).parameters
    preview = routes.MetacellGroupsRequest(group_by=['x'])
    for name in ('min_cells', 'cells_per_group', 'match_depth', 'seed', 'aggregation', 'layer'):
        assert groups[name].default == getattr(preview, name) == adaptor[name].default, name


def test_group_preview_route_and_a_balanced_run_through_the_api():
    a = _uneven()
    routes.set_adaptor(a, slot='primary')
    try:
        c = TestClient(app)
        g = c.post('/api/metacells/groups', json={'group_by': ['grp'], 'cells_per_group': 'min'})
        assert g.status_code == 200 and g.json()['cells_per_group'] == 10
        assert c.post('/api/metacells/groups', json={'group_by': ['nope']}).status_code == 400
        assert c.post('/api/metacells/groups', json={'group_by': ['grp'], 'cells_per_group': 'median'}).status_code == 422
        bad = c.post('/api/metacells', json={'mode': 'annotation', 'group_by': ['grp'], 'cells_per_group': 999,
                                             'slot': 'slot3'})
        assert bad.status_code == 400 and 'largest has 300' in bad.json()['detail']
        res = c.post('/api/metacells', json={'mode': 'annotation', 'group_by': ['grp'], 'cells_per_group': 'min',
                                             'match_depth': True, 'slot': 'slot3'})
        assert res.status_code == 202
        task_id = res.json()['task_id']
        for _ in range(300):
            st = c.get(f'/api/tasks/{task_id}').json()
            if st['status'] != 'running':
                break
            time.sleep(0.05)
        assert st['status'] == 'completed', st
        out = st['result']['metacells']
        assert out['n_metacells'] == 4 and out['balance']['cells_per_group'] == 10 and out['depth_target'] > 0
        assert int(routes.get_adaptor('primary').adata.obs['metacell'].notna().sum()) == 40
    finally:
        routes.remove_adaptor('primary')
        if 'slot3' in routes._adaptors:
            routes.remove_adaptor('slot3')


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
