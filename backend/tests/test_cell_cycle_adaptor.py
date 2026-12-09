"""The Cell cycle step through the adaptor and the routes: what lands in
.obs / .var / .uns, where the gene lists come from, how a cell mask scopes
it, and what crosses the API."""
from __future__ import annotations

import json
import time

import anndata
import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient
from scipy.sparse import csr_matrix

from skopia import gene_types as gt
from skopia.adaptor import DataAdaptor
from skopia.api import routes
from skopia.codegen import translate
from skopia.main import app

N_PER_TYPE = 200
DIVIDING = (0.8, 0.3, 0.1)
N_LISTED = 12


def _listed(species='mouse'):
    sets, _ = gt.load_sets(species)
    return sets['cell_cycle_s']['genes'][:N_LISTED], sets['cell_cycle_g2m']['genes'][:N_LISTED]


def _adata(seed=0, counts_layer=True, raw=False):
    """Three cell types in two samples; the dividing cells share a program.

    Genes: the first 12 shipped S and G2/M genes, ten unlisted genes that
    follow each (``Fs*``, ``Fg*``), ten markers per type (``Marker<t>_*``) and
    300 background genes (``Bg*``). Type 0 divides most.
    """
    rng = np.random.default_rng(seed)
    n = 3 * N_PER_TYPE
    cell_type = np.repeat(np.arange(3), N_PER_TYPE)
    dividing = rng.random(n) < np.asarray(DIVIDING)[cell_type]
    angle = rng.random(n) * 2 * np.pi
    s_act = np.where(dividing, np.clip(np.cos(angle), 0, None), 0.0)
    g_act = np.where(dividing, np.clip(np.sin(angle), 0, None), 0.0)

    def follow(act, k):
        return (0.3 + 6.0 * act[:, None]) * rng.uniform(0.6, 1.4, size=(1, k))

    s_names, g_names = _listed()
    names = list(s_names) + list(g_names)
    cols = [follow(s_act, N_LISTED), follow(g_act, N_LISTED)]
    names += [f'Fs{i}' for i in range(10)] + [f'Fg{i}' for i in range(10)]
    cols += [follow(s_act, 10), follow(g_act, 10)]
    for t in range(3):
        names += [f'Marker{t}_{i}' for i in range(10)]
        cols.append((0.3 + 5.0 * (cell_type == t)[:, None]) * rng.uniform(0.7, 1.3, size=(1, 10)))
    names += [f'Bg{i}' for i in range(300)]
    cols.append(rng.uniform(0.2, 3.0, size=(1, 300)) * np.ones((n, 1)))
    counts = rng.poisson(np.hstack(cols)).astype(np.float32)
    total = counts.sum(1, keepdims=True)
    X = counts if raw else np.log1p(counts / total * np.median(total)).astype(np.float32)
    ad = anndata.AnnData(X=csr_matrix(X))
    ad.var_names = names
    ad.obs_names = [f'c{i}' for i in range(n)]
    ad.obs['celltype'] = pd.Categorical([f'type{t}' for t in cell_type])
    ad.obs['sample'] = pd.Categorical(np.where(np.arange(n) % 2 == 0, 'a', 'b'))
    ad.obs['depth'] = total.ravel()
    if counts_layer:
        ad.layers['counts'] = csr_matrix(counts)
    return ad


def _adaptor(**kw):
    return DataAdaptor("x.h5ad", adata=_adata(**kw))


def _run(a, **kw):
    kw.setdefault('species', 'mouse')
    kw.setdefault('resolution', 0.3)
    compute_fn, apply_fn = a.prepare_cell_cycle(**kw)
    return apply_fn(compute_fn())


def _starts(a, prefix):
    return np.array([str(g).startswith(prefix) for g in a.adata.var_names])


# --------------------------------------------------------------------------
# What a run writes
# --------------------------------------------------------------------------

def test_writes_scores_phase_and_the_gene_flag_and_leaves_x_alone():
    a = _adaptor()
    before = a.adata.X.copy()

    out = _run(a)

    obs = a.adata.obs
    assert obs['S_score'].dtype == np.float64 and obs['S_score'].notna().all()
    assert obs['G2M_score'].notna().all()
    assert list(obs['phase'].cat.categories) == ['G1', 'S', 'G2M']
    assert obs['pct_cell_cycle'].between(0, 100).all()
    assert len(a.adata.uns['phase_colors']) == 3
    related = a.adata.var['cell_cycle_related']
    assert related.dtype == bool
    s_names, g_names = _listed()
    assert related[list(s_names) + list(g_names)].all()
    assert related[_starts(a, 'Fs')].all() and related[_starts(a, 'Fg')].all()
    assert not related[_starts(a, 'Marker')].any()
    assert not related[_starts(a, 'Bg')].any()
    assert (a.adata.X != before).nnz == 0

    assert out['status'] == 'completed'
    assert out['n_cells'] == a.n_cells
    assert out['n_listed'] == 2 * N_LISTED and out['n_found'] == 20
    assert out['n_related'] == 2 * N_LISTED + 20
    assert out['var_column'] == 'cell_cycle_related'
    assert out['obs_columns'] == ['S_score', 'G2M_score', 'phase', 'pct_cell_cycle']
    assert out['n_groups'] >= 3
    assert set(out['phase_share']) == {'G1', 'S', 'G2M'}
    assert abs(sum(out['phase_share'].values()) - 1) < 1e-9
    json.dumps(out, allow_nan=False)


def test_the_gene_table_lists_every_related_gene_with_its_correlations():
    a = _adaptor()
    out = _run(a)
    genes = out['genes']
    assert len(genes) == out['n_related']
    by_name = {g['gene']: g for g in genes}
    s_names, g_names = _listed()
    assert by_name[s_names[0]]['listed'] == 'S' and by_name[g_names[0]]['listed'] == 'G2/M'
    assert by_name['Fs0']['listed'] is None and by_name['Fs0']['r_s'] > 0.15
    assert set(genes[0]) == {'gene', 'listed', 'r_s', 'r_g2m', 'r_s_all', 'r_g2m_all'}
    # Strongest first.
    top = [max(g['r_s'], g['r_g2m']) for g in genes]
    assert top == sorted(top, reverse=True)
    assert out['strongest_unlisted'][0] in {g['gene'] for g in genes if g['listed'] is None}


def test_the_record_is_stored_as_json_and_read_back():
    a = _adaptor()
    out = _run(a, min_r=0.2)
    stored = a.adata.uns['skopia_cell_cycle']
    assert isinstance(stored, str)
    rec = a.cell_cycle_result()
    assert rec['params']['min_r'] == 0.2 and rec['params']['species'] == 'mouse'
    assert rec['n_related'] == out['n_related']
    assert len(rec['genes']) == out['n_related']
    assert 'created_at' in rec
    assert DataAdaptor("x.h5ad", adata=anndata.AnnData(np.ones((3, 3), dtype=np.float32))).cell_cycle_result() is None


def test_the_action_is_recorded_and_exports_as_the_adaptor_call():
    a = _adaptor()
    _run(a, group_columns=['sample'])
    step = a.analysis_record.steps[-1]
    assert step.action == 'cell_cycle'
    assert step.params['group_columns'] == ['sample']
    assert step.result['n_related'] == 2 * N_LISTED + 20
    t = translate(step)
    assert any('prepare_cell_cycle(' in line for line in t.code)
    assert 'cell-cycle' in t.summary.lower()


def test_marker_genes_of_the_dividing_type_are_flagged_when_only_the_sample_groups_the_cells():
    """The grouping is what keeps them out: with the sample alone as the
    group, type 0's markers follow the scores."""
    a = _adaptor()
    _run(a, auto_groups=False, group_columns=['sample'])
    assert a.adata.var['cell_cycle_related'][_starts(a, 'Marker0')].any()
    b = _adaptor()
    out = _run(b, auto_groups=False, group_columns=['celltype', 'sample'])
    assert out['n_groups'] == 6
    assert not b.adata.var['cell_cycle_related'][_starts(b, 'Marker')].any()


def test_scores_only_flags_the_listed_genes():
    a = _adaptor()
    out = _run(a, find_genes=False)
    assert out['n_found'] == 0 and out['n_related'] == 2 * N_LISTED
    assert int(a.adata.var['cell_cycle_related'].sum()) == 2 * N_LISTED
    assert out['n_groups'] == 0


# --------------------------------------------------------------------------
# Scope
# --------------------------------------------------------------------------

def test_a_cell_mask_scores_only_its_cells():
    a = _adaptor()
    inside = list(range(0, a.n_cells, 2))
    out = _run(a, active_cell_indices=inside)
    obs = a.adata.obs
    outside = np.setdiff1d(np.arange(a.n_cells), inside)
    assert out['n_cells'] == len(inside)
    assert obs['S_score'].iloc[inside].notna().all() and obs['S_score'].iloc[outside].isna().all()
    assert obs['pct_cell_cycle'].iloc[outside].isna().all()
    assert (obs['phase'].iloc[outside] == 'unassigned').all()
    assert list(obs['phase'].cat.categories) == ['G1', 'S', 'G2M', 'unassigned']
    assert len(a.adata.uns['phase_colors']) == 4
    assert a.analysis_record.steps[-1].action == 'cell_cycle'
    assert a.analysis_record.steps[-1].n_active == len(inside)


def test_a_rerun_replaces_the_columns():
    a = _adaptor()
    _run(a, active_cell_indices=list(range(0, a.n_cells, 2)))
    _run(a)
    assert a.adata.obs['S_score'].notna().all()
    assert list(a.adata.obs['phase'].cat.categories) == ['G1', 'S', 'G2M']


# --------------------------------------------------------------------------
# Inputs
# --------------------------------------------------------------------------

def test_counts_are_optional():
    a = _adaptor(counts_layer=False)
    out = _run(a)
    assert 'pct_cell_cycle' not in a.adata.obs
    assert out['obs_columns'] == ['S_score', 'G2M_score', 'phase']
    assert out['pct_cell_cycle_median'] is None
    assert any('counts' in n for n in out['notes'])


def test_raw_counts_in_x_are_refused():
    a = _adaptor(raw=True)
    with pytest.raises(ValueError, match='log-normalized'):
        a.prepare_cell_cycle(species='mouse')


def test_the_lists_can_come_from_two_var_columns():
    a = _adaptor()
    s_names, g_names = _listed()
    names = a.adata.var_names
    a.adata.var['my_s'] = names.isin(s_names[:8])
    a.adata.var['my_g2m'] = names.isin(g_names[:8])
    out = _run(a, species=None, s_column='my_s', g2m_column='my_g2m')
    assert out['n_s'] == 8 and out['n_g2m'] == 8
    assert out['list_source'] == 'columns'
    # The four genes left off each list are found by correlation.
    assert a.adata.var['cell_cycle_related'][list(s_names) + list(g_names)].all()
    with pytest.raises(ValueError, match='both'):
        a.prepare_cell_cycle(s_column='my_s')
    with pytest.raises(ValueError, match='not found'):
        a.prepare_cell_cycle(s_column='my_s', g2m_column='nope')


def test_species_is_guessed_and_an_unknown_one_is_refused():
    a = _adaptor()
    out = _run(a, species=None)
    assert out['species'] == 'mouse' and out['list_source'] == 'shipped'
    ad = _adata()
    ad.var_names = [f'x{i}' for i in range(ad.n_vars)]
    with pytest.raises(ValueError, match='species'):
        DataAdaptor("x.h5ad", adata=ad).prepare_cell_cycle()
    with pytest.raises(ValueError, match='5 of each'):
        DataAdaptor("x.h5ad", adata=ad).prepare_cell_cycle(species='mouse')


def test_bad_settings_are_refused_before_the_task_starts():
    a = _adaptor()
    with pytest.raises(ValueError, match='between 0 and 1'):
        a.prepare_cell_cycle(species='mouse', min_r=1.5)
    with pytest.raises(ValueError, match='groups'):
        a.prepare_cell_cycle(species='mouse', auto_groups=False)
    with pytest.raises(KeyError):
        a.prepare_cell_cycle(species='mouse', group_columns=['nope'])
    with pytest.raises(ValueError, match='label column'):
        a.prepare_cell_cycle(species='mouse', group_columns=['depth'])
    with pytest.raises(ValueError, match='resolution'):
        a.prepare_cell_cycle(species='mouse', resolution=0)


def test_columns_that_hold_something_else_are_not_overwritten():
    a = _adaptor()
    a.adata.obs['phase'] = pd.Categorical(np.where(np.arange(a.n_cells) % 2 == 0, 'early', 'late'))
    with pytest.raises(ValueError, match="'phase'"):
        a.prepare_cell_cycle(species='mouse')
    b = _adaptor()
    b.adata.var['cell_cycle_related'] = 'x'
    with pytest.raises(ValueError, match='cell_cycle_related'):
        b.prepare_cell_cycle(species='mouse')
    out = _run(b, var_column='cc_genes')
    assert out['var_column'] == 'cc_genes' and b.adata.var['cc_genes'].dtype == bool
    # scanpy's own columns from an earlier run are replaced.
    c = _adaptor()
    c.adata.obs['phase'] = pd.Categorical(['G1'] * c.n_cells)
    c.adata.obs['S_score'] = 0.0
    _run(c)
    assert c.adata.obs['phase'].nunique() == 3


def test_the_result_says_how_many_selected_genes_are_related():
    a = _adaptor()
    hv = np.zeros(a.n_genes, dtype=bool)
    hv[:40] = True                       # the 24 listed genes and 16 that follow them
    a.adata.var['highly_variable'] = hv
    a.adata.var['highly_variable__union'] = ~hv
    out = _run(a)
    cols = {c['column']: c for c in out['hvg_columns']}
    assert cols['highly_variable'] == {'column': 'highly_variable', 'n_genes': 40, 'n_related': 40}
    assert cols['highly_variable__union']['n_related'] == 4
    assert any('Highly Variable Genes' in n for n in out['notes'])


# --------------------------------------------------------------------------
# The dialog's plan
# --------------------------------------------------------------------------

def test_plan_says_what_the_dialog_can_offer():
    a = _adaptor()
    a.adata.uns['skopia_combine'] = json.dumps({'sources': ['a', 'b']})
    plan = a.cell_cycle_plan()
    assert plan['n_cells'] == a.n_cells
    assert plan['species'] == 'mouse'
    assert plan['lists'] == {'source': 'shipped', 'n_s': N_LISTED, 'n_g2m': N_LISTED, 'error': None}
    assert {c['name'] for c in plan['label_columns']} == {'celltype', 'sample'}
    assert plan['suggested_group_columns'] == ['sample']
    assert plan['has_counts'] is True
    assert plan['x_scale'] in ('log_normalized', 'log_transformed')
    assert plan['previous'] is None
    json.dumps(plan, allow_nan=False)

    _run(a)
    again = a.cell_cycle_plan(active_cell_indices=list(range(100)))
    assert again['n_cells'] == 100
    assert again['previous']['n_related'] == 2 * N_LISTED + 20
    assert 'genes' not in again['previous']


def test_plan_reports_lists_that_cannot_be_used_without_raising():
    ad = _adata()
    ad.var_names = [f'x{i}' for i in range(ad.n_vars)]
    plan = DataAdaptor("x.h5ad", adata=ad).cell_cycle_plan()
    assert plan['species'] is None
    assert plan['lists']['error'] and plan['lists']['n_s'] == 0
    a = _adaptor()
    plan = a.cell_cycle_plan(s_column='nope', g2m_column='nope')
    assert 'not found' in plan['lists']['error']
    assert a.cell_cycle_plan()['suggested_group_columns'] == []


# --------------------------------------------------------------------------
# Routes
# --------------------------------------------------------------------------

def _install():
    a = _adaptor()
    routes.set_adaptor(a, slot='primary')
    return a, TestClient(app)


def _wait(client, task_id):
    for _ in range(600):
        st = client.get(f'/api/tasks/{task_id}').json()
        if st['status'] not in ('running', 'pending'):
            return st
        time.sleep(0.05)
    raise AssertionError('task did not finish')


def test_routes_plan_run_and_result():
    a, client = _install()
    plan = client.post('/api/cell_cycle/plan', json={})
    assert plan.status_code == 200 and plan.json()['lists']['n_s'] == N_LISTED

    r = client.post('/api/cell_cycle', json={'species': 'mouse', 'group_columns': ['sample'], 'resolution': 0.3})
    assert r.status_code == 202
    st = _wait(client, r.json()['task_id'])
    assert st['status'] == 'completed', st
    assert st['result']['n_related'] == 2 * N_LISTED + 20
    assert 'cell_cycle_related' in a.adata.var

    got = client.get('/api/cell_cycle/result').json()['result']
    assert got['n_related'] == 2 * N_LISTED + 20 and len(got['genes']) == got['n_related']

    bad = client.post('/api/cell_cycle', json={'species': 'mouse', 'min_r': 3})
    assert bad.status_code == 400
    missing = client.post('/api/cell_cycle', json={'species': 'mouse', 'group_columns': ['nope']})
    assert missing.status_code == 404


def test_defaults_agree_between_adaptor_and_request_model():
    import inspect

    sig = inspect.signature(DataAdaptor.prepare_cell_cycle).parameters
    fields = routes.CellCycleRequest.model_fields
    assert set(fields) == set(sig) - {'self'}
    for name, field in fields.items():
        assert field.default == sig[name].default, name
