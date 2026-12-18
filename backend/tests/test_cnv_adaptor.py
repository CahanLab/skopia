"""The adaptor side of CNV inference: validation, snapshot, write-back, record,
the cnv_plot figure kind (once cnv_heatmap), and the routes.

Same synthetic tumor as test_cnv.py, with positions carried in .var so no
shipped table is needed. ``normal`` cells are the reference; ``A``, ``B``
and ``C`` carry distinct chromosome events.
"""
import json
import time

import anndata
import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient
from scipy.sparse import csr_matrix

from skopia import codegen
from skopia import cnv
from skopia.adaptor import DataAdaptor, FigureInputMissing
from skopia.api import routes
from skopia.main import app

N_CHROM, GENES_PER_CHROM = 6, 120
GROUPS = {'normal': 100, 'A': 60, 'B': 60, 'C': 60}
EVENTS = {'A': {'chr2': 2.0}, 'B': {'chr4': 0.5}, 'C': {'chr2': 2.0, 'chr6': 0.5}}
N_CELLS = sum(GROUPS.values())


def _adata(seed=0, log=False):
    rng = np.random.default_rng(seed)
    n_genes = N_CHROM * GENES_PER_CHROM
    names = [f'g{c}_{g:03d}' for c in range(1, N_CHROM + 1) for g in range(GENES_PER_CHROM)]
    chroms = np.array([f'chr{c}' for c in range(1, N_CHROM + 1) for _ in range(GENES_PER_CHROM)])
    starts = np.array([1000 * (g + 1) for _ in range(N_CHROM) for g in range(GENES_PER_CHROM)])
    lam = rng.lognormal(0.3, 0.8, size=n_genes)
    labels = np.concatenate([[g] * n for g, n in GROUPS.items()])
    X = np.empty((labels.size, n_genes), dtype=np.float32)
    for i, lab in enumerate(labels):
        scale = np.ones(n_genes)
        for chrom, f in EVENTS.get(lab, {}).items():
            scale[chroms == chrom] = f
        X[i] = rng.poisson(lam * scale * rng.uniform(0.6, 1.8))
    if log:
        X = np.log1p(X / X.sum(axis=1, keepdims=True) * 1e4).astype(np.float32)
    ad = anndata.AnnData(X=csr_matrix(X))
    ad.var_names = names
    ad.var['chromosome'] = chroms
    ad.var['start'] = starts
    ad.obs['group'] = pd.Categorical(labels)
    ad.obs['batch'] = pd.Categorical(['x', 'y'] * (labels.size // 2))
    return ad


def _adaptor(**kw):
    return DataAdaptor('x.h5ad', adata=_adata(**kw))


DEFAULTS = dict(chromosome_column='chromosome', start_column='start', reference_column='group',
                reference_categories=['normal'], window=30, step=5, n_pcs=10, resolution=0.5)


def _run(a, **kw):
    params = {**DEFAULTS, **kw}
    compute_fn, apply_fn = a.prepare_cnv(**params)
    return apply_fn(compute_fn(lambda f, m=None: None))


# ---------- status ----------

def test_status_lists_position_candidates_and_reference_columns():
    s = _adaptor().cnv_status()
    assert s['n_cells'] == N_CELLS
    assert s['species'] is None                      # synthetic names vote for neither
    assert {c['name'] for c in s['var_columns']} >= {'chromosome', 'start'}
    ref = {c['name']: c['categories'] for c in s['obs_categorical']}
    assert ref['group'] == ['A', 'B', 'C', 'normal']
    assert s['x_scale'] == 'raw_counts'
    assert s['keys'] == []
    assert isinstance(s['table_species'], list)


# ---------- validation ----------

def test_z_scored_input_is_refused():
    a = _adaptor(log=True)
    X = a.adata.X.toarray()
    a.adata.X = csr_matrix(((X - X.mean(axis=0)) / (X.std(axis=0) + 1e-9)).astype(np.float32))
    with pytest.raises(ValueError, match='scaled'):
        a.prepare_cnv(**DEFAULTS)


def test_bad_columns_and_categories():
    a = _adaptor()
    with pytest.raises(ValueError, match='chromosome'):
        a.prepare_cnv(**{**DEFAULTS, 'chromosome_column': 'nope'})
    with pytest.raises(ValueError, match='start'):
        a.prepare_cnv(**{**DEFAULTS, 'start_column': None})
    with pytest.raises(ValueError, match='reference_column'):
        a.prepare_cnv(**{**DEFAULTS, 'reference_column': 'nope'})
    with pytest.raises(ValueError, match="'ghost'"):
        a.prepare_cnv(**{**DEFAULTS, 'reference_categories': ['normal', 'ghost']})
    with pytest.raises(ValueError, match='cluster'):
        a.prepare_cnv(**{**DEFAULTS, 'cluster': 'kmeans'})


def test_reference_with_no_cells_inside_the_mask_is_refused():
    a = _adaptor()
    tumor_only = np.where(a.adata.obs['group'] != 'normal')[0].tolist()
    with pytest.raises(ValueError, match='no cells'):
        a.prepare_cnv(**DEFAULTS, active_cell_indices=tumor_only)


def test_no_species_and_no_columns_is_refused():
    a = _adaptor()
    with pytest.raises(ValueError, match='species'):
        a.prepare_cnv(reference_column='group', reference_categories=['normal'])


def test_too_few_placed_genes_is_refused():
    a = _adaptor()
    a.adata.var['chromosome'] = np.where(np.arange(a.n_genes) < 20, 'chr1', None)
    with pytest.raises(ValueError, match='positions'):
        a.prepare_cnv(**DEFAULTS)


def test_key_may_not_take_over_an_existing_obsm():
    a = _adaptor()
    a.adata.obsm['X_umap'] = np.zeros((N_CELLS, 2), dtype=np.float32)
    with pytest.raises(ValueError, match='X_umap'):
        a.prepare_cnv(**{**DEFAULTS, 'key': 'umap'})
    _run(a, key='tumor')
    _run(a, key='tumor')     # a CNV run's own key can be replaced


def test_shipped_table_path_needs_the_species_table():
    a = _adaptor()
    with pytest.raises(ValueError, match='zebrafish'):
        a.prepare_cnv(species='zebrafish', reference_column='group', reference_categories=['normal'])


# ---------- run ----------

def test_run_writes_matrix_scores_clones_and_record():
    a = _adaptor()
    r = _run(a)
    ad = a.adata
    assert r['key'] == 'cnv'
    assert 'X_cnv' in ad.obsm and ad.obsm['X_cnv'].shape == (N_CELLS, r['n_windows'])
    assert ad.obsm['X_cnv'].dtype == np.float32 and np.isfinite(ad.obsm['X_cnv']).all()
    assert ad.obsm['X_cnv_chrom'].shape == (N_CELLS, N_CHROM)
    assert ad.uns['skopia_score_matrices']['X_cnv_chrom']['columns'] == [f'chr{i}' for i in range(1, 7)]
    assert r['score_column'] == 'cnv_score' and 'cnv_score' in ad.obs
    assert r['clone_column'] == 'cnv_clone'
    clones = ad.obs['cnv_clone']
    assert isinstance(clones.dtype, pd.CategoricalDtype)
    assert list(clones.cat.categories) == [f'clone_{i + 1}' for i in range(len(clones.cat.categories))]
    assert len(ad.uns['cnv_clone_colors']) == len(clones.cat.categories)
    # The quietest clone is the normal cells; clones recover the planted groups.
    from sklearn.metrics import adjusted_rand_score
    assert adjusted_rand_score(ad.obs['group'], clones) > 0.9
    assert (ad.obs['group'][clones == 'clone_1'] == 'normal').mean() > 0.9
    rec = json.loads(ad.uns['skopia_cnv']['cnv'])
    assert rec['key'] == 'cnv' and len(rec['windows']) == r['n_windows']
    assert [c['name'] for c in rec['chromosomes']] == [f'chr{i}' for i in range(1, 7)]
    assert rec['params']['window'] == 30
    assert rec['reference'] == {'column': 'group', 'categories': ['normal'], 'counts': {'normal': 100},
                                'bounds_categories': ['normal'], 'pooled': False}
    assert rec['clones'][0]['reference_fraction'] > 0.9
    assert r['clones'] == rec['clones']
    assert r['n_genes_used'] == N_CHROM * GENES_PER_CHROM - r['n_genes_filtered']
    assert r['positions_source'] == 'var_columns'
    assert a.analysis_record.steps[-1].action == 'cnv'
    json.dumps(r)                                     # JSON-clean


def test_log_normalized_input_gives_the_same_clones_as_counts():
    from sklearn.metrics import adjusted_rand_score
    a, b = _adaptor(), _adaptor(log=True)
    _run(a); _run(b)
    assert adjusted_rand_score(a.adata.obs['cnv_clone'], b.adata.obs['cnv_clone']) > 0.95


def test_mask_leaves_nan_and_unassigned_outside():
    a = _adaptor()
    keep = np.where(a.adata.obs['group'].isin(['normal', 'A']))[0]
    r = _run(a, active_cell_indices=keep.tolist())
    M = a.adata.obsm['X_cnv']
    assert np.isfinite(M[keep]).all()
    outside = np.setdiff1d(np.arange(N_CELLS), keep)
    assert np.isnan(M[outside]).all()
    assert np.isnan(a.adata.obs['cnv_score'].to_numpy()[outside]).all()
    assert (a.adata.obs['cnv_clone'].to_numpy()[outside] == 'unassigned').all()
    assert 'unassigned' in a.adata.obs['cnv_clone'].cat.categories
    assert r['n_cells'] == keep.size
    assert a.analysis_record.steps[-1].n_active == keep.size


def test_no_reference_uses_all_cells_and_still_separates():
    from sklearn.metrics import adjusted_rand_score
    a = _adaptor()
    r = _run(a, reference_column=None, reference_categories=None)
    assert r['reference'] is None
    assert any('reference' in w.lower() for w in r['warnings'])
    # Weaker than with a reference: the chr2 gain shared by A and C is partly absorbed by the all-cell mean.
    assert adjusted_rand_score(a.adata.obs['group'], a.adata.obs['cnv_clone']) > 0.6


def test_two_reference_categories_apply_the_bounds_rule():
    a = _adaptor()
    r = _run(a, reference_categories=['normal', 'B'])     # B's chr4 loss is now "normal range"
    rec = json.loads(a.adata.uns['skopia_cnv']['cnv'])
    assert rec['reference']['categories'] == ['normal', 'B']
    chrom = a.adata.obsm['X_cnv_chrom']
    j = [c['name'] for c in rec['chromosomes']].index('chr4')
    b = (a.adata.obs['group'] == 'B').to_numpy()
    assert abs(chrom[b, j].mean()) < 0.1


def test_cluster_none_and_hierarchical_and_custom_key():
    a = _adaptor()
    r = _run(a, cluster='none', key='tumor')
    assert r['clone_column'] is None and 'tumor_clone' not in a.adata.obs
    assert 'X_tumor' in a.adata.obsm and 'tumor_score' in a.adata.obs
    r2 = _run(a, cluster='hierarchical', n_clusters=4, key='tumor')
    assert r2['clone_column'] == 'tumor_clone'
    assert len(a.adata.obs['tumor_clone'].cat.categories) == 4
    assert [k['key'] for k in a.cnv_results()] == ['tumor']
    assert a.cnv_status()['keys'] == ['tumor']


def test_include_xy_and_layer():
    a = _adaptor()
    a.adata.var.loc[a.adata.var_names[:GENES_PER_CHROM], 'chromosome'] = 'chrX'
    a.adata.layers['copy'] = a.adata.X.copy()
    r = _run(a, species='human', layer='copy')
    assert 'chrX' not in [c['name'] for c in r['chromosomes']]
    r = _run(a, species='human', include_xy=True)
    assert [c['name'] for c in r['chromosomes']][-1] == 'chrX'


def test_the_record_step_and_its_notebook_code():
    a = _adaptor()
    _run(a, active_cell_indices=list(range(200)))
    step = a.analysis_record.steps[-1]
    assert step.action == 'cnv' and step.n_active == 200
    assert 'active_cell_indices' not in step.params
    t = codegen.translate(step)
    code = '\n'.join(t.code)
    assert 'xa.prepare_cnv(' in code and "active_cell_indices=SELECTIONS['step_" in code
    compile(code, '<cnv>', 'exec')


# ---------- figure kind ----------

PLOT_DEFAULTS = {'plot_type': 'heatmap', 'genome_axis': 'x', 'group_by': None, 'nest_clones': True,
                 'min_cells': 10, 'row_mode': 'cells', 'max_rows': 400, 'group_order': 'cnv_score', 'vmax': None, 'colormap': 'rdbu'}


def test_cnv_plot_figure_create_and_data():
    a = _adaptor()
    _run(a)
    rec = a.create_figure('cnv_plot', inputs={'key': 'cnv'})
    assert rec['kind'] == 'cnv_plot' and rec['title'] == 'CNV plot: cnv'
    assert rec['params'] == PLOT_DEFAULTS
    data = a.figure_data(rec['id'])
    assert data['kind'] == 'cnv_plot' and data['figure_id'] == rec['id']
    assert data['plot_type'] == 'heatmap' and data['genome_axis'] == 'x'
    assert len(data['matrix']) <= 400 and data['n_cells'] == N_CELLS
    assert [c['name'] for c in data['column_groups']] == [f'chr{i}' for i in range(1, 7)]
    # No group chosen: the clones alone, because the run called them.
    assert data['clone_column'] == 'cnv_clone'
    assert [lv['column'] for lv in data['levels']] == ['cnv_clone']
    assert data['row_groups'][0] == 'clone_1' and data['vmax'] > 0
    clone_colors = dict(zip(a.adata.obs['cnv_clone'].cat.categories, a.adata.uns['cnv_clone_colors']))
    assert data['levels'][0]['colors'] == {k: clone_colors[k] for k in data['levels'][0]['labels']}
    assert {'group', 'batch', 'cnv_clone'} <= set(data['label_columns'])
    assert 'cnv_score' not in data['label_columns']
    grouped = a.figure_data(rec['id'], params_override={'row_mode': 'groups', 'vmax': 0.5})
    assert len(grouped['matrix']) == len(a.adata.obs['cnv_clone'].cat.categories) and grouped['vmax'] == 0.5
    # Scoped to a selection.
    rec2 = a.create_figure('cnv_plot', inputs={'key': 'cnv', 'cell_indices': list(range(50))})
    assert a.figure_data(rec2['id'])['n_cells'] == 50
    json.dumps(data)


def test_cnv_plot_nests_clones_inside_the_chosen_group():
    a = _adaptor()
    _run(a)
    a.adata.uns['group_colors'] = ['#111111', '#222222', '#333333', '#444444']
    rec = a.create_figure('cnv_plot', inputs={'key': 'cnv'}, params={'group_by': 'group', 'row_mode': 'groups'})
    data = a.figure_data(rec['id'])
    assert [lv['column'] for lv in data['levels']] == ['group', 'cnv_clone']
    assert all(len(lv) == 2 for lv in data['row_levels'])
    outer = [lv[0] for lv in data['row_levels']]
    assert outer == sorted(outer, key=outer.index)  # each group's rows contiguous
    assert sum(g['n_cells'] for g in data['groups'] + data['dropped_groups']) == N_CELLS
    by_cat = dict(zip(a.adata.obs['group'].cat.categories, a.adata.uns['group_colors']))
    assert data['levels'][0]['colors'] == {k: by_cat[k] for k in data['levels'][0]['labels']}
    # Off, or grouping by the clones themselves: one level.
    flat = a.figure_data(rec['id'], params_override={'nest_clones': False})
    assert [lv['column'] for lv in flat['levels']] == ['group']
    by_clone = a.figure_data(rec['id'], params_override={'group_by': 'cnv_clone'})
    assert [lv['column'] for lv in by_clone['levels']] == ['cnv_clone']
    none = a.figure_data(rec['id'], params_override={'group_by': None, 'nest_clones': False})
    assert none['levels'] == [] and none['row_labels'] == ['all cells']


def test_cnv_plot_category_order_is_the_column_order():
    a = _adaptor()
    _run(a, cluster='none')
    a.adata.obs['group'] = a.adata.obs['group'].cat.reorder_categories(['normal', 'C', 'B', 'A'])
    rec = a.create_figure('cnv_plot', inputs={'key': 'cnv'},
                          params={'group_by': 'group', 'group_order': 'category', 'row_mode': 'groups'})
    data = a.figure_data(rec['id'])
    assert data['clone_column'] is None
    assert data['row_groups'] == ['normal', 'C', 'B', 'A']


def test_cnv_plot_lines_are_one_mean_per_group_and_echo_the_orientation():
    a = _adaptor()
    _run(a)
    rec = a.create_figure('cnv_plot', inputs={'key': 'cnv'},
                          params={'plot_type': 'lines', 'genome_axis': 'y', 'group_by': 'group'})
    data = a.figure_data(rec['id'])
    assert data['plot_type'] == 'lines' and data['genome_axis'] == 'y'
    # A heatmap's colour limit may saturate; a line clipped flat hides its height.
    peak = max(abs(v) for row in data['matrix'] for v in row)
    assert data['vmax'] >= peak
    heat = a.figure_data(rec['id'], params_override={'plot_type': 'heatmap', 'row_mode': 'groups'})
    assert heat['vmax'] < peak
    # Stray cells a clone shares with another group are left out, and named.
    assert all(g['n_cells'] >= 10 for g in data['groups'])
    assert all(g['n_cells'] < 10 for g in data['dropped_groups'])
    assert sum(g['n_cells'] for g in data['groups'] + data['dropped_groups']) == N_CELLS
    # row_mode stays 'cells' in the record, but a line is a group mean.
    assert len(data['matrix']) == len(data['groups']) == len(set(map(tuple, data['row_levels'])))


def test_cnv_plot_validation_and_missing_inputs():
    a = _adaptor()
    with pytest.raises(ValueError, match='key'):
        a.create_figure('cnv_plot', inputs={'key': 'cnv'})
    _run(a)
    for bad, match in [({'row_mode': 'sideways'}, 'row_mode'), ({'plot_type': 'pie'}, 'plot_type'),
                       ({'genome_axis': 'z'}, 'genome_axis'), ({'group_by': 'nope'}, 'group_by'),
                       ({'min_cells': 0}, 'min_cells'),
                       ({'group_by': 'cnv_score'}, 'label column')]:
        with pytest.raises(ValueError, match=match):
            a.create_figure('cnv_plot', inputs={'key': 'cnv'}, params=bad)
    rec = a.create_figure('cnv_plot', inputs={'key': 'cnv'}, params={'group_by': 'group'})
    with pytest.raises(ValueError, match='label column'):
        a.figure_data(rec['id'], params_override={'group_by': 'cnv_score'})
    with pytest.raises(ValueError, match='label column'):
        a.update_figure(rec['id'], params={'group_by': 'cnv_score'})
    # Too many groups to draw.
    a.adata.obs['barcode'] = [f'c{i}' for i in range(N_CELLS)]
    with pytest.raises(ValueError, match='groups'):
        a.figure_data(rec['id'], params_override={'group_by': 'barcode'})
    # The clone column going away only stops the nesting.
    del a.adata.obs['cnv_clone']
    assert a.figure_data(rec['id'])['clone_column'] is None
    del a.adata.obs['group']
    with pytest.raises(FigureInputMissing):
        a.figure_data(rec['id'])
    rec2 = a.create_figure('cnv_plot', inputs={'key': 'cnv'})
    del a.adata.obsm['X_cnv']
    with pytest.raises(FigureInputMissing):
        a.figure_data(rec2['id'])


def test_a_cnv_heatmap_request_makes_a_cnv_plot_that_draws_as_before():
    # Old analysis records replay create_figure('cnv_heatmap', obs_column=...).
    a = _adaptor()
    _run(a)
    clone = a.create_figure('cnv_heatmap', inputs={'key': 'cnv', 'obs_column': 'cnv_clone'})
    assert clone['kind'] == 'cnv_plot' and 'obs_column' not in clone['inputs']
    assert clone['params']['group_by'] is None and clone['params']['nest_clones'] is True
    other = a.create_figure('cnv_heatmap', inputs={'key': 'cnv', 'obs_column': 'group'})
    assert other['params']['group_by'] == 'group' and other['params']['nest_clones'] is False
    assert other['params']['min_cells'] == 1 and clone['params']['min_cells'] == 1
    plain = a.create_figure('cnv_heatmap', inputs={'key': 'cnv'})
    assert plain['params']['group_by'] is None and plain['params']['nest_clones'] is False
    assert a.figure_data(plain['id'])['levels'] == []


def test_cnv_heatmap_records_in_a_file_are_migrated_on_load():
    a = _adaptor()
    _run(a)
    store = dict(a.adata.uns.get('skopia_figures') or {})
    old = {'id': 'fig_9', 'kind': 'cnv_heatmap', 'title': 'CNV heatmap: cnv by group', 'caption': '',
           'inputs': {'key': 'cnv', 'obs_column': 'group', 'cells': None},
           'params': {'row_mode': 'groups', 'max_rows': 400, 'group_order': 'category', 'vmax': None,
                      'colormap': 'rdbu'}, 'provenance': {}}
    renamed = {**old, 'id': 'fig_10', 'title': 'My CNV figure', 'inputs': {'key': 'cnv', 'obs_column': 'cnv_clone'}}
    store['fig_9'] = json.dumps(old)
    store['fig_10'] = json.dumps(renamed)
    a.adata.uns['skopia_figures'] = store
    b = DataAdaptor('x.h5ad', adata=a.adata)
    fig = b.get_figure('fig_9')
    assert fig['kind'] == 'cnv_plot' and fig['title'] == 'CNV plot: cnv'
    assert fig['inputs'] == {'key': 'cnv', 'cells': None}
    assert fig['params']['group_by'] == 'group' and fig['params']['nest_clones'] is False
    assert fig['params']['row_mode'] == 'groups'
    # Every group was drawn before the floor existed; a migrated figure keeps that.
    assert fig['params']['min_cells'] == 1
    assert b.figure_data('fig_9')['row_groups'] == list(a.adata.obs['group'].cat.categories)
    kept = b.get_figure('fig_10')
    assert kept['title'] == 'My CNV figure' and kept['params']['nest_clones'] is True


# ---------- routes ----------

def _install():
    a = _adaptor()
    routes.set_adaptor(a, slot='primary')
    return a


def test_status_and_results_routes():
    _install()
    c = TestClient(app)
    res = c.get('/api/cnv/status')
    assert res.status_code == 200 and res.json()['n_cells'] == N_CELLS
    assert c.get('/api/cnv/results').json() == {'results': []}


def test_run_route_is_a_task_and_bad_input_is_400():
    _install()
    c = TestClient(app)
    bad = c.post('/api/cnv', json={**DEFAULTS, 'reference_column': 'nope'})
    assert bad.status_code == 400 and 'reference_column' in bad.json()['detail']
    res = c.post('/api/cnv', json=DEFAULTS)
    assert res.status_code == 202
    task_id = res.json()['task_id']
    for _ in range(300):
        st = c.get(f'/api/tasks/{task_id}').json()
        if st['status'] in ('completed', 'failed'):
            break
        time.sleep(0.05)
    assert st['status'] == 'completed', st
    assert st['result']['clone_column'] == 'cnv_clone'
    out = c.get('/api/cnv/results').json()['results']
    assert [r['key'] for r in out] == ['cnv'] and 'windows' not in out[0]   # summary, not the whole record
    assert out[0]['n_windows'] == st['result']['n_windows']


# ---------- persistence ----------

def test_results_survive_an_h5ad_round_trip(tmp_path):
    a = _adaptor()
    _run(a)
    a.create_figure('cnv_plot', inputs={'key': 'cnv'})
    path = tmp_path / 'out.h5ad'
    a.adata.write_h5ad(path)
    b = DataAdaptor('x.h5ad', adata=anndata.read_h5ad(path))
    assert [r['key'] for r in b.cnv_results()] == ['cnv']
    assert b.adata.obsm['X_cnv'].shape == a.adata.obsm['X_cnv'].shape
    assert list(b.adata.obs['cnv_clone'].cat.categories) == list(a.adata.obs['cnv_clone'].cat.categories)
    fig = b.list_figures()[0]
    data = b.figure_data(fig['id'])
    assert data['kind'] == 'cnv_plot' and len(data['column_groups']) == N_CHROM


# ---------- benchmark-driven additions (2026-10-13) ----------

def test_small_reference_categories_do_not_set_bounds():
    # B (60 cells) is a reference category but below min_reference_cells, so it
    # no longer hides its own chr4 loss inside the bounds.
    a = _adaptor()
    r = _run(a, reference_categories=['normal', 'B'], min_reference_cells=70)
    rec = json.loads(a.adata.uns['skopia_cnv']['cnv'])
    assert rec['reference']['categories'] == ['normal', 'B']
    assert rec['reference']['bounds_categories'] == ['normal']
    assert rec['reference']['pooled'] is False
    assert any('B' in w and '70' in w for w in r['warnings'])
    chrom = a.adata.obsm['X_cnv_chrom']
    j = [c['name'] for c in rec['chromosomes']].index('chr4')
    b = (a.adata.obs['group'] == 'B').to_numpy()
    assert chrom[b, j].mean() < -0.1
    # B cells still count as reference cells in the clone summary.
    assert rec['clones'][0]['reference_fraction'] > 0.9


def test_all_small_reference_categories_are_pooled():
    a = _adaptor()
    r = _run(a, reference_categories=['normal', 'B'], min_reference_cells=500)
    rec = json.loads(a.adata.uns['skopia_cnv']['cnv'])
    assert rec['reference']['bounds_categories'] == []
    assert rec['reference']['pooled'] is True
    assert any('pooled' in w.lower() for w in r['warnings'])
    # A pooled mean is one reference row: A's chr2 gain is still found.
    chrom = a.adata.obsm['X_cnv_chrom']
    j = [c['name'] for c in rec['chromosomes']].index('chr2')
    assert chrom[(a.adata.obs['group'] == 'A').to_numpy(), j].mean() > 0.1


def test_lineage_genes_are_excluded_by_default():
    ad = _adata()
    names = list(ad.var_names)
    names[5], names[200] = 'IGHG1', 'TRAC'
    ad.var_names = names
    a = DataAdaptor('x.h5ad', adata=ad)
    r = _run(a)
    assert r['n_genes_lineage_excluded'] == 2
    assert r['n_genes_used'] == N_CHROM * GENES_PER_CHROM - 2 - r['n_genes_filtered']
    a2 = DataAdaptor('x.h5ad', adata=_adata())
    a2.adata.var_names = names
    r2 = _run(a2, exclude_lineage_genes=False)
    assert r2['n_genes_lineage_excluded'] == 0
    assert r2['n_genes_used'] == N_CHROM * GENES_PER_CHROM - r2['n_genes_filtered']


def test_clones_are_called_on_the_unthresholded_matrix():
    # A noise threshold that zeroes everything leaves the stored matrix empty
    # but must not destroy the clone structure.
    from sklearn.metrics import adjusted_rand_score
    a = _adaptor()
    r = _run(a, noise_threshold=100.0)
    assert np.all(a.adata.obsm['X_cnv'] == 0)
    assert adjusted_rand_score(a.adata.obs['group'], a.adata.obs['cnv_clone']) > 0.9
    assert r['n_clones'] if 'n_clones' in r else True


def test_defaults_agree_between_adaptor_route_and_record():
    import inspect
    sig = inspect.signature(DataAdaptor.prepare_cnv)
    req = routes.CnvRequest().model_dump()
    for name, p in sig.parameters.items():
        if name in req:
            assert req[name] == p.default, name
    assert sig.parameters['min_mean'].default == 0.02
    assert sig.parameters['resolution'].default == 0.5
    assert sig.parameters['min_reference_cells'].default == cnv.MIN_REFERENCE_CELLS == 50
    assert sig.parameters['exclude_lineage_genes'].default is True
