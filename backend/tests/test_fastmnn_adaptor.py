"""fastMNN through the adaptor and the routes: what lands in .obsm / .uns,
how the merge order is built from the batch and group columns, how a cell
mask or a named subset scopes it, and what crosses the API."""
from __future__ import annotations

import inspect
import json
import time
import warnings

import anndata
import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient
from scipy.sparse import csr_matrix

from skopia import fastmnn as fm
from skopia.adaptor import DataAdaptor
from skopia.api import routes
from skopia.main import app

N_GENES = 150
#: sample -> (stage, cells of each of the three cell types)
SAMPLES = {
    's1': ('E7.0', (60, 60, 0)),
    's2': ('E7.0', (90, 90, 0)),
    's3': ('E7.5', (70, 70, 40)),
    's4': ('E8.0', (0, 80, 80)),
    's5': ('E8.0', (0, 50, 50)),
}


def _adata(seed: int = 0, counts: bool = False):
    """Five samples over three stages. Each sample adds its own offset to
    every gene; the early stage has no type 2 and the late one no type 0, so
    neighbouring stages share cell types and the two ends share only one."""
    rng = np.random.default_rng(seed)
    programs = rng.gamma(2.0, 1.0, size=(3, N_GENES))
    programs[0, :40] += 5
    programs[1, 40:80] += 5
    programs[2, 80:120] += 5
    rows, sample, stage, kind = [], [], [], []
    for name, (st, per_type) in SAMPLES.items():
        offset = rng.normal(0, 1.2, size=N_GENES)
        for t, n in enumerate(per_type):
            if n == 0:
                continue
            rows.append(np.clip(programs[t] + offset + rng.normal(0, 0.7, size=(n, N_GENES)), 0, None))
            sample += [name] * n
            stage += [st] * n
            kind += [f'type{t}'] * n
    lam = np.vstack(rows)
    if counts:
        X = rng.poisson(lam * 3).astype(np.float32)
    else:
        # Log-normalized, as Normalize Total + Log1p leave it.
        c = rng.poisson(lam * 3).astype(np.float64)
        X = np.log1p(c / c.sum(axis=1, keepdims=True) * 1e4).astype(np.float32)
    ad = anndata.AnnData(X=csr_matrix(X))
    ad.var_names = [f'g{i}' for i in range(N_GENES)]
    ad.obs_names = [f'c{i}' for i in range(X.shape[0])]
    ad.obs['sample'] = pd.Categorical(sample, categories=list(SAMPLES))
    ad.obs['stage'] = stage                       # a string column: natural order
    ad.obs['celltype'] = pd.Categorical(kind)
    ad.obs['depth'] = np.asarray(X.sum(axis=1)).ravel()
    ad.var['highly_variable'] = np.arange(N_GENES) < 120
    return ad


def _adaptor(**kw):
    return DataAdaptor("x.h5ad", adata=_adata(**kw))


def _run(a, **kw):
    kw.setdefault('batch_key', 'sample')
    kw.setdefault('d', 10)
    compute_fn, apply_fn = a.prepare_fastmnn(**kw)
    return apply_fn(compute_fn())


def _mixing(coords, labels, k=20):
    """Mean share of a cell's k nearest neighbors carrying another label."""
    from sklearn.neighbors import NearestNeighbors
    idx = NearestNeighbors(n_neighbors=k + 1).fit(coords).kneighbors(coords)[1][:, 1:]
    return float(np.mean(labels[idx] != labels[:, None]))


# --------------------------------------------------------------------------
# What a run writes
# --------------------------------------------------------------------------

def test_writes_the_corrected_embedding_and_a_record_and_leaves_x_alone():
    a = _adaptor()
    before = a.adata.X.copy()

    out = _run(a)

    emb = a.adata.obsm['X_fastmnn']
    assert emb.shape == (a.n_cells, 10) and emb.dtype == np.float32
    assert np.isfinite(emb).all()
    assert (a.adata.X != before).nnz == 0
    assert out['status'] == 'completed' and out['embedding_name'] == 'X_fastmnn'
    assert out['n_cells'] == a.n_cells and out['n_batches'] == 5 and out['d'] == 10
    assert out['n_genes_used'] == 120 and out['gene_subset_type'] == 'highly_variable (auto)'
    assert 0 < out['variance_explained'] <= 1
    assert [b['label'] for b in out['batches']] == ['s1', 's2', 's3', 's4', 's5']
    assert [b['n_cells'] for b in out['batches']] == [120, 180, 180, 160, 100]
    assert all(b['max_lost_var'] is not None and 0 <= b['max_lost_var'] < 1 for b in out['batches'])
    assert len(out['merges']) == 4
    first = out['merges'][0]
    assert first['left'] == ['s1'] and first['right'] == ['s2']
    assert set(first['lost_var']) == {'s1', 's2'} and first['n_pairs'] > 0
    json.dumps(out)                                   # crosses the API as it is

    record = json.loads(a.adata.uns['skopia_fastmnn']['X_fastmnn'])
    assert record['key'] == 'X_fastmnn' and record['batch_key'] == 'sample'
    assert record['params']['merge_tree'] == [[[['s1', 's2'], 's3'], 's4'], 's5']
    assert record['merges'] == out['merges']
    assert [r['key'] for r in a.fastmnn_results()] == ['X_fastmnn']
    assert a.get_schema()['integrations'] == [
        {'key': 'X_fastmnn', 'n_dims': 10, 'batch_key': 'sample', 'cell_subset': None}]
    step = a.analysis_record.steps[-1]
    assert step.action == 'fastmnn' and step.result['embedding_name'] == 'X_fastmnn'


def test_samples_mix_within_a_cell_type_and_cell_types_stay_apart():
    a = _adaptor()
    a.run_pca(n_comps=30)
    sample = a.adata.obs['sample'].astype(str).to_numpy()
    kind = a.adata.obs['celltype'].astype(str).to_numpy()
    shared = kind == 'type1'                        # the one type every sample has

    out = _run(a, d=30)

    # Perfect mixing of these five samples would put 79% of a cell's
    # neighbors in another sample.
    pca, mnn = a.adata.obsm['X_pca'], a.adata.obsm['X_fastmnn']
    assert _mixing(pca[shared], sample[shared]) < 0.15
    assert _mixing(mnn[shared], sample[shared]) > 0.6
    assert _mixing(mnn, kind, k=15) < 0.02
    # Sample offsets unrelated to cell type: little of any sample's own
    # variance lies along them, so nothing is flagged.
    assert max(b['max_lost_var'] for b in out['batches']) < 0.1
    assert out['notes'] == []


def test_neighbors_runs_on_the_integrated_embedding():
    """No PCA was run: the integrated embedding is the representation."""
    a = _adaptor()
    assert a.check_prerequisites('neighbors') == {'satisfied': False, 'missing': ['pca']}
    _run(a)
    assert a.check_prerequisites('neighbors')['satisfied']
    # Left on the default source, scanpy would compute a PCA of its own.
    with pytest.raises(ValueError, match=r"no PCA\. Pick the integrated embedding \(X_fastmnn\)"):
        a.run_neighbors(n_neighbors=10)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        out = a.run_neighbors(n_neighbors=10, use_rep='X_fastmnn')
    assert out['status'] == 'completed'
    assert a.adata.uns['neighbors']['params']['use_rep'] == 'X_fastmnn'
    assert a.adata.obsp['connectivities'].shape == (a.n_cells, a.n_cells)
    assert 'X_pca' not in a.adata.obsm


def test_a_rerun_replaces_the_embedding_and_another_name_sits_beside_it():
    a = _adaptor()
    _run(a)
    _run(a, d=6)
    assert a.adata.obsm['X_fastmnn'].shape[1] == 6
    _run(a, key_added='by stage', batch_key='stage')
    assert sorted(r['key'] for r in a.fastmnn_results()) == ['X_by_stage', 'X_fastmnn']
    # A record whose embedding is gone is not listed.
    del a.adata.obsm['X_by_stage']
    assert [r['key'] for r in a.fastmnn_results()] == ['X_fastmnn']
    assert [i['key'] for i in a.get_schema()['integrations']] == ['X_fastmnn']


# --------------------------------------------------------------------------
# Merge order
# --------------------------------------------------------------------------

def test_a_given_order_makes_its_first_batch_the_first_reference():
    a = _adaptor()
    out = _run(a, merge_order=['s5', 's4', 's3', 's2', 's1'])
    assert out['merge_tree'] == [[[['s5', 's4'], 's3'], 's2'], 's1']
    assert out['merges'][0]['left'] == ['s5']
    with pytest.raises(ValueError, match='every batch exactly once'):
        a.prepare_fastmnn(batch_key='sample', merge_order=['s1', 's2'])


def test_a_group_column_merges_each_stage_first_then_the_stages_in_the_order_given():
    a = _adaptor()
    out = _run(a, group_key='stage', group_order=['E8.0', 'E7.5', 'E7.0'])

    # Within a stage the larger sample is the reference (s4 160 > s5 100; s2 180 > s1 120).
    assert out['merge_tree'] == [[['s4', 's5'], 's3'], ['s2', 's1']]
    assert out['group_key'] == 'stage'
    assert [b['group'] for b in out['batches']] == ['E7.0', 'E7.0', 'E7.5', 'E8.0', 'E8.0']
    assert sorted((tuple(m['left']), tuple(m['right'])) for m in out['merges']) == sorted([
        (('s2',), ('s1',)), (('s4',), ('s5',)), (('s4', 's5'), ('s3',)), (('s4', 's5', 's3'), ('s2', 's1'))])
    # Unordered, the groups go in the column's own order: a string column sorts
    # with its numbers read as numbers.
    assert _run(a, group_key='stage')['merge_tree'] == [[['s2', 's1'], 's3'], ['s4', 's5']]


def test_a_batch_spread_over_two_groups_is_refused_by_name():
    a = _adaptor()
    stage = a.adata.obs['stage'].to_numpy().astype(object)
    stage[np.where(a.adata.obs['sample'] == 's3')[0][:5]] = 'E8.0'
    a.adata.obs['stage'] = stage
    with pytest.raises(ValueError, match=r"'s3' has cells in 2 groups of 'stage' \(E7.5, E8.0\)"):
        a.prepare_fastmnn(batch_key='sample', group_key='stage')
    with pytest.raises(ValueError, match='must differ from the batch column'):
        a.prepare_fastmnn(batch_key='sample', group_key='sample')


def test_numbers_in_labels_sort_as_numbers():
    labels = ['E10.5', 'E9.5', 'E11.5', 'E9.75', 'adult']
    assert sorted(labels, key=DataAdaptor._natural_key) == ['adult', 'E9.5', 'E9.75', 'E10.5', 'E11.5']
    assert sorted(['s10', 's2', 's1'], key=DataAdaptor._natural_key) == ['s1', 's2', 's10']


def test_the_recorded_tree_replays_the_run_exactly():
    a = _adaptor()
    _run(a, group_key='stage', group_order=['E8.0', 'E7.5', 'E7.0'])
    first = a.adata.obsm['X_fastmnn'].copy()
    params = json.loads(a.adata.uns['skopia_fastmnn']['X_fastmnn'])['params']

    b = _adaptor()
    compute_fn, apply_fn = b.prepare_fastmnn(**params)
    apply_fn(compute_fn())

    assert np.array_equal(b.adata.obsm['X_fastmnn'], first)
    assert set(params) <= set(inspect.signature(DataAdaptor.prepare_fastmnn).parameters)


def test_auto_merge_records_the_order_it_found():
    a = _adaptor()
    out = _run(a, auto_merge=True, merge_order=['s5', 's4', 's3', 's2', 's1'])
    assert out['auto_merge'] is True
    assert sorted(fm.tree_leaves(out['merge_tree'])) == ['s1', 's2', 's3', 's4', 's5']
    record = json.loads(a.adata.uns['skopia_fastmnn']['X_fastmnn'])
    assert record['params']['merge_tree'] is None and record['params']['auto_merge'] is True
    assert record['merge_tree'] == out['merge_tree']


def test_the_exported_code_replays_the_recorded_tree_and_says_what_was_done():
    from skopia.codegen import translate

    a = _adaptor()
    _run(a, group_key='stage', group_order=['E8.0', 'E7.5', 'E7.0'])
    t = translate(a.analysis_record.steps[-1])

    code = '\n'.join(t.code)
    compile(code, '<fastmnn>', 'exec')
    assert 'prepare_fastmnn(' in code and "batch_key='sample'" in code
    assert "merge_tree=[[['s4', 's5'], 's3'], ['s2', 's1']]" in code
    assert t.summary.startswith(
        "fastMNN integration of 5 batches of `.obs['sample']`, merged within each `.obs['stage']` first: "
        "10 components of a multi-batch PCA on 120 genes (highly_variable (auto)), cosine-normalized, k = 20, "
        "merged as ((s4 + s5) + s3) + (s2 + s1). Corrected coordinates of 740 cells in `.obsm['X_fastmnn']`; "
        "the expression matrix is unchanged. The largest share of a batch's variance removed in one merge was ")


# --------------------------------------------------------------------------
# Genes and values
# --------------------------------------------------------------------------

def test_gene_subset_defaults_to_the_highly_variable_genes_and_can_be_every_gene():
    a = _adaptor()
    assert _run(a)['n_genes_used'] == 120
    every = _run(a, use_all_genes=True)
    assert every['n_genes_used'] == N_GENES and every['gene_subset_type'] == 'all'
    a.adata.var['first60'] = np.arange(N_GENES) < 60
    both = _run(a, gene_subset={'columns': ['highly_variable', 'first60'], 'operation': 'intersection'})
    assert both['n_genes_used'] == 60
    del a.adata.var['highly_variable']
    assert _run(a)['n_genes_used'] == N_GENES


def test_genes_pooled_from_per_batch_runs_lead_the_default():
    # Highly Variable Genes run within each sample writes one column per
    # sample and their union, and may write no plain `highly_variable` at
    # all (his E11 to E18 time course did not): the union is the gene set an
    # integration wants, so a run that names none must find it.
    a = _adaptor()
    a.adata.var['highly_variable__union'] = np.arange(N_GENES) < 100

    assert a.fastmnn_plan()['default_gene_subset'] == 'highly_variable__union'
    out = _run(a)
    assert out['n_genes_used'] == 100 and out['gene_subset_type'] == 'highly_variable__union (auto)'

    del a.adata.var['highly_variable']
    assert a.fastmnn_plan()['default_gene_subset'] == 'highly_variable__union'
    assert _run(a)['n_genes_used'] == 100


def test_the_gene_panel_mask_does_not_change_the_embedding():
    a, b = _adaptor(), _adaptor()
    b.adata.var['shown'] = np.arange(N_GENES) < 30
    b.set_gene_mask(['shown'], [])
    assert int(b._visible_gene_mask.sum()) == 30
    _run(a)
    _run(b)
    assert np.array_equal(a.adata.obsm['X_fastmnn'], b.adata.obsm['X_fastmnn'])


def test_raw_counts_are_refused_and_a_layer_can_be_read_instead():
    a = _adaptor(counts=True)
    with pytest.raises(ValueError, match=r"\.X holds raw counts\. Run Normalize Total and Log1p first"):
        a.prepare_fastmnn(batch_key='sample')
    a.adata.layers['lognorm'] = _adata().X
    out = _run(a, layer='lognorm')
    assert out['notes'] == []
    assert json.loads(a.adata.uns['skopia_fastmnn']['X_fastmnn'])['params']['layer'] == 'lognorm'
    with pytest.raises(ValueError, match="Layer 'nope' not found"):
        a.prepare_fastmnn(batch_key='sample', layer='nope')


def test_more_components_than_the_data_allow_are_cut_and_said_so():
    a = _adaptor()
    a.adata.var['few'] = np.arange(N_GENES) < 8
    out = _run(a, gene_subset='few', d=50)
    assert out['d'] == 7 and a.adata.obsm['X_fastmnn'].shape[1] == 7
    assert out['notes'][0] == '50 components were asked for; the data allow 7.'


# --------------------------------------------------------------------------
# Scope
# --------------------------------------------------------------------------

def test_a_cell_mask_integrates_those_cells_and_leaves_the_rest_empty():
    a = _adaptor()
    keep = np.where(a.adata.obs['stage'].isin(['E7.0', 'E7.5']))[0]

    out = _run(a, active_cell_indices=keep.tolist())

    emb = a.adata.obsm['X_fastmnn']
    assert out['n_cells'] == len(keep) and out['n_batches'] == 3
    assert np.isfinite(emb[keep]).all()
    assert np.isnan(np.delete(emb, keep, axis=0)).all()
    assert a.analysis_record.steps[-1].selection is not None


def test_a_named_subset_gets_its_own_embedding_and_its_delete_takes_it():
    a = _adaptor()
    _run(a)
    keep = np.where(a.adata.obs['stage'].isin(['E7.5', 'E8.0']))[0]
    a.create_cell_subset('late', keep.tolist())

    out = _run(a, cell_subset='late')

    assert out['embedding_name'] == 'X_fastmnn_late' and out['cell_subset'] == 'late'
    assert np.isnan(np.delete(a.adata.obsm['X_fastmnn_late'], keep, axis=0)).all()
    assert np.isfinite(a.adata.obsm['X_fastmnn']).all()          # the dataset's own is untouched
    (summary,) = [s for s in a.list_cell_subsets() if s['name'] == 'late']
    assert summary['derived']['fastmnn'] == ['X_fastmnn_late']
    assert 'X_fastmnn_late' in summary['embeddings']
    assert {i['key']: i['cell_subset'] for i in a.get_schema()['integrations']} == {
        'X_fastmnn': None, 'X_fastmnn_late': 'late'}

    a.delete_cell_subset('late', drop_derived=True)

    assert 'X_fastmnn_late' not in a.adata.obsm
    assert list(a.adata.uns['skopia_fastmnn']) == ['X_fastmnn']
    assert 'X_fastmnn' in a.adata.obsm


def test_the_apply_step_refuses_a_dataset_whose_cells_changed():
    a = _adaptor()
    compute_fn, apply_fn = a.prepare_fastmnn(batch_key='sample', d=10)
    result = compute_fn()
    a.adata = a.adata[:-5].copy()
    with pytest.raises(ValueError, match='changed'):
        apply_fn(result)


# --------------------------------------------------------------------------
# Refusals
# --------------------------------------------------------------------------

def test_unusable_requests_are_refused_before_anything_runs():
    a = _adaptor()
    a.adata.obsm['X_other'] = np.zeros((a.n_cells, 2), dtype=np.float32)
    with pytest.raises(ValueError, match="column 'nope' not found"):
        a.prepare_fastmnn(batch_key='nope')
    with pytest.raises(ValueError, match="'depth' is not a label column"):
        a.prepare_fastmnn(batch_key='depth')
    with pytest.raises(ValueError, match="PCA's own namespace"):
        a.prepare_fastmnn(batch_key='sample', key_added='pca_mnn')
    with pytest.raises(ValueError, match=r"obsm\['X_other'\] already exists and is not a fastMNN result"):
        a.prepare_fastmnn(batch_key='sample', key_added='other')
    with pytest.raises(ValueError, match='k must be at least 1'):
        a.prepare_fastmnn(batch_key='sample', k=0)
    with pytest.raises(ValueError, match=r'fewer than k = 150 cells: s1 \(120\), s5 \(100\)'):
        a.prepare_fastmnn(batch_key='sample', k=150)
    with pytest.raises(ValueError, match='at least two batches'):
        a.prepare_fastmnn(batch_key='sample',
                          active_cell_indices=np.where(a.adata.obs['sample'] == 's1')[0].tolist())
    assert 'skopia_fastmnn' not in a.adata.uns


def test_cells_without_a_batch_are_counted_in_the_refusal():
    a = _adaptor()
    sample = a.adata.obs['sample'].astype(object)
    sample.iloc[:7] = np.nan
    a.adata.obs['sample'] = pd.Categorical(sample, categories=list(SAMPLES))
    with pytest.raises(ValueError, match="7 of the cells have no value in 'sample'"):
        a.prepare_fastmnn(batch_key='sample')
    # Left out by the mask, the rest run.
    out = _run(a, active_cell_indices=list(range(7, a.n_cells)))
    assert out['n_cells'] == a.n_cells - 7


# --------------------------------------------------------------------------
# The dialog's preview
# --------------------------------------------------------------------------

def test_plan_lists_what_the_dialog_offers_and_the_batches_of_a_column():
    a = _adaptor()
    a.adata.obs['barcode'] = [f'bc{i}' for i in range(a.n_cells)]
    a.adata.obs['one'] = 'x'

    plan = a.fastmnn_plan()

    assert plan['n_cells'] == a.n_cells
    assert plan['label_columns'] == [
        {'name': 'sample', 'n_labels': 5}, {'name': 'stage', 'n_labels': 3}, {'name': 'celltype', 'n_labels': 3}]
    assert plan['gene_columns'] == [{'name': 'highly_variable', 'n_genes': 120}]
    assert plan['default_gene_subset'] == 'highly_variable' and plan['x_scale'] == 'log_normalized'
    assert plan['suggested_batch_key'] is None and plan['default_key'] == 'fastmnn'
    assert plan['batches'] == [] and plan['error'] is None

    plan = a.fastmnn_plan(batch_key='sample', group_key='stage')
    assert plan['batches'] == [
        {'label': 's1', 'n_cells': 120, 'group': 'E7.0'}, {'label': 's2', 'n_cells': 180, 'group': 'E7.0'},
        {'label': 's3', 'n_cells': 180, 'group': 'E7.5'}, {'label': 's4', 'n_cells': 160, 'group': 'E8.0'},
        {'label': 's5', 'n_cells': 100, 'group': 'E8.0'}]
    assert plan['groups'] == ['E7.0', 'E7.5', 'E8.0'] and plan['error'] is None
    assert plan['merge_tree'] == [[['s2', 's1'], 's3'], ['s4', 's5']]


def test_plan_shows_the_tree_the_run_will_merge():
    a = _adaptor()
    asked = dict(batch_key='sample', group_key='stage', group_order=['E8.0', 'E7.5', 'E7.0'])

    plan = a.fastmnn_plan(**asked)

    assert plan['merge_tree'] == _run(a, **asked)['merge_tree'] == [[['s4', 's5'], 's3'], ['s2', 's1']]
    assert a.fastmnn_plan(batch_key='sample', merge_order=['s3', 's1', 's2', 's5', 's4'])['merge_tree'] == [
        [[['s3', 's1'], 's2'], 's5'], 's4']
    # The dialog asks again on every reorder and skips the matrix read then.
    assert a.fastmnn_plan(batch_key='sample', assess_scale=False)['x_scale'] is None
    # An automatic order is only known once it has run.
    assert a.fastmnn_plan(batch_key='sample', auto_merge=True)['merge_tree'] is None
    stale = a.fastmnn_plan(batch_key='sample', merge_order=['s1', 'gone'])
    assert stale['merge_tree'] is None and 'every batch exactly once' in stale['error']


def test_plan_reports_a_problem_beside_the_batches_instead_of_raising():
    a = _adaptor()
    plan = a.fastmnn_plan(batch_key='sample', k=150)
    assert len(plan['batches']) == 5
    assert 'fewer than k = 150 cells: s1 (120), s5 (100)' in plan['error']
    assert "Each batch must sit in one group" in a.fastmnn_plan(batch_key='stage', group_key='sample')['error']


def test_plan_suggests_the_sample_column_of_a_combined_dataset_and_follows_the_mask():
    a = _adaptor()
    a.adata.uns['skopia_combine'] = {'mode': 'inner', 'labels': list(SAMPLES)}
    keep = np.where(a.adata.obs['stage'] == 'E8.0')[0].tolist()

    plan = a.fastmnn_plan(batch_key='sample', active_cell_indices=keep)

    assert plan['suggested_batch_key'] == 'sample'
    assert plan['n_cells'] == 260
    assert [b['label'] for b in plan['batches']] == ['s4', 's5']
    # 'stage' has one label among these cells, so it is not offered.
    assert [c['name'] for c in plan['label_columns']] == ['sample', 'celltype']


# --------------------------------------------------------------------------
# Routes
# --------------------------------------------------------------------------

def test_defaults_agree_between_adaptor_route_and_module():
    module = inspect.signature(fm.fastmnn).parameters
    adaptor = inspect.signature(DataAdaptor.prepare_fastmnn).parameters
    request = routes.FastMnnRequest(batch_key='sample')
    for name in ('k', 'prop_k', 'd', 'ndist', 'cos_norm', 'min_batch_skip', 'auto_merge', 'seed'):
        assert adaptor[name].default == module[name].default == getattr(request, name), name
    for name in ('merge_order', 'group_key', 'group_order', 'gene_subset', 'use_all_genes', 'layer',
                 'key_added', 'merge_tree', 'cell_subset', 'active_cell_indices'):
        assert adaptor[name].default == getattr(request, name), name
    assert set(routes.FastMnnRequest.model_fields) == set(adaptor) - {'self'}
    assert (fm.DEFAULT_K, fm.DEFAULT_D, fm.DEFAULT_NDIST) == (20, 50, 3.0)


def test_route_runs_as_a_task_and_reports_the_result():
    a = _adaptor()
    a.adata.var['first60'] = np.arange(N_GENES) < 60
    routes.set_adaptor(a, slot='primary')
    try:
        c = TestClient(app)
        plan = c.post('/api/fastmnn/plan', json={'batch_key': 'sample', 'group_key': 'stage'}).json()
        assert len(plan['batches']) == 5 and plan['groups'] == ['E7.0', 'E7.5', 'E8.0']

        res = c.post('/api/fastmnn', json={
            'batch_key': 'sample', 'group_key': 'stage', 'group_order': ['E8.0', 'E7.5', 'E7.0'], 'd': 8,
            # The shape the gene-subset pills send once two are lit.
            'gene_subset': {'columns': ['highly_variable', 'first60'], 'operation': 'union'}})
        assert res.status_code == 202, res.text
        task_id = res.json()['task_id']
        for _ in range(400):
            status = c.get(f'/api/tasks/{task_id}').json()
            if status['status'] != 'running':
                break
            time.sleep(0.05)
        assert status['status'] == 'completed', status
        assert status['result']['embedding_name'] == 'X_fastmnn'
        assert status['result']['merge_tree'] == [[['s4', 's5'], 's3'], ['s2', 's1']]
        assert a.adata.obsm['X_fastmnn'].shape == (a.n_cells, 8)

        assert c.post('/api/fastmnn', json={'batch_key': 'depth'}).status_code == 400
        assert c.post('/api/fastmnn', json={'batch_key': 'sample', 'cell_subset': 'nope'}).status_code == 404
        assert c.post('/api/fastmnn', json={}).status_code == 422
        listed = c.get('/api/fastmnn/results').json()['results']
        assert [r['key'] for r in listed] == ['X_fastmnn']
        assert c.get('/api/schema').json()['integrations'][0]['key'] == 'X_fastmnn'
    finally:
        routes.remove_adaptor('primary')
