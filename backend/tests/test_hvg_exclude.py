"""Highly Variable Genes with genes left out.

``exclude_columns`` names boolean .var columns (the Cell cycle step's
``cell_cycle_related``) whose genes may not be selected. The contract is the
gene subset's, from the other side: the flags equal scanpy's own call on the
remaining genes, an excluded gene is never highly variable, the preview flags
what the run writes, and the code export reproduces the column.
"""
import anndata
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from fastapi.testclient import TestClient
from scipy.sparse import csr_matrix

from skopia.adaptor import DataAdaptor
from skopia.api import routes
from skopia.codegen import EXACT, SKOPIA, translate
from skopia.main import app


def _adata(n_cells=240, n_genes=120):
    rng = np.random.default_rng(0)
    rates = rng.gamma(0.6, 2.0, size=n_genes)
    counts = rng.poisson(rates, size=(n_cells, n_genes)).astype(np.float32)
    counts[:, :5] = 0
    ad = anndata.AnnData(X=csr_matrix(counts))
    ad.var_names = [f'g{i}' for i in range(n_genes)]
    ad.obs_names = [f'c{i}' for i in range(n_cells)]
    X = counts / np.maximum(counts.sum(1, keepdims=True), 1) * 1e4
    ad.X = csr_matrix(np.log1p(X).astype(np.float32))
    ad.obs['sample'] = pd.Categorical(np.where(np.arange(n_cells) % 2 == 0, 'a', 'b'))
    cycle = np.zeros(n_genes, dtype=bool)
    cycle[5::4] = True
    ad.var['cell_cycle_related'] = cycle
    stress = np.zeros(n_genes, dtype=bool)
    stress[6::7] = True
    ad.var['stress'] = stress
    ad.var['analysis_genes'] = np.arange(n_genes) < 100
    return ad


def _adaptor(ad=None):
    return DataAdaptor('x.h5ad', adata=ad if ad is not None else _adata())


PARAMS = dict(flavor='seurat', n_top_genes=20, min_mean=0.0125, max_mean=3.0, min_disp=0.5)


def _scanpy_on(ad, genes_mask):
    sub = ad[:, genes_mask].copy()
    sc.pp.highly_variable_genes(sub, **PARAMS)
    return ad.var_names.isin(sub.var_names[sub.var['highly_variable'].values])


def test_excluded_genes_are_never_selected_and_the_rest_is_scanpys_choice():
    ad = _adata()
    cycle = ad.var['cell_cycle_related'].values
    a = _adaptor(ad.copy())
    out = a.run_highly_variable_genes(exclude_columns=['cell_cycle_related'], **PARAMS)
    hv = a.adata.var['highly_variable'].values.astype(bool)
    assert not hv[cycle].any()
    np.testing.assert_array_equal(hv, _scanpy_on(ad, ~cycle))
    assert hv.sum() == 20 == out['n_highly_variable']
    assert out['n_genes_excluded'] == int(cycle.sum())
    assert out['n_genes_considered'] == int((~cycle).sum())
    # The exclusion changes the answer, or this test proves nothing.
    whole = ad.copy()
    sc.pp.highly_variable_genes(whole, **PARAMS)
    assert whole.var['highly_variable'].values[cycle].any()
    # The flagged genes stay in the dataset.
    assert a.n_genes == ad.n_vars


def test_several_columns_exclude_their_union_and_combine_with_a_gene_subset():
    ad = _adata()
    gone = ad.var['cell_cycle_related'].values | ad.var['stress'].values
    keep = ad.var['analysis_genes'].values & ~gone
    a = _adaptor(ad.copy())
    out = a.run_highly_variable_genes(
        gene_subset='analysis_genes', exclude_columns=['cell_cycle_related', 'stress'], **PARAMS)
    hv = a.adata.var['highly_variable'].values.astype(bool)
    np.testing.assert_array_equal(hv, _scanpy_on(ad, keep))
    assert out['n_genes_considered'] == int(keep.sum())
    # Counted among the genes the subset allowed.
    assert out['n_genes_excluded'] == int((ad.var['analysis_genes'].values & gone).sum())


def test_no_exclusion_runs_and_records_as_before():
    a = _adaptor()
    out = a.run_highly_variable_genes(**PARAMS)
    assert 'n_genes_excluded' not in out
    assert 'exclude_columns' not in a.analysis_record.steps[-1].params
    b = _adaptor()
    b.run_highly_variable_genes(exclude_columns=[], **PARAMS)
    np.testing.assert_array_equal(
        a.adata.var['highly_variable'].values, b.adata.var['highly_variable'].values)
    assert 'exclude_columns' not in b.analysis_record.steps[-1].params


def test_the_run_is_recorded_with_its_exclusion():
    a = _adaptor()
    a.run_highly_variable_genes(exclude_columns=['cell_cycle_related'], **PARAMS)
    step = a.analysis_record.steps[-1]
    assert step.params['exclude_columns'] == ['cell_cycle_related']
    assert step.result['n_genes_excluded'] == int(a.adata.var['cell_cycle_related'].sum())


def test_a_split_run_excludes_in_every_group_and_in_the_union():
    ad = _adata()
    cycle = ad.var['cell_cycle_related'].values
    a = _adaptor(ad.copy())
    out = a.run_highly_variable_genes(
        split_by='sample', add_union=True, exclude_columns=['cell_cycle_related'], **PARAMS)
    for col in ('highly_variable__a', 'highly_variable__b', 'highly_variable__union'):
        assert col in out['columns']
        assert not a.adata.var[col].values.astype(bool)[cycle].any(), col
    assert a.analysis_record.steps[-1].params['exclude_columns'] == ['cell_cycle_related']
    assert out['n_genes_excluded'] == int(cycle.sum())


def test_a_cell_selection_and_a_named_subset_exclude_too():
    ad = _adata()
    cycle = ad.var['cell_cycle_related'].values
    a = _adaptor(ad.copy())
    a.run_highly_variable_genes(
        active_cell_indices=list(range(0, 240, 2)), exclude_columns=['cell_cycle_related'], **PARAMS)
    assert not a.adata.var['highly_variable'].values.astype(bool)[cycle].any()
    b = _adaptor(ad.copy())
    b.create_cell_subset('half', list(range(120)))
    b.run_highly_variable_genes(cell_subset='half', exclude_columns=['cell_cycle_related'], **PARAMS)
    assert not b.adata.var['highly_variable__half'].values.astype(bool)[cycle].any()


def test_a_column_that_cannot_exclude_is_refused_and_nothing_is_written():
    a = _adaptor()
    with pytest.raises(ValueError, match='nope'):
        a.run_highly_variable_genes(exclude_columns=['nope'], **PARAMS)
    a.adata.var['text'] = 'x'
    with pytest.raises(ValueError, match='text'):
        a.run_highly_variable_genes(exclude_columns=['text'], **PARAMS)
    assert 'highly_variable' not in a.adata.var
    a.adata.var['all'] = True
    with pytest.raises(ValueError, match='no gene'):
        a.run_highly_variable_genes(exclude_columns=['all'], **PARAMS)


def test_the_preview_flags_what_the_run_writes():
    a = _adaptor()
    pre = a.preview_highly_variable_genes(exclude_columns=['cell_cycle_related'], **PARAMS)
    a.run_highly_variable_genes(exclude_columns=['cell_cycle_related'], **PARAMS)
    hv = set(a.adata.var_names[a.adata.var['highly_variable'].values.astype(bool)])
    flagged = {g for g, f in zip(pre['genes'], pre['highly_variable']) if f}
    assert flagged == hv
    cycle = set(a.adata.var_names[a.adata.var['cell_cycle_related'].values])
    assert not cycle & set(pre['genes'])


@pytest.mark.parametrize('path', ['/api/scanpy/highly_variable_genes', '/api/scanpy/highly_variable_genes/preview'])
def test_both_routes_take_the_exclusion(path):
    a = _adaptor()
    routes.set_adaptor(a, slot='primary')
    r = TestClient(app).post(path, json={**PARAMS, 'exclude_columns': ['cell_cycle_related']})
    assert r.status_code == 200, r.text
    bad = TestClient(app).post(path, json={**PARAMS, 'exclude_columns': ['nope']})
    assert bad.status_code == 400


def test_the_export_of_an_exclusion_is_exact_and_reproduces_the_columns():
    ad = _adata()
    a = _adaptor(ad.copy())
    a.run_highly_variable_genes(exclude_columns=['cell_cycle_related', 'stress'], **PARAMS)
    t = translate(a.analysis_record.steps[-1])
    assert t.fidelity == EXACT
    scope = {'adata': ad.copy(), 'sc': sc, 'np': np, 'pd': pd}
    exec('\n'.join(t.code), scope)
    for col in ('highly_variable', 'means', 'dispersions', 'dispersions_norm'):
        np.testing.assert_array_equal(scope['adata'].var[col].values, a.adata.var[col].values, err_msg=col)

    b = _adaptor(ad.copy())
    b.run_highly_variable_genes(gene_subset='analysis_genes', exclude_columns=['cell_cycle_related'], **PARAMS)
    t = translate(b.analysis_record.steps[-1])
    scope = {'adata': ad.copy(), 'sc': sc, 'np': np, 'pd': pd}
    exec('\n'.join(t.code), scope)
    np.testing.assert_array_equal(
        scope['adata'].var['highly_variable'].values, b.adata.var['highly_variable'].values)


def test_the_export_of_a_split_run_keeps_the_exclusion_in_the_adaptor_call():
    a = _adaptor()
    a.run_highly_variable_genes(split_by='sample', exclude_columns=['cell_cycle_related'], **PARAMS)
    t = translate(a.analysis_record.steps[-1])
    assert t.fidelity == SKOPIA
    assert "exclude_columns=['cell_cycle_related']" in t.code[0]


def test_the_summary_names_the_exclusion():
    a = _adaptor()
    a.run_highly_variable_genes(exclude_columns=['cell_cycle_related'], **PARAMS)
    assert 'cell_cycle_related' in translate(a.analysis_record.steps[-1]).summary
    b = _adaptor()
    b.run_highly_variable_genes(split_by='sample', exclude_columns=['cell_cycle_related'], **PARAMS)
    assert 'cell_cycle_related' in translate(b.analysis_record.steps[-1]).summary
