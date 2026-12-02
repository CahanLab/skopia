"""Grouping the cells of a heatmap or dot plot by more than one .obs column:
the first column outermost, each ``then_by`` column nested inside it."""
import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient
from scipy.sparse import csr_matrix

from skopia.adaptor import DataAdaptor, FigureInputMissing
from skopia.api import routes
from skopia.heatmap import compute_heatmap_data, nested_codes

GENES = [f'g{i}' for i in range(6)]


def _adata() -> ad.AnnData:
    rng = np.random.default_rng(0)
    n = 240
    X = rng.poisson(2.0, size=(n, len(GENES))).astype(np.float32)
    a = ad.AnnData(csr_matrix(X))
    a.var_names = GENES
    a.obs_names = [f'c{i}' for i in range(n)]
    # Numeric-looking labels whose category order is not the string sort.
    a.obs['cluster'] = pd.Categorical([str(i % 12) for i in range(n)], categories=[str(i) for i in range(12)])
    a.obs['type'] = pd.Categorical(np.where(np.arange(n) < 120, 'stem', 'diff'), categories=['stem', 'diff'])
    # s3 is absent from the stem cells, so stem × s3 must not appear.
    sample = np.array(['s2', 's1', 's3'])[np.arange(n) % 3]
    sample[(np.arange(n) < 120) & (sample == 's3')] = 's1'
    a.obs['sample'] = pd.Categorical(sample, categories=['s1', 's2', 's3'])
    a.obs['batch'] = np.where(np.arange(n) % 2 == 0, 'b', 'a').astype(object)   # a string column
    a.obs['depth'] = rng.random(n)
    a.uns['type_colors'] = ['#111111', '#222222']
    a.uns['sample_colors'] = ['#aa0000', '#00aa00', '#0000aa']
    return a


def _adaptor() -> DataAdaptor:
    return DataAdaptor('x.h5ad', adata=_adata())


# --- the pure rule ------------------------------------------------------------

def test_nested_codes_orders_the_first_level_outermost_and_drops_absent_combinations():
    first = np.array(['b', 'a', 'b', 'a', 'b'])
    second = np.array(['y', 'x', 'x', 'x', 'y'])
    combos, codes = nested_codes([first, second], [['b', 'a'], ['x', 'y']])
    assert combos == [('b', 'x'), ('b', 'y'), ('a', 'x')]
    assert codes.tolist() == [1, 2, 0, 2, 1]


def test_nested_codes_marks_a_cell_outside_a_level_order():
    combos, codes = nested_codes([np.array(['a', 'b', 'c'])], [['a', 'b']])
    assert combos == [('a',), ('b',)]
    assert codes.tolist() == [0, 1, -1]


# --- heatmap ------------------------------------------------------------------

def test_heatmap_follows_the_category_order_of_the_column_not_the_string_sort():
    out = compute_heatmap_data(_adaptor(), GENES, cell_ordering='category', obs_column='cluster')
    assert [g['name'] for g in out['column_groups']] == [str(i) for i in range(12)]
    assert out['then_by'] == []
    assert all('levels' not in g for g in out['column_groups'])


def test_heatmap_nests_the_second_column_inside_the_first():
    a = _adaptor()
    out = compute_heatmap_data(a, GENES, cell_ordering='category', obs_column='type', then_by=['sample'])
    groups = out['column_groups']
    assert [g['levels'] for g in groups] == [
        ['stem', 's1'], ['stem', 's2'], ['diff', 's1'], ['diff', 's2'], ['diff', 's3']]
    assert [g['name'] for g in groups] == ['stem | s1', 'stem | s2', 'diff | s1', 'diff | s2', 'diff | s3']
    assert out['then_by'] == ['sample']
    assert out['group_levels'] == ['type', 'sample']
    # contiguous blocks covering every cell, with the true sizes
    obs = a.adata.obs
    assert [g['start'] for g in groups] == list(np.cumsum([0] + [g['size'] for g in groups[:-1]]))
    for g in groups:
        assert g['size'] == int(((obs['type'] == g['levels'][0]) & (obs['sample'] == g['levels'][1])).sum())
    assert sum(g['size'] for g in groups) == 240


def test_heatmap_group_pick_applies_to_the_first_column_and_keeps_its_order():
    out = compute_heatmap_data(_adaptor(), GENES, cell_ordering='category', obs_column='type',
                               groups=['diff', 'stem'], then_by=['sample'])
    assert [g['levels'] for g in out['column_groups']] == [
        ['diff', 's1'], ['diff', 's2'], ['diff', 's3'], ['stem', 's1'], ['stem', 's2']]
    only = compute_heatmap_data(_adaptor(), GENES, cell_ordering='category', obs_column='type',
                                groups=['diff'], then_by=['sample'])
    assert [g['levels'][0] for g in only['column_groups']] == ['diff'] * 3
    assert only['n_cells'] == 120


def test_heatmap_three_levels_and_a_string_column():
    out = compute_heatmap_data(_adaptor(), GENES, cell_ordering='category', obs_column='type',
                               then_by=['sample', 'batch'])
    levels = [g['levels'] for g in out['column_groups']]
    assert levels[:4] == [['stem', 's1', 'a'], ['stem', 's1', 'b'], ['stem', 's2', 'a'], ['stem', 's2', 'b']]
    assert out['group_levels'] == ['type', 'sample', 'batch']


def test_heatmap_group_columns_gives_one_column_per_combination_with_its_mean():
    a = _adaptor()
    out = compute_heatmap_data(a, ['g0'], cell_ordering='category', obs_column='type', then_by=['sample'],
                               group_columns=True, scale_rows=False)
    assert out['n_bins'] == 5
    assert [g['levels'] for g in out['column_groups']] == [
        ['stem', 's1'], ['stem', 's2'], ['diff', 's1'], ['diff', 's2'], ['diff', 's3']]
    obs = a.adata.obs
    X = a.adata.X.toarray()[:, 0]
    want = [X[((obs['type'] == t) & (obs['sample'] == s)).to_numpy()].mean()
            for t, s in (g['levels'] for g in out['column_groups'])]
    assert np.allclose(out['matrix'][0], want, atol=1e-3)


def test_heatmap_binning_and_similarity_keep_the_levels():
    binned = compute_heatmap_data(_adaptor(), GENES, cell_ordering='category', obs_column='type',
                                  then_by=['sample'], n_bins=60)
    assert [g['levels'] for g in binned['column_groups']][0] == ['stem', 's1']
    assert len(binned['column_groups']) == 5
    sim = compute_heatmap_data(_adaptor(), GENES, cell_ordering='category_then_similarity', obs_column='type',
                               then_by=['sample'])
    assert [g['name'] for g in sim['column_groups']][-1] == 'diff | s3'


def test_heatmap_refuses_then_by_it_cannot_use():
    a = _adaptor()
    with pytest.raises(ValueError, match='category'):
        compute_heatmap_data(a, GENES, cell_ordering='none', then_by=['sample'])
    with pytest.raises(ValueError, match="'nope'"):
        compute_heatmap_data(a, GENES, cell_ordering='category', obs_column='type', then_by=['nope'])
    with pytest.raises(ValueError, match='not a label column'):
        compute_heatmap_data(a, GENES, cell_ordering='category', obs_column='type', then_by=['depth'])
    with pytest.raises(ValueError, match='already'):
        compute_heatmap_data(a, GENES, cell_ordering='category', obs_column='type', then_by=['type'])
    with pytest.raises(ValueError, match='already'):
        compute_heatmap_data(a, GENES, cell_ordering='category', obs_column='type', then_by=['sample', 'sample'])


# --- dot plot -----------------------------------------------------------------

def test_dotplot_groups_by_the_combination_and_colours_by_the_first_column():
    a = _adaptor()
    out = a.dotplot_data(GENES, None, 'type', then_by=['sample'])
    assert out['categories'] == ['stem | s1', 'stem | s2', 'diff | s1', 'diff | s2', 'diff | s3']
    assert out['category_levels'] == [['stem', 's1'], ['stem', 's2'], ['diff', 's1'], ['diff', 's2'], ['diff', 's3']]
    assert out['then_by'] == ['sample']
    assert out['group_levels'] == ['type', 'sample']
    assert out['category_colors'] == ['#111111', '#111111', '#222222', '#222222', '#222222']
    obs = a.adata.obs
    rows = ((obs['type'] == 'diff') & (obs['sample'] == 's3')).to_numpy()
    assert out['n_cells_per_category'][4] == int(rows.sum())
    X = a.adata.X.toarray()
    assert np.allclose(np.array(out['mean'])[:, 4], X[rows].mean(axis=0))
    assert np.allclose(np.array(out['pct'])[:, 4], (X[rows] > 0).mean(axis=0))
    json.dumps(out)


def test_dotplot_without_then_by_is_unchanged():
    out = _adaptor().dotplot_data(GENES, None, 'type')
    assert out['categories'] == ['stem', 'diff']
    assert out['category_levels'] is None and out['then_by'] == []


def test_dotplot_group_pick_and_cluster_order_act_on_the_first_column():
    a = _adaptor()
    out = a.dotplot_data(GENES, None, 'type', groups=['diff'], then_by=['sample'])
    assert out['categories'] == ['diff | s1', 'diff | s2', 'diff | s3']
    # Clustering reorders the first column's groups; the nested ones stay together and in order.
    plain = a.dotplot_data(GENES, None, 'cluster', group_ordering='cluster')
    nested = a.dotplot_data(GENES, None, 'cluster', then_by=['type'], group_ordering='cluster')
    firsts = [lv[0] for lv in nested['category_levels']]
    assert list(dict.fromkeys(firsts)) == plain['categories']
    assert [lv[1] for lv in nested['category_levels'][:2]] == ['stem', 'diff']
    assert nested['group_ordering'] == 'cluster'


def test_dotplot_refuses_a_bad_then_by():
    a = _adaptor()
    with pytest.raises(ValueError, match='not a label column'):
        a.dotplot_data(GENES, None, 'type', then_by=['depth'])
    with pytest.raises(ValueError, match="'nope'"):
        a.dotplot_data(GENES, None, 'type', then_by=['nope'])


# --- routes -------------------------------------------------------------------

def _client(a: DataAdaptor) -> TestClient:
    routes.set_adaptor(a, slot='primary')
    app = FastAPI()
    app.include_router(routes.router)
    return TestClient(app)


def test_routes_pass_then_by_through():
    c = _client(_adaptor())
    h = c.post('/api/heatmap/data', json={'genes': GENES, 'cell_ordering': 'category', 'obs_column': 'type',
                                          'then_by': ['sample']})
    assert h.status_code == 200, h.text
    assert len(h.json()['column_groups']) == 5
    d = c.post('/api/dotplot/data', json={'genes': GENES, 'obs_column': 'type', 'then_by': ['sample']})
    assert d.status_code == 200, d.text
    assert len(d.json()['categories']) == 5
    bad = c.post('/api/dotplot/data', json={'genes': GENES, 'obs_column': 'type', 'then_by': ['depth']})
    assert bad.status_code == 400
    assert routes.HeatmapRequest().then_by is None
    assert routes.DotplotRequest(obs_column='type').then_by is None


# --- saved figures ------------------------------------------------------------

def _sets():
    return [{'name': 'A', 'genes': ['g0', 'g1']}, {'name': 'B', 'genes': ['g2', 'g3']}]


def test_figures_record_then_by_and_draw_with_it():
    a = _adaptor()
    dot = a.create_figure('expression_dotplot', inputs={'gene_sets': _sets(), 'obs_column': 'type',
                                                        'then_by': ['sample']})
    assert dot['inputs']['then_by'] == ['sample']
    assert 'type, sample' in dot['title']
    data = a.figure_data(dot['id'])
    assert len(data['categories']) == 5 and data['then_by'] == ['sample']

    heat = a.create_figure('expression_heatmap', inputs={'gene_sets': _sets(), 'obs_column': 'type',
                                                         'then_by': ['sample']},
                           params={'cell_ordering': 'category', 'group_columns': True})
    assert heat['inputs']['then_by'] == ['sample']
    assert len(a.figure_data(heat['id'])['column_groups']) == 5

    plain = a.create_figure('expression_dotplot', inputs={'gene_sets': _sets(), 'obs_column': 'type'})
    assert plain['inputs']['then_by'] is None
    json.dumps(a.adata.uns['skopia_figures']) if isinstance(a.adata.uns['skopia_figures'], dict) else None


def test_figures_refuse_a_bad_then_by_and_report_a_deleted_column():
    a = _adaptor()
    with pytest.raises(ValueError, match='not a label column'):
        a.create_figure('expression_dotplot', inputs={'gene_sets': _sets(), 'obs_column': 'type', 'then_by': ['depth']})
    with pytest.raises(ValueError, match='then_by'):
        a.create_figure('expression_heatmap', inputs={'gene_sets': _sets(), 'then_by': ['sample']})
    fig = a.create_figure('expression_dotplot', inputs={'gene_sets': _sets(), 'obs_column': 'type', 'then_by': ['sample']})
    del a.adata.obs['sample']
    with pytest.raises(FigureInputMissing, match='sample'):
        a.figure_data(fig['id'])
