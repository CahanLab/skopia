"""Expression along a chosen axis: DataAdaptor.trend_data and POST /api/trends/data."""
import json

import anndata
import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient
from scipy.sparse import csr_matrix

from skopia import config as user_config
from skopia import trends
from skopia.adaptor import DataAdaptor
from skopia.api import routes
from skopia.main import app

N = 400


def _adata():
    rng = np.random.default_rng(0)
    x = np.sort(rng.uniform(0, 10, size=N))
    y = rng.normal(size=N)
    genes = ['up', 'down'] + [f'g{i}' for i in range(6)]
    X = np.zeros((N, len(genes)), dtype=np.float32)
    X[:, 0] = x
    X[:, 1] = 10 - x
    X[:, 2:] = rng.poisson(1.0, size=(N, 6))
    stage = np.where(x < 5, 'E9.5', 'E13.5')
    cluster = np.array(['a', 'b'] * (N // 2), dtype=object)
    cluster[:5] = 'c'                                     # five cells: under any min_cells of 10
    obs = pd.DataFrame({'stage': stage, 'cluster': pd.Categorical(cluster, categories=['a', 'b', 'c']),
                        'pt': x}, index=[f'c{i}' for i in range(N)])
    ad = anndata.AnnData(X=csr_matrix(X), obs=obs, var=pd.DataFrame(index=genes))
    ad.obsm['X_umap'] = np.column_stack([x, y]).astype(np.float32)
    return ad


def _adaptor():
    a = DataAdaptor('x.h5ad', adata=_adata())
    a.set_lines([
        {'name': 'L1', 'embeddingName': 'X_umap', 'points': [[0, 0], [10, 0]], 'dimX': 0, 'dimY': 1},
        {'name': 'L2', 'embeddingName': 'X_umap', 'points': [[10, 0], [0, 0]], 'dimX': 0, 'dimY': 1},
        {'name': 'dot', 'embeddingName': 'X_umap', 'points': [[1, 1]], 'dimX': 0, 'dimY': 1},
    ])
    return a


LINE = {'source': 'line', 'lines': [{'name': 'L1'}], 'measure': 'position'}


def _values(out, i=0):
    return np.array([np.nan if v is None else v for v in out['series'][i]['values']], dtype=float)


def test_line_position_puts_a_rising_gene_up():
    out = _adaptor().trend_data([], ['up'], LINE)
    v = _values(out)
    assert np.all(np.diff(v) > 0)
    assert out['x']['kind'] == 'continuous'
    xs = [p['x'] for p in out['x']['points']]
    assert 0 <= xs[0] < xs[-1] <= 1
    assert out['n_cells'] == N
    assert out['series'][0]['role'] == 'gene' and out['rows'][0] == {'name': 'up', 'kind': 'gene', 'genes': ['up']}
    assert 'L1' in out['x']['label']


def test_reversed_line_flips_position():
    out = _adaptor().trend_data([], ['up'], {**LINE, 'lines': [{'name': 'L1', 'reversed': True}]})
    assert np.all(np.diff(_values(out)) < 0)


def test_pooled_lines_use_each_lines_cells():
    # L2 runs the other way; reversing it lines the two halves up again.
    pos = {'source': 'line', 'measure': 'position', 'lines': [
        {'name': 'L1', 'cell_indices': list(range(0, 200))},
        {'name': 'L2', 'reversed': True, 'cell_indices': list(range(200, N))}]}
    out = _adaptor().trend_data([], ['up'], pos)
    assert out['n_cells'] == N
    assert np.all(np.diff(_values(out)) > 0)


def test_the_mask_narrows_every_source():
    out = _adaptor().trend_data([], ['up'], LINE, cell_indices=list(range(100)))
    assert out['n_cells'] == 100


def test_obs_and_embedding_sources_label_the_axis():
    a = _adaptor()
    obs = a.trend_data([], ['up'], {'source': 'obs', 'column': 'pt'})
    assert obs['x']['label'] == 'pt' and np.all(np.diff(_values(obs)) > 0)
    emb = a.trend_data([], ['down'], {'source': 'embedding', 'embedding': 'X_umap', 'dim': 0})
    assert emb['x']['label'] == 'X_umap 1' and np.all(np.diff(_values(emb)) < 0)


def test_signed_distance_from_a_line():
    out = _adaptor().trend_data([], ['up'], {**LINE, 'measure': 'signed_distance'}, binning='bins', n_bins=4)
    xs = [p['x'] for p in out['x']['points']]
    assert xs[0] < 0 < xs[-1]                             # cells on both sides of the line


def test_groups_follow_the_given_order():
    a = _adaptor()
    given = a.trend_data([], ['up'], {'source': 'groups', 'column': 'stage', 'groups': ['E9.5', 'E13.5']})
    assert [p['label'] for p in given['x']['points']] == ['E9.5', 'E13.5']
    assert given['x']['kind'] == 'groups'
    assert _values(given)[0] < _values(given)[1]
    sorted_ = a.trend_data([], ['up'], {'source': 'groups', 'column': 'stage'})
    assert [p['label'] for p in sorted_['x']['points']] == ['E13.5', 'E9.5']   # a string column sorts as text
    one = a.trend_data([], ['up'], {'source': 'groups', 'column': 'stage', 'groups': ['E13.5']})
    assert one['n_cells'] == int((a.adata.obs['stage'] == 'E13.5').sum())


def test_split_by_makes_one_series_per_combination_and_names_dropped():
    out = _adaptor().trend_data([], ['up'], LINE, split_by=['cluster'])
    assert [s['label'] for s in out['splits']] == ['a', 'b']
    assert out['dropped_splits'] == [{'label': 'c', 'n_cells': 5}]
    assert {s['split'] for s in out['series']} == {0, 1}
    assert out['layout'] == 'by_row'


def test_min_cells_leaves_gaps_as_none():
    a = _adaptor()
    stage = a.adata.obs['stage'].to_numpy()
    mask = np.flatnonzero(stage == 'E9.5').tolist() + np.flatnonzero(stage == 'E13.5')[:6].tolist()
    out = a.trend_data([], ['up'], {'source': 'groups', 'column': 'stage', 'groups': ['E9.5', 'E13.5']},
                       cell_indices=mask, min_cells=10, y_scale='values')
    assert out['series'][0]['values'][1] is None
    assert out['n_cells_point'][0][1] == 6


def test_set_score_is_the_embedding_score_binned():
    a = _adaptor()
    s = {'name': 'S', 'genes': ['up', 'down', 'g0']}
    out = a.trend_data([s], [], {'source': 'groups', 'column': 'stage', 'groups': ['E9.5', 'E13.5']},
                       set_values='score', y_scale='values')
    assert [r['role'] for r in out['series']] == ['score']
    score = a._aggregate_gene_set_scores(['up', 'down', 'g0'], a.adata.X)
    stage = a.adata.obs['stage'].to_numpy()
    np.testing.assert_allclose(_values(out), [score[stage == 'E9.5'].mean(), score[stage == 'E13.5'].mean()],
                               rtol=1e-6)


def test_members_and_score_in_both_mode():
    out = _adaptor().trend_data([{'name': 'S', 'genes': ['up', 'down', 'nope']}], [], LINE)
    assert [(r['role'], r['gene']) for r in out['series']] == [('member', 'up'), ('member', 'down'), ('score', None)]
    assert out['rows'][0]['genes'] == ['up', 'down']
    assert out['layout'] == 'by_split'


def test_by_row_with_split_draws_scores_and_says_so():
    out = _adaptor().trend_data([{'name': 'S', 'genes': ['up', 'down']}], ['g0'], LINE,
                                split_by=['cluster'], set_values='genes')
    assert out['layout'] == 'by_row'
    assert {(r['row'], r['role']) for r in out['series']} == {(0, 'score'), (1, 'gene')}
    assert any('score' in n for n in out['notes'])


def test_values_scale_mixing_scores_and_genes_adds_a_note():
    out = _adaptor().trend_data([{'name': 'S', 'genes': ['up', 'down']}], ['g0'], LINE,
                                set_values='score', y_scale='values')
    assert any('units' in n for n in out['notes'])
    plain = _adaptor().trend_data([], ['up', 'g0'], LINE, y_scale='values')
    assert not any('units' in n for n in plain['notes'])


def test_unknown_genes_are_named():
    out = _adaptor().trend_data([], ['up', 'Nope1'], LINE)
    assert [r['name'] for r in out['rows']] == ['up']
    assert any('Nope1' in n for n in out['notes'])
    with pytest.raises(ValueError, match='none of'):
        _adaptor().trend_data([], ['Nope1'], LINE)


def test_bands_follow_their_line():
    out = _adaptor().trend_data([], ['g0'], LINE, band='sem', y_scale='minmax')
    s = out['series'][0]
    for v, lo, hi in zip(s['values'], s['lo'], s['hi']):
        assert lo <= v <= hi


def test_response_is_json_finite():
    a = _adaptor()
    out = a.trend_data([{'name': 'S', 'genes': ['up', 'g1']}], ['g0'], LINE, band='sd', show_cells=True,
                       y_scale='values', split_by=['cluster'], layout='by_split')
    json.dumps(out, allow_nan=False)
    assert out['series'][0]['cells'] is not None
    out2 = a.trend_data([], ['up'], {'source': 'groups', 'column': 'stage'}, show_cells=True, band='sem',
                        split_by=['cluster'], min_cells=50)
    json.dumps(out2, allow_nan=False)


def test_show_cells_needs_values_and_a_continuous_axis():
    out = _adaptor().trend_data([], ['up'], LINE, show_cells=True, y_scale='minmax')
    assert out['series'][0]['cells'] is None
    assert any('cells' in n for n in out['notes'])


def test_bad_position_specs_are_refused():
    a = _adaptor()
    for spec, msg in [({'source': 'line', 'lines': [{'name': 'dot'}]}, 'two points'),
                      ({'source': 'line', 'lines': [{'name': 'nope'}]}, 'not found'),
                      ({'source': 'line', 'lines': []}, 'at least one'),
                      ({'source': 'obs', 'column': 'stage'}, 'numeric'),
                      ({'source': 'obs', 'column': 'nope'}, 'not found'),
                      ({'source': 'groups', 'column': 'pt'}, 'label column'),
                      ({'source': 'groups', 'column': 'stage', 'groups': ['E99']}, 'E99'),
                      ({'source': 'embedding', 'embedding': 'X_umap', 'dim': 5}, 'dimension'),
                      ({'source': 'sideways'}, 'source')]:
        with pytest.raises(ValueError, match=msg):
            a.trend_data([], ['up'], spec)


def test_bad_params_are_refused():
    a = _adaptor()
    for params, msg in [({'binning': 'smooth'}, 'binning'), ({'window_fraction': 0}, 'window_fraction'),
                        ({'split_by': ['pt']}, 'label column'), ({'layout': 'grid'}, 'layout'),
                        ({'min_cells': 0}, 'min_cells')]:
        with pytest.raises(ValueError, match=msg):
            a.trend_data([], ['up'], LINE, **params)


# ---------- defaults and the route ----------

def test_route_defaults_match_trends_defaults_and_config():
    shipped = user_config._parse(user_config._repo_default_path())
    assert shipped['figures']['expression_trend'] == trends.DEFAULTS
    req = routes.TrendDataRequest.model_fields
    for key, value in trends.DEFAULTS.items():
        assert req[key].default == value, key


def _install(monkeypatch, a):
    monkeypatch.setattr(routes, 'get_adaptor', lambda dataset=None: a)
    return TestClient(app)


def test_route_returns_the_plot(monkeypatch):
    c = _install(monkeypatch, _adaptor())
    r = c.post('/api/trends/data', json={'genes': ['up'], 'gene_sets': [{'name': 'S', 'genes': ['up', 'down']}],
                                         'position': LINE, 'split_by': ['cluster']})
    assert r.status_code == 200, r.text
    assert r.json()['layout'] == 'by_row'


def test_line_with_one_point_is_a_400(monkeypatch):
    c = _install(monkeypatch, _adaptor())
    r = c.post('/api/trends/data', json={'genes': ['up'], 'position': {'source': 'line', 'lines': [{'name': 'dot'}]}})
    assert r.status_code == 400 and 'two points' in r.json()['detail']


def test_unknown_column_is_a_400(monkeypatch):
    c = _install(monkeypatch, _adaptor())
    r = c.post('/api/trends/data', json={'genes': ['up'], 'position': {'source': 'obs', 'column': 'nope'}})
    assert r.status_code == 400


def _subset_line_adaptor():
    ad = _adata()
    sub = ad.obsm['X_umap'].copy()
    sub[:200] = np.nan                    # cells are sorted by x: the first half (x < 5) is outside
    ad.obsm['X_umap_sub'] = sub
    a = DataAdaptor('x.h5ad', adata=ad)
    a.set_lines([{'name': 'S', 'embeddingName': 'X_umap_sub', 'points': [[0, 0], [10, 0]], 'dimX': 0, 'dimY': 1}])
    return a


def test_cells_without_coordinates_on_the_lines_embedding_are_left_out_and_counted():
    out = _subset_line_adaptor().trend_data([], ['up'], {'source': 'line', 'lines': [{'name': 'S'}],
                                                         'measure': 'position'}, y_scale='values')
    assert out['n_cells'] == 200
    assert any('200 cells have no coordinates in X_umap_sub' in n for n in out['notes'])
    v = _values(out)
    assert np.nanmin(v) >= 5 and np.all(np.diff(v[np.isfinite(v)]) > 0)


def test_association_projection_keeps_its_output_for_cells_without_coordinates():
    a = _subset_line_adaptor()
    pos, dist = a._project_cells_onto_line([[0, 0], [10, 0]], a.adata.obsm['X_umap_sub'])
    assert (pos[:200] == 0).all() and np.isinf(dist[:200]).all()
    assert np.isfinite(pos[200:]).all()


def test_pooled_lines_sharing_cells_report_distinct_cells():
    a = _adaptor()
    a.set_lines([*a._drawn_lines, {'name': 'L1b', 'embeddingName': 'X_umap', 'points': [[0, 0], [10, 0]],
                                   'dimX': 0, 'dimY': 1}])
    out = a.trend_data([], ['up'], {'source': 'line', 'measure': 'position',
                                    'lines': [{'name': 'L1'}, {'name': 'L1b'}]})
    assert out['n_cells'] == N


def test_lines_left_with_no_cells_are_named():
    # Plan Review Focus 1: a 400 naming the lines when none has a cell, and
    # a note for one empty line among several (review finding 8).
    a = _adaptor()
    both_empty = {'source': 'line', 'measure': 'position',
                  'lines': [{'name': 'L1', 'cell_indices': [0, 1, 2]}, {'name': 'L2', 'cell_indices': [3, 4]}]}
    with pytest.raises(ValueError, match='L1, L2'):
        a.trend_data([], ['up'], both_empty, cell_indices=list(range(100, 200)))
    one_empty = {'source': 'line', 'measure': 'position',
                 'lines': [{'name': 'L1'}, {'name': 'L2', 'cell_indices': [3, 4]}]}
    out = a.trend_data([], ['up'], one_empty, cell_indices=list(range(100, 200)))
    assert out['n_cells'] == 100
    assert any(n.startswith('Line L2 has no cells to plot') for n in out['notes'])


def test_a_line_whose_cells_all_lack_coordinates_counts_as_empty():
    a = _subset_line_adaptor()
    pos = {'source': 'line', 'measure': 'position', 'lines': [{'name': 'S', 'cell_indices': list(range(50))}]}
    with pytest.raises(ValueError, match='No cells to plot on S'):
        a.trend_data([], ['up'], pos)


def test_schema_lists_boolean_columns_so_the_dialog_can_leave_them_off_numeric_x():
    # The schema calls a boolean column numeric, and a trend axis refuses it
    # (review finding 9).
    ad = _adata()
    ad.obs['subset_a'] = np.arange(N) < 100
    a = DataAdaptor('x.h5ad', adata=ad)
    schema = a.get_schema()
    assert schema['obs_boolean_columns'] == ['subset_a']
    assert schema['obs_dtypes']['subset_a'] == 'numeric'
    with pytest.raises(ValueError, match='not a numeric column'):
        a.trend_data([], ['up'], {'source': 'obs', 'column': 'subset_a'})


def test_trend_scoring_defaults_equal_display_in_module_route_and_figure_config():
    # A set's score is Display's (the spec); pinned like the heatmap's
    # (test_heatmap_gene_set_scoring), review finding 11.
    shipped = user_config._parse(user_config._repo_default_path())
    req = routes.TrendDataRequest.model_fields
    for key in ('gene_set_scoring_method', 'gene_set_per_gene_norm', 'gene_set_per_gene_clip', 'gene_set_aggregation'):
        assert trends.DEFAULTS[key] == req[key].default == shipped['figures']['expression_trend'][key] \
            == shipped['display'][key], key
