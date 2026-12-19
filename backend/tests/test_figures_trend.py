"""The expression_trend figure kind: a trend plot kept as a figure record."""
import anndata
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

from skopia import adaptor as adaptor_mod
from skopia.adaptor import DataAdaptor, FigureInputMissing

N = 200
LINE = {'source': 'line', 'lines': [{'name': 'L1'}], 'measure': 'position'}
SET = {'name': 'S', 'genes': ['up', 'down']}


def _adaptor():
    rng = np.random.default_rng(0)
    x = np.sort(rng.uniform(0, 10, size=N))
    X = np.column_stack([x, 10 - x, rng.poisson(1.0, size=N)]).astype(np.float32)
    obs = pd.DataFrame({'stage': np.where(x < 5, 'E9.5', 'E13.5'),
                        'cluster': pd.Categorical(np.array(['a', 'b'] * (N // 2))), 'pt': x},
                       index=[f'c{i}' for i in range(N)])
    ad = anndata.AnnData(X=csr_matrix(X), obs=obs, var=pd.DataFrame(index=['up', 'down', 'g0']))
    ad.obsm['X_umap'] = np.column_stack([x, rng.normal(size=N)]).astype(np.float32)
    a = DataAdaptor('x.h5ad', adata=ad)
    a.set_lines([{'name': 'L1', 'embeddingName': 'X_umap', 'points': [[0, 0], [10, 0]], 'dimX': 0, 'dimY': 1}])
    return a


def _strip(d):
    return {k: v for k, v in d.items() if k not in ('figure_id', 'kind')}


def _make(a, **params):
    return a.create_figure('expression_trend', inputs={'gene_sets': [SET], 'genes': ['g0'], 'position': LINE},
                           params=params)


def test_create_and_draw_equals_trend_data():
    a = _adaptor()
    fig = _make(a, split_by=['cluster'])
    assert fig['inputs']['position'] == {'source': 'line', 'measure': 'position',
                                         'lines': [{'name': 'L1', 'reversed': False, 'cell_indices': None}]}
    assert fig['params']['split_by'] == ['cluster'] and fig['params']['y_scale'] == 'minmax'
    out = a.figure_data(fig['id'])
    assert out['kind'] == 'expression_trend' and out['figure_id'] == fig['id']
    want = a.trend_data([SET], ['g0'], LINE, split_by=['cluster'])
    assert _strip(out) == want


def test_figure_cells_narrow_the_plot():
    a = _adaptor()
    fig = a.create_figure('expression_trend', inputs={'genes': ['up'], 'position': LINE,
                                                      'cell_indices': list(range(50))})
    assert a.figure_data(fig['id'])['n_cells'] == 50


def test_params_override_previews_without_persisting():
    a = _adaptor()
    fig = _make(a)
    assert a.figure_data(fig['id'], {'y_scale': 'values'})['y_scale'] == 'values'
    assert a.get_figure(fig['id'])['params']['y_scale'] == 'minmax'
    with pytest.raises(ValueError, match='unknown params'):
        a.figure_data(fig['id'], {'colour': 'red'})


def test_deleted_line_reports_missing():
    a = _adaptor()
    fig = _make(a)
    a.set_lines([])
    with pytest.raises(FigureInputMissing, match='L1'):
        a.figure_data(fig['id'])


def test_deleted_columns_report_missing():
    a = _adaptor()
    split = _make(a, split_by=['cluster'])
    groups = a.create_figure('expression_trend', inputs={'genes': ['up'], 'position': {'source': 'groups', 'column': 'stage'}})
    obs = a.create_figure('expression_trend', inputs={'genes': ['up'], 'position': {'source': 'obs', 'column': 'pt'}})
    del a.adata.obs['cluster'], a.adata.obs['stage'], a.adata.obs['pt']
    for fid, col in ((split['id'], 'cluster'), (groups['id'], 'stage'), (obs['id'], 'pt')):
        with pytest.raises(FigureInputMissing, match=col):
            a.figure_data(fid)


def test_bad_inputs_and_params_are_refused_at_create():
    a = _adaptor()
    with pytest.raises(ValueError, match='binning'):
        _make(a, binning='smooth')
    with pytest.raises(ValueError, match='gene'):
        a.create_figure('expression_trend', inputs={'gene_sets': [], 'genes': [], 'position': LINE})
    with pytest.raises(ValueError, match='not found'):
        a.create_figure('expression_trend', inputs={'genes': ['up'], 'position': {'source': 'obs', 'column': 'nope'}})
    with pytest.raises(ValueError, match='transform'):
        a.create_figure('expression_trend', inputs={'genes': ['up'], 'position': LINE, 'transform': 'sqrt'})


def test_update_checks_params():
    a = _adaptor()
    fig = _make(a)
    a.update_figure(fig['id'], params={'band': 'sem'})
    assert a.get_figure(fig['id'])['params']['band'] == 'sem'
    with pytest.raises(ValueError, match='band'):
        a.update_figure(fig['id'], params={'band': 'iqr'})


def test_default_titles_name_the_rows_and_the_axis():
    a = _adaptor()
    assert _make(a)['title'] == 'Trend: S, g0 along L1'
    by = a.create_figure('expression_trend', inputs={'genes': ['up'], 'position': {'source': 'groups', 'column': 'stage'}})
    assert by['title'] == 'Trend: up by stage'


def test_long_line_cell_lists_stay_out_of_the_record(monkeypatch):
    monkeypatch.setattr(adaptor_mod, 'SELECTION_CAP', 50)
    a = _adaptor()
    many, few = list(range(N)), list(range(10))
    pos = {'source': 'line', 'lines': [{'name': 'L1', 'cell_indices': many}, {'name': 'L1', 'cell_indices': few}]}
    fig = a.create_figure('expression_trend', inputs={'genes': ['up'], 'position': pos})
    assert fig['inputs']['position']['lines'][0]['cell_indices'] == many      # the figure keeps them
    logged = a.analysis_record.steps[-1].params['inputs']['position']['lines']
    assert 'cell_indices' not in logged[0] and logged[0]['n_cell_indices'] == N and logged[0]['cell_indices_omitted']
    assert logged[1]['cell_indices'] == few
