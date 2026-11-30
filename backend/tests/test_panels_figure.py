"""The `embedding_panels` figure kind: a Panels-tab figure saved as a spec.

The browser draws it; the backend keeps the record, checks it, and says when
it can no longer be drawn as saved (embedding gone, cells changed under a
crop). These tests pin the record's shape and those refusals."""
import anndata
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

from skopia.adaptor import DataAdaptor, FigureInputMissing


def _adata(n=40):
    rng = np.random.default_rng(0)
    ad = anndata.AnnData(X=csr_matrix(rng.poisson(1.0, (n, 6)).astype(np.float32)))
    ad.var_names = [f'G{i}' for i in range(6)]
    ad.obs['grp'] = pd.Categorical(['a', 'b'] * (n // 2))
    ad.obs['score'] = rng.normal(size=n)
    ad.obsm['X_umap'] = rng.normal(size=(n, 2)).astype(np.float32)
    ad.obsm['X_pca'] = rng.normal(size=(n, 5)).astype(np.float32)
    return ad


def _adaptor(n=40):
    return DataAdaptor('x.h5ad', adata=_adata(n))


def _panel(**over):
    p = {
        'colorMode': 'none', 'selectedGenes': [], 'selectedGeneSetName': None, 'genesDown': [],
        'selectedColorColumn': None, 'scoreSource': None, 'bivariateSet1': None, 'bivariateSet2': None,
        'bivariateGene1': None, 'bivariateGene2': None, 'bivariateGenes1': None, 'bivariateGenes2': None,
        'bivariateLabel1': None, 'bivariateLabel2': None, 'title': '', 'titleEdited': False,
        'colorScale': 'viridis', 'bivariateColormap': 'blue-red', 'background': '#16213e',
        'showBorder': True, 'showHighlightOverlay': True, 'showLabels': True, 'labelFontSize': 13,
    }
    p.update(over)
    return p


def _params(**over):
    p = {'rows': 2, 'cols': 2,
         'panels': [_panel(colorMode='metadata', selectedColorColumn='grp', title='grp'),
                    _panel(colorMode='expression', selectedGenes=['G1'], title='G1'),
                    _panel(), _panel()]}
    p.update(over)
    return p


def _inputs(**over):
    i = {'embedding': 'X_umap', 'dim_x': 0, 'dim_y': 1, 'cell_indices': None}
    i.update(over)
    return i


def test_create_records_inputs_with_the_cell_count_and_defaults():
    a = _adaptor()
    f = a.create_figure('embedding_panels', inputs=_inputs(), params=_params())
    assert f['inputs'] == {'embedding': 'X_umap', 'dim_x': 0, 'dim_y': 1, 'cell_subset': None,
                           'cell_indices': None, 'n_cells': 40}
    p = f['params']
    assert (p['rows'], p['cols'], len(p['panels'])) == (2, 2, 4)
    # Unsent params come from config.yaml figures.embedding_panels
    assert p['overlay'] == [] and p['scoring'] is None and p['show_grid'] is False
    assert f['title'] == 'Panels: X_umap'
    assert a.list_figures()[0]['kind'] == 'embedding_panels'


@pytest.mark.parametrize('bad, match', [
    ({'rows': 0}, 'rows'),
    ({'cols': 4}, 'cols'),
    ({'panels': [_panel()]}, 'panels'),
    ({'panels': [_panel(colorMode='rainbow')] * 4}, 'colorMode'),
    ({'background': 'white'}, 'background'),
    ({'overlay': [{'kind': 'geneset', 'label': 'x', 'genes': [], 'color': '#ff0000', 'intensity': 1}]}, 'genes'),
    ({'overlay': [{'kind': 'blob'}]}, 'overlay'),
    ({'scoring': {'expressionTransform': 'log1p'}}, 'scoring'),
])
def test_params_are_checked(bad, match):
    a = _adaptor()
    with pytest.raises(ValueError, match=match):
        a.create_figure('embedding_panels', inputs=_inputs(), params=_params(**bad))


@pytest.mark.parametrize('bad, match', [
    ({'embedding': 'X_tsne'}, 'embedding'),
    ({'dim_y': 2}, 'dim'),
    ({'dim_x': -1}, 'dim'),
    ({'cell_indices': [0, 99]}, 'range'),
])
def test_inputs_are_checked(bad, match):
    a = _adaptor()
    with pytest.raises(ValueError, match=match):
        a.create_figure('embedding_panels', inputs=_inputs(**bad), params=_params())


def test_update_can_change_inputs_only_for_panels():
    a = _adaptor()
    f = a.create_figure('embedding_panels', inputs=_inputs(), params=_params())
    g = a.update_figure(f['id'], inputs=_inputs(cell_indices=[3, 1, 2]), params={'rows': 1, 'cols': 1, 'panels': [_panel()]})
    assert g['inputs']['cell_indices'] == [3, 1, 2] and g['params']['rows'] == 1
    assert a.get_figure(f['id'])['inputs']['n_cells'] == 40
    step = a.analysis_record.steps[-1]
    assert step.action == 'figure_update' and step.params['inputs']['cell_indices'] == [3, 1, 2]
    bar = a.create_figure('composition_barplot', inputs={'column_a': 'grp', 'column_b': 'grp'})
    with pytest.raises(ValueError, match='inputs'):
        a.update_figure(bar['id'], inputs={'column_a': 'grp', 'column_b': 'grp'})


def test_figure_data_summarises_and_notes_missing_columns():
    a = _adaptor()
    f = a.create_figure('embedding_panels', inputs=_inputs(cell_indices=[0, 1, 2]), params=_params(
        panels=[_panel(colorMode='metadata', selectedColorColumn='grp', title='grp'),
                _panel(colorMode='metadata', selectedColorColumn='score'),
                _panel(colorMode='score', scoreSource={'obsm': 'X_gone', 'column': 'c1'}),
                _panel(colorMode='expression', selectedGenes=['G1', 'Nope'])]))
    a.adata.obs.drop(columns=['score'], inplace=True)
    d = a.figure_data(f['id'])
    assert d['kind'] == 'embedding_panels' and d['figure_id'] == f['id']
    assert (d['embedding'], d['dim_x'], d['dim_y'], d['n_cells'], d['rows'], d['cols']) == ('X_umap', 0, 1, 3, 2, 2)
    assert [p['source'] for p in d['panels']] == ['grp', 'score', 'X_gone: c1', 'G1, Nope']
    assert "column 'score'" in d['note'] and "'X_gone'" in d['note'] and 'Nope' in d['note']
    assert d['n_overlay'] == 0


def test_figure_data_refuses_a_crop_after_cells_change():
    a = _adaptor()
    f = a.create_figure('embedding_panels', inputs=_inputs(cell_indices=[0, 1, 2]), params=_params())
    a.adata = a.adata[:30].copy()
    with pytest.raises(FigureInputMissing, match='40 cells'):
        a.figure_data(f['id'])


def test_all_cells_figure_survives_a_cell_count_change():
    a = _adaptor()
    f = a.create_figure('embedding_panels', inputs=_inputs(), params=_params())
    a.adata = a.adata[:30].copy()
    assert a.figure_data(f['id'])['n_cells'] == 30


def test_figure_data_refuses_a_missing_embedding_or_dim():
    a = _adaptor()
    f = a.create_figure('embedding_panels', inputs=_inputs(embedding='X_pca', dim_x=3, dim_y=4), params=_params())
    a.adata.obsm['X_pca'] = a.adata.obsm['X_pca'][:, :3]
    with pytest.raises(FigureInputMissing, match='dimension'):
        a.figure_data(f['id'])
    del a.adata.obsm['X_pca']
    with pytest.raises(FigureInputMissing, match='X_pca'):
        a.figure_data(f['id'])


def test_caps_long_index_lists_in_the_record(monkeypatch):
    import skopia.adaptor as mod
    monkeypatch.setattr(mod, 'SELECTION_CAP', 5)
    a = _adaptor()
    cells = list(range(10))
    overlay = [{'kind': 'cellset', 'label': 'sel', 'color': '#ff0000', 'intensity': 1, 'size': 1, 'cell_indices': cells}]
    f = a.create_figure('embedding_panels', inputs=_inputs(cell_indices=cells), params=_params(overlay=overlay))
    step = a.analysis_record.steps[-1]
    assert step.params['inputs']['n_cell_indices'] == 10 and 'cell_indices' not in step.params['inputs']
    logged = step.params['params']['overlay'][0]
    assert logged['n_cell_indices'] == 10 and 'cell_indices' not in logged
    stored = a.get_figure(f['id'])
    assert stored['inputs']['cell_indices'] == cells and stored['params']['overlay'][0]['cell_indices'] == cells


def test_codegen_replays_create_and_update_with_inputs():
    from skopia import codegen
    a = _adaptor()
    f = a.create_figure('embedding_panels', inputs=_inputs(), params=_params())
    a.update_figure(f['id'], title='Mine', inputs=_inputs(cell_indices=[4, 5]))
    steps = [s for s in a.analysis_record.steps if s.action.startswith('figure_')]
    b = _adaptor()
    ns = {'xa': b, 'adata': b.adata}
    exec('\n'.join(codegen.notebook_preamble()), ns)
    for s in steps:
        for line in codegen.translate(s).code:
            exec(line, ns)
    rec = b.get_figure('fig_1')
    assert rec['title'] == 'Mine' and rec['inputs']['cell_indices'] == [4, 5]
    assert rec['params']['panels'] == a.get_figure(f['id'])['params']['panels']


def test_update_route_takes_inputs(monkeypatch):
    from fastapi.testclient import TestClient
    from skopia.api import routes
    from skopia.main import app
    a = _adaptor()
    monkeypatch.setattr(routes, 'get_adaptor', lambda dataset=None: a)
    c = TestClient(app)
    r = c.post('/api/figures', json={'kind': 'embedding_panels', 'inputs': _inputs(), 'params': _params()})
    assert r.status_code == 200, r.text
    fid = r.json()['id']
    r = c.put(f'/api/figures/{fid}', json={'inputs': _inputs(cell_indices=[1, 2])})
    assert r.status_code == 200, r.text
    assert a.get_figure(fid)['inputs']['cell_indices'] == [1, 2]
    a.adata = a.adata[:30].copy()   # cells removed under the crop
    r = c.post(f'/api/figures/{fid}/data', json={})
    assert r.status_code == 409


def _cellset(cells):
    return {'kind': 'cellset', 'label': 'sel', 'color': '#ff0000', 'intensity': 1, 'size': 1, 'cell_indices': cells}


def test_an_all_cells_figure_with_a_cell_overlay_refuses_after_cells_change():
    # The overlay's indices are numbered against the cell count too.
    a = _adaptor()
    f = a.create_figure('embedding_panels', inputs=_inputs(), params=_params(overlay=[_cellset([0, 1, 30])]))
    a.adata = a.adata[10:].copy()
    with pytest.raises(FigureInputMissing, match='40 cells'):
        a.figure_data(f['id'])


def test_a_copy_carrying_a_stale_cell_count_is_refused():
    # Duplicate posts the record's inputs, n_cells included: indices numbered
    # against 40 cells must not be re-stamped as valid for 30.
    a = _adaptor()
    rec = a.create_figure('embedding_panels', inputs=_inputs(cell_indices=[0, 1, 2]), params=_params())
    a.adata = a.adata[:30].copy()
    with pytest.raises(ValueError, match='40 cells'):
        a.create_figure('embedding_panels', inputs=rec['inputs'], params=rec['params'])
    over = a.create_figure('embedding_panels', inputs=_inputs(), params=_params())
    with pytest.raises(ValueError, match='40 cells'):
        a.create_figure('embedding_panels', inputs={**_inputs(), 'n_cells': 40},
                        params=_params(overlay=[_cellset([1])]))
    # no index list: nothing to misplace, so a stale count is fine
    assert a.create_figure('embedding_panels', inputs={**over['inputs'], 'n_cells': 40}, params=_params())['inputs']['n_cells'] == 30


def test_replaying_a_capped_cell_overlay_drops_it_rather_than_failing(monkeypatch):
    from skopia import codegen
    import skopia.adaptor as mod
    monkeypatch.setattr(mod, 'SELECTION_CAP', 3)
    a = _adaptor()
    a.create_figure('embedding_panels', inputs=_inputs(), params=_params(overlay=[_cellset([0, 1, 2, 3, 4]), _cellset([5])]))
    steps = [s for s in a.analysis_record.steps if s.action == 'figure_create']
    b = _adaptor()
    ns = {'xa': b, 'adata': b.adata}
    exec('\n'.join(codegen.notebook_preamble()), ns)
    for line in codegen.translate(steps[0]).code:
        exec(line, ns)
    assert b.get_figure('fig_1')['params']['overlay'] == [_cellset([5])]
