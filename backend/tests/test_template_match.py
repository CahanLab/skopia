"""Genes that follow a template along the trend plot's axis:
DataAdaptor.prepare_template_match and POST /api/trends/template_match."""
import json

import anndata
import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient
from scipy.sparse import csr_matrix

from skopia.adaptor import DataAdaptor
from skopia.api import routes
from skopia.main import app

N = 600
LINE = {'source': 'line', 'lines': [{'name': 'L1'}], 'measure': 'position'}
PEAK = {'x': [0.0, 0.3, 0.5, 0.7, 1.0], 'y': [0.0, 0.0, 1.0, 0.0, 0.0]}


def _adaptor():
    rng = np.random.default_rng(0)
    x = rng.uniform(0, 10, size=N)
    bump = np.exp(-(((x - 5) / 1.2) ** 2))
    genes = ['peak', 'dip'] + [f'g{i}' for i in range(30)]
    X = rng.poisson(1.0, size=(N, len(genes))).astype(np.float32)
    X[:, 0] = rng.poisson(0.3 + 3 * bump)
    X[:, 1] = rng.poisson(3.3 - 3 * bump)
    obs = pd.DataFrame({'stage': np.where(x < 5, 'early', 'late')}, index=[f'c{i}' for i in range(N)])
    ad = anndata.AnnData(X=csr_matrix(X), obs=obs, var=pd.DataFrame(index=genes))
    ad.obsm['X_umap'] = np.column_stack([x, rng.normal(size=N)]).astype(np.float32)
    a = DataAdaptor('x.h5ad', adata=ad)
    a.set_lines([{'name': 'L1', 'embeddingName': 'X_umap', 'points': [[0, 0], [10, 0]], 'dimX': 0, 'dimY': 1}])
    return a


def _run(a, **kw):
    compute, apply = a.prepare_template_match(kw.pop('position', LINE), kw.pop('template', PEAK), **kw)
    return apply(compute(lambda frac, msg: None))


def test_planted_pattern_is_found_through_the_adaptor():
    out = _run(_adaptor())
    top = out['genes'][0]
    assert top['gene'] == 'peak'
    assert top['r'] > 0.9 and top['q'] < 1e-6
    assert top['peak_x'] == pytest.approx(0.5, abs=0.1)
    assert len(top['profile']) == len(out['points']) == len(out['template'])
    assert 'dip' not in [g['gene'] for g in out['genes']]
    assert out['n_tested'] == 32 and out['n_candidates'] == 32
    assert out['x_label'] == 'position along L1'


def test_opposite_direction_finds_the_mirror():
    out = _run(_adaptor(), direction='opposite')
    assert out['genes'][0]['gene'] == 'dip' and out['genes'][0]['r'] < -0.9


def test_both_directions_rank_by_strength():
    out = _run(_adaptor(), direction='both', max_q=None)
    assert {g['gene'] for g in out['genes'][:2]} == {'peak', 'dip'}
    assert len(out['genes']) == 32                         # null ranks every tested gene


def test_gene_subset_limits_the_candidates():
    out = _run(_adaptor(), gene_subset=['g0', 'g1', 'peak'])
    assert out['n_candidates'] == 3
    assert {g['gene'] for g in out['genes']} <= {'g0', 'g1', 'peak'}


def test_top_n_caps_the_list_but_not_the_count():
    out = _run(_adaptor(), direction='both', max_q=None, top_n=5)
    assert len(out['genes']) == 5 and out['n_passing'] == 32


def test_flat_template_is_refused_before_the_task():
    with pytest.raises(ValueError, match='flat'):
        _adaptor().prepare_template_match(LINE, {'x': [0, 1], 'y': [1, 1]})


def test_too_few_points_is_refused():
    with pytest.raises(ValueError, match='three points'):
        _adaptor().prepare_template_match({'source': 'groups', 'column': 'stage'},
                                          {'labels': ['early', 'late'], 'y': [0, 1]})


def test_bad_options_are_refused():
    a = _adaptor()
    for kw, msg in [({'method': 'kendall'}, 'method'), ({'direction': 'up'}, 'direction'),
                    ({'max_q': 2}, 'max_q'), ({'top_n': 0}, 'top_n'), ({'min_cells_expressing': 0}, 'min_cells_expressing'),
                    ({'gene_subset': ['nope']}, '')]:
        with pytest.raises(ValueError, match=msg):
            a.prepare_template_match(LINE, PEAK, **kw)


def test_progress_is_reported():
    a = _adaptor()
    compute, _ = a.prepare_template_match(LINE, PEAK)
    seen = []
    compute(lambda frac, msg: seen.append(frac))
    assert seen and seen[-1] == pytest.approx(1.0) and seen == sorted(seen)


def test_result_is_json_finite():
    a = _adaptor()
    dense = a.adata.X.toarray()
    dense[:, 5] = 0                                       # a gene that is never tested
    a.adata.X = csr_matrix(dense)
    out = _run(a, direction='both', max_q=None)
    json.dumps(out, allow_nan=False)
    assert out['n_skipped'] == 1


def _install(monkeypatch, a):
    monkeypatch.setattr(routes, 'get_adaptor', lambda dataset=None: a)
    return TestClient(app)


def test_route_returns_a_task(monkeypatch):
    c = _install(monkeypatch, _adaptor())
    r = c.post('/api/trends/template_match', json={'position': LINE, 'template': PEAK,
                                                   'gene_subset': {'columns': [], 'operation': 'union'}})
    assert r.status_code != 422                           # a gene subset dict is not narrowed away
    r = c.post('/api/trends/template_match', json={'position': LINE, 'template': PEAK})
    assert r.status_code == 202 and r.json()['task_id']


def test_route_refuses_a_flat_template(monkeypatch):
    c = _install(monkeypatch, _adaptor())
    r = c.post('/api/trends/template_match', json={'position': LINE, 'template': {'x': [0, 1], 'y': [0, 0]}})
    assert r.status_code == 400 and 'flat' in r.json()['detail']


def test_pooled_lines_sharing_cells_count_each_cell_once_in_the_test():
    # Two lines over the same cells make every cell two rows; as rows the
    # permutation counted each cell twice and z grew by about sqrt(2)
    # (review finding 2). Bins of equal width keep both copies together, so
    # the pooled test must equal the single line's.
    a = _adaptor()
    a.set_lines([*a._drawn_lines, {'name': 'L1b', 'embeddingName': 'X_umap', 'points': [[0, 0], [10, 0]],
                                   'dimX': 0, 'dimY': 1}])
    kw = {'binning': 'bins', 'n_bins': 12, 'max_q': None, 'top_n': 40}
    single = _run(a, **kw)
    pooled = _run(a, position={'source': 'line', 'measure': 'position',
                               'lines': [{'name': 'L1'}, {'name': 'L1b'}]}, **kw)
    assert pooled['n_cells'] == single['n_cells'] == N
    zs = {g['gene']: g['z'] for g in single['genes']}
    for g in pooled['genes']:
        assert g['z'] == pytest.approx(zs[g['gene']], rel=1e-9)
        assert g['r'] == pytest.approx(next(s['r'] for s in single['genes'] if s['gene'] == g['gene']), rel=1e-9)
