"""Cell-cycle scores and cell-cycle-related genes (skopia/cell_cycle.py).

The module is a port of cryten's handling (cryten/broad.py:
cell_cycle_scores, cycle_related_genes, find_cycle_genes). The last tests
compare it with cryten itself when that package can be imported.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse

from skopia import cell_cycle as cc


def _find_cryten():
    try:
        import cryten.broad  # noqa: F401
        return True
    except Exception:
        pass
    here = Path(__file__).resolve()
    for cand in (os.environ.get('SKOPIA_CRYTEN_PATH'), here.parents[2].parent / 'cryten'):
        if cand and (Path(cand) / 'cryten' / 'broad.py').exists():
            sys.path.insert(0, str(cand))
            try:
                import cryten.broad  # noqa: F401
                return True
            except Exception:
                sys.path.remove(str(cand))
    return False


HAVE_CRYTEN = _find_cryten()

N_PER_TYPE = 220
# Share of each cell type that is dividing: type 0 divides far more than
# the others, so its markers follow the scores across all cells.
DIVIDING = (0.8, 0.3, 0.1)


def _data(seed=0):
    """Three cell types; a cycle program shared by the dividing cells.

    Gene blocks, in order: listed S (12), listed G2/M (12), unlisted S (10),
    unlisted G2/M (10), markers of type 0, 1, 2 (10 each), genes that fall in
    dividing cells (6), background (300).
    """
    rng = np.random.default_rng(seed)
    n = 3 * N_PER_TYPE
    cell_type = np.repeat(np.arange(3), N_PER_TYPE)
    dividing = rng.random(n) < np.asarray(DIVIDING)[cell_type]
    angle = rng.random(n) * 2 * np.pi
    s_act = np.where(dividing, np.clip(np.cos(angle), 0, None), 0.0)
    g_act = np.where(dividing, np.clip(np.sin(angle), 0, None), 0.0)
    blocks = {}
    cols = []

    def add(name, k, rate):
        start = sum(c.shape[1] for c in cols)
        cols.append(rate)
        blocks[name] = np.arange(start, start + k)

    def follow(act, k):
        return (0.3 + 6.0 * act[:, None]) * rng.uniform(0.6, 1.4, size=(1, k))

    add('listed_s', 12, follow(s_act, 12))
    add('listed_g2m', 12, follow(g_act, 12))
    add('found_s', 10, follow(s_act, 10))
    add('found_g2m', 10, follow(g_act, 10))
    for t in range(3):
        add(f'marker_{t}', 10, (0.3 + 5.0 * (cell_type == t)[:, None]) * rng.uniform(0.7, 1.3, size=(1, 10)))
    add('falling', 6, (4.0 - 3.0 * np.maximum(s_act, g_act)[:, None]) * np.ones((1, 6)))
    add('background', 300, rng.uniform(0.2, 3.0, size=(1, 300)) * np.ones((n, 1)))
    counts = rng.poisson(np.hstack(cols)).astype(np.float32)
    total = counts.sum(1, keepdims=True)
    L = np.log1p(counts / total * np.median(total)).astype(np.float32)
    g = counts.shape[1]
    s_genes = np.zeros(g, bool)
    s_genes[blocks['listed_s']] = True
    g2m_genes = np.zeros(g, bool)
    g2m_genes[blocks['listed_g2m']] = True
    return {
        'L': sparse.csr_matrix(L), 'counts': sparse.csr_matrix(counts), 'cell_type': cell_type,
        'dividing': dividing, 's_genes': s_genes, 'g2m_genes': g2m_genes, 'blocks': blocks,
    }


def _scores(d, seed=0):
    return cc.cell_cycle_scores(d['L'], d['s_genes'], d['g2m_genes'], seed)


# ---------------------------------------------------------------- scores

def test_scores_are_scanpys_own():
    import anndata as ad
    import scanpy as sc

    d = _data()
    got = _scores(d, seed=3)
    a = ad.AnnData(d['L'].copy())
    a.var_names = [f'g{i}' for i in range(a.n_vars)]
    sc.tl.score_genes_cell_cycle(
        a, s_genes=[f'g{i}' for i in np.flatnonzero(d['s_genes'])],
        g2m_genes=[f'g{i}' for i in np.flatnonzero(d['g2m_genes'])], random_state=3)
    assert np.allclose(got['S_score'], a.obs['S_score'].values)
    assert np.allclose(got['G2M_score'], a.obs['G2M_score'].values)
    assert list(got['phase']) == list(a.obs['phase'].astype(str))
    assert set(got['phase']) <= {'G1', 'S', 'G2M'}


def test_scores_separate_dividing_cells():
    d = _data()
    got = _scores(d)
    top = np.maximum(got['S_score'], got['G2M_score'])
    assert top[d['dividing']].mean() > top[~d['dividing']].mean() + 0.5
    assert (got['phase'][~d['dividing']] == 'G1').mean() > 0.6


def test_scoring_needs_five_detected_genes_of_each_list():
    d = _data()
    few = np.zeros_like(d['s_genes'])
    few[d['blocks']['listed_s'][:4]] = True
    with pytest.raises(ValueError, match='5 of each'):
        cc.check_lists(d['L'], few, d['g2m_genes'])
    # A listed gene nobody expresses does not count.
    L = d['L'].tolil()
    L[:, d['blocks']['listed_g2m'][:8]] = 0
    with pytest.raises(ValueError, match='4 G2/M'):
        cc.check_lists(L.tocsr(), d['s_genes'], d['g2m_genes'])


def test_pct_counts_is_the_share_of_counts_in_the_genes():
    X = sparse.csr_matrix(np.array([[1, 3, 0, 4], [0, 0, 0, 0], [2, 0, 2, 0]], dtype=np.float32))
    genes = np.array([True, False, True, False])
    assert np.allclose(cc.pct_counts(X, genes), [12.5, 0.0, 100.0])


# ---------------------------------------------------------------- correlation

def _within_group_r(x, y, codes):
    x = x.astype(float).copy()
    y = y.astype(float).copy()
    for c in np.unique(codes):
        m = codes == c
        x[m] -= x[m].mean()
        y[m] -= y[m].mean()
    den = np.sqrt((x @ x) * (y @ y))
    return 0.0 if den < 1e-12 else float(x @ y / den)


def test_correlation_within_groups_matches_a_direct_calculation():
    d = _data()
    s = _scores(d)
    rng = np.random.default_rng(1)
    codes = rng.integers(0, 5, size=d['L'].shape[0])
    got = cc.cycle_related_genes(d['L'], s['S_score'], s['G2M_score'], groups=codes)
    dense = d['L'].toarray()
    for j in (0, 13, 30, 47, 70, 200):
        assert got['r_s'][j] == pytest.approx(_within_group_r(dense[:, j], s['S_score'], codes), abs=1e-6)
        assert got['r_g2m'][j] == pytest.approx(_within_group_r(dense[:, j], s['G2M_score'], codes), abs=1e-6)
    plain = cc.cycle_related_genes(d['L'], s['S_score'], s['G2M_score'])
    assert plain['r_s'][30] == pytest.approx(np.corrcoef(dense[:, 30], s['S_score'])[0, 1], abs=1e-6)


def test_groups_accept_labels_of_any_kind():
    d = _data()
    s = _scores(d)
    by_code = cc.cycle_related_genes(d['L'], s['S_score'], s['G2M_score'], groups=d['cell_type'])
    names = np.array(['a b', 'c', 'd'], dtype=object)[d['cell_type']]
    by_name = cc.cycle_related_genes(d['L'], s['S_score'], s['G2M_score'], groups=names)
    assert np.allclose(by_code['r_s'], by_name['r_s'])


def test_markers_of_a_dividing_cell_type_are_flagged_only_without_groups():
    d = _data()
    s = _scores(d)
    b = d['blocks']
    listed = d['s_genes'] | d['g2m_genes']
    within = cc.cycle_related_genes(d['L'], s['S_score'], s['G2M_score'], groups=d['cell_type'], listed=listed)
    overall = cc.cycle_related_genes(d['L'], s['S_score'], s['G2M_score'], listed=listed)
    # Type 0 divides most, so its markers follow the scores over all cells...
    assert overall['related'][b['marker_0']].all()
    # ...and not inside the cell types.
    assert not within['related'][b['marker_0']].any()
    assert not within['related'][b['marker_1']].any()
    assert not within['related'][b['background']].any()
    # The genes of the program that no list names are found either way.
    assert within['related'][b['found_s']].all()
    assert within['related'][b['found_g2m']].all()


def test_listed_genes_are_related_and_falling_genes_are_not():
    d = _data()
    s = _scores(d)
    listed = d['s_genes'] | d['g2m_genes']
    got = cc.cycle_related_genes(d['L'], s['S_score'], s['G2M_score'], groups=d['cell_type'], listed=listed)
    assert got['related'][listed].all()
    falling = d['blocks']['falling']
    assert (np.minimum(got['r_s'][falling], got['r_g2m'][falling]) < -0.15).all()
    assert not got['related'][falling].any()
    strict = cc.cycle_related_genes(d['L'], s['S_score'], s['G2M_score'], groups=d['cell_type'],
                                    listed=listed, min_r=0.99)
    assert strict['related'].sum() == listed.sum()


def test_a_gene_without_variance_has_r_zero():
    d = _data()
    s = _scores(d)
    L = d['L'].tolil()
    L[:, 100] = 0
    got = cc.cycle_related_genes(L.tocsr(), s['S_score'], s['G2M_score'], groups=d['cell_type'])
    assert got['r_s'][100] == 0 and got['r_g2m'][100] == 0
    assert np.isfinite(got['r_s']).all() and np.isfinite(got['r_g2m']).all()


# ---------------------------------------------------------------- grouping

def test_group_codes_cross_label_arrays():
    a = np.array(['x', 'x', 'y', 'y', 'x'])
    b = np.array([1, 2, 1, 1, 1])
    codes = cc.group_codes(a, b)
    assert codes[0] == codes[4]
    assert len({codes[0], codes[1], codes[2]}) == 3
    assert codes[2] == codes[3]
    assert (cc.group_codes(a) == np.array([0, 0, 1, 1, 0])).all()


def test_cycle_free_groups_follow_cell_type_not_the_cycle():
    from sklearn.metrics import adjusted_rand_score

    d = _data()
    s = _scores(d)
    listed = d['s_genes'] | d['g2m_genes']
    overall = cc.cycle_related_genes(d['L'], s['S_score'], s['G2M_score'], listed=listed)
    allowed = ~overall['related']
    groups = cc.cycle_free_groups(d['L'], allowed, resolution=0.3, seed=0)
    assert adjusted_rand_score(d['cell_type'], groups) > 0.95
    # Labels are 0, 1, ... by decreasing size.
    sizes = np.bincount(groups)
    assert (np.diff(sizes) <= 0).all()


# ---------------------------------------------------------------- the whole step

def test_find_cycle_genes_end_to_end():
    d = _data()
    b = d['blocks']
    seen = []
    out = cc.find_cycle_genes(d['L'], d['s_genes'], d['g2m_genes'], resolution=0.3, seed=0,
                              report=lambda f, m: seen.append((f, m)))
    assert out['related'][b['listed_s']].all() and out['related'][b['listed_g2m']].all()
    assert out['related'][b['found_s']].all() and out['related'][b['found_g2m']].all()
    for name in ('marker_0', 'marker_1', 'marker_2', 'falling', 'background'):
        assert not out['related'][b[name]].any(), name
    assert out['n_groups'] >= 3
    assert out['groups'].shape == (d['L'].shape[0],)
    assert out['n_related_all_cells'] > out['related'].sum()      # the markers of type 0
    assert set(out) >= {'S_score', 'G2M_score', 'phase', 'r_s', 'r_g2m', 'r_s_all', 'r_g2m_all', 'listed'}
    assert seen and seen[-1][0] <= 1.0 and all(0 <= f <= 1 for f, _ in seen)


def test_given_groups_replace_or_cross_the_automatic_ones():
    d = _data()
    b = d['blocks']
    given = cc.find_cycle_genes(d['L'], d['s_genes'], d['g2m_genes'], auto_groups=False,
                                groups=d['cell_type'], seed=0)
    assert given['n_groups'] == 3
    assert not given['related'][b['marker_0']].any()
    sample = np.arange(d['L'].shape[0]) % 2
    crossed = cc.find_cycle_genes(d['L'], d['s_genes'], d['g2m_genes'], groups=sample,
                                  resolution=0.3, seed=0)
    auto = cc.find_cycle_genes(d['L'], d['s_genes'], d['g2m_genes'], resolution=0.3, seed=0)
    assert crossed['n_groups'] == 2 * auto['n_groups']


def test_no_grouping_is_refused():
    d = _data()
    with pytest.raises(ValueError, match='groups'):
        cc.find_cycle_genes(d['L'], d['s_genes'], d['g2m_genes'], auto_groups=False)


def test_scores_only_flags_the_listed_genes():
    d = _data()
    out = cc.find_cycle_genes(d['L'], d['s_genes'], d['g2m_genes'], find_genes=False)
    assert (out['related'] == (d['s_genes'] | d['g2m_genes'])).all()
    assert out['r_s'] is None and out['n_groups'] == 0


def test_a_listed_gene_nobody_expresses_stays_flagged():
    d = _data()
    L = d['L'].tolil()
    gone = d['blocks']['listed_s'][0]
    L[:, gone] = 0
    out = cc.find_cycle_genes(L.tocsr(), d['s_genes'], d['g2m_genes'], auto_groups=False,
                              groups=d['cell_type'])
    assert out['related'][gone]


def test_the_result_does_not_depend_on_matrix_type():
    d = _data()
    a = cc.find_cycle_genes(d['L'], d['s_genes'], d['g2m_genes'], auto_groups=False, groups=d['cell_type'])
    b = cc.find_cycle_genes(d['L'].toarray(), d['s_genes'], d['g2m_genes'], auto_groups=False,
                            groups=d['cell_type'])
    assert np.allclose(a['r_s'], b['r_s'], atol=1e-6)
    assert (a['related'] == b['related']).all()


# ---------------------------------------------------------------- cryten

needs_cryten = pytest.mark.skipif(not HAVE_CRYTEN, reason='cryten is not importable')


@needs_cryten
def test_scores_and_correlations_equal_crytens():
    import pandas as pd
    from cryten import broad

    d = _data()
    ours = _scores(d, seed=0)
    theirs = broad.cell_cycle_scores(d['L'], d['s_genes'], d['g2m_genes'], 0)
    assert np.allclose(ours['S_score'], theirs.S_score.values)
    assert np.allclose(ours['G2M_score'], theirs.G2M_score.values)
    assert list(ours['phase']) == list(theirs.phase.values)
    listed = d['s_genes'] | d['g2m_genes']
    scores = pd.DataFrame({'S_score': ours['S_score'], 'G2M_score': ours['G2M_score']})
    for groups in (None, d['cell_type']):
        t = broad.cycle_related_genes(d['L'], scores, groups, listed, 0.15)
        o = cc.cycle_related_genes(d['L'], ours['S_score'], ours['G2M_score'], groups=groups, listed=listed)
        assert np.allclose(o['r_s'], t.r_s.values, atol=1e-9)
        assert np.allclose(o['r_g2m'], t.r_g2m.values, atol=1e-9)
        assert (o['related'] == t.related.values).all()
    assert np.allclose(cc.pct_counts(d['counts'], listed), broad.pct_counts(d['counts'], listed))


@needs_cryten
def test_the_whole_step_equals_crytens_with_the_same_settings():
    from cryten import broad

    d = _data()
    listed = d['s_genes'] | d['g2m_genes']
    detected = np.asarray((d['L'] > 0).sum(0)).ravel() > 0
    theirs_scores = broad.cell_cycle_scores(d['L'], d['s_genes'], d['g2m_genes'], 0)
    tab, glob, grp = broad.find_cycle_genes(
        d['L'], theirs_scores, detected, listed, min_r=0.15, n_top=cc.GROUP_N_TOP, flavor='cell_ranger',
        n_pcs=cc.GROUP_N_PCS, n_neighbors=cc.GROUP_N_NEIGHBORS, resolution=0.3, n_iterations=2, seed=0)
    ours = cc.find_cycle_genes(d['L'], d['s_genes'], d['g2m_genes'], resolution=0.3, seed=0)
    assert (ours['groups'] == grp).all()
    assert np.allclose(ours['r_s'], tab.r_s.values, atol=1e-9)
    assert (ours['related'] == (tab.related.values & detected) | listed).all()
