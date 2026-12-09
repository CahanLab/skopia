"""Cell-cycle scores and the genes that follow them.

Dividing cells of any type share a large gene program. Left among the
features, it pulls the S and G2/M cells of a type together, and in an
integration it decides which cells are paired across batches. The handling
here keeps the program out of feature selection and changes nothing else:
no value is regressed out and no gene is removed.

1. Every cell gets an S and a G2/M score from two gene lists (scanpy's
   ``score_genes_cell_cycle``).
2. A gene is *cell-cycle related* if it is listed, or if its Pearson
   correlation with either score is above ``min_r``. Only genes that rise
   with a score count: a highly expressed gene falls a little in dividing
   cells because the program takes a share of the counts, and that dilution
   is no reason to drop it.
3. The correlation is taken within groups of similar cells. A marker of a
   cell type that divides more than the others follows the scores across
   all cells without belonging to the program; inside the cell types it
   does not. The groups come from a clustering in which no gene that
   follows the scores over all cells is a feature, so the cycle cannot have
   shaped them, optionally crossed with label columns (the sample).

This is a port of the handling in cryten (``cryten/broad.py``:
``cell_cycle_scores``, ``cycle_related_genes``, ``find_cycle_genes``),
written to give the same numbers with the same settings;
``tests/test_cell_cycle.py`` compares the two when cryten is importable.
Departures: the grouping PCA always uses ``GROUP_N_PCS`` components (cryten
can choose the number from the elbow of the variance); a listed gene stays
flagged when no cell in scope expresses it; the groups can be crossed with
labels given by the caller.

Pure: arrays in, arrays out. scanpy is imported inside the functions.
"""
from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import scipy.sparse as sp

DEFAULT_MIN_R = 0.15
MIN_LISTED = 5            # detected genes needed of each list
PHASES = ('G1', 'S', 'G2M')

# The clustering that groups similar cells. cryten's values; the resolution
# is low on purpose, since the groups only have to hold cell types apart.
GROUP_N_TOP = 4000
GROUP_FLAVOR = 'cell_ranger'
GROUP_N_PCS = 30
GROUP_N_NEIGHBORS = 15
GROUP_RESOLUTION = 0.1
GROUP_N_ITERATIONS = 2

Report = Callable[[float, str], None]


def _csr(M, dtype=np.float32) -> sp.csr_matrix:
    return sp.csr_matrix(M, dtype=dtype)


def detected_genes(L) -> np.ndarray:
    """True for genes with a value above zero in at least one cell."""
    L = _csr(L)
    return np.asarray((L > 0).sum(0)).ravel() > 0


def check_lists(L, s_genes, g2m_genes) -> tuple[np.ndarray, np.ndarray]:
    """The two lists cut to detected genes; ValueError when either is too short."""
    det = detected_genes(L)
    s = np.asarray(s_genes, bool) & det
    g = np.asarray(g2m_genes, bool) & det
    if s.sum() < MIN_LISTED or g.sum() < MIN_LISTED:
        raise ValueError(
            f"Only {int(s.sum())} S and {int(g.sum())} G2/M genes of the lists are detected in these "
            f"cells; {MIN_LISTED} of each are needed to score the cell cycle.")
    return s, g


def cell_cycle_scores(L, s_genes, g2m_genes, seed: int = 0) -> dict[str, np.ndarray]:
    """S score, G2/M score and scanpy's phase of every cell.

    ``L`` holds log-normalized values; ``s_genes`` / ``g2m_genes`` are
    True/False per gene. A score is the mean of the listed genes minus the
    mean of control genes of similar average expression, so the scores are
    RELATIVE to the cells given: they average about zero whether 2% or all
    of the cells divide, and cannot say how many do. ``phase`` is scanpy's
    rule (S or G2M, whichever score is higher, if it is above zero; else
    G1): it orders cells that divide, and in a resting population still
    calls about half the cells S or G2M. :func:`pct_counts` is the absolute
    measure.
    """
    import anndata as ad  # noqa: PLC0415
    import scanpy as sc  # noqa: PLC0415

    a = ad.AnnData(_csr(L))
    a.var_names = [str(i) for i in range(a.n_vars)]
    sc.tl.score_genes_cell_cycle(
        a, s_genes=[str(i) for i in np.flatnonzero(s_genes)],
        g2m_genes=[str(i) for i in np.flatnonzero(g2m_genes)], random_state=seed)
    return {
        'S_score': a.obs['S_score'].values.astype(float),
        'G2M_score': a.obs['G2M_score'].values.astype(float),
        'phase': a.obs['phase'].astype(str).values.astype(object),
    }


def pct_counts(X, genes) -> np.ndarray:
    """Percent of each cell's counts that fall on ``genes``; 0 for a cell without counts."""
    X = sp.csr_matrix(X)
    total = np.asarray(X.sum(1)).ravel().astype(np.float64)
    part = np.asarray(X[:, np.flatnonzero(genes)].sum(1)).ravel().astype(np.float64)
    return np.divide(100.0 * part, total, out=np.zeros(len(total)), where=total > 0)


def group_codes(*labels) -> np.ndarray:
    """One integer per cell for the combination of its labels, 0, 1, ... in order of first appearance."""
    if not labels:
        raise ValueError("group_codes needs at least one array of labels.")
    n = len(labels[0])
    combined = np.zeros(n, dtype=np.int64)
    for lab in labels:
        lab = np.asarray(lab)
        if len(lab) != n:
            raise ValueError("Label arrays differ in length.")
        _, inverse = np.unique(lab.astype(str), return_inverse=True)
        combined = combined * (int(inverse.max()) + 1) + inverse
    _, first, inverse = np.unique(combined, return_index=True, return_inverse=True)
    rank = np.empty(len(first), dtype=np.int64)
    rank[np.argsort(first)] = np.arange(len(first))
    return rank[inverse]


def cycle_related_genes(
    L, s_score, g2m_score, groups=None, listed=None, min_r: float = DEFAULT_MIN_R,
) -> dict[str, np.ndarray]:
    """Per gene: ``r_s``, ``r_g2m`` and ``related`` (listed, or r above ``min_r`` for either score).

    With ``groups`` (a label per cell) the correlation is taken within the
    groups: group means are removed from the gene and from the score first.
    A gene without variance has r 0.
    """
    X = _csr(L, np.float64)
    n, g = X.shape
    codes = np.zeros(n, dtype=np.int64) if groups is None else group_codes(groups)
    M = sp.csr_matrix((np.ones(n), (codes, np.arange(n))), shape=(int(codes.max()) + 1, n))
    size = np.asarray(M.sum(1)).ravel()
    gmean = np.asarray((M @ X).todense()) / size[:, None]                 # groups x genes
    ssx = np.asarray(X.multiply(X).sum(0)).ravel() - (size[:, None] * gmean ** 2).sum(0)
    out: dict[str, np.ndarray] = {}
    for name, y in (('r_s', s_score), ('r_g2m', g2m_score)):
        y = np.asarray(y, dtype=np.float64)
        yc = y - (np.asarray(M @ y).ravel() / size)[codes]
        # yc sums to zero in every group, so the sum of x * yc is already the
        # centered cross product and the sparse matrix is never centered.
        num = np.asarray(X.T @ yc).ravel()
        den = np.sqrt(np.clip(ssx, 0, None) * float(yc @ yc))
        out[name] = np.divide(num, den, out=np.zeros(g), where=den > 1e-12)
    ann = np.zeros(g, bool) if listed is None else np.asarray(listed, bool)
    out['related'] = ann | (np.maximum(out['r_s'], out['r_g2m']) > float(min_r))
    return out


def cycle_free_groups(
    L, allowed, *, n_top: int = GROUP_N_TOP, n_pcs: int = GROUP_N_PCS,
    n_neighbors: int = GROUP_N_NEIGHBORS, resolution: float = GROUP_RESOLUTION,
    n_iterations: int = GROUP_N_ITERATIONS, seed: int = 0,
) -> np.ndarray:
    """A clustering made from the ``allowed`` genes alone: labels 0, 1, ... by decreasing size.

    Highly variable genes among the allowed, detected genes (``cell_ranger``
    on the log values), a PCA of centered, unscaled values, scanpy's neighbor
    graph and Leiden. Every step is scanpy's, called as cryten calls it.
    """
    import anndata as ad  # noqa: PLC0415
    import pandas as pd  # noqa: PLC0415
    import scanpy as sc  # noqa: PLC0415

    L = _csr(L)
    n_cells = L.shape[0]
    idx = np.flatnonzero(np.asarray(allowed, bool) & detected_genes(L))
    if len(idx) < 3 or n_cells < 4:
        return np.zeros(n_cells, dtype=int)
    a = ad.AnnData(L[:, idx])
    a.uns['log1p'] = {'base': None}
    hv = sc.pp.highly_variable_genes(
        a, n_top_genes=int(min(n_top, len(idx))), flavor=GROUP_FLAVOR, inplace=False,
    )['highly_variable'].values.astype(bool)
    most = max(2, min(n_cells - 2, int(hv.sum()) - 1))
    p = ad.AnnData(sp.csr_matrix(L[:, idx[hv]], dtype=np.float32))
    n_comps = int(min(max(2, min(int(n_pcs), most)), min(p.shape) - 1))
    try:
        sc.pp.pca(p, n_comps=n_comps, zero_center=True, svd_solver='arpack', random_state=seed)
    except Exception:  # ARPACK can fail to converge
        sc.pp.pca(p, n_comps=n_comps, zero_center=True, svd_solver='randomized', random_state=seed)
    scores = np.asarray(p.obsm['X_pca'], dtype=np.float32)[:, :int(n_pcs)]
    k = ad.AnnData(np.zeros((n_cells, 1), dtype=np.float32))
    k.obsm['X_rep'] = np.array(scores, dtype=np.float32, copy=True)
    sc.pp.neighbors(k, n_neighbors=int(min(n_neighbors, n_cells - 1)), use_rep='X_rep',
                    metric='euclidean', random_state=seed)
    c = ad.AnnData(np.zeros((n_cells, 1), dtype=np.float32))
    sc.tl.leiden(c, resolution=float(resolution), n_iterations=int(n_iterations), random_state=seed,
                 adjacency=k.obsp['connectivities'].tocsr(), flavor='igraph', directed=False)
    raw = pd.Series(c.obs['leiden'].astype(str).values)
    order = raw.value_counts(sort=True).index                 # ties keep first-seen order
    return raw.map({name: i for i, name in enumerate(order)}).values.astype(int)


def find_cycle_genes(
    L, s_genes, g2m_genes, *,
    min_r: float = DEFAULT_MIN_R,
    find_genes: bool = True,
    auto_groups: bool = True,
    groups=None,
    resolution: float = GROUP_RESOLUTION,
    seed: int = 0,
    report: Report | None = None,
) -> dict[str, Any]:
    """Scores for every cell and the cell-cycle-related genes.

    Args:
        L: log-normalized values, cells x genes.
        s_genes, g2m_genes: True/False per gene, the two lists.
        min_r: a gene is related when it rises with either score with a
            correlation above this, within the groups.
        find_genes: False scores the cells and flags the listed genes only.
        auto_groups: group similar cells by a clustering the cycle cannot
            have shaped (:func:`cycle_free_groups`).
        groups: labels per cell (one array, or a list of arrays) that the
            correlation is also taken within, such as the sample. Crossed
            with the automatic groups, or used alone when those are off.
        resolution: Leiden resolution of the automatic grouping.

    Returns:
        ``S_score``, ``G2M_score``, ``phase`` per cell; per gene ``listed``,
        ``related``, ``r_s`` / ``r_g2m`` (within the groups) and ``r_s_all``
        / ``r_g2m_all`` (over all cells); ``groups`` (a code per cell),
        ``n_groups`` and ``n_related_all_cells``. Without ``find_genes`` the
        correlations and groups are None and ``n_groups`` is 0.
    """
    def tell(frac: float, message: str) -> None:
        if report is not None:
            report(frac, message)

    L = _csr(L)
    s_det, g_det = check_lists(L, s_genes, g2m_genes)
    listed = np.asarray(s_genes, bool) | np.asarray(g2m_genes, bool)
    given = None
    if groups is not None:
        arrays = groups if isinstance(groups, (list, tuple)) else [groups]
        given = [np.asarray(a) for a in arrays]
    if find_genes and not auto_groups and not given:
        raise ValueError(
            "The correlation needs groups of similar cells: over all cells, the markers of a cell "
            "type that divides more than the others are taken for cell-cycle genes. Keep the "
            "automatic groups on or give label columns.")

    tell(0.05, 'Scoring cells')
    scores = cell_cycle_scores(L, s_det, g_det, seed)
    out: dict[str, Any] = {**scores, 'listed': listed}
    if not find_genes:
        out.update(related=listed.copy(), r_s=None, r_g2m=None, r_s_all=None, r_g2m_all=None,
                   groups=None, n_groups=0, n_related_all_cells=None)
        tell(1.0, 'Done')
        return out

    detected = detected_genes(L)
    tell(0.25, 'Finding genes that follow the scores over all cells')
    overall = cycle_related_genes(L, scores['S_score'], scores['G2M_score'], None, listed, min_r)
    labels = list(given or [])
    if auto_groups:
        tell(0.4, 'Grouping similar cells without those genes')
        labels.insert(0, cycle_free_groups(L, detected & ~overall['related'], resolution=resolution, seed=seed))
    codes = group_codes(*labels)
    tell(0.8, 'Finding genes that follow the scores within the groups')
    within = cycle_related_genes(L, scores['S_score'], scores['G2M_score'], codes, listed, min_r)
    out.update(
        related=(within['related'] & detected) | listed,
        r_s=within['r_s'], r_g2m=within['r_g2m'],
        r_s_all=overall['r_s'], r_g2m_all=overall['r_g2m'],
        groups=codes, n_groups=int(codes.max()) + 1,
        n_related_all_cells=int(((overall['related'] & detected) | listed).sum()),
    )
    tell(1.0, 'Done')
    return out
