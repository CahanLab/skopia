"""Tight clusters: what the shipped method does on data with known end states,
and what it buys on a real dataset.

    python benchmarks/tight_clusters/run.py                 # the two simulations
    python benchmarks/tight_clusters/run.py --h5ad x.h5ad   # plus a dataset of yours

The simulation is a star tree: a root state and four end states in a
12-dimensional latent space, each cell at a position t in [0, 1] along one
branch. Truth: t > 0.8 is that branch's end state, t < 0.2 the root, the rest
transitional. ``dense`` piles 55% of the cells near the ends and 15% near the
root; ``uniform`` spreads them evenly, so nothing but the geometry marks the
ends. Counts are Poisson around a log-linear readout of the latent position.

For an .h5ad (log-normalized X, a ``connectivities`` graph) it reports the
tight clusters, how well they repeat on 80% subsamples, and the marker contrast
(mean log2 fold change of each group's top 25 genes by t statistic, groups
compared among the labelled cells) against Leiden with the same number of
clusters, and against that Leiden with cells dropped at random to the tight clusters'
coverage.

Results: docs/measurements/2026-12-02-tight-clusters.md.
"""
from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from skopia.tight_clusters import tight_clusters  # noqa: E402

warnings.filterwarnings('ignore')
THRESHOLDS = (0.8, 0.9)


def simulate(n=6000, k=4, n_genes=2000, dense_ends=True, seed=0, depth=3000) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    d = 12
    ends = rng.normal(size=(k, d))
    ends /= np.linalg.norm(ends, axis=1, keepdims=True)
    branch = rng.integers(0, k, size=n)
    if dense_ends:
        u = rng.random(n)
        t = np.where(u < 0.55, rng.beta(10, 1.5, n), np.where(u < 0.70, rng.beta(1.5, 10, n), rng.random(n)))
    else:
        t = rng.random(n)
    z = t[:, None] * ends[branch] * 3.0 + rng.normal(scale=0.35, size=(n, d))
    w = rng.normal(scale=0.5, size=(d, n_genes)) * (rng.random((d, n_genes)) < 0.15)
    lam = np.exp(z @ w + rng.normal(-1.0, 1.0, size=n_genes))
    lam = lam / lam.sum(1, keepdims=True) * depth * rng.lognormal(0, 0.3, size=(n, 1))
    a = ad.AnnData(sp.csr_matrix(rng.poisson(lam).astype(np.float32)))
    a.obs['truth'] = np.where(t > 0.8, np.char.add('end', branch.astype(str)), np.where(t < 0.2, 'root', 'transit'))
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000)
    sc.pp.pca(a, n_comps=30, mask_var='highly_variable')
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=30)
    return a


def on_simulation(name: str, a: ad.AnnData) -> None:
    truth = a.obs['truth'].to_numpy().astype(str)
    is_end = np.char.startswith(truth, 'end')
    transit = truth == 'transit'
    # A local-density baseline: mean distance to the neighbours, low = dense.
    dist = a.obsp['distances']
    mean_d = np.asarray(dist.sum(axis=1)).ravel() / np.maximum(np.diff(dist.indptr), 1)
    keep = is_end | transit
    print(f"{name}: {a.n_obs} cells, {int(is_end.sum())} end-state, {int(transit.sum())} transitional, "
          f"{int((truth == 'root').sum())} root")
    print(f"  kNN density, end vs transitional AUC: {roc_auc_score(is_end[keep], -mean_d[keep]):.2f}")
    for thr in THRESHOLDS:
        r = tight_clusters(a.obsp['connectivities'], threshold=thr)
        lab = r['labels']
        got = lab >= 0
        both = got & is_end
        if thr == THRESHOLDS[0]:
            print(f"  stability, end vs transitional AUC: {roc_auc_score(is_end[keep], r['score'][keep]):.2f}")
        print(f"  threshold {thr}: {r['n_tight_clusters']} tight clusters, {got.mean():.0%} of cells kept; "
              f"end-state kept {both.sum() / is_end.sum():.0%}, transitional left out {1 - got[transit].mean():.0%}, "
              f"root kept {got[truth == 'root'].mean():.0%}; "
              f"ARI of kept end-state cells vs their branch {adjusted_rand_score(truth[both], lab[both]):.2f}")
    two = tight_clusters(a.obsp['connectivities'], resolution_max=1.5)
    print(f"  resolutions 0.5 to 1.5, threshold 0.9: {two['n_tight_clusters']} tight clusters, {two['n_assigned'] / two['n_cells']:.0%} kept")


def contrast(a: ad.AnnData, labels: np.ndarray, top: int = 25) -> float:
    """Mean log2FC of each group's top genes by t statistic, groups compared
    among the labelled cells, averaged over groups."""
    sub = a[labels != ''].copy()
    sub.obs['g'] = np.asarray(labels[labels != ''], dtype=str)
    sub.obs['g'] = sub.obs['g'].astype('category')
    sc.tl.rank_genes_groups(sub, 'g', method='t-test_overestim_var', n_genes=top)
    lfc = sub.uns['rank_genes_groups']['logfoldchanges']
    return float(np.mean([np.mean(lfc[g]) for g in lfc.dtype.names]))


def leiden_with(a: ad.AnnData, n_clusters: int) -> tuple[np.ndarray, float]:
    """Leiden at the resolution whose cluster count is closest to n_clusters."""
    best = None
    for res in np.round(np.arange(0.1, 2.05, 0.05), 2):
        sc.tl.leiden(a, resolution=float(res), key_added='_l', flavor='igraph', n_iterations=2, random_state=0)
        k = a.obs['_l'].nunique()
        if best is None or abs(k - n_clusters) < abs(best[2] - n_clusters):
            best = (a.obs['_l'].to_numpy().astype(str), float(res), k)
        if k > n_clusters + 2:
            break
    return best[0], best[1]


def on_dataset(path: str) -> None:
    a = ad.read_h5ad(path)
    g = a.obsp['connectivities']
    r = tight_clusters(g)
    lab = r['labels']
    print(f"{Path(path).name}: {a.n_obs} cells")
    print(f"  defaults: {r['n_tight_clusters']} tight clusters, {r['n_assigned'] / r['n_cells']:.0%} of cells kept; "
          f"partitions had {min(r['clusters_per_partition'])} to {max(r['clusters_per_partition'])} clusters")
    print('  by threshold: ' + ', '.join(f"{c['threshold']}: {c['n_tight_clusters']} ({c['fraction']:.0%})" for c in r['curve']))
    tight_lab = np.where(lab >= 0, np.char.add('C', lab.astype(str)), '')
    leiden, res = leiden_with(a, r['n_tight_clusters'])
    rng = np.random.default_rng(0)
    dropped = np.where(rng.random(a.n_obs) < (lab >= 0).mean(), leiden, '')
    print(f"  marker contrast (mean log2FC, top 25 genes per group): tight clusters {contrast(a, tight_lab):.2f}; "
          f"Leiden resolution {res} ({len(set(leiden))} clusters, all cells) {contrast(a, leiden):.2f}; "
          f"the same Leiden with cells dropped at random to the tight clusters' coverage {contrast(a, dropped):.2f}")
    # Repeatability: 80% of the cells, neighbours recomputed on the stored PCA.
    aris, jac, l_aris = [], [], []
    sc.tl.leiden(a, resolution=1.0, key_added='_full', flavor='igraph', n_iterations=2, random_state=0)
    for seed in range(5):
        idx = np.sort(np.random.default_rng(seed).choice(a.n_obs, int(0.8 * a.n_obs), replace=False))
        s = a[idx].copy()
        sc.pp.neighbors(s, n_neighbors=15, use_rep='X_pca')
        sub = tight_clusters(s.obsp['connectivities'])['labels']
        both = (lab[idx] >= 0) & (sub >= 0)
        aris.append(adjusted_rand_score(lab[idx][both], sub[both]))
        jac.append(both.sum() / ((lab[idx] >= 0) | (sub >= 0)).sum())
        sc.tl.leiden(s, resolution=1.0, key_added='_l', flavor='igraph', n_iterations=2, random_state=0)
        l_aris.append(adjusted_rand_score(a.obs['_full'].to_numpy()[idx], s.obs['_l'].to_numpy()))
    print(f"  five 80% subsamples: ARI of tight cluster labels among cells kept in both runs {np.mean(aris):.2f} "
          f"(min {np.min(aris):.2f}); Jaccard of the kept sets {np.mean(jac):.2f}; "
          f"all-cell Leiden at resolution 1, full vs subsample ARI {np.mean(l_aris):.2f}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--h5ad', help='a dataset with log-normalized X, X_pca and a connectivities graph')
    parser.add_argument('--skip-simulations', action='store_true')
    args = parser.parse_args()
    if not args.skip_simulations:
        on_simulation('dense ends', simulate(dense_ends=True))
        on_simulation('uniform', simulate(dense_ends=False))
    if args.h5ad:
        on_dataset(args.h5ad)
