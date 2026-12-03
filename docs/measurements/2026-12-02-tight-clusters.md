# Tight clusters: choosing the method and its defaults

Date: 2026-12-02. Branch `feat/metacells`. Harness:
`backend/benchmarks/tight_clusters/run.py`. Every number in the *Shipped
method* sections below is that script's output with the shipped
`skopia.tight_clusters` at its defaults unless a condition says otherwise. The
*Alternatives* section reports exploratory scripts that were not kept, and
says so. The tool was called Core clusters when these runs were made; only
the name has changed since.

## Question

Leiden labels every cell. In a population with continuous structure (the
motivating case is limb mesenchymal progenitors) most cluster boundaries fall
where nothing separates the cells, so they move with the resolution and the
seed. Can we label only the cells whose grouping is stable, leave the rest
unassigned, and get groups that are more reproducible and have stronger
markers?

## Data

- **Simulations.** A star tree in a 12-dimensional latent space: a root state
  and four end states, each cell at a position t in [0, 1] along one branch,
  6,000 cells, 2,000 genes, Poisson counts at a mean depth of 3,000. Truth:
  t > 0.8 is the branch's end state, t < 0.2 the root, the rest transitional.
  *Dense ends* piles 55% of cells near the ends and 15% near the root
  (2,924 end-state, 1,958 transitional, 1,118 root cells). *Uniform* spreads t
  evenly (1,204 end-state, 3,572 transitional, 1,224 root), so only geometry
  marks the ends. Processing: normalize to 10,000, log1p, 2,000 HVGs, 30 PCs,
  15 neighbors.
- **E11.5 hindlimb mesenchyme.** 9,186 cells from the lab's annotated E11.5
  hindlimb scRNA-seq object, mesenchyme compartment only, 3,721 feature genes
  (the object's `mes_feature` column), 30 PCs, 15 neighbors. No truth labels.

## Shipped method

Ten Leiden partitions over resolutions 0.5 to 1.0, a different seed each. A
cell's stability is the probability that a 3-step random walk on the graph
ends in the cell's own cluster, averaged over the partitions. Cells at or
above the threshold (0.9) are kept and joined along edges that at least half
of the partitions do not cut; connected groups of 30 or more cells are the
tight clusters.

### Simulations

| | Dense ends | Uniform |
|---|---|---|
| Stability, end-state vs transitional (AUC) | 0.88 | 0.92 |
| kNN density (mean neighbor distance), same contrast (AUC) | 0.60 | 0.50 |
| Threshold 0.9: tight clusters | 5 | 4 |
| Threshold 0.9: cells kept | 78% | 46% |
| Threshold 0.9: end-state cells kept | 98% | 99% |
| Threshold 0.9: transitional cells left out | 45% | 57% |
| Threshold 0.9: root cells kept | 65% | 0% |
| Threshold 0.9: ARI of kept end-state cells against their branch | 1.00 | 1.00 |
| Threshold 0.8: cells kept / transitional left out | 89% / 28% | 61% / 41% |

The four end states are recovered exactly in both. In *dense ends* the root
is a fifth tight cluster, which is correct: it is a dense, separate state there. In
*uniform* the root is not a tight cluster at 0.9 (it is at 0.8, with 27% of its cells).
About half of the transitional cells are still kept at 0.9: the ones adjacent
to an end state on its own branch. The method trims boundaries; it does not
remove everything that is "in between".

### Walk length

| Steps | Dense: AUC, cells kept | Uniform: AUC, cells kept |
|---|---|---|
| 1 | 0.76, 87% | 0.80, 67% |
| 2 | 0.87, 82% | 0.90, 53% |
| 3 (shipped) | 0.89, 78% | 0.92, 46% |
| 5 | 0.89, 68% | 0.93, 38% |
| 8 | 0.88, 56% | 0.93, 29% |

Three steps takes nearly all of the gain. Longer walks keep fewer cells for
no better separation.

### Resolution range

On the simulations a top resolution of 1.5 instead of 1.0 gave the same tight clusters
with fewer cells (72% and 35% kept). On two clean, well-separated 250-cell
groups (the unit-test fixture), 0.5 to 1.5 gave **no tight clusters at all**: above the
data's own structure Leiden splits a homogeneous group at random, differently
each time, so no cell is stable. 0.5 to 1.0 gave both groups whole. That is
why the default top is 1.0 (scanpy's default resolution), why the result
reports the cluster count of each partition, and why a run that assigns under
5% of cells says to lower the top resolution or the threshold.

An automatic cap on the range from seed-to-seed agreement was tried and
dropped: on the limb data the ARI between two seeds at one resolution was
0.45 to 0.66 at every resolution tested (exploratory script, not kept), so it
does not single out a resolution.

### Limb mesenchyme

At the defaults: **8 tight clusters holding 16% of the 9,186 cells**. The ten
partitions had 9 to 15 clusters.

| Threshold | 0.5 | 0.6 | 0.7 | 0.75 | 0.8 | 0.85 | 0.9 | 0.95 |
|---|---|---|---|---|---|---|---|---|
| Tight clusters | 1 | 1 | 1 | 5 | 10 | 11 | 8 | 6 |
| Cells kept | 93% | 78% | 59% | 48% | 36% | 25% | 16% | 6% |

Below about 0.75 the kept cells are one connected mass, which is the honest
answer for a continuum: there is no threshold at which most cells fall into
separate groups.

**Marker contrast.** Mean log2 fold change of each group's top 25 genes by t
statistic (`t-test_overestim_var`), groups compared among the labelled cells,
averaged over groups:

| Labels | Contrast |
|---|---|
| Tight clusters (8 groups, 16% of cells) | 2.60 |
| Leiden, resolution 0.4 (8 clusters, all cells) | 1.61 |
| The same Leiden, cells dropped at random to 16% | 1.59 |

The gain comes from which cells are kept, not from testing fewer cells.

**Repeatability.** Five random 80% subsamples, neighbors recomputed on the
stored PCA, method rerun:

| | Value |
|---|---|
| ARI of tight cluster labels, cells assigned in both runs | 0.98 (minimum 0.95) |
| Jaccard of the two kept sets | 0.68 |
| All-cell Leiden at resolution 1, full data vs subsample (ARI) | 0.63 |

Which tight cluster a cell belongs to is nearly fixed. Whether a borderline cell is
kept is not: about a third of the kept set changes between a full run and an
80% subsample.

## Alternatives tried

These used exploratory scripts on the same three datasets; the scripts were
not kept, so treat the numbers as a record of why each was dropped rather
than as reproducible results. Only the density AUC above is in the harness.

- **kNN density.** End states are not denser than transitional cells in the
  kNN graph: AUC 0.60 and 0.50 above. Density-peak methods have nothing to
  find here.
- **HDBSCAN on the PCA embedding.** Did not separate the end states on the
  simulations at the settings tried.
- **Strict consensus** (cells that no partition ever separates). Fragmented
  into 17 to 34 groups, or chained across branches through single edges,
  depending on the agreement cutoff.
- **Extreme points of a diffusion map.** Recovered the simulated end states
  (ARI 1.00) but on the limb data picked outlier populations (a non-limb
  *Hand1*+ group, flank) and large mixed groups.
- **Merging tight clusters that most partitions group together.** Changed 11 tight clusters to
  10 at one threshold and nothing elsewhere, so it was left out. The result
  instead reports, for each tight cluster, the tight cluster it is most often grouped with and
  how often.
- **Trimming Leiden clusters by silhouette.** Raised the limb marker contrast
  less than tight clusters did in the same exploratory run (2.55 against 2.80, with
  resolutions 0.5 to 1.5).

## What this does not show

- **Stability is graph separation, not density or biology.** A thin, well
  separated chain of cells can be a tight cluster; a real but small state under
  `min_size` cannot.
- **The result depends on the resolution range.** It is the granularity
  dial, and there is no data-driven way here to set it.
- **Differential expression on tight clusters is partly selection.** The cells were
  chosen because they separate, so fold changes and p-values between tight clusters
  are optimistic. Random dropping rules out the "fewer cells" explanation but
  not this one. Confirm a signature on held-out cells or another dataset.
- **Tight clusters in a uniform continuum reflect distance from moving boundaries.**
  The uniform simulation recovers the ends because the ends are far from
  every boundary, not because they are distinct states in any other sense.
- One real dataset. The defaults may be too strict or too loose elsewhere;
  the per-threshold table in every result is there for that reason.
