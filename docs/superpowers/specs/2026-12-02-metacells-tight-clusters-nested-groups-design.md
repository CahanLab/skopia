# Metacells, tight clusters, and nested plot groups: design

Date: 2026-12-02. Branch `feat/metacells`. Requested in one message with
"proceed without my input unless needed", so the approach choices below were
made without a review round; each is stated with its reason.

## Intent

1. Compute metacells de novo (by similarity) or from annotation (sample, cell
   type), with a choice of aggregation, and have the result behave like any
   scRNA-seq dataset.
2. For populations with continuous structure (limb mesenchymal progenitors),
   find only the groups of cells that are clearly distinct and leave the
   cells between them unclustered, expecting cleaner signatures.
3. Let heatmaps and dot plots group cells by several `.obs` columns, such as
   cluster and then sample.

Both analyses should reuse upstream results (the kNN graph) and pick defaults
from the literature and from the data.

## Metacells

**Approaches.** (a) SuperCell: walktrap on the existing kNN graph, cut at
n / gamma. (b) MetaCell / Metacell-2: own graph construction, resampling,
outlier pruning. (c) SEACells: kernel archetypal analysis. (d) Leiden at a
high resolution as a stand-in.

**Chosen: (a).** It is the only one that takes the dataset's existing graph
as its whole input, has one parameter with a direct meaning, and is small
enough to reimplement with igraph, which is already a dependency. (b) and (c)
are separate packages with their own preprocessing, which would ignore the
user's gene choice and graph. (d) has no size control.

**Decisions.**

- The result is a **new dataset in its own slot**, as Merge Spots and Combine
  make one. A metacell matrix inside the source AnnData would need every tool
  to learn a second observation axis.
- The source gains only `obs['metacell']` (the id), so the membership can be
  used for coloring and is exported.
- **Supervised mode** is one metacell per label combination. The per-label
  constraint on the similarity mode (`within`) covers "by similarity, but
  per sample".
- **Aggregation**: sum of raw counts (the `counts` layer, else an integer
  `X`) or mean of `X`; `auto` sums when counts exist. Sum is refused on a
  non-integer matrix.
- **Suggested gamma**: 160,000 counts per metacell (Metacell-2's target) from
  the median depth, clamped to 10 to 50 (SuperCell's documented range), never
  leaving under 50 metacells; 20 without counts (SuperCell 2.0's default).
- **Scaling**: components above 20,000 cells are cut into Leiden blocks before
  walktrap. SuperCell samples cells and maps the rest by nearest metacell in
  PCA space; blocks need only the graph.
- `.obs` carry-over: majority label (+ purity on request) for label columns,
  mean for numeric ones, share true for booleans; `.obsm` as member means.
  Graphs and PCA are not carried: they describe cells.

**Not done.** Size-weighted downstream tests; outlier pruning; a preview
step; distinct tab names for repeated runs.

## Tight clusters

**Approaches measured** (details and numbers in
`docs/measurements/2026-12-02-tight-clusters.md`): kNN density peaks; HDBSCAN
on the embedding; strict consensus of Leiden partitions; extreme points of a
diffusion map; an ensemble of Leiden partitions with a per-cell stability
score. Clustering metacells was considered and not measured, for the reason
below.

**Chosen: ensemble stability.** It was the only one that recovered the end
states of both simulations and gave sensible groups on limb mesenchyme. The
metacell idea did not help here: metacells reduce noise but every metacell
still gets a cluster, so the "leave the periphery unclustered" requirement
has to come from somewhere else. The two tools are independent.

**Decisions.**

- Stability = probability that a 3-step random walk ends in the cell's own
  cluster, averaged over partitions. One step only sees the outermost layer.
- Tight clusters = connected components of kept cells over edges that at least half
  of the partitions keep together, of at least `min_size` cells.
- Defaults: resolutions 0.5 to 1.0, 10 partitions, threshold 0.9, min size 30.
  The top resolution is the granularity dial and the main risk (too high
  gives no tight clusters), so the result reports partition cluster counts and a
  note when under 5% of cells are assigned.
- The result carries a per-threshold table so a second run is chosen from
  the first rather than by trial.
- A scoped operation in the named-subset system (`tight_<name>`).
- Name: "Tight clusters", after Tseng and Wong's tight clustering, the
  statistical precedent. The first version shipped to `main` as "Core
  clusters" (the Allen Institute's term); Patrick chose the rename the same
  day, before any release. Superseded reasoning: "core" was picked because
  "core" is the Allen Institute's term and reads correctly to a biologist.

**Not done.** Merging tight clusters (measured: almost no effect); automatic choice
of the resolution range (seed agreement does not single one out); assigning
unassigned cells to the nearest tight cluster afterwards.

## Nested plot groups

**Approaches.** (a) A `then_by` list of columns nested inside `obs_column`,
resolved to composite groups server-side. (b) Have the user make a combined
`.obs` column and group by that. (c) Facet into one plot per sample.

**Chosen: (a).** (b) pollutes `.obs` and loses the tiered labels and the
first column's colors; (c) breaks the shared row order and scale.

**Decisions.** One group per combination that has cells; first column
outermost; nested columns in their own category order; the group pick,
colors, marker-block order and the dot plot's cluster ordering act on the
first column; `then_by` is a figure *input* next to `obs_column`; each group
carries `levels` so the client never parses the joined name.

## Verification

Backend and frontend suites; all three driven in the browser on the limb
mesenchyme dataset on an isolated stack.
