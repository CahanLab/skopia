# Roadmap / future work

Notes on planned improvements. Add new items as they come up.

## Next up: core marker-gene set per cluster (adaptive)

Identify a **core set of genes that distinguishes each cluster from all others**
(per-cluster one-vs-rest markers), likely with **adaptive filtering** — i.e.
pick the minimal/robust gene set per cluster rather than a fixed top-N, adapting
thresholds (effect size, specificity, detection fraction) to each cluster's
separability. Open design questions to settle when we start: one-vs-rest vs
pairwise; ranking statistic (AUROC / log-fold-change / specificity score);
how "adaptive" chooses the cutoff (e.g. elbow on the ranked statistic, or a
target separability); de-duplhication across clusters; and how it surfaces in
the UI (a new Analyze → Genes tool writing a gene set per cluster). Build on the
existing diffexp / marker-gene plumbing.

## Cell typing (PySingleCellNet)

- **Intermediate vs Hybrid.** `pySingleCellNet.tl.categorize_classification`
  splits cells that clear more than one class threshold into *Intermediate*
  (the classes are close in a cell-type relatedness graph) and *Hybrid* (they
  are not). skopia has no such graph, so it reports those cells as **Ambiguous**.
  To do this properly we'd need the training-time graph — PySCN builds it with
  `paga_connectivities_to_igraph` on the reference — persisted alongside the
  classifier. Worth proposing upstream: `train_classifier` could stash the PAGA
  graph in the returned dict, which would make the full categorization portable
  to any consumer.
- **Gene symbols containing `_`.** PySCN encodes gene pairs as the string
  `geneA_geneB` and decodes with `split("_")`, so such symbols can't round-trip.
  skopia currently excludes them at training time and refuses clearly when too
  few remain. A delimiter that can't occur in a symbol (or storing pairs as
  tuples rather than joined strings) would fix this upstream; until then any
  dataset using underscores in gene names — including our own
  `toy_spatial.h5ad` — cannot train a classifier.
- **Held-out assessment in the UI.** `tl.create_classifier_report` +
  `pl.heatmap_classifier_report` give precision/recall/F1 per class against
  ground truth. The Train tab could hold out a fraction of cells, score the
  classifier on them, and show the confusion matrix — turning "it trained" into
  "here's how well it works" before anyone applies it to a query.
- **Cross-species classifiers.** Gene matching is exact, with an opt-in
  case-insensitive fallback for the `ACTB`/`Actb` case. A real ortholog table
  would let a mouse classifier be applied to human data (and vice versa) — the
  same missing piece as the L-R item below, so one table would serve both.

## Ligand-Receptor (Analyze → Spatial → Ligand-Receptor)

- **Proper mouse→human ortholog table.** The bundled L-R database (`backend/skopia/data/lr_pairs.csv`) uses human UPPERCASE HGNC symbols. Mouse data currently works via case-insensitive matching (`Pdgfb` → `PDGFB`) in `prepare_ligrec`, mirroring CytoSignal. This is a heuristic and fails for genes whose mouse/human symbols genuinely differ, or 1:many ortholog cases. **We need to add a real ortholog mapping** (e.g. MGI `HOM_MouseHumanSequence`, or Ensembl BioMart orthologs) as an option, selectable by species, so mouse (and other species) genes map to the human database correctly. Until then, document the limitation in the tool.
- Possible follow-ups: Ensembl-ID → symbol fallback when `.var_names` are Ensembl IDs; expose `p_thresh` re-thresholding from stored p-values without re-running; per-interaction spatial-variability ranking (SPARK-X / Moran's I).

## Panels (multi-panel embedding figures)

- **PNG export gaps.** Text annotations and per-panel colour bars are drawn
  live but not in the exported PNG.
- **Saved crops survive filtering.** A saved Panels figure keeps a crop as
  cell indices and refuses to open once cells are removed; storing
  `obs_names` instead would let it reopen on the cells that remain (about
  1 MB of JSON in `uns` for a 42k-cell crop). Saving shipped 2026-11-30.
- **A saved figure's id can be reused.** Figure ids come from a counter in
  `uns`; reloading the `.h5ad` from before a save can hand the same id to a
  new figure, and a Panels *Save* holding the old id then updates that one
  (refused if it is another kind). Checking the record's kind and title
  before an update would catch it.

## Found while writing the docs (2026-11-30, not fixed)

Verified by running it (browser or a test script):

- **Log1p with a cell mask does nothing.** `run_log1p` passes `out=` a
  boolean-indexed copy (`np.log1p(csr.data[mask], out=csr.data[mask])`,
  adaptor.py ~9447; the dense branch has the same shape), so the data is
  unchanged, yet the step is logged as done.
- **Record panel says a Cell subset step "runs on the whole dataset"**, but the
  exported notebook replays the recorded selection: the notebook reproduced
  `leiden_mesen` 231/208/161 exactly. Same stale wording in the export header
  for marker genes, diffusion map, stemFinder and CNV, which also replay.
- **Combine Neighbors text is stale**: says the result replaces
  `obsp['connectivities']` and becomes the default graph; it writes
  `combined_connectivities`, and the success message tells you to re-run into
  `connectivities` although Leiden/UMAP now have a kNN graph picker.
- **README's "Leiden on the spatial graph finds spatial domains"** (now removed
  from the README): on `toy_spatial_3sections` it gives 14 geometric patches;
  domains need Combine Neighbors (the spatial-domains tutorial shows both).
- File menu *Combine datasets…* subtitle "Place 2+ ST h5ads left-to-right"
  predates non-spatial combine. Localize reference picker preselects the first
  spatial dataset, not an obvious match.
- Panels tab tooltip still says "(unsaved)"; Figures tab tooltip lists only
  the enrichment kinds.

Reported by doc writers from reading the code (check before fixing):

- Expression/barplot figures with frozen mask indices have no cell-count check
  (only Panels refuses after cells change), so they can draw the wrong cells.
- PNGs attached to the analysis record are dropped from the saved h5ad.
- Cell typing writes `uns['pyscn']` without the `skopia_` prefix.
- Add species column (`.var`) and Spatial Neighbors' `section_col` are missing
  from `_log_action`, so the notebook omits or changes them.
- Shipped `config.yaml`: `scanpy.filter_genes.min_cells` is read by nothing
  (field is `min_cells_pct`); `string_required_score` / `string_partner_limit`
  are read by nothing (STRING dialog hard-codes 400 / 30);
  `cluster_gene_sets.use_gene_mask: false` while README/CHANGELOG said on.
- Display defaults disagree: config `point_size` 1 / `clip_percentile` 0.0,
  store fallback 3 / 1.0, bivariate route clip 1.0.
- Highlight layers and bivariate coloring always score with the mean pipeline,
  even with Display set to UCell.
- Multi-set Contour reads only `spatial` / `X_spatial`, ignoring a chosen
  Localize map. Map quality scores only embeddings named `*pred*`/`*spatial*`.
- Spatial Autocorrelation: `spatially_variable` comes from the analytic BH p
  whatever the permutations say; clearing the gene subset still tests only
  HVGs when the column exists. Its top genes go to Manual; the "Spatially
  Variable" category is never filled.
- Ligand-Receptor and line association take `.X` as-is (LR normalizes it
  itself, assuming counts), with no layer choice or warning.
- Human Exclude Genes preset includes `^ENS`, which matches every gene of an
  Ensembl-indexed dataset.
- DEG with 3+ groups opens Find Marker Genes with all groups ticked; marker
  filters labeled "%" take fractions 0-1.
- Lasso selects masked cells. A dataset whose only embedding has 3+ columns
  cannot switch to 3D (axes picker needs >1 embedding).
- `SKOPIA_DATA_PATH` does not load `.rds` (only File → Load… converts it).
- The in-app Localize guide's injective numbers (2,683 spots, 7%) disagree with
  the old README/CHANGELOG (1,522, "a few percent").
- No LICENSE file in the repo; `backend/pyproject.toml` and `CITATION.cff`
  say MIT.

## Found while building Metacells, Tight clusters and nested plot groups (2026-12-02)

Open items, none blocking:

- Metacells: Skopia's tests do not weight a metacell by `n_cells`, so a
  3-cell metacell counts like a 60-cell one. Numeric `.obs` columns on the
  metacell dataset are per-cell means (`total_counts` is not the metacell's
  total). Two runs from one source give two tabs with the same name. No
  preview of the size distribution before the run. SuperCell's approximate
  mode (sample, then map the rest) is not implemented; large graphs are cut
  into Leiden blocks instead, which was timed but not compared for quality.
- Tight clusters: the resolution range is set by hand; seed-to-seed agreement
  did not single out a top resolution on the limb data. There is no step that
  assigns the unassigned cells to their nearest tight cluster afterwards. Evidence is
  two simulations and one real dataset
  (`docs/measurements/2026-12-02-tight-clusters.md`). The palette fix that
  keeps a tight cluster from being drawn in the gray of `unassigned` is pinned by a
  test but was not looked at again in the browser.
- Nested plot groups: with one dominant group (84% `unassigned`), the other
  groups' blocks are slivers in the per-cell heatmap; *one value per cell
  group* is the readable view. The band reserved for slanted labels stays
  empty above the tiers when the labels are upright.
- `GET /api/obs/summaries` is requested about 11 times per refresh, once per
  hook instance.
- React warns that `CellPanel` / `CategoryColumn` mixes the `border`
  shorthand with a longhand border property on rerender.

## Found while building balanced groups for Metacells and Downsample (2026-12-03)

Open items, none blocking:

- Metacells by annotation: depth is matched to the shallowest profile only;
  there is no field for a chosen total, and by similarity has no depth
  matching. A balanced profile is one random draw; nothing repeats the draw
  and reports the spread. The left-out groups are listed in column order,
  not by size.
- Downsample: balancing takes one column, not a combination of columns, and
  reads it through `GET /api/obs/{column}`, so a column whose name contains
  `/` cannot be used. The earlier roadmap line "No preview of the size
  distribution before the run" is closed for grouping by annotation only.

## Found while building fastMNN integration (2026-12-09)

Open items, none blocking:

- **No comparison with the R package.** The port is tested against a
  transcription of `.fast_mnn_core` kept in `test_fastmnn.py`, which checks
  the vectorization, not the reading of the R code. bioconda has no
  `osx-arm64` build of batchelor (its dependencies exist) and building it from
  source was not permitted in the session that wrote the port. On the Intel
  iMac `bioconda::bioconductor-batchelor` installs; run `fastMNN` and
  `skopia.fastmnn.fastmnn` on the same log-normalized matrix with the same
  merge order and compare `corrected` up to component sign, plus `lost.var`
  and `batch.size`. The PCA solvers differ (IRLBA there, ARPACK here), so
  expect agreement to solver tolerance, not to 1e-9.
- The neighbor search is exact brute force. Timed on a synthetic matrix
  (2,000 genes, 50 components, MacBook): 20,000 cells in 8 batches took 4.0 s
  for the PCA and 2.1 s for the merges; 100,000 cells in 20 batches took
  20.8 s and 10.0 s. Automatic order searches every pair of batches first and
  was not timed at that size. No approximate search is offered.
- Not ported: `restrict`, `weights`, `correct.all`, and the low-rank
  reconstructed expression. The rotation is not stored, so corrected values
  cannot be mapped back to genes.
- Evidence is thin. The limb check (four samples, 10,272 cells) has no cell
  type labels. The one labeled check is a 713-cell sample of the Pijuan-Sala
  atlas with a median of 20 cells per type, where integrating by stage
  lowered the share of same-type neighbors from 0.65 to 0.57 while stage
  mixing rose from 0.60 to 0.75 (`docs/guide/analyze/integration.md`). That
  is what tiny batches should give, but it cannot separate a data limit from
  a fault in the port. A labeled dataset at full size (the atlas itself, by
  sample within stage) together with the R comparison above would settle it.
- A run can be replaced by running again under its name but there is no
  button that deletes one; a subset's own run goes with the subset.
- *Group by group* needs the stage as an `.obs` column. A combined dataset
  has only `sample`; nothing derives a stage from sample names.
- The Neighbors variance chart still requests the plain PCA's variance and
  shows nothing when the PC source is an integrated embedding without one
  (`/api/scanpy/cell_pca_variance` answers 400, which the modal ignores).
- A gene set from the Gene Panel cannot be picked in the dialog; only
  boolean `.var` columns or every gene (the API takes a list).

## Found while building the Cell cycle step (2026-12-09)

Open items, none blocking:

- **Named subsets are not scoped.** The step takes the ad-hoc cell mask and
  writes the dataset's own columns (`S_score`, `G2M_score`, `phase`,
  `pct_cell_cycle`, `cell_cycle_related`), also when a saved subset is
  active. A subset's own scores and gene flag would need suffixed keys and a
  step in the subset registry, as HVG has.
- **Some cycle signal stays after the exclusion.** On three hindlimb samples
  the share of neighbors in the cell's own phase fell from 0.82 to 0.53; cell
  type and sample composition alone would give about 0.40, and flagging 2,802
  genes (threshold 0.05) reached only 0.49. Where the rest comes from was not
  worked out. Candidates: genes that follow the cycle only in some cell
  types, and the control genes of the scores.
- **Cell types after the exclusion were not checked.** No dataset at hand has
  cell type labels made without the cycle genes; a labeled atlas with a
  proliferating compartment would do.
- **The integrated components cannot be inspected.** fastMNN discards its
  rotation, and the loadings viewer and the drop-components tool read the
  plain PCA only. Storing the rotation (`varm['PCs_fastmnn']`) and the
  per-component variance before and after correction would let both read an
  integrated embedding. Dropping components did less than leaving genes out
  in the one comparison made, so this is a diagnostic, not a remedy.
- **PCA with an explicit Gene Subset does not exclude.** The exclusion lives
  in Highly Variable Genes; a PCA or an integration told to use another gene
  column, or every gene, takes the flagged genes with it.
- **A wrong species still finds genes.** On mouse data the human lists
  matched 43 S and 52 G2/M genes, so nothing warns about the choice.
- **The marker counts are not touched.** cryten also keeps the flagged genes
  out of its marker counts; Skopia's marker genes and differential
  expression still report them.

## Found while building expression trends and template matching (2026-12-19)

- **The test treats cells as independent.** q over cells is not a test
  across samples: on the Grosswendt demo, stages as the x axis (WT_65 to
  WT_85, five points), a peak at WT_75 and Pearson gave Phlda2 r 0.98,
  q = 1.5e-8. A sample-bootstrap band or a test over samples, which the
  tf-dynamics project used for the same reason, would answer that.
- **The normal tail is too small for sparse genes under a narrow
  template.** Null genes, 2,000 cells, 50 windows of 10%, a peak over the
  first 30% of x: genes in 10 cells had p < 0.01 at 2.7% and p < 0.001 at
  0.47%, and 2 of 3,000 passed q ≤ 0.05; genes in 30 cells were near
  nominal. The default floor stays 10 cells and the guide says to raise it.
  A floor that grows as the template narrows, or an exact tail, would fix it.
- **Spearman shares Pearson's test.** z, p and q are the linear contrast's
  for both; Spearman changes r and the order only. A ranked template in the
  contrast would give Spearman its own test.
- **Closed shapes are projected two ways.** The trend plot closes the ring;
  line association and the heatmap's line ordering do not, so positions
  near the closing edge differ between *Plot expression along this line*
  and the association beside it. Aligning them changes existing results.
- **A missing line embedding or deleted group labels make a trend figure a
  400**, not the 409 missing-input other figures give.
- **A trend figure draws other cells after cells are deleted.** Its per-line
  cell lists are indices; recording `n_cells` as `embedding_panels` does
  would catch it.
- **String label columns** are offered as groups and split in the Figures
  form but not in the Expression tab.
- **Speed.** Dragging a template point re-renders up to 20,000 cell dots;
  projecting 200,000 cells onto a 299-segment line takes 2.1 s and runs on
  every refetch.
