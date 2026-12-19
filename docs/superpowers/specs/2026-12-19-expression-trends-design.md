# Expression along an axis, and genes that follow a pattern

Date: 2026-12-19. Requested by Patrick; he said to proceed without his
feedback, so every choice below not quoted from the request is mine and is
marked as such in the summary at the end.

## What was asked

1. See gene expression as a function of position relative to a drawn line or
   curve, as the CNV line plot shows copy number along the genome.
2. More generally, a plot with expression on y and a chosen cell "position" on
   x. Cells are binned by combinations of `.obs` columns (stage and cluster),
   or followed along a sliding window.
3. Plot genes, gene sets (every member gene, or one summary value), and
   several gene sets at once, to compare the dynamics of gene clusters.
4. A function that takes a template, a pattern of expression over the chosen
   axis, and finds the genes whose expression follows it.

The request pointed to `projects/tf-dynamics_dev/` for code and
visualisations, template matching included. That project
(`CahanLab Dropbox/.../projects/tf-dynamics_dev`) has no template matching:
no file in its code, docs or session notes mentions one. What carries over is
its gene heat map ordering (peak position; average-linkage clustering on the
correlation of log profiles) and its practice of naming what a band means
(samples, not cells, are replicates). Both inform this design; nothing is
copied.

## What exists today

- Drawn shapes live in the browser and sync wholesale to
  `uns['skopia_lines_json']`. `_project_cells_onto_line` gives each cell a
  position along the line (0..1 by arc length) and a distance to it, in a
  Python loop over cells and segments.
- Line association (`_run_spline_association`) tests every gene for a spline
  trend along position or distance and returns min-max profiles at 50 points
  for significant genes. Pooled multi-line association flips and pools lines.
- The Expression tab (`HeatmapView`) draws a heat map or a dot plot from
  Gene Panel sets or a marker run; "Save as figure" makes a figure record.
- Figures: kind + inputs + params in `uns['skopia_figures']`, drawn from
  `figure_data`. The CNV plot's line mode is the visual precedent.
- `heatmap.nested_codes` / `level_order` group cells by several label columns.
- Set scores for the heat map's aggregate rows are the embedding's own score
  (`_aggregate_gene_set_scores` / `ucell_scores`), never a re-implementation.

## Approaches considered

**A. A third plot type in the Expression tab plus a figure kind, with template
matching inside the same view (chosen).** The trend plot shares the tab's gene
set picker, cell mask handling and Save as figure. The template is drawn on
the plot's own x axis, so the axis, the cells and the bins that define the
template are by construction the ones the genes are scored on.

**B. Extend line association instead.** Its spline profiles already exist, but
only for a line, only for significant genes, and only as min-max shapes. It
cannot take an `.obs` axis or groups, and its result is a modal, not a plot.

**C. A separate Analyze operation for template matching that writes a ranked
table to `uns`, with the plot separate.** Persisting results like marker runs
adds a store, a migration surface and codegen, and splits the template from
the axis it was drawn on. Rejected for now; the result is a read, as line
association's is.

## Design

### The x axis ("position")

One spec, used by the plot, the figure record and template matching:

| `source` | what x is | fields |
|---|---|---|
| `line` | position along one or more drawn lines (0 start, 1 end), distance from them, or signed distance | `lines: [{name, reversed, cell_indices?}]`, `measure: position \| distance \| signed_distance` |
| `obs` | a numeric `.obs` column (pseudotime, DPT, a score) | `column` |
| `embedding` | one dimension of an `.obsm` matrix (spatial x, PC1, a diffusion component) | `embedding`, `dim` |
| `groups` | the labels of one label column, in order | `column`, `groups` (labels to keep, in order; null = all in the column's order) |

- Several lines pool, as multi-line association pools them: each line's cells
  are projected onto it, flipped when `reversed`. A line's own
  `cell_indices` (its projections intersected with the mask) restrict it.
- Signed distance: for an open line the left side, as drawn, is positive;
  for a closed shape outside is positive and inside negative. `reversed`
  flips the sign. Distances are in embedding units and are not normalised (the
  association normalises per line to fit splines; a plot should keep units).
- Projection is vectorised over cells in a pure module; the adaptor's
  `_project_cells_onto_line` calls it, so line association, the heat map's
  line ordering and the projection embedding get faster too. A test pins it
  to the old loop's results.

### Points along x

- Continuous x, `binning`:
  - `window` (default): cells sorted by x; `n_points` (50) windows of
    `window_fraction` (0.1) of the cells, evenly spaced in rank. A point's x
    is the median x of its cells. Where cells are dense, points crowd: that
    is the data's density, not an artefact to hide.
  - `bins`: `n_bins` (20) bins, equal width (`bin_spacing: width`) or equal
    cell count (`cells`); x is the bin's median.
  Each point is an interval of x, so the same intervals serve every series.
- Groups x: one point per label, in the chosen order.
- `min_cells` (10): a point with fewer cells, in any series, is a gap and is
  named under the plot. The CNV plot taught this: one-cell means dominate.

### Series ("bin by combinations")

- `split_by`: zero or more label columns. Their combinations
  (`nested_codes`, first column outermost) split the cells into series, so
  stage on x split by cluster draws one line per cluster across stages.
  Combinations with no point left are dropped and named.
- Rows come from the Expression tab's picker: Gene Panel sets plus genes typed
  in. A typed gene is a row of kind `gene`; a Gene Panel set is a row of kind
  `set`, even with one gene.
- `set_values`: `genes` (every member a line), `score` (one line, the set's
  per-cell score by the figure's gene-set scoring params, which default to
  Display's, averaged per point) or `both` (members thin, score bold).
- `layout`:
  - `by_split`: one panel per split combination (one panel without a split);
    every row's lines in each.
  - `by_row`: one panel per row. Without a split it holds the set's members
    and/or score; with a split, one line per combination of that row's score
    (or gene). Members are not split: their count times the combinations is
    unreadable.
  - `auto` (default): `by_row` when there is a split, else `by_split`.
- `y_scale`: `minmax` (default; each line 0..1, for comparing shapes),
  `zscore` (each line standardised over its points) or `values`. Under
  `values`, a panel holding set scores and gene expression gets a note: the
  units differ.
- `band`: `none` (default), `sem` or `sd` of the point's cells. The guide says
  SEM over cells understates uncertainty because cells of one sample are not
  independent (the tf-dynamics lesson).
- `show_cells`: a seeded sample of up to 2,000 cells per series as dots
  under the lines; only with continuous x and `y_scale: values`.
- `background`: as the dot plot's, text ink by contrast (`figureInk`).

### Template matching

- The template is control points `{x: [...], y: [...]}` over continuous x
  (interpolated linearly at the points), or one value per label over groups.
  The editor overlays the plot's x axis; presets are rising, falling, peak,
  trough, early step and late step, with a draggable centre; "from a plotted
  line" copies a row's profile ("genes like this one").
- Candidates: a gene subset (`GeneSubsetSpec`: all visible genes, a boolean
  `.var` column, a set), the plot's cells and the plot's points, with no split.
  Genes expressed in fewer than `min_cells_expressing` (10) of those cells are
  not tested.
- Score: Pearson (default) or Spearman correlation between the gene's profile
  (point means) and the template at the same points. `direction`: `similar`
  (r > 0), `opposite` (r < 0) or `both`.
- Is the match beyond noise? For a gene with per-cell values `x_c`, the
  statistic `T = sum_points t'_w m_w` (t' the centred template, m the profile)
  is linear in the cells: `T = sum_c a_c x_c`, with
  `a_c = sum_w t'_w W_cw / n_w`. Under random reassignment of positions among
  the cells (a permutation test), its mean is `x_bar * sum_c a_c` and its
  variance `sum_c (a_c - a_bar)^2 * sum_c (x_c - x_bar)^2 / (N - 1)`. Both
  are exact. `z = (T - E) / SD`, p from the normal tail (one-sided for
  similar/opposite, two-sided for both), q by Benjamini-Hochberg over the
  genes tested. This is the analytic counterpart of shuffling positions, so it
  needs no permutation loop; a test compares it with 2,000 real permutations,
  and another checks that p is uniform on null data. The normal approximation
  is worst for genes seen in few cells, which is what the floor is for.
- Ranking: by r among genes with q <= `max_q` (0.05; null ranks every gene),
  top `top_n` (100) returned, each with r, z, p, q, mean, fraction
  expressing, peak x and its profile. Overlapping windows are handled by the
  same formula (W is then not an indicator).
- A background task (`prepare_template_match`) with progress over gene chunks;
  read-only like line association, so no `_log_action` and no `uns` record.
- Results: sparkline per gene, tick to select, *Plot selected* (adds them as
  typed genes), *Save as gene set* (a new Gene Panel category, *Template
  matches*; hydration already merges new categories into saved ones),
  *Download CSV*.

### Where it lives

- Backend: `skopia/trends.py` (pure: projection, intervals, group points,
  profiles, scaling, template interpolation, matching statistics); adaptor
  `trend_positions`, `trend_data`, `prepare_template_match`; figure kind
  `expression_trend` (inputs: `gene_sets`, `genes`, `position`, `transform`,
  cells; params: everything else above, plus the gene-set scoring keys);
  `config.yaml figures.expression_trend` defaults; routes
  `POST /api/trends/data` and `POST /api/trends/template_match` (202).
  `figure_data` reports a deleted line or column as a missing input.
- Frontend: plot type `trend` in `HeatmapConfig` with `trend` options;
  `HeatmapConfigModal` gains the radio and a `TrendConfigSection`;
  `HeatmapView` fetches and draws `ExpressionTrendFigure` (shared with the
  Figures tab) and mounts `TemplateMatchPanel` under it; `lib/trends.ts`
  holds the pure helpers (request from config, layout of panels and colours,
  presets, interpolation) with vitest tests; `FIGURE_SCHEMAS.expression_trend`.
  The line dialog in the Shapes manager gains *Plot expression along this line*.
- Fix: the tab's line sync calls `syncLinesToBackend` instead of posting a
  stripped copy.
- Docs: a guide page (Where to find it / How it works / Run it / Parameters /
  What it writes / Tips / Related), the Figures tab page, the changelog.

## Non-goals

- No sample-level bands (bootstrap over a replicate column). Worth doing, but
  it needs a replicate column and is a second feature.
- No persisted template-match results, no codegen for the match itself (the
  figure's creation is recorded and replays).
- No principal curves or automatic trajectories: x is what the user chose.

## Anti-goals

- A template match whose cells or points differ from the plot it was drawn
  on.
- A p-value presented without its condition: the guide states that cells are
  treated as exchangeable, which a cell's sample breaks.
