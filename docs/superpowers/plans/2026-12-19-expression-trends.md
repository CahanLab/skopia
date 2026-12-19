# Expression trends and template matching: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A trend plot (expression on y, a chosen cell position on x) in the
Expression tab and the Figures tab, and template matching on its axis.

**Architecture:** A pure module `skopia/trends.py` owns geometry, points,
profiles, scaling and matching statistics; the adaptor resolves the position
spec and the rows and calls it; routes are thin. The frontend adds plot type
`trend` to the Expression tab, one renderer shared with the Figures tab, and a
template-matching panel under the plot.

**Tech Stack:** numpy, scipy.sparse, scipy.stats; FastAPI + Pydantic; React +
Zustand, inline styles, SVG; pytest, vitest.

**Spec:** `docs/superpowers/specs/2026-12-19-expression-trends-design.md`

## Global Constraints

- Every number crossing the API is finite or `None` (no NaN, no inf).
- `trends.py` never imports the adaptor and never mutates AnnData.
- Defaults live once, in `trends.DEFAULTS`; `config.yaml figures.expression_trend`,
  the route models and the frontend `TREND_DEFAULTS` equal it (a test pins
  the backend three, a vitest the frontend one against the schema).
- Number fields are `NumberInput`; no `Math.min(...arr)` over per-cell arrays.
- A new mount-time fetch waits on `slotsResolved` and skips while `backendEmpty`.
- Changelog entries go under `## [Unreleased]`; `**Fixed: …**` for the line sync.

## Review Focus

1. A line with fewer than two points, or a pooled line list where every line
   has no cells: a 400 naming the line, not a 500.
2. Groups x on a string column whose labels sort wrongly (E9.5 after E13.5):
   the `groups` order is honoured exactly; labels outside it are left out.
3. A gene with zero variance over the used cells (or below
   `min_cells_expressing`): not tested, never a NaN in the response.
4. A template that is flat (all control points equal): a 400 saying a flat
   template matches nothing, not r = NaN for every gene.
5. Points dropped by `min_cells` in one series but not another: gaps, with the
   polyline broken rather than joined across the gap.

---

### Task 1: Vectorised projection onto a polyline

**Files:** Create `backend/skopia/trends.py`; modify
`backend/skopia/adaptor.py` (`_project_cells_onto_line`); test
`backend/tests/test_trends.py`.

**Interfaces:**
- Produces: `project_onto_polyline(points: np.ndarray, coords: np.ndarray, closed: bool = False) -> tuple[np.ndarray, np.ndarray, np.ndarray]`
  returning `(positions in [0, 1] by arc length, distances >= 0, signed distances)`.
  Signed: open line, left of the drawing direction positive; closed shape,
  outside positive (point-in-polygon by ray casting on the drawn points).
- `_project_cells_onto_line(line_points, coords)` keeps its signature and
  returns `(positions, distances)` from it.

- [ ] Tests: `test_projection_matches_the_old_loop` (random 300 cells, 7-point
  line; positions and distances equal a copy of the old loop to 1e-9);
  `test_signed_distance_sides_of_an_open_line` (horizontal line left to
  right: a cell above is positive, below negative);
  `test_signed_distance_inside_a_closed_square_is_negative`;
  `test_degenerate_line_gives_zero_position_and_nan_distance` (one point).
- [ ] Implement with a loop over segments (vectorised over cells); ties keep
  the first segment, as the old loop did.
- [ ] Run `pytest tests/test_trends.py tests/test_line*.py -q`; commit.

### Task 2: Points, profiles, scaling

**Files:** `backend/skopia/trends.py`; `backend/tests/test_trends.py`.

**Interfaces (produced):**
- `@dataclass Points: W: sp.csr_matrix (cells × points, 0/1), x: np.ndarray, lo: np.ndarray, hi: np.ndarray, labels: list[str] | None`; `n_cells` property = column sums.
- `window_points(x, n_points: int, fraction: float) -> Points`: cells sorted by
  x; window size `max(1, round(fraction * n))`; `n_points` starts evenly
  spaced over `0 .. n - size` in rank; x = median of members; duplicate windows
  (fewer cells than points) collapse.
- `bin_points(x, n_bins: int, spacing: 'width' | 'cells') -> Points`: empty
  bins removed; the top edge is inclusive.
- `group_points(labels: np.ndarray, order: list[str]) -> Points`: one point
  per label of `order` that has cells; other labels belong to no point.
- `point_means(W, X) -> tuple[mean, sd, n]` for X cells × features (dense or
  sparse), each points × features; `sd` uses ddof=1 and is NaN where n < 2.
- `scale_series(values: np.ndarray, mode: 'values' | 'minmax' | 'zscore') -> tuple[np.ndarray, np.ndarray, np.ndarray]`:
  returns `(scaled, slope, offset)` per row so bands map through the same
  affine; a flat row maps to 0.5 (minmax) or 0 (zscore).
- `DEFAULTS` dict (spec values): `binning 'window', n_points 50,
  window_fraction 0.1, n_bins 20, bin_spacing 'width', min_cells 10,
  split_by None, set_values 'both', layout 'auto', y_scale 'minmax',
  band 'none', show_cells False, background '#16213e'` plus the four
  gene-set scoring keys at Display's defaults.

- [ ] Tests: `test_window_points_hold_the_fraction_and_cover_the_ends`
  (1,000 cells, fraction 0.1, 50 points → every column sums to 100, first
  window holds the 100 lowest x, last the 100 highest);
  `test_bin_points_width_and_cells` (equal-count bins differ in size by at
  most one; empty width bins dropped); `test_group_points_keep_the_given_order`
  (`['E9.5', 'E13.5']` stays in that order, an unlisted label is in no point);
  `test_point_means_equal_numpy_on_dense_and_sparse`;
  `test_scale_series_maps_bands_affinely` and the flat-row cases.
- [ ] Implement; run; commit.

### Task 3: Matching statistics

**Files:** `backend/skopia/trends.py`; `backend/tests/test_trends.py`.

**Interfaces (produced):**
- `template_at(template: dict, points: Points) -> np.ndarray`: `{x, y}`
  interpolated with `np.interp` at `points.x` (continuous), or
  `{labels, y}` matched to `points.labels` (a label without a value is a
  400-able `ValueError`). Flat result → `ValueError('A flat template …')`.
- `contrast_moments(W: sp.csr_matrix, t: np.ndarray) -> np.ndarray` the per-cell
  weights `a = W @ (t_centred / n_w)`.
- `match_genes(W, t, X, *, method, direction, min_cells_expressing) -> dict`
  for one gene chunk (X cells × genes, sparse or dense): arrays `r, z, p,
  mean, pct, tested (bool), profile (genes × points)`. z per the spec's exact
  permutation moments; p one-sided for `similar` (upper) / `opposite` (lower),
  two-sided for `both`.
- `bh(p: np.ndarray) -> np.ndarray` (NaN stays NaN).

- [ ] Tests: `test_contrast_moments_match_real_permutations` (one gene,
  2,000 shuffles of x: mean and variance of T within 5% of the formula);
  `test_null_p_values_are_uniform` (200 genes of Poisson noise, 2,000 cells,
  windows: KS p > 0.01 for genes with ≥ 50 expressing cells);
  `test_planted_gene_ranks_first` (one gene rising along x among noise:
  r > 0.9, q < 1e-6, top of `similar`, bottom of `opposite`);
  `test_spearman_ranks_both_sides`; `test_flat_template_is_refused`;
  `test_untested_genes_carry_no_nan_into_the_result` (zero gene, gene in 3
  cells).
- [ ] Implement; run; commit.

### Task 4: Adaptor trend data and its route

**Files:** `backend/skopia/adaptor.py`; `backend/skopia/api/routes.py`;
`backend/skopia/config.yaml`; test `backend/tests/test_trend_data.py`.

**Interfaces:**
- Consumes Tasks 1–2.
- Produces `DataAdaptor.trend_position_spec(position: dict) -> dict` (validated,
  cleaned spec; `ValueError` on bad input), `DataAdaptor.trend_positions(spec, cells: np.ndarray) -> tuple[cells, x | labels, x_label, kind]`
  (lines pool their own cells ∩ `cells`, so a cell may appear twice), and
  `DataAdaptor.trend_data(gene_sets, genes, position, *, transform=None, cell_indices=None, **params) -> dict`
  with the response keys of the spec: `x {kind, label, points[{x, lo, hi,
  label, n_cells}]}`, `rows`, `splits`, `series[{row, role, gene, split,
  values, lo, hi}]`, `n_cells_point`, `cells`, `layout`, `y_scale`,
  `set_values`, `band`, `y_label`, `notes`, `dropped_splits`, `n_cells`,
  `label_columns`, `split_colors`, `value_range`.
- Route `POST /api/trends/data` with `TrendDataRequest` (fields default to
  `trends.DEFAULTS`; `gene_sets: list[TrendRow]`, `genes: list[str]`,
  `position: TrendPosition`, `transform`, `cell_indices`, `split_by: list[str] | None`).

- [ ] Tests (adaptor and route, toy AnnData with a 3-point line, a numeric
  `.obs` column, a `stage` label column with labels `E9.5`/`E13.5`, a
  `cluster` column, an `X_umap`):
  `test_line_position_puts_a_rising_gene_up` (gene = position: minmax series
  increases monotonically); `test_reversed_line_flips_position`;
  `test_pooled_lines_use_each_lines_cells`;
  `test_obs_and_embedding_sources_label_the_axis`;
  `test_groups_follow_the_given_order`;
  `test_split_by_makes_one_series_per_combination_and_names_dropped`;
  `test_min_cells_leaves_gaps_as_none`;
  `test_set_score_is_the_embedding_score_binned` (score series equals the
  binned mean of `_aggregate_gene_set_scores` over the same cells);
  `test_by_row_with_split_draws_scores_and_says_so`;
  `test_values_scale_mixing_scores_and_genes_adds_a_note`;
  `test_response_is_json_finite` (json.dumps with `allow_nan=False`);
  `test_route_defaults_match_trends_defaults_and_config`;
  `test_line_with_one_point_is_a_400`; `test_unknown_column_is_a_400`.
- [ ] Implement; run `pytest tests/test_trend_data.py tests/test_trends.py -q`; commit.

### Task 5: Template matching task and route

**Files:** `backend/skopia/adaptor.py`; `backend/skopia/api/routes.py`;
test `backend/tests/test_template_match.py`.

**Interfaces:**
- Produces `DataAdaptor.prepare_template_match(position, template, *, gene_subset=None, transform=None, cell_indices=None, binning, n_points, window_fraction, n_bins, bin_spacing, min_cells, method='pearson', direction='similar', max_q=0.05, top_n=100, min_cells_expressing=10) -> (compute_fn(report), apply_fn)`.
  Result: `{genes: [{gene, r, z, p, q, mean, pct, peak_x, peak_label, profile}],
  points: [...as trend x points], template: [...at points], n_tested,
  n_passing, n_skipped, method, direction, max_q, x_label}`, sorted by r
  (descending for similar and both by |r|, ascending for opposite).
- Route `POST /api/trends/template_match` (202, `{task_id, status}`), request
  `TemplateMatchRequest` with `gene_subset: str | list[str] | GeneSubsetSpec | None`.

- [ ] Tests: `test_planted_pattern_is_found_through_the_adaptor`;
  `test_gene_subset_limits_the_candidates`; `test_flat_template_is_a_400`
  (validated in `prepare_*`); `test_progress_is_reported`;
  `test_route_returns_a_task` (monkeypatched `get_adaptor` with
  `dataset=None`); `test_result_is_json_finite`.
- [ ] Implement (chunks of 2,000 genes, `report(fraction, message)`); run; commit.

### Task 6: Figure kind `expression_trend`

**Files:** `backend/skopia/adaptor.py` (`FIGURE_KINDS`, `_FIGURE_PARAM_KEYS`,
`_validate_figure_inputs`, `figure_data`); `backend/skopia/config.yaml`;
`frontend/src/lib/figures.ts` (kind, label, default title);
`frontend/src/lib/figureSchemas.ts`; tests
`backend/tests/test_figures_trend.py`, `frontend/src/lib/figureSchemas.test.ts`.

**Interfaces:**
- Inputs `{gene_sets, genes, position, transform, cell_subset, cell_indices}`
  (position via `trend_position_spec`, line cells frozen in it); params =
  `trends.DEFAULTS` keys.
- `figure_data` raises `FigureInputMissing` for a deleted line, `.obs`
  column (source or `split_by`) or embedding.

- [ ] Tests: create → `figure_data` equals `trend_data` for the same inputs;
  params override previews without persisting; a deleted line reports missing;
  the frontend schema test lists the new kind's keys (existing test pins
  schema to config keys).
- [ ] Implement; run backend figure tests and `npx vitest run lib/figureSchemas.test.ts`; commit.

### Task 7: Frontend helpers `lib/trends.ts`

**Files:** Create `frontend/src/lib/trends.ts`, `frontend/src/lib/trends.test.ts`;
modify `frontend/src/store.ts` (`HeatmapConfig.plotType` adds `'trend'`,
`HeatmapConfig.trend?: TrendOptions`, category `template_match`).

**Interfaces (produced):**
- Types `TrendPosition`, `TrendOptions`, `TrendData`, `TemplateMatchResult`.
- `TREND_DEFAULTS: TrendOptions-params` equal to the schema defaults.
- `trendRequest(config: HeatmapConfig, cells: number[] | null, lineCells: (name: string) => number[] | undefined, transform: 'log1p' | null) -> object`
  (body of `/api/trends/data`; rows from `rowsFromConfig` + `trend.genes`).
- `trendPanels(data: TrendData) -> TrendPanel[]` where
  `TrendPanel = {title, nCells, lines: TrendLine[]}` and
  `TrendLine = {key, label, color, width, opacity, values, lo, hi}`; colours by
  row under `by_split` (one multi-gene set in genes mode: a colour per gene),
  by split combination under `by_row` with a split (`split_colors` first).
- `templatePreset(kind: 'rising' | 'falling' | 'peak' | 'trough' | 'early' | 'late', center: number, n: number) -> {x: number[], y: number[]}` on [0, 1].
- `templateFromLine(data, line: TrendLine) -> {x, y}`; `interpolate(xs, ys, at)`.

- [ ] Tests: `trendRequest` sends line cells per line and the mask;
  `trendPanels` panel and colour rules for the four layouts; gaps stay `null`;
  presets peak at `center`; `interpolate` clamps at the ends.
- [ ] Implement; `npx vitest run lib/trends.test.ts`; commit.

### Task 8: Renderer `ExpressionTrendFigure` and the Figures tab

**Files:** Create `frontend/src/components/figures/ExpressionTrendFigure.tsx`;
modify `frontend/src/components/FiguresView.tsx` (`dataMatchesKind`,
dispatch).

- Panels in a grid (one column when the plot width allows only one; otherwise
  `floor(width / 340)` columns); per panel: inset rect, y ticks, x ticks
  (continuous: 5 nice ticks; groups: labels, rotated when crowded), bands as
  polygons per contiguous run, polylines broken at `null`, cells as dots,
  title with cell count; legend under the grid; notes and dropped splits
  under it; background and ink by `figureInk`. `forwardRef<SVGSVGElement>`
  for export, as the CNV lines plot.
- [ ] `npx tsc --noEmit` clean; checked in the browser in Task 12.

### Task 9: The Expression tab's trend mode, and the line-sync fix

**Files:** Create `frontend/src/components/TrendConfigSection.tsx`; modify
`HeatmapConfigModal.tsx` (third radio, trend section, hide cell/gene ordering
in trend mode), `HeatmapView.tsx` (fetch `/api/trends/data`, draw, save as
figure via `trendFigureFromConfig` in `lib/figures.ts`; lines synced with
`syncLinesToBackend`), `hooks/useData.ts` (`fetchTrendData`).

- Position controls: source radio; lines (multi-select with reverse toggles,
  measure), numeric `.obs` column, embedding + dimension, label column with an
  ordered label pick (drag or up/down, as the dot plot's groups); binning;
  split by (label column pills, ordered); set values; layout; y scale; band;
  show cells; genes typed in (comma or space separated, unknown names shown).
- [ ] Test: `lib/figures.test.ts` `trendFigureFromConfig` freezes line cells
  and the mask; `npx tsc --noEmit`; commit.

### Task 10: Template matching panel

**Files:** Create `frontend/src/components/TemplateMatchPanel.tsx`; modify
`HeatmapView.tsx` (mount under a trend plot), `hooks/useData.ts`
(`runTemplateMatch` → `pollTask` with progress), `store.ts` (category).

- Editor: SVG strip over the plot's x range; control points (7 for continuous,
  one per group) dragged vertically; presets with a centre slider; *from a
  plotted line* select. Options: `GeneSubsetPicker`, method, direction, max q,
  top N. Results: rows with a sparkline of the gene's profile against the
  template, r and q; tick boxes; *Plot selected*, *Save as gene set*
  (`addFolderToCategory('template_match', …)`), *Download CSV*.
- [ ] Test: `lib/trends.test.ts` covers the CSV rows and the template sent
  (control points mapped to the axis range); `npx tsc --noEmit`; commit.

### Task 11: Shapes manager entry

**Files:** `frontend/src/components/ShapeManager.tsx`.

- *Plot expression along this line* in the line dialog: sets `heatmapConfig`
  to trend mode with this line (keeping the current rows, or the Gene Panel's
  selected set when none) and switches to the Expression tab.
- [ ] `npx tsc --noEmit`; commit.

### Task 12: Docs, suites, browser check

**Files:** Create `docs/guide/.../expression-trends.md` (guide skeleton) and
link it in `mkdocs.yml`; modify the Figures tab page, `CHANGELOG.md`
(`[Unreleased]`: the feature; `**Fixed:**` line sync).

- [ ] Backend suite in the pyscn env from the worktree's `backend/`; vitest;
  tsc; `pixi run -e docs docs-build` (strict).
- [ ] Isolated stack (:8100 / :5273) on `ad_Grosswendt_demo.h5ad`: a line on
  the UMAP, a trend along it with a set in *both* mode, stage on x split by
  cell type, a template match that finds the planted shape, save as figure and
  reopen in the Figures tab; no console errors.
