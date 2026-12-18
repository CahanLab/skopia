# CNV plot and file search (2026-12-18)

Patrick asked for two changes, then said to proceed without his feedback
unless needed. Everything below marked *my call* was decided without him.

## 1. CNV plot (was the CNV heatmap)

**His words.** Group cells by a categorical `.obs` column (`leiden`,
`sample`); allow an orientation with genomic position on the y axis; rename
it *CNV plot*; choose a line plot or a heatmap; cells are averaged by the
group selected; when clones were computed they nest inside the selected
group.

**Today.** The `cnv_heatmap` figure kind already takes any `.obs` column as
`inputs.obs_column`, but the only way to make one is the CNV dialog's button,
which fixes it to `<key>_clone`; figure inputs cannot change afterwards.
Group colors come from a fixed palette, not `uns['<col>_colors']`, and
*category order* sorts names as text (`clone_10` before `clone_2`, leiden
`10` before `2`). Numeric columns are accepted and make one group per value.

**Approaches considered.**

- *Grouping as a figure input, made editable for this kind.* Keeps the
  input/param split of the expression plots, but the Figures form edits only
  params, so this needs a second editing path in the form and in
  `update_figure`.
- *Grouping as a param* (chosen, my call). The Figures tab already previews
  and saves params live, records them, and replays them in the code export,
  so `group_by` gets all of that for free. The cost is a legacy translation
  for records that carry `inputs.obs_column`.
- *A separate line-plot figure kind.* Rejected: the line plot is the
  group-mean rows of the same table, and two kinds would duplicate the
  grouping, validation and migration.

**Design.**

- Kind `cnv_plot`, shown as *CNV plot*. Files saved with `cnv_heatmap`
  records are migrated when loaded (constructor, after the other
  migrations), and `create_figure('cnv_heatmap', …)` is accepted as an
  alias, so an old analysis record's code export still replays.
- Params (`config.yaml` `figures.cnv_plot`): `plot_type` `heatmap` | `lines`
  (default heatmap); `genome_axis` `x` | `y` (default x); `group_by` a label
  column or null (default null); `nest_clones` (default true); and the
  existing `row_mode`, `max_rows`, `group_order`, `vmax`, `colormap`.
- Legacy `inputs.obs_column` becomes params so every old figure draws as
  before: `<key>_clone` → `group_by` null + `nest_clones` true; any other
  column → `group_by` that column + `nest_clones` false; none →
  `group_by` null + `nest_clones` false. A title that is still the old
  default is renamed to the new one.
- Grouping levels: `[group_by]`, then `<key>_clone` when `nest_clones` is on,
  the column exists, and it is not `group_by` itself. One group per
  combination that has cells, outer first (`heatmap.nested_codes`).
  `group_order='cnv_score'` puts outer groups in order of mean burden and
  inner groups in order of their own mean burden within each outer group;
  `category` uses each column's own order (`heatmap.level_order`), which
  fixes the text sort.
- Heatmap: rows are cells binned within each group, or one mean row per
  group (`row_mode`), as before. Lines: always one mean per group, whatever
  `row_mode` says.
- Line layout (my call): with two levels, one panel per outer group and a
  line per clone inside it; with one level, one panel with a line per group;
  with none, one line for all cells. Lines are colored by the innermost level
  from `uns['<col>_colors']`, else a generated palette.
- `genome_axis='y'`: windows run down the page. The heatmap is transposed
  (groups across, chromosome labels on the left); line panels stand side by
  side with the value on the x axis.
- `group_by` must be a label column (400 otherwise); a deleted `group_by`
  column is a missing input, as a deleted `obs_column` was. If the clone
  column is gone, nesting just stops and the data says so
  (`clone_column: null`): clones are optional by his wording.
- The line plot is SVG (exports SVG and PNG); the heatmap stays a canvas
  (PNG).
- The data adds `row_levels`, `levels` (per level: column, labels in order,
  colors), `groups` (per group: labels, cell count), `clone_column`,
  `label_columns` (the form's options), `plot_type`, `genome_axis`.
- Figures form: `group_by` lists the label columns; `row_mode`, `max_rows`
  and `colormap` show only for the heatmap; `nest_clones` only when the run
  called clones.

## 2. Search in the file pickers

**His words.** A search field in the file-loading dialogs so users find the
file faster. He did not answer whether the problem is a crowded folder or
not knowing the folder, so both are covered (my call, the recommendation he
was given).

**Today.** File → Load has a *Filter this folder* box (substring, current
folder only). The shared `FileBrowser` component (Cell Typing's classifier
pickers, the save and export pickers) has none. Import uses the operating
system's dialog and is left alone.

**Design.**

- `FileBrowser` gets the same filter box.
- Both get a *Search subfolders* checkbox beside it. With it on, typing
  queries `GET /api/browse/search?path=&q=&kind=`, which walks below the
  folder shown and returns what the listing would show (files of the kind,
  10x folders and trios for `data`) plus folders whose names contain the
  text, case-insensitive substring as the filter does. Each result carries
  its folder relative to the search root, shown under its name. A folder
  result navigates there; anything else selects as a listed entry does,
  including combine mode.
- Limits (my call): hidden entries and symlinked folders are skipped, a
  folder that cannot be read is skipped, depth 8 below the root, 200
  results, 5,000 folders, 3 seconds. The response says which limit stopped
  the walk, and the list says so.
- The per-folder classification moves out of `routes.py` into a pure
  `skopia/browse.py` (`list_directory`, `search`) shared by the listing and
  the search, so the two cannot disagree about what a dataset is.
- Requests are debounced (300 ms) and stale responses dropped; the checkbox
  is remembered in localStorage.
- Not addressed: Dropbox online-only files are listed like any other file,
  and opening one downloads it.
