# Save a Panels figure (2026-11-30)

## Intent

A Panels figure lives only in the browser store (`activeFigure`). *New figure*,
a page reload or a backend restart loses it, and it never reaches the `.h5ad`.
Patrick asked on 2026-11-25 for it to be saved, and on 2026-11-30 approved the
recommendations below and asked for the work to proceed without further
questions.

## Goals

- Save the figure on the Panels tab into `uns['skopia_figures']` as a new
  Figures-tab kind, `embedding_panels`, so it survives a reload and travels in
  the `.h5ad` once the file is written.
- List it in the Figures tab like the other kinds, and open it back into the
  Panels tab.
- Reopen it as it was drawn: the same cells, embedding, columns, layout, panel
  colourings, titles, labels, overlay layers, and the Display scoring settings
  in force when it was saved.
- Make an unsaved change visible, and warn before *New figure*, opening another
  saved figure, or leaving the page throws it away.

## Non-goals

- Drawing a Panels figure inside the Figures tab (a second renderer). The
  Figures tab shows a summary and *Open in Panels*.
- Persisting pan and zoom. The figure re-fits on open.
- Robustness to cell filtering for a crop: cells are indices, and a crop saved
  before cells were removed is refused on open, not remapped. (`obs_names`
  would survive filtering; deferred.)
- Autosave.

## Anti-goals

- A reopened figure that silently draws different values than when it was
  saved (Display settings changed since, a column re-made, cells removed).
  Either it draws what was saved, or it says why it cannot.

## Approaches

1. **Figures-tab kind; *Open* loads it into Panels** (chosen). Reuses the
   figure store, ids, record steps, codegen and the Figures list. One renderer.
2. Figures-tab kind drawn in the Figures tab: needs a backend `figure_data`
   returning coordinates plus every panel's values, and a static multi-panel
   renderer that must track the live one. Rejected: twice the drawing code.
3. A separate `uns['skopia_panels']` store: rejected, it would duplicate the
   Figures machinery (ids, listing, record steps, codegen, delete).

## Design

### Record (`kind: 'embedding_panels'`)

- **inputs**: `embedding` (an `.obsm` key), `dim_x`, `dim_y`, `cell_indices`
  (`null` = every cell with coordinates on that embedding; else the crop),
  `cell_subset` (always `null` here, accepted for the shared cell-input
  validator), and `n_cells`, the dataset's cell count when saved, which the
  indices are numbered against.
- **params** (flat; defaults in `config.yaml figures.embedding_panels`):
  `rows`, `cols` (1..3 each), `background`, `point_size`, `point_opacity`,
  `show_grid`, `grid_color`, `grid_line_width`, `grid_divisions`, `panels`
  (list, one entry per grid cell), `overlay` (list), `scoring` (the Display
  settings snapshot, or `null`).
- A **panel** entry is the Panels tab's own spec in its own (camelCase) field
  names: the colour spec (`colorMode`, `selectedGenes`, `selectedGeneSetName`,
  `genesDown`, `selectedColorColumn`, `scoreSource`, the bivariate fields),
  plus `title`, `titleEdited`, `colorScale`, `bivariateColormap`,
  `background`, `showBorder`, `showHighlightOverlay`, `showLabels`,
  `labelFontSize`. Panel ids are not stored; they are minted on open.
- An **overlay** entry is a spec, not values: `{kind: 'geneset', label, genes,
  color, intensity, size, thresholdMode, lo, hi}` is rescored on open with the
  figure's scoring; `{kind: 'cellset', label, color, intensity, size,
  cell_indices}`.
- **scoring**: `expressionTransform`, `clipPercentile`, `geneSetScoringMethod`,
  `geneSetPerGeneNorm`, `geneSetPerGeneClip`, `geneSetAggregation`, `layer`:
  every Display setting `panelRequest` reads.

### Backend

- `FIGURE_KINDS` + `_FIGURE_PARAM_KEYS` + config defaults +
  `_validate_figure_inputs` branch + `_check_panels_params` (types, ranges,
  `len(panels) == rows * cols`, colour modes, hex colours) on create and
  update.
- `update_figure` takes `inputs` for this kind only (a re-save after a crop
  changes the cells); it is validated like a create and recorded. The
  `figure_update` codegen entry passes `inputs` through.
- Record steps carry the figure; a long `cell_indices` (inputs, or a cellset
  overlay) is replaced by its length past `SELECTION_CAP`, as figure inputs
  already are.
- `figure_data` returns a summary (embedding, dims, cell count, layout, panel
  titles and sources, overlay count, notes) and raises `FigureInputMissing`
  (409) when the embedding is gone, a dim is out of range, or a crop's
  `n_cells` no longer matches. Notes name panel columns or score matrices
  that are gone; those panels show their own error when opened.

### Frontend

- `Figure` gains `savedId`, `savedSignature`, `allCells`, `scoring`.
  `scoring: null` (every new figure) follows the dataset's live Display
  settings, as today; an opened figure carries its saved snapshot, and its
  panels and overlay score with it. The Panels sidebar says so and offers
  *Use Display's settings* (sets it to `null`).
- A pure module (`lib/panelsFigureRecord.ts`) turns a figure into
  `{title, inputs, params}` and back; the signature of that payload is what
  *unsaved* compares against, so any edit that changes what would be saved
  marks it, and panning does not.
- *Save* creates the record, or updates it when `savedId` names one that
  still exists. *New figure*, opening another figure, and closing the tab
  confirm when the figure has unsaved changes.
- Figures tab: an `embedding_panels` record shows the summary and *Open in
  Panels*, which fetches the record and the embedding coordinates, refuses
  what the backend refused, rescores the overlay, sets `activeFigure`, and
  switches to the Panels tab. The params form is empty for this kind
  (`FIGURE_SCHEMAS.embedding_panels = []`); the schema test exempts it.

## Left to the builder

- Copy, layout of the Save control and the Figures-tab summary.
- Whether a failed overlay rescore drops the layer with a notice or keeps
  it empty (drop it and say so).
