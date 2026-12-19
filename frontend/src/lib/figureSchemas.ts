/** Per-kind parameter schemas that drive the Figures tab's params form.
 *  The field names are the backend's `figures.<kind>` config keys; a test
 *  pins the two lists together so a form field can never 400. */

import type { FigureKind } from './figures'
import { SCORING_METHOD_OPTIONS, PER_GENE_NORM_OPTIONS, AGGREGATION_OPTIONS } from './geneSetScoring'

export interface ParamOption { value: string; label: string }

export interface ParamField {
  name: string
  label: string
  /** 'order': a dragged order (a list of names) set by interacting with the
   *  plot, not typed; the form shows a line with a clear button. */
  /** 'columns': a list of label columns, lit in order from the live data (a trend plot's split_by). */
  type: 'number' | 'int' | 'select' | 'bool' | 'nullable-number' | 'color' | 'order' | 'columns'
  /** What a blank nullable number means, shown after the label; default 'off'. */
  blank?: string
  min?: number
  max?: number
  step?: number
  options?: ParamOption[]
  /** Options that only the live data knows: the crosstab's column-B
   *  categories, or the label columns a CNV plot can group by. */
  optionsFrom?: 'b_categories' | 'label_columns'
  help?: string
  /** Shown only when the figure's inputs carry this key (the marker fields need a marker run). */
  whenInput?: 'marker_key'
  /** Shown only while another param has this value (the heatmap-only fields of a CNV plot). */
  showIf?: { param: string; equals: string }
  /** Hidden when the figure's data says this key is null (clone nesting without clones). */
  whenData?: 'clone_column'
  /** 'order' fields: the ordering param that 'clear' sets back, and to what. */
  resets?: { name: string; value: string }
}

/** Top N and the filters on a stored marker run — the same for both expression kinds. */
const MARKER_FIELDS: ParamField[] = [
  { name: 'marker_top_n', label: 'Top markers per group', type: 'int', min: 1, max: 500, whenInput: 'marker_key', help: 'Selected from the stored ranking after the filters below; nothing is re-run.' },
  { name: 'marker_min_pct_in', label: 'Min % in group', type: 'nullable-number', min: 0, max: 1, step: 0.05, whenInput: 'marker_key', help: 'Fraction of the group\'s cells expressing the gene (0..1); blank = no filter.' },
  { name: 'marker_max_pct_out', label: 'Max % in others', type: 'nullable-number', min: 0, max: 1, step: 0.05, whenInput: 'marker_key' },
  { name: 'marker_min_log2fc', label: 'Min log2 fold change', type: 'nullable-number', step: 0.25, whenInput: 'marker_key' },
  { name: 'marker_max_padj', label: 'Max adjusted p', type: 'nullable-number', min: 0, max: 1, step: 0.01, whenInput: 'marker_key' },
  { name: 'marker_rank_by', label: 'Rank by', type: 'select', options: [{ value: 'score', label: 'Wilcoxon score' }, { value: 'log2fc', label: 'log2 fold change' }], whenInput: 'marker_key' },
]

const VALUE_OPTIONS: ParamOption[] = [
  { value: 'nes', label: 'NES' },
  { value: 'signed_logp', label: 'signed −log10 padj' },
  { value: 'es', label: 'ES' },
  { value: 'fold_enrichment', label: 'log2 fold enrichment' },
]
const DIRECTION_OPTIONS: ParamOption[] = [
  { value: 'both', label: 'up and down' }, { value: 'up', label: 'up only' }, { value: 'down', label: 'down only' },
]
const COLORMAP_OPTIONS: ParamOption[] = [
  { value: 'rdbu', label: 'blue – white – red' }, { value: 'prgn', label: 'purple – white – green' }, { value: 'roma', label: 'roma' },
]

const SHARED_ENRICHMENT: ParamField[] = [
  { name: 'value', label: 'Value', type: 'select', options: VALUE_OPTIONS, help: 'What a cell / edge carries. ORA results have no NES: use signed −log10 padj.' },
  { name: 'padj_max', label: 'padj ≤', type: 'number', min: 0, max: 1, step: 0.01, help: 'Cells above this are drawn as 0.' },
  { name: 'top_n', label: 'Top N per column', type: 'int', min: 1, max: 100, help: 'Positive and negative separately; rows are the union.' },
  { name: 'direction', label: 'Direction', type: 'select', options: DIRECTION_OPTIONS },
]

export const FIGURE_SCHEMAS: Record<FigureKind, ParamField[]> = {
  enrichment_heatmap: [
    ...SHARED_ENRICHMENT,
    { name: 'collapse_jaccard', label: 'Collapse rows (Jaccard ≥)', type: 'nullable-number', min: 0, max: 1, step: 0.05, help: 'Merge sets whose member genes overlap at least this much; blank = off.' },
    { name: 'row_order', label: 'Row order', type: 'select', options: [{ value: 'peak', label: 'by peak column' }, { value: 'cluster', label: 'hierarchical' }, { value: 'input', label: 'as selected' }, { value: 'custom', label: 'custom (dragged)' }], help: 'Drag a row label in the plot to move it; click a column label to sort the rows by that column.' },
    { name: 'row_custom_order', label: 'Rows', type: 'order', resets: { name: 'row_order', value: 'peak' } },
    { name: 'col_order', label: 'Column order', type: 'select', options: [{ value: 'input', label: 'as given' }, { value: 'cluster', label: 'hierarchical' }, { value: 'custom', label: 'custom (dragged)' }], help: 'Drag a column label in the plot to move it.' },
    { name: 'col_custom_order', label: 'Columns', type: 'order', resets: { name: 'col_order', value: 'input' } },
    { name: 'colormap', label: 'Colours', type: 'select', options: COLORMAP_OPTIONS },
    { name: 'vmax', label: 'Colour limit (±)', type: 'nullable-number', blank: 'automatic', min: 0, step: 0.5, help: 'Blank = the data maximum.' },
    { name: 'show_values', label: 'Show values', type: 'bool' },
    { name: 'label_max_chars', label: 'Label length', type: 'int', min: 8, max: 120 },
    { name: 'cell_size', label: 'Cell size (px)', type: 'int', min: 6, max: 40 },
  ],
  enrichment_network: [
    ...SHARED_ENRICHMENT,
    { name: 'set_edge_jaccard', label: 'Set–set edges (Jaccard ≥)', type: 'nullable-number', min: 0, max: 1, step: 0.05, help: 'Link two gene sets whose members overlap at least this much; blank = none.' },
    { name: 'layout', label: 'Layout', type: 'select', options: [{ value: 'force', label: 'force-directed' }, { value: 'bipartite', label: 'two columns' }] },
    { name: 'seed', label: 'Layout seed', type: 'int', min: 0 },
    { name: 'node_size_by', label: 'Node size', type: 'select', options: [{ value: 'degree', label: 'by degree' }, { value: 'n_set', label: 'by set size' }, { value: 'constant', label: 'constant' }] },
    { name: 'edge_width_by', label: 'Edge width', type: 'select', options: [{ value: 'value', label: 'by value' }, { value: 'constant', label: 'constant' }] },
    { name: 'label_max_chars', label: 'Label length', type: 'int', min: 8, max: 120 },
    { name: 'colormap', label: 'Colours', type: 'select', options: COLORMAP_OPTIONS },
  ],
  composition_barplot: [
    { name: 'order', label: 'Bar order', type: 'select', options: [{ value: 'category', label: 'category order' }, { value: 'alphabetical', label: 'alphabetical' }, { value: 'total', label: 'by total cells' }, { value: 'share', label: 'by share of…' }] },
    { name: 'share_of', label: 'Share of', type: 'select', options: [], optionsFrom: 'b_categories', help: 'Which column-B category sorts the bars when the order is "by share of…".' },
    { name: 'normalize', label: 'Normalise to 100%', type: 'bool' },
    { name: 'min_cells', label: 'Min cells per bar', type: 'int', min: 0 },
    { name: 'show_values', label: 'Show values', type: 'bool' },
  ],
  expression_heatmap: [
    { name: 'cell_ordering', label: 'Cell order', type: 'select', options: [{ value: 'none', label: 'none' }, { value: 'category', label: 'by category' }, { value: 'line_position', label: 'by line position' }, { value: 'line_distance', label: 'by line distance' }, { value: 'category_then_position', label: 'category, then position' }, { value: 'similarity', label: 'by similarity (clustered)' }, { value: 'category_then_similarity', label: 'category, then similarity' }] },
    { name: 'gene_ordering', label: 'Gene order', type: 'select', options: [{ value: 'as_provided', label: 'as provided' }, { value: 'peak_position', label: 'by peak position' }, { value: 'similarity', label: 'by similarity (clustered)' }] },
    { name: 'aggregate_gene_sets', label: 'Aggregate gene sets', type: 'bool' },
    { name: 'gene_set_scoring_method', label: 'Aggregate scoring', type: 'select', options: SCORING_METHOD_OPTIONS.map(({ value, label }) => ({ value, label })), help: 'How an aggregate row scores its set, as Display colours the embedding by it.' },
    { name: 'gene_set_per_gene_norm', label: 'Per-gene normalization', type: 'select', options: PER_GENE_NORM_OPTIONS.map(({ value, label }) => ({ value, label })), help: 'Mean scoring only. Statistics are over every cell, as for the embedding colour.' },
    { name: 'gene_set_per_gene_clip', label: 'Per-gene clip %', type: 'number', min: 0, max: 5, step: 0.5, help: 'Min-max only: each gene is clipped at this percentile at both ends before the rescale.' },
    { name: 'gene_set_aggregation', label: 'Aggregation across genes', type: 'select', options: AGGREGATION_OPTIONS.map(({ value, label }) => ({ value, label })), help: 'Mean scoring only. Each row is rescaled to 0..1 afterwards, so Sum draws the same as Mean.' },
    { name: 'n_bins', label: 'Bins', type: 'int', min: 0, max: 1000 },
    { name: 'group_columns', label: 'One column per group', type: 'bool', help: 'The mean of each group\'s cells, one column per group; needs a category cell order. Bins then do not apply.' },
    { name: 'scale_rows', label: 'Scale each row 0..1', type: 'bool', help: 'Off: the values themselves (group means) on one colour scale, so rows can be compared.' },
    ...MARKER_FIELDS,
  ],
  expression_dotplot: [
    ...MARKER_FIELDS,
    { name: 'color_by', label: 'Dot colour', type: 'select', options: [{ value: 'mean', label: 'mean expression (all cells in group)' }, { value: 'mean_expressing', label: 'mean in expressing cells' }] },
    { name: 'standard_scale', label: 'Scale', type: 'select', options: [{ value: 'none', label: 'none' }, { value: 'gene', label: 'per gene, 0..1 across groups' }] },
    { name: 'expression_cutoff', label: 'Expressing above', type: 'number', min: 0, step: 0.1, help: 'A cell counts as expressing when its value exceeds this.' },
    { name: 'gene_ordering', label: 'Gene order', type: 'select', options: [{ value: 'as_provided', label: 'as provided' }, { value: 'peak_group', label: 'by peak group' }] },
    { name: 'group_ordering', label: 'Group order', type: 'select', options: [{ value: 'as_given', label: 'as given' }, { value: 'cluster', label: 'cluster groups by expression profile' }], help: 'As given: the column\'s own order, or the chosen groups\' order. Cluster: average-linkage on the per-gene standardised means.' },
    { name: 'swap_axes', label: 'Genes as rows', type: 'bool', help: 'Off: groups as rows and genes as columns, scanpy\'s layout.' },
    { name: 'colormap', label: 'Colours', type: 'select', options: [{ value: 'viridis', label: 'viridis' }, { value: 'reds', label: 'white – red' }, { value: 'rdbu', label: 'blue – white – red' }] },
    { name: 'vmax', label: 'Colour limit', type: 'nullable-number', blank: 'automatic', min: 0, step: 0.5, help: 'Blank = the data maximum.' },
    { name: 'dot_max', label: 'Largest dot at fraction', type: 'nullable-number', blank: '1.0', min: 0.05, max: 1, step: 0.05, help: 'Blank = 1.0 (a dot fills its cell when every cell in the group expresses).' },
    { name: 'background', label: 'Background', type: 'color', help: 'Also the exported file\'s background. Text and grid lines turn dark on a light colour.' },
  ],
  cnv_plot: [
    { name: 'plot_type', label: 'Plot', type: 'select', options: [{ value: 'heatmap', label: 'heatmap' }, { value: 'lines', label: 'lines (one per group)' }] },
    { name: 'genome_axis', label: 'Genome along', type: 'select', options: [{ value: 'x', label: 'x axis (left to right)' }, { value: 'y', label: 'y axis (top to bottom)' }] },
    { name: 'group_by', label: 'Group cells by', type: 'select', optionsFrom: 'label_columns', help: 'A label .obs column; each group is its cells\' mean. Blank = no grouping.' },
    { name: 'nest_clones', label: 'Clones inside each group', type: 'bool', whenData: 'clone_column', help: 'The run\'s clones, nested in the chosen group (or on their own without one).' },
    { name: 'min_cells', label: 'Leave out groups under (cells)', type: 'int', min: 1, max: 100000, help: 'A clone shares a few stray cells with other groups; the mean of one cell is noise. The plot names what it left out. 1 = draw every group.' },
    { name: 'row_mode', label: 'Rows', type: 'select', showIf: { param: 'plot_type', equals: 'heatmap' }, options: [{ value: 'cells', label: 'cells, binned within each group' }, { value: 'groups', label: 'one mean row per group' }] },
    { name: 'max_rows', label: 'Max rows', type: 'int', min: 1, max: 2000, showIf: { param: 'plot_type', equals: 'heatmap' }, help: 'Rows across all groups; each group gets rows in proportion to its size, at least one.' },
    { name: 'group_order', label: 'Group order', type: 'select', options: [{ value: 'cnv_score', label: 'by CNV score (quietest first)' }, { value: 'category', label: 'column order' }] },
    { name: 'vmax', label: 'Value limit (±)', type: 'nullable-number', blank: 'automatic', min: 0, step: 0.1, help: 'Colour limit of the heatmap, axis limit of the lines. Blank = the 99th percentile of |value| for the heatmap, the largest value for the lines.' },
    { name: 'colormap', label: 'Colours', type: 'select', showIf: { param: 'plot_type', equals: 'heatmap' }, options: COLORMAP_OPTIONS },
  ],
  // Edited in the Panels tab (lib/panelsFigureRecord), never in this form.
  embedding_panels: [],
  expression_trend: [
    { name: 'binning', label: 'Points along x', type: 'select', options: [{ value: 'window', label: 'sliding windows of cells' }, { value: 'bins', label: 'bins of x' }], help: 'A continuous axis only; groups are their own points.' },
    { name: 'n_points', label: 'Windows', type: 'int', min: 3, max: 500, showIf: { param: 'binning', equals: 'window' } },
    { name: 'window_fraction', label: 'Cells per window (fraction)', type: 'number', min: 0.01, max: 1, step: 0.01, showIf: { param: 'binning', equals: 'window' }, help: 'Of the plotted cells; a window never holds fewer than "Leave a gap under" cells.' },
    { name: 'n_bins', label: 'Bins', type: 'int', min: 2, max: 500, showIf: { param: 'binning', equals: 'bins' } },
    { name: 'bin_spacing', label: 'Bins of', type: 'select', options: [{ value: 'width', label: 'equal width' }, { value: 'cells', label: 'equal cell counts' }], showIf: { param: 'binning', equals: 'bins' } },
    { name: 'min_cells', label: 'Leave a gap under (cells)', type: 'int', min: 1, max: 100000, help: 'A point with fewer cells in a series is not drawn; the mean of a few cells is noise.' },
    { name: 'split_by', label: 'Split by', type: 'columns', optionsFrom: 'label_columns', help: 'Label columns; each combination of their labels is its own line. Click in the order to nest.' },
    { name: 'set_values', label: 'Sets drawn as', type: 'select', options: [{ value: 'both', label: 'members and score' }, { value: 'genes', label: 'members' }, { value: 'score', label: 'score' }] },
    { name: 'layout', label: 'Panels', type: 'select', options: [{ value: 'auto', label: 'automatic' }, { value: 'by_split', label: 'one per split' }, { value: 'by_row', label: 'one per set or gene' }], help: 'Automatic: one per set or gene when the cells are split, else one panel.' },
    { name: 'y_scale', label: 'y', type: 'select', options: [{ value: 'minmax', label: 'each line 0..1' }, { value: 'zscore', label: 'each line as a z-score' }, { value: 'values', label: 'values' }] },
    { name: 'band', label: 'Band', type: 'select', options: [{ value: 'none', label: 'none' }, { value: 'sem', label: '± SEM of the cells' }, { value: 'sd', label: '± SD of the cells' }], help: 'Cells of one sample are not independent, so a SEM over cells is narrower than the uncertainty between samples.' },
    { name: 'show_cells', label: 'Show cells', type: 'bool', help: 'A sample of cells as dots; continuous x with values on y only.' },
    { name: 'background', label: 'Background', type: 'color' },
    { name: 'gene_set_scoring_method', label: 'Set scoring', type: 'select', options: SCORING_METHOD_OPTIONS.map(({ value, label }) => ({ value, label })), help: 'How a set\'s score line is computed, as Display colors the embedding by it.' },
    { name: 'gene_set_per_gene_norm', label: 'Per-gene normalization', type: 'select', options: PER_GENE_NORM_OPTIONS.map(({ value, label }) => ({ value, label })), help: 'Mean scoring only. Statistics are over every cell, as for the embedding color.' },
    { name: 'gene_set_per_gene_clip', label: 'Per-gene clip %', type: 'number', min: 0, max: 5, step: 0.5, help: 'Min-max only: each gene is clipped at this percentile at both ends before the rescale.' },
    { name: 'gene_set_aggregation', label: 'Aggregation', type: 'select', options: AGGREGATION_OPTIONS.map(({ value, label }) => ({ value, label })) },
  ],
}

/** Turn form strings into what the backend expects: ints rounded and
 *  clamped at their minimum, blank nullable numbers → null, booleans kept. */
export function coerceParams(kind: FigureKind, raw: Record<string, unknown>): Record<string, unknown> {
  const fields = new Map(FIGURE_SCHEMAS[kind].map((f) => [f.name, f]))
  const out: Record<string, unknown> = {}
  for (const [name, value] of Object.entries(raw)) {
    const f = fields.get(name)
    if (!f) { out[name] = value; continue }
    if (f.type === 'bool') { out[name] = Boolean(value); continue }
    if (f.type === 'order' || f.type === 'columns') { out[name] = Array.isArray(value) && value.length ? value.map(String) : null; continue }
    if (f.type === 'select' || f.type === 'color') { out[name] = value == null ? null : String(value); continue }
    if (f.type === 'nullable-number') {
      const s = value == null ? '' : String(value).trim()
      const n = Number(s)
      out[name] = s === '' || !Number.isFinite(n) ? null : n
      continue
    }
    let n = Number(value)
    if (!Number.isFinite(n)) n = f.min ?? 0
    if (f.type === 'int') n = Math.round(n)
    if (f.min !== undefined) n = Math.max(f.min, n)
    if (f.max !== undefined) n = Math.min(f.max, n)
    out[name] = n
  }
  return out
}

/** The fields the form shows for a figure: marker fields need a marker run,
 *  heatmap-only fields need the heatmap, and clone nesting needs clones.
 *  ``data`` is null until the first preview arrives; nothing is hidden on
 *  its account then. */
export function visibleFields(kind: FigureKind, params: Record<string, unknown>, inputs: Record<string, unknown>,
                              data: Record<string, unknown> | null): ParamField[] {
  return FIGURE_SCHEMAS[kind].filter((f) => {
    if (f.whenInput && !inputs[f.whenInput]) return false
    if (f.showIf && String(params[f.showIf.param] ?? '') !== f.showIf.equals) return false
    if (f.whenData && data && data[f.whenData] == null) return false
    return true
  })
}

/** A live select's options from the figure's data, keeping the current value
 *  listed when the data no longer offers it (a renamed column) so the select
 *  shows what is saved rather than silently blank. */
export function fieldOptions(field: ParamField, data: Record<string, unknown> | null, current?: unknown): string[] {
  const raw = field.optionsFrom && data ? data[field.optionsFrom] : undefined
  const out = Array.isArray(raw) ? raw.map(String) : []
  if (current != null && current !== '' && !out.includes(String(current))) out.push(String(current))
  return out
}

/** The note after a field's label saying what leaving it blank does. */
export function blankLabel(field: ParamField): string {
  return field.type === 'nullable-number' ? ` (blank = ${field.blank ?? 'off'})` : ''
}
