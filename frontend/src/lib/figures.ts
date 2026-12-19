/** Types and pure helpers for the Figures tab: the figure record, the data
 *  shapes each renderer draws, colour ramps, filenames and PNG rasterising.
 *  Kept free of React so the contract is unit-testable. */

import { markerParams, type MarkerSource, type DotplotOptions, DEFAULT_DOTPLOT_OPTIONS, restrictionWire, geneSetGroupWire } from './markerSelection'
import { DEFAULT_GENE_SET_SCORING, scoringParams, type GeneSetScoring } from './geneSetScoring'
import { positionWire, trendOptionsOf, type TrendData, type TrendOptions } from './trends'

export type FigureKind = 'enrichment_heatmap' | 'enrichment_network' | 'composition_barplot' | 'expression_heatmap' | 'cnv_plot' | 'expression_dotplot' | 'embedding_panels' | 'expression_trend'

export const FIGURE_KIND_LABELS: Record<FigureKind, string> = {
  enrichment_heatmap: 'Enrichment heatmap',
  enrichment_network: 'Enrichment network',
  composition_barplot: 'Composition barplot',
  expression_heatmap: 'Expression heatmap',
  cnv_plot: 'CNV plot',
  expression_dotplot: 'Dot plot',
  embedding_panels: 'Panels',
  expression_trend: 'Trend plot',
}

export interface FigureProvenance {
  steps: number[]
  created_step: number | null
  source: string
}

export interface FigureRecord {
  id: string
  kind: FigureKind
  title: string
  caption: string
  created_at: string
  updated_at: string
  inputs: Record<string, unknown>
  params: Record<string, unknown>
  provenance: FigureProvenance
}

export interface FigureSummary {
  id: string
  kind: FigureKind
  title: string
  created_at: string
  updated_at: string
  inputs: Record<string, unknown>
  n_provenance_steps: number
}

export interface EnrichmentHeatmapData {
  rows: { name: string; library: string; members: string[]; n_set: number }[]
  cols: { label: string; key?: string }[]
  values: number[][]
  padj: number[][]
  value_label: string
  n_rows_total: number
  n_collapsed: number
  note: string | null
}

export interface EnrichmentNetworkData {
  nodes: { id: string; kind: 'group' | 'set'; label: string; x: number; y: number; size: number; degree: number; library: string | null }[]
  edges: { source: string; target: string; kind: 'enrichment' | 'overlap'; value: number; padj: number | null }[]
  bounds: [number, number, number, number]
  note: string | null
}

/** `/api/obs/crosstab` plus the params echoed back (composition_barplot). */
export interface CrosstabData {
  a: string
  b: string
  a_categories: string[]
  b_categories: string[]
  a_colors: (string | null)[] | null
  b_colors: (string | null)[] | null
  counts: number[][]
  n_cells: number
  n_total?: number
  params?: Record<string, unknown>
}

/** `/api/heatmap/data` (expression_heatmap). */
export interface ExpressionHeatmapData {
  matrix: number[][]
  row_labels: string[]
  row_groups: (string | null)[]
  /** `levels`: under `then_by`, the group's label per grouping column. */
  column_groups: { name: string; start: number; size: number; levels?: string[] }[]
  /** Label columns nested inside the grouping column, outermost first. */
  then_by?: string[]
  /** The grouping columns, outermost first; null when the cells are not grouped. */
  group_levels?: string[] | null
  n_bins: number
  n_cells: number
  n_genes_hidden?: number
  /** How a similarity cell ordering was computed; null for the other orderings. */
  cell_ordering_method?: 'exact' | 'centroids' | null
  /** One column per cell group (the mean of its cells), not cells or bins. */
  group_columns?: boolean
  /** False: values are not rescaled per row; `value_range` gives the scale. */
  scale_rows?: boolean
  value_range?: [number, number]
}

/** Rows (cells binned within a group, or one row per group) × genome windows. */
/** One grouping column of a CNV plot, outermost first. */
export interface CnvPlotLevel {
  column: string
  /** The labels that have rows, in row order. */
  labels: string[]
  /** The column's own colors (uns['<column>_colors']), or null. */
  colors: Record<string, string> | null
}

/** `figure_data` of a cnv_plot: rows × genome windows. Heatmap rows are cells
 *  binned within a group or a group's mean; a line plot gets group means. */
export interface CnvPlotData {
  matrix: number[][]
  row_labels: string[]
  /** Each row's group name (labels joined for display only), or null. */
  row_groups: (string | null)[]
  /** Each row's label per level: read these, never split row_groups. */
  row_levels: string[][]
  row_n_cells: number[]
  groups: { name: string | null; levels: string[]; n_cells: number }[]
  /** Groups under `min_cells`, left out of the plot. */
  dropped_groups: { name: string; levels: string[]; n_cells: number }[]
  min_cells: number
  levels: CnvPlotLevel[]
  /** Chromosomes: contiguous runs of windows. */
  column_groups: { name: string; start: number; size: number }[]
  n_cells: number
  vmax: number
  colormap: string
  cnv_key: string
  /** The run's clone column, when it called clones; null otherwise. */
  clone_column: string | null
  /** Label .obs columns, the group_by choices. */
  label_columns: string[]
  plot_type: 'heatmap' | 'lines'
  genome_axis: 'x' | 'y'
}

/** `/api/dotplot/data` (expression_dotplot): genes × categories. */
export interface ExpressionDotplotData {
  genes: string[]
  row_groups: (string | null)[]
  categories: string[]
  category_colors: (string | null)[] | null
  /** Under `then_by`: each category's label per grouping column; else null. */
  category_levels?: string[][] | null
  then_by?: string[]
  group_levels?: string[]
  n_cells: number
  n_cells_per_category: number[]
  /** Fraction of the category's cells above the expression cutoff. */
  pct: number[][]
  mean: number[][]
  color_label: string
  obs_column: string
  n_genes_hidden?: number
  transform?: string | null
  params?: Record<string, unknown>
}

/** Every data payload names the figure and kind it was computed for, so the
 *  view never has to guess what it is drawing. */
export interface FigureDataTag { figure_id?: string; kind?: FigureKind }

/** `figure_data` of a saved Panels figure: a summary; the Panels tab draws it. */
export interface PanelsSummaryData {
  embedding: string
  dim_x: number
  dim_y: number
  n_cells: number
  rows: number
  cols: number
  panels: { title: string; color_mode: string; source: string }[]
  n_overlay: number
  note: string | null
}

export type FigureData = (EnrichmentHeatmapData | EnrichmentNetworkData | CrosstabData | ExpressionHeatmapData | CnvPlotData | ExpressionDotplotData | PanelsSummaryData | TrendData) & FigureDataTag

export interface BarplotConfigLike {
  columnA: string
  columnB: string
  order: 'category' | 'alphabetical' | 'total' | 'share'
  shareOf: string | null
  normalize: boolean
  minCells: number
  showValues: boolean
}

export interface HeatmapConfigLike {
  selectedGeneSets: { id?: string; name: string; genes: string[]; genesDown?: string[] }[]
  /** How an aggregate row scores its set; absent = the Display defaults. */
  geneSetScoring?: GeneSetScoring
  cellOrdering: string
  obsColumn: string | null
  lineName: string | null
  geneOrdering: string
  aggregateGeneSets: boolean
  nBins: number
  cellIndices?: number[] | null
  markerSource?: MarkerSource | null
  dotplot?: Partial<DotplotOptions>
  plotType?: 'heatmap' | 'dotplot' | 'trend'
  trend?: TrendOptions
  /** Heatmap only: labels of obsColumn to keep, in order; null = all. */
  groups?: string[] | null
  /** Heatmap aggregates: one column per group (see `groupColumnsFor`). */
  groupColumns?: boolean
  /** Per-group view: false draws the group means on one scale (see `scaleRowsFor`). */
  scaleRows?: boolean
  /** Label columns nested inside obsColumn, in order (see `thenByFor`). */
  thenBy?: string[] | null
}

const CATEGORY_ORDERINGS: ReadonlySet<string> = new Set(['category', 'category_then_similarity', 'category_then_position'])

/** The heatmap's group pick as sent: only under an ordering that groups the
 * cells by obsColumn. The picker is shown only then, so a pick left from an
 * earlier category ordering must not silently drop cells from another. */
export function heatmapGroupsFor(cfg: Pick<HeatmapConfigLike, 'cellOrdering' | 'obsColumn' | 'groups'>): string[] | null {
  if (!cfg.obsColumn || !CATEGORY_ORDERINGS.has(cfg.cellOrdering)) return null
  return cfg.groups && cfg.groups.length ? cfg.groups : null
}

/** The columns nested inside obsColumn, as sent: only while the plot groups
 * its cells by obsColumn (always for a dot plot, under a category ordering
 * for a heatmap; the backend refuses it otherwise), without obsColumn itself
 * or repeats. null when there are none. */
export function thenByFor(cfg: Pick<HeatmapConfigLike, 'cellOrdering' | 'obsColumn' | 'plotType' | 'thenBy'>): string[] | null {
  if (!cfg.obsColumn) return null
  if (cfg.plotType !== 'dotplot' && !CATEGORY_ORDERINGS.has(cfg.cellOrdering)) return null
  const cols = Array.from(new Set(cfg.thenBy ?? [])).filter((c) => c && c !== cfg.obsColumn)
  return cols.length ? cols : null
}

/** One column per group, as sent: asked for under the gene-set aggregates,
 * and only meaningful while the cells are grouped by obsColumn (the backend
 * refuses it otherwise), so a choice left from a category ordering is
 * dropped under another. */
export function groupColumnsFor(cfg: Pick<HeatmapConfigLike, 'cellOrdering' | 'obsColumn' | 'aggregateGeneSets' | 'groupColumns'>): boolean {
  return Boolean(cfg.groupColumns && cfg.aggregateGeneSets && cfg.obsColumn && CATEGORY_ORDERINGS.has(cfg.cellOrdering))
}

/** Rows rescaled 0..1, as sent: raw values are offered only in the
 * per-group view, so a choice left from it reverts to scaled rows when the
 * plot goes back to cells or bins. */
export function scaleRowsFor(cfg: Pick<HeatmapConfigLike, 'cellOrdering' | 'obsColumn' | 'aggregateGeneSets' | 'groupColumns' | 'scaleRows'>): boolean {
  return !(groupColumnsFor(cfg) && cfg.scaleRows === false)
}

/** The cells a tab is showing, as figure inputs: a named subset when one is
 *  active (it follows edits), else the frozen selection, else every cell. */
function cellInputs(cellSubset: string | null, cellIndices: number[] | null | undefined) {
  if (cellSubset) return { cell_subset: cellSubset, cell_indices: null }
  return { cell_subset: null, cell_indices: cellIndices && cellIndices.length ? cellIndices : null }
}

export function barplotFigureFromConfig(cfg: BarplotConfigLike, cellSubset: string | null, cellIndices: number[] | null) {
  return {
    kind: 'composition_barplot' as const,
    inputs: { column_a: cfg.columnA, column_b: cfg.columnB, ...cellInputs(cellSubset, cellIndices) },
    params: { order: cfg.order, share_of: cfg.shareOf, normalize: cfg.normalize, min_cells: cfg.minCells, show_values: cfg.showValues },
  }
}

/** `cfg.cellIndices` / `cellSubset` are the cells the tab drew — its own
 *  restriction narrowed by the cell mask (see `heatmapCellScope`); `transform`
 *  is the display transform the tab drew with, part of what the figure is. */
export function heatmapFigureFromConfig(cfg: HeatmapConfigLike, cellSubset: string | null, transform: 'log1p' | null = null) {
  const src = cfg.markerSource ?? null
  return {
    kind: 'expression_heatmap' as const,
    inputs: {
      gene_sets: (cfg.selectedGeneSets ?? []).map(geneSetGroupWire),
      marker_key: src ? src.key : null,
      marker_restrict: src?.restrictTo ? restrictionWire(src.restrictTo) : null,
      marker_group_order: src?.groupOrder && src.groupOrder.length ? src.groupOrder : null,
      obs_column: cfg.obsColumn, line_name: cfg.lineName, transform, groups: heatmapGroupsFor(cfg),
      then_by: thenByFor({ ...cfg, plotType: 'heatmap' }),
      ...cellInputs(cellSubset, cfg.cellIndices ?? null),
    },
    params: {
      cell_ordering: cfg.cellOrdering, gene_ordering: cfg.geneOrdering, aggregate_gene_sets: cfg.aggregateGeneSets, n_bins: cfg.nBins,
      group_columns: groupColumnsFor(cfg),
      scale_rows: scaleRowsFor(cfg),
      ...scoringParams(cfg.geneSetScoring ?? DEFAULT_GENE_SET_SCORING),
      ...(src ? markerParams(src) : {}),
    } as Record<string, unknown>,
  }
}

/** The trend plot the tab drew, as a figure: each line's cells and the mask
 *  are frozen into the inputs (a named subset by name), so the figure keeps
 *  drawing these cells after the selection changes. */
export function trendFigureFromConfig(
  cfg: HeatmapConfigLike, cellSubset: string | null, cells: number[] | null,
  lineCells: (name: string) => number[] | undefined, transform: 'log1p' | null = null,
) {
  const t = trendOptionsOf(cfg)
  if (!t) throw new Error('This configuration has no trend options')
  return {
    kind: 'expression_trend' as const,
    inputs: {
      gene_sets: (cfg.selectedGeneSets ?? []).map(geneSetGroupWire),
      genes: t.genes,
      position: positionWire(t.position, lineCells),
      transform,
      ...cellInputs(cellSubset, cells),
    },
    params: { ...t.params, ...scoringParams(cfg.geneSetScoring ?? DEFAULT_GENE_SET_SCORING) } as Record<string, unknown>,
  }
}

/** A dot plot of the tab's rows grouped by its column; `obsColumn` is required by the backend. */
export function dotplotFigureFromConfig(cfg: HeatmapConfigLike, cellSubset: string | null, transform: 'log1p' | null = null) {
  const src = cfg.markerSource ?? null
  const d = { ...DEFAULT_DOTPLOT_OPTIONS, ...(cfg.dotplot ?? {}) }
  return {
    kind: 'expression_dotplot' as const,
    inputs: {
      gene_sets: (cfg.selectedGeneSets ?? []).map(geneSetGroupWire),
      marker_key: src ? src.key : null,
      marker_restrict: src?.restrictTo ? restrictionWire(src.restrictTo) : null,
      marker_group_order: src?.groupOrder && src.groupOrder.length ? src.groupOrder : null,
      obs_column: cfg.obsColumn, transform, groups: d.groups && d.groups.length ? d.groups : null,
      then_by: thenByFor({ ...cfg, plotType: 'dotplot' }),
      ...cellInputs(cellSubset, cfg.cellIndices ?? null),
    },
    params: {
      ...(src ? markerParams(src) : {}),
      color_by: d.colorBy, standard_scale: d.standardScale, expression_cutoff: d.expressionCutoff, gene_ordering: d.geneOrdering,
      group_ordering: d.groupOrdering, swap_axes: d.swapAxes, colormap: d.colormap, vmax: d.vmax, dot_max: d.dotMax,
      background: d.background,
    } as Record<string, unknown>,
  }
}

/** Params → the BarplotView config shape the shared renderer draws from. */
export function paramsToBarplotConfig(params: Record<string, unknown>): Omit<BarplotConfigLike, 'columnA' | 'columnB'> {
  return {
    order: (params.order as BarplotConfigLike['order']) ?? 'category',
    shareOf: (params.share_of as string | null) ?? null,
    normalize: params.normalize !== false,
    minCells: Number(params.min_cells ?? 0),
    showValues: Boolean(params.show_values),
  }
}

export interface CanvasLegend {
  /** Gradient stops, left to right, as CSS colours. */
  gradient: string[]
  gradientLabel: string
  /** Text after the label; defaults to '0 … 1'. */
  gradientRange?: string
  groups: { name: string; color: string }[]
}

/** Compose a canvas figure into a PNG at `scale`× with a title and legend
 *  drawn in, so the file stands on its own like the SVG exports do. The
 *  source canvas is a DPR-scaled backing store; it is drawn at its CSS size. */
export function canvasToPngBlob(canvas: HTMLCanvasElement, opts: { scale?: number; title?: string; legend?: CanvasLegend; background?: string } = {}): Promise<Blob> {
  const scale = Math.max(1, opts.scale ?? 1)
  const cssW = canvas.clientWidth || canvas.width
  const cssH = canvas.clientHeight || canvas.height
  const titleH = opts.title ? 22 : 0
  const legendH = opts.legend ? 18 + 14 * Math.max(1, opts.legend.groups.length) : 0
  const out = document.createElement('canvas')
  out.width = Math.round(cssW * scale)
  out.height = Math.round((cssH + titleH + legendH + 8) * scale)
  const ctx = out.getContext('2d')
  if (!ctx) return Promise.reject(new Error('No 2D canvas context'))
  ctx.scale(scale, scale)
  ctx.fillStyle = opts.background ?? '#1a1a2e'
  ctx.fillRect(0, 0, cssW, cssH + titleH + legendH + 8)
  if (opts.title) {
    ctx.fillStyle = '#eee'
    ctx.font = '600 13px sans-serif'
    ctx.fillText(opts.title, 8, 15)
  }
  ctx.drawImage(canvas, 0, titleH, cssW, cssH)
  if (opts.legend) {
    const y0 = titleH + cssH + 8
    const g = ctx.createLinearGradient(8, 0, 108, 0)
    opts.legend.gradient.forEach((c, i) => g.addColorStop(i / Math.max(1, opts.legend!.gradient.length - 1), c))
    ctx.fillStyle = g
    ctx.fillRect(8, y0, 100, 10)
    ctx.fillStyle = '#aaa'
    ctx.font = '10px sans-serif'
    ctx.fillText(`${opts.legend.gradientLabel}  ${opts.legend.gradientRange ?? '0 … 1'}`, 114, y0 + 9)
    opts.legend.groups.forEach((grp, i) => {
      const y = y0 + 16 + i * 14
      ctx.fillStyle = grp.color
      ctx.fillRect(8, y, 10, 10)
      ctx.fillStyle = '#aaa'
      ctx.fillText(grp.name, 22, y + 9)
    })
  }
  return new Promise((resolve, reject) => {
    out.toBlob((blob) => (blob ? resolve(blob) : reject(new Error('PNG encoding failed (too large for this browser?)'))), 'image/png')
  })
}

export function defaultTitle(kind: FigureKind, inputs: Record<string, unknown>, labelsByKey: Record<string, string>): string {
  if (kind === 'enrichment_heatmap' || kind === 'enrichment_network') {
    const keys = (inputs.enrichment_keys as string[] | undefined) ?? []
    const what = kind === 'enrichment_heatmap' ? 'heatmap' : 'network'
    return `Enrichment ${what}: ${keys.map((k) => labelsByKey[k] ?? k).join('; ')}`
  }
  if (kind === 'composition_barplot') return `Composition of ${String(inputs.column_a)} by ${String(inputs.column_b)}`
  if (kind === 'embedding_panels') return `Panels: ${String(inputs.embedding)}`
  if (kind === 'cnv_plot') return `CNV plot: ${String(inputs.key)}`
  if (kind === 'expression_trend') {
    // The backend's _default_figure_title, word for word.
    const names = [...((inputs.gene_sets as { name: string }[] | undefined) ?? []).map((s) => s.name), ...((inputs.genes as string[] | undefined) ?? [])]
    const what = names.slice(0, 3).join(', ') + (names.length > 3 ? ` and ${names.length - 3} more` : '')
    const pos = (inputs.position ?? {}) as { source?: string; lines?: { name: string }[]; column?: string; embedding?: string; dim?: number }
    const axis = pos.source === 'line' ? `along ${(pos.lines ?? []).map((l) => l.name).join(', ')}`
      : pos.source === 'groups' ? `by ${pos.column}`
        : pos.source === 'embedding' ? `along ${pos.embedding} ${(pos.dim ?? 0) + 1}`
          : `along ${pos.column}`
    return `Trend: ${what} ${axis}`
  }
  const sets = (inputs.gene_sets as { name: string }[] | undefined) ?? []
  const restrict = inputs.marker_restrict as { label: string } | null | undefined
  const markers = inputs.marker_key ? [`markers ${String(inputs.marker_key)}${restrict ? ` in ${restrict.label}` : ''}`] : []
  const parts = [...markers, ...sets.slice(0, 3).map((s) => s.name)]
  if (kind === 'expression_dotplot') {
    const by = [String(inputs.obs_column), ...((inputs.then_by as string[] | null | undefined) ?? [])]
    return `Dot plot: ${parts.join(', ')} by ${by.join(', ')}`
  }
  return `Expression heatmap: ${parts.join(', ')}`
}

/** A figure's inputs on one line: gene lists as `<name> (<n> genes)`, a
 *  restriction as `in <label>`, nulls skipped. */
export function inputsSummary(inputs: Record<string, unknown>): string {
  const parts: string[] = []
  for (const [k, v] of Object.entries(inputs)) {
    if (v === null || v === undefined) continue
    if (k === 'gene_sets' && Array.isArray(v)) {
      if (v.length) parts.push(`gene_sets: ${v.map((s) => `${(s as { name: string }).name} (${((s as { genes: string[] }).genes ?? []).length} genes)`).join(', ')}`)
    } else if (k === 'marker_restrict' && typeof v === 'object') {
      parts.push(`in ${(v as { label: string }).label}`)
    } else if (k === 'groups' && Array.isArray(v)) {
      parts.push(`groups: ${v.join(', ')}`)
    } else if (k === 'then_by' && Array.isArray(v)) {
      if (v.length) parts.push(`then by: ${v.join(', ')}`)
    } else if (Array.isArray(v)) {
      parts.push(`${k}: ${v.length} items`)
    } else {
      parts.push(`${k}: ${String(v)}`)
    }
  }
  return parts.join(' · ')
}

/** Five-stop diverging ramps, negative → zero → positive. */
const RAMPS: Record<string, [number, number, number][]> = {
  rdbu: [[5, 48, 97], [103, 169, 207], [247, 247, 247], [239, 138, 98], [103, 0, 31]],
  prgn: [[64, 0, 75], [175, 141, 195], [247, 247, 247], [127, 191, 123], [0, 68, 27]],
  roma: [[126, 23, 0], [219, 165, 95], [247, 247, 247], [96, 176, 176], [1, 51, 80]],
}

export function divergingColor(v: number, vmax: number, colormap: string): string {
  const ramp = RAMPS[colormap] ?? RAMPS.rdbu
  if (!(vmax > 0) || !Number.isFinite(v)) return `rgb(${ramp[2].join(',')})`
  const t = Math.max(-1, Math.min(1, v / vmax))   // −1..1
  const pos = (t + 1) * 2                            // 0..4 across five stops
  const i = Math.min(3, Math.floor(pos))
  const f = pos - i
  const a = ramp[i], b = ramp[i + 1]
  const mix = a.map((c, k) => Math.round(c + (b[k] - c) * f))
  return `rgb(${mix.join(',')})`
}

/** Five-stop sequential ramps, low → high, for the dot plot's colour. */
const SEQ_RAMPS: Record<string, [number, number, number][]> = {
  viridis: [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]],
  reds: [[255, 245, 240], [252, 187, 161], [251, 106, 74], [203, 24, 29], [103, 0, 13]],
}

export function sequentialColor(t: number, colormap: string): string {
  const ramp = SEQ_RAMPS[colormap] ?? SEQ_RAMPS.viridis
  const c = Number.isFinite(t) ? Math.max(0, Math.min(1, t)) : 0
  const pos = c * (ramp.length - 1)
  const i = Math.min(ramp.length - 2, Math.floor(pos))
  const f = pos - i
  const a = ramp[i], b = ramp[i + 1]
  return `rgb(${a.map((v, k) => Math.round(v + (b[k] - v) * f)).join(',')})`
}

export interface FigureInk { title: string; text: string; muted: string; grid: string; mark: string; warn: string }

const LIGHT_INK: FigureInk = { title: '#eee', text: '#ccc', muted: '#aaa', grid: '#0f3460', mark: '#ccc', warn: '#e9a23b' }
const DARK_INK: FigureInk = { title: '#111', text: '#333', muted: '#555', grid: '#d0d0d0', mark: '#666', warn: '#a66300' }

/** `#rgb` or `#rrggbb` as given, else null. */
export function hexColor(v: unknown): string | null {
  return typeof v === 'string' && /^#(?:[0-9a-f]{3}|[0-9a-f]{6})$/i.test(v) ? v : null
}

/** WCAG relative luminance of a hex colour. */
function luminance(hex: string): number {
  let h = hex.slice(1)
  if (h.length === 3) h = h.split('').map((c) => c + c).join('')
  const [r, g, b] = [0, 2, 4].map((i) => {
    const c = parseInt(h.slice(i, i + 2), 16) / 255
    return c <= 0.03928 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4
  })
  return 0.2126 * r + 0.7152 * g + 0.0722 * b
}

const contrast = (a: number, b: number) => (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05)

/** Text, grid and legend colours for a figure drawn on `background`: the
 *  dark panel's light ink or a dark one, whichever gives the body text more
 *  contrast. A user-picked background can be anything, so a fixed light ink
 *  would vanish on white. Anything but hex gets the light ink. */
export function figureInk(background: unknown): FigureInk {
  const bg = hexColor(background)
  if (!bg) return LIGHT_INK
  const l = luminance(bg)
  return contrast(l, luminance(DARK_INK.text)) > contrast(l, luminance(LIGHT_INK.text)) ? DARK_INK : LIGHT_INK
}

/** Stroke for the line from a shifted category label back to its centroid:
 *  the label itself is white with a dark halo and reads on anything, but a
 *  thin translucent white line vanishes on a light background. */
export function labelLeaderStroke(background: unknown): string {
  return figureInk(background) === DARK_INK ? 'rgba(0,0,0,0.55)' : 'rgba(255,255,255,0.55)'
}

export function truncate(label: string, n: number): string {
  return label.length > n ? `${label.slice(0, Math.max(1, n - 1))}…` : label
}

export function figureFilename(record: Pick<FigureRecord, 'id' | 'title'>, ext: string): string {
  const safe = record.title.trim().replace(/[^A-Za-z0-9_-]+/g, '_').replace(/^_+|_+$/g, '')
  return `${record.id}_${safe || 'figure'}.${ext}`
}

/** Rasterise an on-screen SVG at `scale`× onto a canvas and return a PNG blob.
 *  The SVG is serialised with its xmlns and painted onto a background so the
 *  file is not white-on-transparent in viewers. */
export function svgToPngBlob(svg: SVGSVGElement, scale: number, background: string): Promise<Blob> {
  return new Promise((resolve, reject) => {
    const w = svg.width.baseVal.value || svg.getBoundingClientRect().width
    const h = svg.height.baseVal.value || svg.getBoundingClientRect().height
    if (!(w > 0 && h > 0)) return reject(new Error('The figure has no size yet'))
    let markup = new XMLSerializer().serializeToString(svg)
    if (!markup.includes('xmlns=')) markup = markup.replace('<svg', '<svg xmlns="http://www.w3.org/2000/svg"')
    const url = URL.createObjectURL(new Blob([markup], { type: 'image/svg+xml;charset=utf-8' }))
    const img = new Image()
    img.onload = () => {
      const canvas = document.createElement('canvas')
      canvas.width = Math.round(w * scale)
      canvas.height = Math.round(h * scale)
      const ctx = canvas.getContext('2d')
      if (!ctx) { URL.revokeObjectURL(url); return reject(new Error('No 2D canvas context')) }
      ctx.fillStyle = background
      ctx.fillRect(0, 0, canvas.width, canvas.height)
      ctx.drawImage(img, 0, 0, canvas.width, canvas.height)
      URL.revokeObjectURL(url)
      canvas.toBlob((blob) => (blob ? resolve(blob) : reject(new Error('PNG encoding failed'))), 'image/png')
    }
    img.onerror = () => { URL.revokeObjectURL(url); reject(new Error('The SVG could not be rasterised')) }
    img.src = url
  })
}

export function blobToBase64(blob: Blob): Promise<string> {
  return new Promise((resolve, reject) => {
    const reader = new FileReader()
    reader.onload = () => resolve(String(reader.result))
    reader.onerror = () => reject(new Error('Could not read the PNG'))
    reader.readAsDataURL(blob)
  })
}

export function downloadBlob(filename: string, blob: Blob): void {
  const url = URL.createObjectURL(blob)
  const a = document.createElement('a')
  a.href = url
  a.download = filename
  document.body.appendChild(a)
  a.click()
  document.body.removeChild(a)
  setTimeout(() => URL.revokeObjectURL(url), 1000)
}
