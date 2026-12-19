/** The trend plot (Expression tab and Figures tab): expression on y against
 *  a cell position on x, from `POST /api/trends/data`; and template matching,
 *  `POST /api/trends/template_match`. Request building, panel and color rules
 *  and template shapes live here so they are unit-testable. */

import type { HeatmapConfig } from '../store'
import { geneSetGroupWire } from './markerSelection'
import { DEFAULT_GENE_SET_SCORING, scoringFromDisplay, scoringParams, type GeneSetScoring } from './geneSetScoring'

/** The x axis. Line cells are not stored: they are each line's selection,
 *  read when the request is made (`trendRequest`). */
export type TrendPosition =
  | { source: 'line'; lines: { name: string; reversed?: boolean }[]; measure: 'position' | 'distance' | 'signed_distance' }
  | { source: 'obs'; column: string }
  | { source: 'embedding'; embedding: string; dim: number }
  | { source: 'groups'; column: string; groups?: string[] | null }

/** The plot's params, named as the backend and the figure record name them.
 *  Set scoring is not here: it is the config's `geneSetScoring`. */
export interface TrendParams {
  binning: 'window' | 'bins'
  n_points: number
  window_fraction: number
  n_bins: number
  bin_spacing: 'width' | 'cells'
  min_cells: number
  split_by: string[] | null
  set_values: 'both' | 'genes' | 'score'
  layout: 'auto' | 'by_split' | 'by_row'
  y_scale: 'minmax' | 'zscore' | 'values'
  band: 'none' | 'sem' | 'sd'
  show_cells: boolean
  background: string
}

export interface TrendOptions {
  position: TrendPosition
  /** Single genes, each its own row, besides the config's gene sets. */
  genes: string[]
  params: TrendParams
}

/** backend `trends.DEFAULTS`, the scoring fields aside; a test pins them. */
export const TREND_DEFAULTS: TrendParams = {
  binning: 'window', n_points: 50, window_fraction: 0.1, n_bins: 20, bin_spacing: 'width', min_cells: 10,
  split_by: null, set_values: 'both', layout: 'auto', y_scale: 'minmax', band: 'none', show_cells: false,
  background: '#16213e',
}

export interface TrendPoint { x: number | null; lo: number | null; hi: number | null; label: string | null; n_cells: number }

export interface TrendSeries {
  row: number
  role: 'gene' | 'member' | 'score'
  gene: string | null
  split: number
  values: (number | null)[]
  lo: (number | null)[] | null
  hi: (number | null)[] | null
  cells: { x: (number | null)[]; y: (number | null)[] } | null
}

export interface TrendData {
  x: { kind: 'continuous' | 'groups'; label: string; points: TrendPoint[] }
  rows: { name: string; kind: 'set' | 'gene'; genes: string[] }[]
  splits: { label: string | null; levels: string[]; n_cells: number }[]
  split_by: string[]
  dropped_splits: { label: string | null; n_cells: number }[]
  series: TrendSeries[]
  n_cells_point: number[][]
  n_cells: number
  layout: 'by_split' | 'by_row'
  y_scale: TrendParams['y_scale']
  set_values: TrendParams['set_values']
  band: TrendParams['band']
  y_label: string
  notes: string[]
  split_colors: Record<string, string> | null
  value_range: [number, number]
  label_columns: string[]
  background: string
  transform: 'log1p' | null
  figure_id?: string
  kind?: 'expression_trend'
}

export interface TemplateMatchGene {
  gene: string
  r: number | null
  z: number | null
  p: number | null
  q: number | null
  mean: number | null
  pct: number | null
  peak_x: number | null
  peak_label: string | null
  profile: (number | null)[]
}

export interface TemplateMatchResult {
  genes: TemplateMatchGene[]
  points: TrendPoint[]
  template: number[]
  x_label: string
  x_kind: 'continuous' | 'groups'
  n_cells: number
  n_candidates: number
  n_tested: number
  n_passing: number
  n_skipped: number
  method: 'pearson' | 'spearman'
  direction: 'similar' | 'opposite' | 'both'
  max_q: number | null
  top_n: number
  min_cells_expressing: number
}

export type TrendTemplate = { x: number[]; y: number[] } | { labels: string[]; y: number[] }

/** The config's trend options, defaults filled in (a config saved without them reads as defaults). */
export function trendOptionsOf(config: Pick<HeatmapConfig, 'trend'>): TrendOptions | null {
  const t = config.trend
  if (!t) return null
  return { ...t, genes: t.genes ?? [], params: { ...TREND_DEFAULTS, ...(t.params ?? {}) } }
}

/** The position as the backend takes it: each line carries its own cells
 *  (its selection, or null for every plotted cell). */
export function positionWire(position: TrendPosition, lineCells: (name: string) => number[] | undefined) {
  if (position.source !== 'line') return position
  return {
    source: 'line' as const, measure: position.measure,
    lines: position.lines.map((l) => ({ name: l.name, reversed: Boolean(l.reversed), cell_indices: lineCells(l.name) ?? null })),
  }
}

/** The body of `POST /api/trends/data`: every gene set is a row, and so is
 *  every typed gene. `cells` is the mask (null = every cell). */
export function trendRequest(
  config: HeatmapConfig, cells: number[] | null, lineCells: (name: string) => number[] | undefined,
  transform: 'log1p' | null,
) {
  const t = trendOptionsOf(config)
  if (!t) throw new Error('This configuration has no trend options')
  return {
    gene_sets: (config.selectedGeneSets ?? []).map(geneSetGroupWire),
    genes: t.genes,
    position: positionWire(t.position, lineCells),
    transform,
    cell_indices: cells,
    ...t.params,
    ...scoringParams(config.geneSetScoring ?? DEFAULT_GENE_SET_SCORING),
  }
}

/** tab10, then ten more that stay apart from it on a dark or a light
 *  background; past 20 lines colors repeat and the legend says which is which. */
export const TREND_PALETTE = [
  '#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
  '#8c564b', '#e377c2', '#bcbd22', '#17becf', '#637939',
  '#aec7e8', '#ffbb78', '#98df8a', '#ff9896', '#c5b0d5',
  '#c49c94', '#f7b6d2', '#dbdb8d', '#9edae5', '#e7cb94',
]

export interface TrendLine {
  key: string
  label: string
  /** The legend entry: a set's members colored by row share the set's. */
  legend: string
  color: string
  width: number
  opacity: number
  values: (number | null)[]
  lo: (number | null)[] | null
  hi: (number | null)[] | null
  cells: TrendSeries['cells']
  /** What the line is, for "use as template" and the legend. */
  series: TrendSeries
}

export interface TrendPanel { title: string | null; nCells: number; lines: TrendLine[] }

const pick = (i: number) => TREND_PALETTE[i % TREND_PALETTE.length]

/** The panels to draw. One panel per split (by_split) or per row (by_row).
 *  Colors: lines in one panel that differ by split are colored by split (the
 *  column's own colors first, so a split keeps its color in every panel);
 *  otherwise by row, a set's members thin in its color under its score;
 *  and where a panel holds one set alone, a color per member with the score
 *  in `ink`. */
export function trendPanels(data: TrendData, ink = '#e0e0e0'): TrendPanel[] {
  const split = data.splits.length > 1 || data.split_by.length > 0
  const splitColor = (i: number) => {
    const level = data.splits[i]?.levels[0]
    return (data.split_by.length === 1 && level != null && data.split_colors?.[level]) || pick(i)
  }
  const line = (sr: TrendSeries, color: string, label: string, legend = label): TrendLine => ({
    key: `${sr.row}:${sr.role}:${sr.gene ?? ''}:${sr.split}`, label, legend, color,
    width: sr.role === 'member' ? 1 : sr.role === 'score' ? 2.5 : 2,
    opacity: sr.role === 'member' ? 0.45 : 1,
    values: sr.values, lo: sr.lo, hi: sr.hi, cells: sr.cells, series: sr,
  })
  const rowLabel = (sr: TrendSeries) => (sr.role === 'score' ? `${data.rows[sr.row].name} (score)` : sr.gene ?? data.rows[sr.row].name)

  // Lines colored by row; a panel holding one set alone colors its members.
  const byRow = (series: TrendSeries[]): TrendLine[] => {
    const rows = [...new Set(series.map((sr) => sr.row))]
    const lone = rows.length === 1 && data.rows[rows[0]].kind === 'set' && series.some((sr) => sr.role === 'member')
    let member = 0
    return series.map((sr) => {
      if (lone) return line(sr, sr.role === 'score' ? ink : pick(member++), rowLabel(sr))
      return line(sr, pick(sr.row), rowLabel(sr), data.rows[sr.row].name)
    })
  }

  if (data.layout === 'by_split') {
    return data.splits.map((sp, i) => ({
      title: sp.label, nCells: sp.n_cells, lines: byRow(data.series.filter((sr) => sr.split === i)),
    }))
  }
  return data.rows.map((row, r) => {
    const series = data.series.filter((sr) => sr.row === r)
    return {
      title: row.name, nCells: data.n_cells,
      lines: split
        ? series.map((sr) => line(sr, splitColor(sr.split), data.splits[sr.split].label ?? 'all cells'))
        : byRow(series),
    }
  })
}

/** Linear between control points (in any order), flat past the ends. */
export function interpolate(xs: number[], ys: number[], at: number): number {
  const order = xs.map((_, i) => i).sort((a, b) => xs[a] - xs[b])
  const x = order.map((i) => xs[i])
  const y = order.map((i) => ys[i])
  if (at <= x[0]) return y[0]
  if (at >= x[x.length - 1]) return y[y.length - 1]
  for (let i = 1; i < x.length; i++) {
    if (at <= x[i]) {
      const span = x[i] - x[i - 1]
      return span === 0 ? y[i] : y[i - 1] + ((at - x[i - 1]) / span) * (y[i] - y[i - 1])
    }
  }
  return y[y.length - 1]
}

export type TemplatePresetKind = 'rising' | 'falling' | 'peak' | 'trough' | 'early' | 'late'

export const TEMPLATE_PRESETS: { value: TemplatePresetKind; label: string }[] = [
  { value: 'rising', label: 'rising' }, { value: 'falling', label: 'falling' },
  { value: 'peak', label: 'peak' }, { value: 'trough', label: 'dip' },
  { value: 'late', label: 'switches on' }, { value: 'early', label: 'switches off' },
]

/** A shape on [0, 1] with `n` control points. Rising and falling are ramps
 *  through 0.5 at `center`; late and early are steep steps there; a peak
 *  or a dip is centered there. */
export function templatePreset(kind: TemplatePresetKind, center: number, n: number): { x: number[]; y: number[] } {
  const c = Math.min(1, Math.max(0, center))
  const count = Math.max(2, Math.round(n))
  const x = Array.from({ length: count }, (_, i) => i / (count - 1))
  const ramp = (v: number) => (v <= c ? (c === 0 ? 0.5 : 0.5 * (v / c)) : (c === 1 ? 0.5 : 0.5 + 0.5 * ((v - c) / (1 - c))))
  const step = (v: number) => 1 / (1 + Math.exp(-(v - c) / 0.04))
  const bump = (v: number) => Math.exp(-(((v - c) / 0.15) ** 2))
  const f: Record<TemplatePresetKind, (v: number) => number> = {
    rising: ramp, falling: (v) => 1 - ramp(v), late: step, early: (v) => 1 - step(v), peak: bump, trough: (v) => 1 - bump(v),
  }
  return { x, y: x.map((v) => Math.round(f[kind](v) * 1000) / 1000) }
}

/** A shape drawn on [0, 1] as the backend's template for this axis: on a
 *  continuous axis, x stretched over the plotted range (in the axis's units);
 *  on a groups axis, one value per label, read at evenly spaced places. */
export function templateForAxis(data: Pick<TrendData, 'x'>, shape: { x: number[]; y: number[] }): TrendTemplate {
  const pts = data.x.points
  if (data.x.kind === 'groups') {
    const labels = pts.map((p) => p.label ?? '')
    return { labels, y: labels.map((_, i) => interpolate(shape.x, shape.y, labels.length > 1 ? i / (labels.length - 1) : 0)) }
  }
  const xs = pts.map((p) => p.x).filter((v): v is number => v != null)
  let lo = Infinity, hi = -Infinity
  for (const v of xs) { if (v < lo) lo = v; if (v > hi) hi = v }
  if (!Number.isFinite(lo)) { lo = 0; hi = 1 }
  return { x: shape.x.map((v) => lo + v * (hi - lo)), y: [...shape.y] }
}

/** A plotted line as a template, over the points it has a value at. On a
 *  groups axis the backend needs a value for every label, so a gap is read
 *  between its neighbors by label position. */
export function templateFromLine(data: Pick<TrendData, 'x'>, line: Pick<TrendLine, 'values'>): TrendTemplate {
  const keep = line.values.map((v, i) => (v == null ? -1 : i)).filter((i) => i >= 0)
  if (data.x.kind === 'groups') {
    const ys = keep.map((i) => line.values[i] as number)
    return {
      labels: data.x.points.map((p) => p.label ?? ''),
      y: data.x.points.map((_, i) => (line.values[i] ?? (keep.length ? interpolate(keep, ys, i) : 0))),
    }
  }
  return { x: keep.map((i) => data.x.points[i].x as number), y: keep.map((i) => line.values[i] as number) }
}

/** About `count` round tick values inside [lo, hi]. */
export function niceTicks(lo: number, hi: number, count: number): number[] {
  if (!Number.isFinite(lo) || !Number.isFinite(hi)) return []
  if (hi - lo <= 0) return [lo]
  const raw = (hi - lo) / Math.max(1, count)
  const mag = 10 ** Math.floor(Math.log10(raw))
  const step = ([1, 2, 2.5, 5, 10].find((m) => m * mag >= raw) ?? 10) * mag
  const out: number[] = []
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) {
    out.push(Number((Math.abs(v) < step * 1e-9 ? 0 : v).toPrecision(12)))
  }
  return out
}

/** The index runs of a line between its gaps (null or non-finite values). */
export function finiteRuns(values: (number | null)[]): number[][] {
  const runs: number[][] = []
  let cur: number[] = []
  values.forEach((v, i) => {
    if (v != null && Number.isFinite(v)) cur.push(i)
    else if (cur.length) { runs.push(cur); cur = [] }
  })
  if (cur.length) runs.push(cur)
  return runs
}

/** Gene names typed into a field: commas, spaces or new lines between them. */
export function parseGenes(text: string): string[] {
  return [...new Set(text.split(/[\s,;]+/).map((g) => g.trim()).filter(Boolean))]
}

// A numeric column that reads as a pseudotime goes first.
const PSEUDOTIME = /pseudotime|dpt|latent_time|velocity_pseudo|monocle|palantir/i

/** Where a new trend plot starts: along a drawn line when there is one,
 *  else a numeric column (a pseudotime first), else the groups of a label
 *  column, else the first embedding's first dimension. */
/** The `.obs` columns a trend plot can put on a continuous x: numeric, not
 *  boolean (the schema calls booleans numeric; the backend refuses them). */
export function trendNumericColumns(
  schema: { obs_columns: string[]; obs_dtypes: Record<string, string>; obs_boolean_columns?: string[] } | null,
): string[] {
  if (!schema) return []
  const bools = new Set(schema.obs_boolean_columns ?? [])
  return schema.obs_columns.filter((c) => schema.obs_dtypes[c] === 'numeric' && !bools.has(c))
}

/** What of the drawn lines a trend plot reads, as a string that changes
 *  when a line it uses moves or its cells change: every projected cell is
 *  hashed, since a new selection can keep the size and the first cell. */
export function trendLinesKey(
  position: TrendPosition | null | undefined,
  lines: { name: string; closed?: boolean; points: unknown; smoothedPoints?: unknown; projections: { cellIndex: number }[] }[],
): string {
  if (!position || position.source !== 'line') return ''
  return position.lines.map((entry) => {
    const l = lines.find((d) => d.name === entry.name)
    if (!l) return `${entry.name}:gone`
    let h = 2166136261
    for (const p of l.projections) { h ^= p.cellIndex; h = Math.imul(h, 16777619) }
    return `${l.name}:${l.closed}:${JSON.stringify(l.smoothedPoints ?? l.points)}:${l.projections.length}:${h >>> 0}`
  }).join('|')
}

/** The set scoring a plot is applied with: a trend plot's set scores are
 *  the Embedding's (Display's options); a heatmap's aggregate rows and a dot
 *  plot keep the dialog's own. */
export function geneSetScoringFor(
  plotType: 'heatmap' | 'dotplot' | 'trend', dialog: GeneSetScoring, display: Parameters<typeof scoringFromDisplay>[0],
): GeneSetScoring {
  return plotType === 'trend' ? scoringFromDisplay(display) : dialog
}

/** Why "Find matching genes" cannot run now, or null. While the plot
 *  reloads, its points are the old axis's and the config is the new one's,
 *  so the template would be read in the wrong units or labels. */
export function templateRunProblem(state: { flat: boolean; updating: boolean }): string | null {
  if (state.updating) return 'The plot is updating; the match runs on its points once it has drawn'
  if (state.flat) return 'A flat template matches nothing: give it a rise, a fall or a peak.'
  return null
}

export function defaultTrendPosition(
  lines: string[], numericColumns: string[], labelColumns: string[], embeddings: string[],
): TrendPosition | null {
  if (lines.length) return { source: 'line', lines: [{ name: lines[0] }], measure: 'position' }
  if (numericColumns.length) return { source: 'obs', column: numericColumns.find((c) => PSEUDOTIME.test(c)) ?? numericColumns[0] }
  if (labelColumns.length) return { source: 'groups', column: labelColumns[0], groups: null }
  if (embeddings.length) return { source: 'embedding', embedding: embeddings[0], dim: 0 }
  return null
}

/** Why this axis cannot be drawn yet, or null. */
export function trendPositionProblem(position: TrendPosition | null, lineNames: string[]): string | null {
  if (!position) return 'Draw a line, or load a dataset with a numeric or label column, to have an axis'
  if (position.source === 'line') {
    if (!position.lines.length) return 'Pick at least one drawn line'
    const gone = position.lines.filter((l) => !lineNames.includes(l.name)).map((l) => l.name)
    return gone.length ? `No drawn line named ${gone.join(', ')}` : null
  }
  if (position.source === 'embedding') return position.embedding ? null : 'Pick an embedding'
  if (!position.column) return 'Pick a column'
  if (position.source === 'groups' && position.groups && position.groups.length === 0) return 'Tick at least one group'
  return null
}

export interface TemplateMatchOptions {
  geneSubset: unknown
  method: 'pearson' | 'spearman'
  direction: 'similar' | 'opposite' | 'both'
  maxQ: number | null
  topN: number
  minCellsExpressing: number
}

/** The body of `POST /api/trends/template_match`: the plot's axis, cells and
 *  points (its split is not used: the match pools every plotted cell), the
 *  editor's 0..1 shape stretched over this axis, and the options. */
export function templateMatchRequest(
  config: HeatmapConfig, cells: number[] | null, lineCells: (name: string) => number[] | undefined,
  transform: 'log1p' | null, data: Pick<TrendData, 'x'>, shape: { x: number[]; y: number[] }, opts: TemplateMatchOptions,
) {
  const t = trendOptionsOf(config)
  if (!t) throw new Error('This configuration has no trend options')
  const p = t.params
  return {
    position: positionWire(t.position, lineCells),
    template: templateForAxis(data, shape),
    gene_subset: opts.geneSubset ?? null,
    transform,
    cell_indices: cells,
    binning: p.binning, n_points: p.n_points, window_fraction: p.window_fraction, n_bins: p.n_bins,
    bin_spacing: p.bin_spacing, min_cells: p.min_cells,
    method: opts.method, direction: opts.direction, max_q: opts.maxQ, top_n: opts.topN,
    min_cells_expressing: opts.minCellsExpressing,
  }
}

/** The template at each plotted point (the dashed overlay). */
export function templateAtPoints(data: Pick<TrendData, 'x'>, shape: { x: number[]; y: number[] }): number[] {
  const t = templateForAxis(data, shape)
  if ('labels' in t) return t.y
  return data.x.points.map((p) => interpolate(t.x, t.y, p.x ?? 0))
}

const minmax01 = (ys: number[]) => {
  let lo = Infinity, hi = -Infinity
  for (const v of ys) { if (v < lo) lo = v; if (v > hi) hi = v }
  return ys.map((v) => (hi > lo ? Math.round(((v - lo) / (hi - lo)) * 1000) / 1000 : 0.5))
}

/** A plotted line as the editor's shape: read at `n` evenly spaced control
 *  points over a continuous axis (one per label on a groups axis), scaled
 *  0..1 so it sits in the editor. */
export function shapeFromLine(data: Pick<TrendData, 'x'>, line: Pick<TrendLine, 'values'>, n: number): { x: number[]; y: number[] } {
  const t = templateFromLine(data, line)
  if ('labels' in t) {
    const k = t.labels.length
    return { x: t.labels.map((_, i) => (k > 1 ? i / (k - 1) : 0)), y: minmax01(t.y) }
  }
  const xs = data.x.points.map((p) => p.x).filter((v): v is number => v != null)
  let lo = Infinity, hi = -Infinity
  for (const v of xs) { if (v < lo) lo = v; if (v > hi) hi = v }
  const count = Math.max(2, n)
  const x = Array.from({ length: count }, (_, i) => i / (count - 1))
  if (!t.x.length) return { x, y: x.map(() => 0.5) }
  return { x, y: minmax01(x.map((v) => interpolate(t.x, t.y, lo + v * (hi - lo)))) }
}

const csvCell = (v: unknown) => {
  if (v == null) return ''
  const s = String(v)
  return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s
}

/** The ranking as CSV: one row per gene listed. */
export function templateMatchCsv(result: Pick<TemplateMatchResult, 'genes' | 'x_label' | 'x_kind' | 'method' | 'direction'>): string {
  // The axis label is in the file name; a header named after it would carry
  // spaces and commas (`position along L1, L2`) into every reader's code.
  const head = ['gene', 'r', 'z', 'p', 'q', 'mean', 'pct_expressing', result.x_kind === 'groups' ? 'peak_group' : 'peak_x']
  const rows = result.genes.map((g) => [g.gene, g.r, g.z, g.p, g.q, g.mean, g.pct, result.x_kind === 'groups' ? g.peak_label : g.peak_x])
  return [head, ...rows].map((r) => r.map(csvCell).join(',')).join('\n') + '\n'
}

/** Where a template came from: a preset at a center, a plotted line it was
 *  seeded from, or points dragged by hand after either. */
export type TemplateOrigin =
  | { kind: 'preset'; preset: TemplatePresetKind; center: number }
  | { kind: 'line'; label: string }
  | { kind: 'drawn' }

/** The name a saved gene set gets: the match direction and the template's
 *  origin. No gene count: every set list shows one beside the name. */
export function templateSetName(direction: TemplateMatchResult['direction'], origin: TemplateOrigin): string {
  const verb = direction === 'opposite' ? 'mirror' : direction === 'both' ? 'follow or mirror' : 'follow'
  const presetLabel = (k: TemplatePresetKind) => TEMPLATE_PRESETS.find((p) => p.value === k)?.label ?? k
  const what = origin.kind === 'preset' ? `${presetLabel(origin.preset)} at ${Math.round(origin.center * 100)}%`
    : origin.kind === 'line' ? origin.label : 'drawn template'
  return `${verb} ${what}`
}

/** The Expression tab's config for *Plot expression along this line*: this
 *  line on x, the current rows and options kept. With no rows yet, the
 *  modules of this line's gene association run (if one is held) become the
 *  rows, drawn as scores (their members together would be unreadable). */
export function trendConfigForLine(
  current: HeatmapConfig | null, lineName: string, measure: 'position' | 'distance',
  association: { line_name: string; modules: { module_id: number; pattern: string; n_genes: number; genes: { gene: string }[] }[] } | null,
): HeatmapConfig & { trend: TrendOptions; selectedGeneSets: HeatmapConfig['selectedGeneSets'] } {
  const prior = current ? trendOptionsOf(current) : null
  let sets = current?.selectedGeneSets ?? []
  const genes = prior?.genes ?? []
  let params: TrendParams = prior?.params ?? { ...TREND_DEFAULTS }
  if (!sets.length && !genes.length && association && association.line_name === lineName && association.modules.length) {
    sets = association.modules.map((m) => ({ name: `module ${m.module_id}: ${m.pattern} (${m.n_genes})`, genes: m.genes.map((g) => g.gene) }))
    params = { ...params, set_values: 'score' }
  }
  return {
    cellOrdering: 'none', obsColumn: null, lineName: null, geneOrdering: 'as_provided', aggregateGeneSets: false, nBins: 50,
    ...(current ?? {}),
    markerSource: null,
    selectedGeneSets: sets,
    plotType: 'trend',
    trend: { position: { source: 'line', lines: [{ name: lineName }], measure }, genes, params },
  }
}
