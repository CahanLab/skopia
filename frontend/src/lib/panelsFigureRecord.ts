/** A Panels figure as a saved Figures-tab record (`embedding_panels`) and back.
 *
 *  The record is a spec, not pixels or values: the cells (null = every cell
 *  with coordinates), the embedding and its two columns, each panel's colour
 *  spec, the overlay layers as genes-and-cutoffs or cell indices, and the
 *  Display scoring settings the panels were computed with. Opening it
 *  recomputes the colours from those. `figureSignature` is what "unsaved
 *  changes" compares, so it covers exactly what a save would write. */
import type { DisplayPreferences, Figure, FigurePanel, HighlightLayer, HighlightThresholdMode } from '../store'
import { cellsForFigure } from './figurePanels'

/** Every Display setting a panel's request reads (figurePanels.panelRequest). */
export interface ScoringSnapshot {
  expressionTransform: DisplayPreferences['expressionTransform']
  clipPercentile: number
  geneSetScoringMethod: DisplayPreferences['geneSetScoringMethod']
  geneSetPerGeneNorm: DisplayPreferences['geneSetPerGeneNorm']
  geneSetPerGeneClip: number
  geneSetAggregation: DisplayPreferences['geneSetAggregation']
  layer: string
}

export type OverlaySpec =
  | { kind: 'geneset'; label: string; genes: string[]; color: string; intensity: number; size: number; thresholdMode: HighlightThresholdMode; lo: number; hi: number; scoring?: ScoringSnapshot }
  | { kind: 'cellset'; label: string; color: string; intensity: number; size: number; cell_indices: number[] }

export type PanelSpec = Omit<FigurePanel, 'id'>

export interface PanelsParams {
  rows: number
  cols: number
  background: string
  point_size: number
  point_opacity: number
  show_grid: boolean
  grid_color: string
  grid_line_width: number
  grid_divisions: number
  panels: PanelSpec[]
  overlay: OverlaySpec[]
  scoring: ScoringSnapshot
}

export interface PanelsInputs {
  embedding: string
  dim_x: number
  dim_y: number
  cell_indices: number[] | null
}

/** The stored record as `GET /api/figures/{id}` returns it. */
export interface PanelsRecord {
  id: string
  kind: 'embedding_panels'
  title: string
  inputs: PanelsInputs & { cell_subset: string | null; n_cells: number }
  params: PanelsParams
}

export function scoringSnapshot(prefs: DisplayPreferences, layer: string): ScoringSnapshot {
  return {
    expressionTransform: prefs.expressionTransform,
    clipPercentile: prefs.clipPercentile,
    geneSetScoringMethod: prefs.geneSetScoringMethod,
    geneSetPerGeneNorm: prefs.geneSetPerGeneNorm,
    geneSetPerGeneClip: prefs.geneSetPerGeneClip,
    geneSetAggregation: prefs.geneSetAggregation,
    layer,
  }
}

/** The settings a figure's panels and overlay score with: its own saved ones
 *  when it carries them (an opened figure), else the dataset's Display. */
export function effectiveScoring(fig: Pick<Figure, 'scoring'>, prefs: DisplayPreferences, layer: string): { prefs: DisplayPreferences; layer: string } {
  if (!fig.scoring) return { prefs, layer }
  const { layer: own, ...rest } = fig.scoring
  return { prefs: { ...prefs, ...rest }, layer: own }
}

function overlaySpec(l: HighlightLayer, scoring: ScoringSnapshot): OverlaySpec {
  const base = { label: l.source.label, color: l.color, intensity: l.intensity, size: l.size ?? 1 }
  if (l.source.kind === 'geneset') {
    // Cutoffs only mean something on the scale the values were scored on.
    const s = l.source
    return { kind: 'geneset', ...base, genes: [...s.genes], thresholdMode: s.thresholdMode, lo: s.lo, hi: s.hi, scoring: s.scoring ?? scoring }
  }
  const cells: number[] = []
  const mask = l.source.mask
  for (let i = 0; i < mask.length; i++) if (mask[i]) cells.push(i)
  return { kind: 'cellset', ...base, cell_indices: cells }
}

export function figureToRecord(fig: Figure, live: ScoringSnapshot): { title: string; inputs: PanelsInputs; params: PanelsParams } {
  const scoring = fig.scoring ?? live
  return {
    title: fig.title.trim() || `Panels: ${fig.embeddingName}`,
    inputs: {
      embedding: fig.embeddingName,
      dim_x: fig.dimX ?? 0,
      dim_y: fig.dimY ?? 1,
      cell_indices: fig.allCells ? null : [...fig.cellIndices],
    },
    params: {
      rows: fig.rows,
      cols: fig.cols,
      background: fig.background,
      point_size: fig.pointSize,
      point_opacity: fig.pointOpacity,
      show_grid: fig.showGrid,
      grid_color: fig.gridColor,
      grid_line_width: fig.gridLineWidth,
      grid_divisions: fig.gridDivisions,
      panels: fig.panels.map(({ id: _id, ...spec }) => spec),
      overlay: fig.overlayLayers.map((l) => overlaySpec(l, scoring)),
      scoring,
    },
  }
}

/** FNV-1a over an index list: a cheap stand-in for a long list in the
 *  signature, which is recomputed on every figure edit. */
function hashIndices(a: readonly number[]): string {
  let h = 0x811c9dc5
  for (let i = 0; i < a.length; i++) {
    h ^= a[i] & 0xffff
    h = Math.imul(h, 0x01000193)
    h ^= a[i] >>> 16
    h = Math.imul(h, 0x01000193)
  }
  return `${a.length}:${(h >>> 0).toString(36)}`
}

/** What a save would write, as a string: equal signatures mean nothing to save. */
export function figureSignature(fig: Figure, live: ScoringSnapshot): string {
  const rec = figureToRecord(fig, live)
  const cells = rec.inputs.cell_indices
  const overlay = rec.params.overlay.map((o) => (o.kind === 'cellset' ? { ...o, cell_indices: hashIndices(o.cell_indices) } : o))
  return JSON.stringify({
    ...rec,
    inputs: { ...rec.inputs, cell_indices: cells ? hashIndices(cells) : null },
    params: { ...rec.params, overlay },
  })
}

/** The overlay specs of a stored record's params. */
export function overlaySpecs(params: Pick<PanelsParams, 'overlay'>): OverlaySpec[] {
  return params.overlay ?? []
}

let openedSeq = 0

export interface BuildContext {
  /** Every cell's coordinates on the record's embedding and dims (null where it has none). */
  coordinates: readonly ([number, number] | null | undefined)[]
  nCells: number
  slot: string
  datasetKey: string | null
  /** A fresh panel with its id; the saved spec is laid over it. */
  basePanel: (i: number) => FigurePanel
  /** The record's gene-set layers rescored, in their order among the gene-set
   *  specs; null drops a layer that could not be scored. */
  geneLayers: (HighlightLayer | null)[]
}

/** The Panels figure a stored record describes, ready to be the active one. */
export function buildFigureFromRecord(record: PanelsRecord, ctx: BuildContext): Figure {
  const p = record.params
  const { indices, coordinates } = cellsForFigure(ctx.coordinates, record.inputs.cell_indices)
  const panels = p.panels.map((spec, i) => ({ ...ctx.basePanel(i), ...spec, id: ctx.basePanel(i).id }))
  const overlay: HighlightLayer[] = []
  let g = 0
  for (const spec of overlaySpecs(p)) {
    if (spec.kind === 'geneset') {
      const layer = ctx.geneLayers[g++]
      if (layer) overlay.push(layer)
      continue
    }
    const mask = new Uint8Array(ctx.nCells)
    for (const i of spec.cell_indices) if (i >= 0 && i < ctx.nCells) mask[i] = 1
    openedSeq += 1
    overlay.push({ id: `hl_open_${openedSeq}`, color: spec.color, intensity: spec.intensity, size: spec.size,
      source: { kind: 'cellset', label: spec.label, mask } })
  }
  const fig: Figure = {
    cellIndices: indices,
    coordinates,
    embeddingName: record.inputs.embedding,
    dimX: record.inputs.dim_x,
    dimY: record.inputs.dim_y,
    slot: ctx.slot,
    datasetKey: ctx.datasetKey,
    overlayLayers: overlay,
    activePanelId: null,
    panels,
    rows: p.rows,
    cols: p.cols,
    // An untitled figure is saved under the default title (the Figures list
    // needs a name); it comes back untitled rather than with that drawn on it.
    title: record.title === `Panels: ${record.inputs.embedding}` ? '' : record.title,
    background: p.background,
    pointSize: p.point_size,
    pointOpacity: p.point_opacity,
    showGrid: p.show_grid,
    gridColor: p.grid_color,
    gridLineWidth: p.grid_line_width,
    gridDivisions: p.grid_divisions,
    sharedZoom: null,
    sharedTargetX: null,
    sharedTargetY: null,
    savedId: record.id,
    savedSignature: null,
    allCells: record.inputs.cell_indices === null,
    scoring: p.scoring ?? null,
  }
  fig.savedSignature = figureSignature(fig, p.scoring)
  return fig
}

/** Whether closing this figure would lose work: for a saved one, anything a
 *  save would write differently; for one never saved, any colouring, title
 *  or overlay (a fresh blank figure has nothing to lose). */
export function figureHasUnsavedChanges(fig: Figure, prefs: DisplayPreferences, layer: string): boolean {
  if (fig.savedId === null) {
    return fig.title.trim() !== '' || fig.overlayLayers.length > 0 ||
      fig.panels.some((p) => p.colorMode !== 'none' || p.titleEdited)
  }
  return figureSignature(fig, scoringSnapshot(prefs, layer)) !== fig.savedSignature
}
