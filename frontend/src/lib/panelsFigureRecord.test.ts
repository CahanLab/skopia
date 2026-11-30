import { describe, it, expect } from 'vitest'
import type { DisplayPreferences, Figure, FigurePanel, HighlightLayer } from '../store'
import {
  buildFigureFromRecord, effectiveScoring, figureHasUnsavedChanges, figureSignature, figureToRecord, overlaySpecs, scoringSnapshot,
  type PanelsRecord, type ScoringSnapshot,
} from './panelsFigureRecord'

// A saved Panels figure is a spec (lib/panelsFigureRecord); these pin what
// goes into it, what comes back out, and what counts as an unsaved change.

const LIVE: ScoringSnapshot = {
  expressionTransform: 'log1p', clipPercentile: 1, geneSetScoringMethod: 'mean', geneSetPerGeneNorm: 'zscore_mad',
  geneSetPerGeneClip: 1, geneSetAggregation: 'mean', layer: 'X',
}

function panel(i: number, over: Partial<FigurePanel> = {}): FigurePanel {
  return {
    id: `p${i}`, title: '', titleEdited: false, colorMode: 'none', selectedGenes: [], selectedGeneSetName: null,
    genesDown: [], selectedColorColumn: null, scoreSource: null, bivariateSet1: null, bivariateSet2: null,
    bivariateGene1: null, bivariateGene2: null, bivariateGenes1: null, bivariateGenes2: null, bivariateLabel1: null,
    bivariateLabel2: null, colorScale: 'viridis', bivariateColormap: 'blue-red', background: '#16213e',
    showBorder: true, showHighlightOverlay: true, showLabels: true, labelFontSize: 13, ...over,
  } as FigurePanel
}

function figure(over: Partial<Figure> = {}): Figure {
  return {
    cellIndices: [0, 1, 2, 3], coordinates: [[0, 0], [1, 1], [2, 2], [3, 3]], embeddingName: 'X_umap', dimX: 0, dimY: 1,
    slot: 'primary', datasetKey: 'a.h5ad|4', overlayLayers: [], activePanelId: null,
    panels: [panel(0, { colorMode: 'metadata', selectedColorColumn: 'grp', title: 'grp' }), panel(1)],
    rows: 1, cols: 2, title: '', background: '#16213e', pointSize: 2, pointOpacity: 0.8, showGrid: false,
    gridColor: '#888888', gridLineWidth: 0.5, gridDivisions: 8, sharedZoom: null, sharedTargetX: null, sharedTargetY: null,
    savedId: null, savedSignature: null, allCells: true, scoring: null, ...over,
  } as Figure
}

const geneLayer: HighlightLayer = {
  id: 'hl1', color: '#ff0000', intensity: 0.8, size: 1.5,
  source: { kind: 'geneset', label: 'heart', genes: ['Myl7'], values: [0, 1, 2, 3], min: 0, max: 3, thresholdMode: 'above', lo: 1, hi: 3 },
}
const cellLayer: HighlightLayer = {
  id: 'hl2', color: '#00ff00', intensity: 1,
  source: { kind: 'cellset', label: 'sel', mask: new Uint8Array([0, 1, 0, 1]) },
}

describe('figureToRecord', () => {
  it('saves every cell as null, a crop as its indices, and panels without their ids', () => {
    const rec = figureToRecord(figure(), LIVE)
    expect(rec.title).toBe('Panels: X_umap')
    expect(rec.inputs).toEqual({ embedding: 'X_umap', dim_x: 0, dim_y: 1, cell_indices: null })
    expect(figureToRecord(figure({ allCells: false, cellIndices: [3, 1] }), LIVE).inputs.cell_indices).toEqual([3, 1])
    const p = rec.params
    expect(p).toMatchObject({ rows: 1, cols: 2, background: '#16213e', point_size: 2, point_opacity: 0.8, show_grid: false })
    expect(p.panels).toHaveLength(2)
    expect(p.panels[0]).toMatchObject({ colorMode: 'metadata', selectedColorColumn: 'grp', title: 'grp' })
    expect('id' in p.panels[0]).toBe(false)
  })

  it('saves the live Display scoring for a figure that follows Display, and its own otherwise', () => {
    expect(figureToRecord(figure(), LIVE).params.scoring).toEqual(LIVE)
    const own: ScoringSnapshot = { ...LIVE, geneSetScoringMethod: 'ucell', layer: 'counts' }
    expect(figureToRecord(figure({ scoring: own }), LIVE).params.scoring).toEqual(own)
  })

  it('saves overlay layers as specs: genes and cutoffs, or cell indices', () => {
    const p = figureToRecord(figure({ overlayLayers: [geneLayer, cellLayer] }), LIVE).params
    expect(p.overlay).toEqual([
      { kind: 'geneset', label: 'heart', genes: ['Myl7'], color: '#ff0000', intensity: 0.8, size: 1.5, thresholdMode: 'above', lo: 1, hi: 3, scoring: LIVE },
      { kind: 'cellset', label: 'sel', color: '#00ff00', intensity: 1, size: 1, cell_indices: [1, 3] },
    ])
  })

  it('saves a gene-set layer with the scoring its values came from, else the figure\'s', () => {
    const own: ScoringSnapshot = { ...LIVE, expressionTransform: 'none' }
    const tagged: HighlightLayer = { ...geneLayer, source: { ...(geneLayer.source as Extract<HighlightLayer['source'], { kind: 'geneset' }>), scoring: own } }
    const [a, b] = figureToRecord(figure({ overlayLayers: [tagged, geneLayer] }), LIVE).params.overlay
    expect(a).toMatchObject({ kind: 'geneset', scoring: own })
    expect(b).toMatchObject({ kind: 'geneset', scoring: LIVE })
  })

  it('uses the figure title when there is one', () => {
    expect(figureToRecord(figure({ title: '  Limb  ' }), LIVE).title).toBe('Limb')
  })
})

describe('figureSignature', () => {
  it('ignores panning and the active panel, and sees a recolour, a crop or a Display change', () => {
    const f = figure()
    const sig = figureSignature(f, LIVE)
    expect(figureSignature({ ...f, sharedZoom: 3, sharedTargetX: 1, activePanelId: 'p1' }, LIVE)).toBe(sig)
    expect(figureSignature({ ...f, panels: [f.panels[0], panel(1, { colorMode: 'expression', selectedGenes: ['G1'] })] }, LIVE)).not.toBe(sig)
    expect(figureSignature({ ...f, allCells: false, cellIndices: [0, 1] }, LIVE)).not.toBe(sig)
    expect(figureSignature(f, { ...LIVE, expressionTransform: 'none' })).not.toBe(sig)
    // a figure with its own scoring does not follow Display
    const own = figure({ scoring: LIVE })
    expect(figureSignature(own, { ...LIVE, expressionTransform: 'none' })).toBe(figureSignature(own, LIVE))
  })

  it('sees a change of a single cell in a long crop', () => {
    const cells = Array.from({ length: 50000 }, (_, i) => i)
    const a = figure({ allCells: false, cellIndices: cells })
    const moved = [...cells]; moved[25000] = 50001
    expect(figureSignature({ ...a, cellIndices: moved }, LIVE)).not.toBe(figureSignature(a, LIVE))
  })
})

describe('effectiveScoring', () => {
  const prefs = { expressionTransform: 'none', clipPercentile: 0, geneSetScoringMethod: 'mean', geneSetPerGeneNorm: 'none',
    geneSetPerGeneClip: 0, geneSetAggregation: 'sum', pointSize: 3 } as unknown as DisplayPreferences
  it('is the live settings unless the figure carries its own', () => {
    expect(effectiveScoring(figure(), prefs, 'X')).toEqual({ prefs, layer: 'X' })
    const own = effectiveScoring(figure({ scoring: { ...LIVE, layer: 'counts' } }), prefs, 'X')
    expect(own.layer).toBe('counts')
    expect(own.prefs).toMatchObject({ expressionTransform: 'log1p', geneSetAggregation: 'mean', pointSize: 3 })
  })
  it('snapshots exactly the settings a panel request reads', () => {
    expect(Object.keys(scoringSnapshot(prefs, 'X')).sort()).toEqual(Object.keys(LIVE).sort())
  })
})

describe('buildFigureFromRecord', () => {
  const record = (inputs: Partial<PanelsRecord['inputs']> = {}): PanelsRecord => ({
    id: 'fig_4', kind: 'embedding_panels', title: 'Limb',
    inputs: { embedding: 'X_umap', dim_x: 0, dim_y: 1, cell_indices: null, cell_subset: null, n_cells: 4, ...inputs },
    params: { ...figureToRecord(figure({ overlayLayers: [cellLayer] }), LIVE).params },
  })
  const coords: ([number, number] | null)[] = [[0, 0], null, [2, 2], [3, 3]]
  const ctx = { coordinates: coords, nCells: 4, slot: 'primary', datasetKey: 'a.h5ad|4', basePanel: (i: number) => panel(i, { id: `new${i}` }), geneLayers: [] }

  it('rebuilds the figure: cells with coordinates, panels with fresh ids, its scoring, saved and clean', () => {
    const f = buildFigureFromRecord(record(), ctx)
    expect(f.cellIndices).toEqual([0, 2, 3])
    expect(f.coordinates).toEqual([[0, 0], [2, 2], [3, 3]])
    expect(f.allCells).toBe(true)
    expect(f.panels.map((p) => p.id)).toEqual(['new0', 'new1'])
    expect(f.panels[0]).toMatchObject({ colorMode: 'metadata', selectedColorColumn: 'grp', title: 'grp' })
    expect(f).toMatchObject({ title: 'Limb', rows: 1, cols: 2, pointSize: 2, savedId: 'fig_4', scoring: LIVE, embeddingName: 'X_umap' })
    expect(f.overlayLayers).toHaveLength(1)
    expect(Array.from((f.overlayLayers[0].source as { mask: Uint8Array }).mask)).toEqual([0, 1, 0, 1])
    expect(f.savedSignature).toBe(figureSignature(f, LIVE))
  })

  it('reopens an untitled figure untitled', () => {
    const f = buildFigureFromRecord({ ...record(), title: 'Panels: X_umap' }, ctx)
    expect(f.title).toBe('')
    expect(figureHasUnsavedChanges(f, {} as DisplayPreferences, 'X')).toBe(false)
  })

  it('keeps a crop as its indices', () => {
    const f = buildFigureFromRecord(record({ cell_indices: [3, 0] }), ctx)
    expect(f.cellIndices).toEqual([3, 0])
    expect(f.allCells).toBe(false)
  })

  it('puts rescored gene-set layers back in their place among the overlay', () => {
    const rec = record()
    rec.params.overlay = overlaySpecs(figureToRecord(figure({ overlayLayers: [geneLayer, cellLayer] }), LIVE).params)
    const f = buildFigureFromRecord(rec, { ...ctx, geneLayers: [{ ...geneLayer, id: 'fresh' }] })
    expect(f.overlayLayers.map((l) => l.source.kind)).toEqual(['geneset', 'cellset'])
    expect(f.overlayLayers[0].id).toBe('fresh')
  })
})

describe('figureHasUnsavedChanges', () => {
  const prefs = { expressionTransform: 'log1p', clipPercentile: 1, geneSetScoringMethod: 'mean', geneSetPerGeneNorm: 'zscore_mad',
    geneSetPerGeneClip: 1, geneSetAggregation: 'mean' } as unknown as DisplayPreferences
  it('a never-saved figure has something to lose only once it is coloured, titled or overlaid', () => {
    const blank = figure({ panels: [panel(0), panel(1)] })
    expect(figureHasUnsavedChanges(blank, prefs, 'X')).toBe(false)
    expect(figureHasUnsavedChanges(figure(), prefs, 'X')).toBe(true)
    expect(figureHasUnsavedChanges({ ...blank, title: 'Limb' }, prefs, 'X')).toBe(true)
  })
  it('a saved figure has unsaved changes exactly when its signature moved', () => {
    const f = figure()
    const saved = { ...f, savedId: 'fig_1', savedSignature: figureSignature(f, LIVE) }
    expect(figureHasUnsavedChanges(saved, prefs, 'X')).toBe(false)
    expect(figureHasUnsavedChanges({ ...saved, sharedZoom: 4 }, prefs, 'X')).toBe(false)
    expect(figureHasUnsavedChanges({ ...saved, pointSize: 5 }, prefs, 'X')).toBe(true)
  })
})
