import { describe, it, expect } from 'vitest'
import {
  TREND_DEFAULTS, trendRequest, trendPanels, templatePreset, templateFromLine, interpolate, templateForAxis, niceTicks, finiteRuns,
  parseGenes, defaultTrendPosition, trendPositionProblem,
  templateMatchRequest, templateAtPoints, shapeFromLine, templateMatchCsv, templateSetName, trendConfigForLine,
  trendNumericColumns, trendLinesKey, geneSetScoringFor, templateRunProblem,
  type TrendData, type TrendOptions,
} from './trends'
import type { HeatmapConfig } from '../store'

const BACKEND_TREND_DEFAULTS = {
  binning: 'window', n_points: 50, window_fraction: 0.1, n_bins: 20, bin_spacing: 'width', min_cells: 10,
  split_by: null, set_values: 'both', layout: 'auto', y_scale: 'minmax', band: 'none', show_cells: false,
  background: '#16213e',
}

const trend = (over: Partial<TrendOptions> = {}): TrendOptions => ({
  position: { source: 'line', lines: [{ name: 'L1' }, { name: 'L2', reversed: true }], measure: 'position' },
  genes: ['Sox2'],
  params: { ...TREND_DEFAULTS },
  ...over,
})

const config = (t: TrendOptions): HeatmapConfig => ({
  selectedGeneSets: [{ id: 'a', name: 'S', genes: ['g1', 'g2'], genesDown: ['g3'] }],
  plotType: 'trend', trend: t,
  cellOrdering: 'none', obsColumn: null, lineName: null, geneOrdering: 'as_provided', aggregateGeneSets: false, nBins: 50,
})

describe('TREND_DEFAULTS', () => {
  it('equals the backend defaults, scoring aside (it comes from the config\'s own scoring)', () => {
    expect(TREND_DEFAULTS).toEqual(BACKEND_TREND_DEFAULTS)
  })
})

describe('trendRequest', () => {
  it('sends each line\'s own cells and the mask, sets as rows and typed genes as rows', () => {
    const body = trendRequest(config(trend()), [1, 2, 3], (name) => (name === 'L1' ? [5, 6] : undefined), 'log1p')
    expect(body.gene_sets).toEqual([{ name: 'S', genes: ['g1', 'g2'], genes_down: ['g3'] }])
    expect(body.genes).toEqual(['Sox2'])
    expect(body.position).toEqual({
      source: 'line', measure: 'position',
      lines: [{ name: 'L1', reversed: false, cell_indices: [5, 6] }, { name: 'L2', reversed: true, cell_indices: null }],
    })
    expect(body.cell_indices).toEqual([1, 2, 3])
    expect(body.transform).toBe('log1p')
    expect(body.binning).toBe('window')
    expect(body.gene_set_scoring_method).toBe('mean')       // a config without scoring scores as the Display defaults
  })
  it('passes other axes through unchanged', () => {
    const body = trendRequest(config(trend({ position: { source: 'groups', column: 'stage', groups: ['E9.5', 'E13.5'] } })), null, () => undefined, null)
    expect(body.position).toEqual({ source: 'groups', column: 'stage', groups: ['E9.5', 'E13.5'] })
    expect(body.cell_indices).toBeNull()
  })
})

const base = (over: Partial<TrendData>): TrendData => ({
  x: { kind: 'continuous', label: 'position along L1', points: [0, 0.5, 1].map((x) => ({ x, lo: x, hi: x, label: null, n_cells: 20 })) },
  rows: [], splits: [{ label: null, levels: [], n_cells: 60 }], split_by: [], dropped_splits: [], series: [],
  n_cells_point: [[20, 20, 20]], n_cells: 60, layout: 'by_split', y_scale: 'minmax', set_values: 'both', band: 'none',
  y_label: 'each line scaled to 0..1', notes: [], split_colors: null, value_range: [0, 1], label_columns: [],
  background: '#16213e', transform: null,
  ...over,
})
const s = (row: number, role: 'gene' | 'member' | 'score', gene: string | null, split = 0, values: (number | null)[] = [0, 1, null]) =>
  ({ row, role, gene, split, values, lo: null, hi: null, cells: null })

describe('trendPanels', () => {
  it('one panel, a color per row, a set\'s members thin under its score', () => {
    const panels = trendPanels(base({
      rows: [{ name: 'S', kind: 'set', genes: ['a', 'b'] }, { name: 'Sox2', kind: 'gene', genes: ['Sox2'] }],
      series: [s(0, 'member', 'a'), s(0, 'member', 'b'), s(0, 'score', null), s(1, 'gene', 'Sox2')],
    }))
    expect(panels).toHaveLength(1)
    const [a, b, score, sox] = panels[0].lines
    expect(a.color).toBe(b.color)
    expect(a.color).toBe(score.color)
    expect(sox.color).not.toBe(score.color)
    expect(a.width).toBeLessThan(score.width)
    expect(a.opacity).toBeLessThan(1)
    expect(score.label).toBe('S (score)')
    expect(a.label).toBe('a')
    expect(a.values).toEqual([0, 1, null])                  // a gap stays a gap
  })
  it('one set alone: a color per member, the score in the ink color', () => {
    const panels = trendPanels(base({
      rows: [{ name: 'S', kind: 'set', genes: ['a', 'b'] }],
      series: [s(0, 'member', 'a'), s(0, 'member', 'b'), s(0, 'score', null)],
    }), '#111111')
    const [a, b, score] = panels[0].lines
    expect(a.color).not.toBe(b.color)
    expect(score.color).toBe('#111111')
  })
  it('one panel per split under by_split', () => {
    const panels = trendPanels(base({
      rows: [{ name: 'Sox2', kind: 'gene', genes: ['Sox2'] }],
      splits: [{ label: 'E9.5', levels: ['E9.5'], n_cells: 30 }, { label: 'E13.5', levels: ['E13.5'], n_cells: 40 }],
      split_by: ['stage'], series: [s(0, 'gene', 'Sox2', 0), s(0, 'gene', 'Sox2', 1)],
    }))
    expect(panels.map((p) => [p.title, p.nCells, p.lines.length])).toEqual([['E9.5', 30, 1], ['E13.5', 40, 1]])
  })
  it('one panel per row under by_row, a color per split, the column\'s own colors first', () => {
    const panels = trendPanels(base({
      layout: 'by_row',
      rows: [{ name: 'S', kind: 'set', genes: ['a', 'b'] }, { name: 'Sox2', kind: 'gene', genes: ['Sox2'] }],
      splits: [{ label: 'E9.5', levels: ['E9.5'], n_cells: 30 }, { label: 'E13.5', levels: ['E13.5'], n_cells: 40 }],
      split_by: ['stage'], split_colors: { 'E9.5': '#ff0000' },
      series: [s(0, 'score', null, 0), s(1, 'gene', 'Sox2', 0), s(0, 'score', null, 1), s(1, 'gene', 'Sox2', 1)],
    }))
    expect(panels.map((p) => p.title)).toEqual(['S', 'Sox2'])
    expect(panels[0].nCells).toBe(60)
    const [early, late] = panels[0].lines
    expect(early.label).toBe('E9.5')
    expect(early.color).toBe('#ff0000')
    expect(late.color).not.toBe('#ff0000')
    expect(panels[1].lines[0].color).toBe('#ff0000')       // a split keeps its color in every panel
  })
  it('by_row without a split: a set\'s panel colors its members', () => {
    const panels = trendPanels(base({
      layout: 'by_row',
      rows: [{ name: 'S', kind: 'set', genes: ['a', 'b'] }, { name: 'Sox2', kind: 'gene', genes: ['Sox2'] }],
      series: [s(0, 'member', 'a'), s(0, 'member', 'b'), s(0, 'score', null), s(1, 'gene', 'Sox2')],
    }))
    expect(panels).toHaveLength(2)
    expect(panels[0].lines[0].color).not.toBe(panels[0].lines[1].color)
  })
})

describe('templatePreset', () => {
  const argmax = (y: number[]) => y.indexOf(Math.max(...y))
  const argmin = (y: number[]) => y.indexOf(Math.min(...y))
  it('peaks and troughs sit at the center', () => {
    const p = templatePreset('peak', 0.3, 11)
    expect(p.x).toHaveLength(11)
    expect(p.x[0]).toBe(0)
    expect(p.x[10]).toBe(1)
    expect(p.x[argmax(p.y)]).toBeCloseTo(0.3)
    const t = templatePreset('trough', 0.7, 11)
    expect(t.x[argmin(t.y)]).toBeCloseTo(0.7)
  })
  it('rising and late cross the middle at the center; falling and early mirror them', () => {
    for (const kind of ['rising', 'late'] as const) {
      const p = templatePreset(kind, 0.4, 101)
      expect(interpolate(p.x, p.y, 0.4)).toBeCloseTo(0.5, 1)
      expect(p.y[0]).toBeLessThan(p.y[100])
    }
    for (const kind of ['falling', 'early'] as const) {
      const p = templatePreset(kind, 0.4, 101)
      expect(interpolate(p.x, p.y, 0.4)).toBeCloseTo(0.5, 1)
      expect(p.y[0]).toBeGreaterThan(p.y[100])
    }
  })
})

describe('interpolate', () => {
  it('is linear between control points and flat past the ends', () => {
    expect(interpolate([0, 1], [0, 2], 0.25)).toBe(0.5)
    expect(interpolate([0, 1], [0, 2], -3)).toBe(0)
    expect(interpolate([0, 1], [0, 2], 9)).toBe(2)
    expect(interpolate([1, 0], [2, 0], 0.25)).toBe(0.5)     // control points in any order
  })
})

describe('templateForAxis and templateFromLine', () => {
  it('maps a 0..1 shape onto a continuous axis\'s range', () => {
    const data = base({ x: { kind: 'continuous', label: 'dpt', points: [2, 4, 6].map((x) => ({ x, lo: x, hi: x, label: null, n_cells: 20 })) } })
    expect(templateForAxis(data, { x: [0, 1], y: [0, 1] })).toEqual({ x: [2, 6], y: [0, 1] })
  })
  it('reads a 0..1 shape at evenly spaced labels on a groups axis', () => {
    const data = base({ x: { kind: 'groups', label: 'stage', points: ['a', 'b', 'c'].map((label) => ({ x: null, lo: null, hi: null, label, n_cells: 20 })) } })
    expect(templateForAxis(data, { x: [0, 1], y: [0, 1] })).toEqual({ labels: ['a', 'b', 'c'], y: [0, 0.5, 1] })
  })
  it('a plotted line becomes a template over its own points, gaps left out', () => {
    const data = base({})
    const line = trendPanels(base({ rows: [{ name: 'g', kind: 'gene', genes: ['g'] }], series: [s(0, 'gene', 'g', 0, [0.2, null, 0.9])] }))[0].lines[0]
    expect(templateFromLine(data, line)).toEqual({ x: [0, 1], y: [0.2, 0.9] })
  })
  it('on a groups axis every label gets a value: a gap is read between its neighbors', () => {
    const data = base({ x: { kind: 'groups', label: 'stage', points: ['a', 'b', 'c'].map((label) => ({ x: null, lo: null, hi: null, label, n_cells: 20 })) } })
    expect(templateFromLine(data, { values: [0.2, null, 0.8] })).toEqual({ labels: ['a', 'b', 'c'], y: [0.2, 0.5, 0.8] })
  })
})

describe('niceTicks', () => {
  it('gives round values inside the range', () => {
    expect(niceTicks(0, 1, 5)).toEqual([0, 0.2, 0.4, 0.6, 0.8, 1])
    expect(niceTicks(3, 97, 5)).toEqual([20, 40, 60, 80])
    const t = niceTicks(-0.37, 2.4, 5)
    expect(t[0]).toBeGreaterThanOrEqual(-0.37)
    expect(t[t.length - 1]).toBeLessThanOrEqual(2.4)
  })
  it('a zero-width range is one tick', () => {
    expect(niceTicks(2, 2, 5)).toEqual([2])
  })
})

describe('finiteRuns', () => {
  it('splits a line at its gaps', () => {
    expect(finiteRuns([1, 2, null, 4, null, null, 7, 8])).toEqual([[0, 1], [3], [6, 7]])
    expect(finiteRuns([null, null])).toEqual([])
  })
})

describe('legend labels', () => {
  it('a set\'s members colored by row share the set\'s entry; colored apart, each is its own', () => {
    const many = trendPanels(base({
      rows: [{ name: 'S', kind: 'set', genes: ['a', 'b'] }, { name: 'Sox2', kind: 'gene', genes: ['Sox2'] }],
      series: [s(0, 'member', 'a'), s(0, 'member', 'b'), s(0, 'score', null), s(1, 'gene', 'Sox2')],
    }))[0].lines
    expect(many.map((l) => l.legend)).toEqual(['S', 'S', 'S', 'Sox2'])
    const lone = trendPanels(base({
      rows: [{ name: 'S', kind: 'set', genes: ['a', 'b'] }],
      series: [s(0, 'member', 'a'), s(0, 'member', 'b'), s(0, 'score', null)],
    }))[0].lines
    expect(lone.map((l) => l.legend)).toEqual(['a', 'b', 'S (score)'])
  })
})

describe('the settings helpers', () => {
  it('parseGenes splits on commas, spaces and new lines, keeps the first of each name', () => {
    expect(parseGenes(' Sox2, Pax6\nSox2  Nes,')).toEqual(['Sox2', 'Pax6', 'Nes'])
    expect(parseGenes('')).toEqual([])
  })
  it('defaultTrendPosition: a drawn line first, then a numeric column, then groups, then an embedding', () => {
    expect(defaultTrendPosition(['L1'], ['dpt'], ['stage'], ['X_umap'])).toEqual({ source: 'line', lines: [{ name: 'L1' }], measure: 'position' })
    expect(defaultTrendPosition([], ['total_counts', 'dpt_pseudotime'], ['stage'], ['X_umap'])).toEqual({ source: 'obs', column: 'dpt_pseudotime' })
    expect(defaultTrendPosition([], [], ['stage'], ['X_umap'])).toEqual({ source: 'groups', column: 'stage', groups: null })
    expect(defaultTrendPosition([], [], [], ['X_umap'])).toEqual({ source: 'embedding', embedding: 'X_umap', dim: 0 })
    expect(defaultTrendPosition([], [], [], [])).toBeNull()
  })
  it('trendPositionProblem names what is missing, or null when the axis can be drawn', () => {
    expect(trendPositionProblem({ source: 'line', lines: [], measure: 'position' }, ['L1'])).toMatch(/line/)
    expect(trendPositionProblem({ source: 'line', lines: [{ name: 'gone' }], measure: 'position' }, ['L1'])).toMatch(/gone/)
    expect(trendPositionProblem({ source: 'line', lines: [{ name: 'L1' }], measure: 'position' }, ['L1'])).toBeNull()
    expect(trendPositionProblem({ source: 'groups', column: 'stage', groups: [] }, [])).toMatch(/group/)
    expect(trendPositionProblem({ source: 'obs', column: '' }, [])).toMatch(/column/)
  })
})

describe('template matching helpers', () => {
  const axis = base({ x: { kind: 'continuous', label: 'dpt', points: [2, 4, 6].map((x) => ({ x, lo: x - 1, hi: x + 1, label: null, n_cells: 20 })) } })
  it('templateMatchRequest sends the plot\'s axis and cells, the shape mapped onto the axis, and the options', () => {
    const t = trend({ params: { ...TREND_DEFAULTS, binning: 'bins', n_bins: 12, split_by: ['stage'], layout: 'by_row' } })
    const body = templateMatchRequest(config(t), [1, 2], (n) => (n === 'L1' ? [7] : undefined), 'log1p', axis,
      { x: [0, 0.5, 1], y: [0, 1, 0] },
      { geneSubset: ['g1'], method: 'spearman', direction: 'both', maxQ: null, topN: 50, minCellsExpressing: 5 })
    expect(body.template).toEqual({ x: [2, 4, 6], y: [0, 1, 0] })
    expect(body.position).toEqual({
      source: 'line', measure: 'position',
      lines: [{ name: 'L1', reversed: false, cell_indices: [7] }, { name: 'L2', reversed: true, cell_indices: null }],
    })
    expect(body).toMatchObject({
      cell_indices: [1, 2], transform: 'log1p', gene_subset: ['g1'], binning: 'bins', n_bins: 12, n_points: 50,
      window_fraction: 0.1, bin_spacing: 'width', min_cells: 10,
      method: 'spearman', direction: 'both', max_q: null, top_n: 50, min_cells_expressing: 5,
    })
    expect(body).not.toHaveProperty('split_by')                 // the match pools the splits
    expect(body).not.toHaveProperty('layout')
  })
  it('templateAtPoints is the template at each plotted point, for the overlay', () => {
    expect(templateAtPoints(axis, { x: [0, 0.5, 1], y: [0, 1, 0] })).toEqual([0, 1, 0])
    expect(templateAtPoints(axis, { x: [0, 1], y: [0, 1] })).toEqual([0, 0.5, 1])
  })
  it('shapeFromLine resamples a plotted line onto the editor\'s control points, scaled 0..1', () => {
    expect(shapeFromLine(axis, { values: [10, 30, 20] }, 5)).toEqual({ x: [0, 0.25, 0.5, 0.75, 1], y: [0, 0.5, 1, 0.75, 0.5] })
    const groups = base({ x: { kind: 'groups', label: 'stage', points: ['a', 'b', 'c'].map((label) => ({ x: null, lo: null, hi: null, label, n_cells: 20 })) } })
    expect(shapeFromLine(groups, { values: [4, null, 2] }, 7)).toEqual({ x: [0, 0.5, 1], y: [1, 0.5, 0] })
  })
  it('templateMatchCsv names the peak column by the axis kind, not by its label', () => {
    const csv = templateMatchCsv({
      x_label: 'position along L1, L2', x_kind: 'groups', method: 'pearson', direction: 'similar',
      genes: [{ gene: 'T', r: 0.9, z: 4, p: 1e-5, q: 1e-4, mean: 1, pct: 0.5, peak_x: null, peak_label: 'WT_75', profile: [] }],
    })
    expect(csv.split('\n')[0]).toBe('gene,r,z,p,q,mean,pct_expressing,peak_group')
    expect(csv.split('\n')[1].endsWith(',WT_75')).toBe(true)
  })
  it('templateSetName says where the template came from and which way genes matched', () => {
    expect(templateSetName('similar', { kind: 'preset', preset: 'peak', center: 0.2 })).toBe('follow peak at 20%')
    expect(templateSetName('opposite', { kind: 'preset', preset: 'rising', center: 0.5 })).toBe('mirror rising at 50%')
    expect(templateSetName('both', { kind: 'line', label: 'Cardiac (score)' })).toBe('follow or mirror Cardiac (score)')
    expect(templateSetName('similar', { kind: 'drawn' })).toBe('follow drawn template')
    expect(templateSetName('similar', { kind: 'preset', preset: 'late', center: 0.7 })).toBe('follow switches on at 70%')
  })
  it('templateMatchCsv writes one row per gene, a blank for what was not computed', () => {
    const csv = templateMatchCsv({
      x_label: 'dpt', x_kind: 'continuous', method: 'pearson', direction: 'similar',
      genes: [{ gene: 'Sox2', r: 0.91, z: 5.2, p: 1e-7, q: 2e-6, mean: 1.5, pct: 0.4, peak_x: 3.5, peak_label: null, profile: [] },
        { gene: 'Pax6', r: 0.8, z: null, p: null, q: null, mean: 0.2, pct: 0.1, peak_x: null, peak_label: null, profile: [] }],
    })
    const lines = csv.trim().split('\n')
    expect(lines[0]).toBe('gene,r,z,p,q,mean,pct_expressing,peak_x')
    expect(lines[1]).toBe('Sox2,0.91,5.2,1e-7,0.000002,1.5,0.4,3.5')
    expect(lines[2]).toBe('Pax6,0.8,,,,0.2,0.1,')
  })
})

describe('trendConfigForLine (Shapes → Plot expression along this line)', () => {
  const assoc = (line_name: string) => ({
    line_name, modules: [
      { module_id: 1, pattern: 'increasing', n_genes: 2, genes: [{ gene: 'a' }, { gene: 'b' }] },
      { module_id: 2, pattern: 'peak', n_genes: 1, genes: [{ gene: 'c' }] },
    ],
  })
  it('keeps the current rows and options, and puts this line on x', () => {
    const current = config(trend({ params: { ...TREND_DEFAULTS, y_scale: 'values' } }))
    const next = trendConfigForLine(current, 'L9', 'distance', null)
    expect(next.plotType).toBe('trend')
    expect(next.selectedGeneSets).toEqual(current.selectedGeneSets)
    expect(next.trend).toEqual({ position: { source: 'line', lines: [{ name: 'L9' }], measure: 'distance' }, genes: ['Sox2'], params: { ...TREND_DEFAULTS, y_scale: 'values' } })
  })
  it('a heatmap config keeps its sets; with no rows, this line\'s association modules become the rows, drawn as scores', () => {
    const fromHeatmap = trendConfigForLine({ ...config(trend()), plotType: 'heatmap', trend: undefined }, 'L1', 'position', null)
    expect(fromHeatmap.selectedGeneSets).toHaveLength(1)
    expect(fromHeatmap.trend!.genes).toEqual([])
    const fromModules = trendConfigForLine(null, 'L1', 'position', assoc('L1'))
    expect(fromModules.selectedGeneSets.map((s) => [s.name, s.genes])).toEqual([['module 1: increasing (2)', ['a', 'b']], ['module 2: peak (1)', ['c']]])
    expect(fromModules.trend!.params.set_values).toBe('score')
    const otherLine = trendConfigForLine(null, 'L1', 'position', assoc('L2'))
    expect(otherLine.selectedGeneSets).toEqual([])
  })
})

describe('trendNumericColumns', () => {
  it('leaves boolean columns off numeric x: the schema calls them numeric and the backend refuses them', () => {
    const schema = {
      obs_columns: ['subset_a', 'total_counts', 'leiden', 'dpt_pseudotime'],
      obs_dtypes: { subset_a: 'numeric', total_counts: 'numeric', leiden: 'category', dpt_pseudotime: 'numeric' },
      obs_boolean_columns: ['subset_a'],
    }
    expect(trendNumericColumns(schema)).toEqual(['total_counts', 'dpt_pseudotime'])
    expect(trendNumericColumns({ ...schema, obs_boolean_columns: undefined })).toEqual(['subset_a', 'total_counts', 'dpt_pseudotime'])
    expect(trendNumericColumns(null)).toEqual([])
  })
})

describe('trendLinesKey', () => {
  const line = (cells: number[]) => ({ name: 'L1', closed: false, points: [[0, 0], [1, 1]] as [number, number][],
    smoothedPoints: null, projections: cells.map((cellIndex) => ({ cellIndex, positionOnLine: 0, distanceToLine: 0 })) })
  const pos = { source: 'line' as const, lines: [{ name: 'L1' }], measure: 'position' as const }
  it('changes when a selection of the same size and first cell changes (review finding 10)', () => {
    expect(trendLinesKey(pos, [line([3, 5, 9])])).not.toBe(trendLinesKey(pos, [line([3, 6, 9])]))
    expect(trendLinesKey(pos, [line([3, 5, 9])])).toBe(trendLinesKey(pos, [line([3, 5, 9])]))
  })
  it('is empty off a line axis and names a line that is gone', () => {
    expect(trendLinesKey({ source: 'obs', column: 'dpt' }, [line([1])])).toBe('')
    expect(trendLinesKey(null, [line([1])])).toBe('')
    expect(trendLinesKey(pos, [])).toBe('L1:gone')
  })
})

describe('geneSetScoringFor', () => {
  const display = { geneSetScoringMethod: 'mean', geneSetPerGeneNorm: 'zscore_mad', geneSetPerGeneClip: 1, geneSetAggregation: 'mean' } as const
  const ucell = { scoringMethod: 'ucell', perGeneNorm: 'none', perGeneClip: 0, aggregation: 'mean' } as const
  it("a trend plot scores sets as Display does, whatever the heatmap's aggregates were set to (review finding 11)", () => {
    expect(geneSetScoringFor('trend', ucell, display)).toEqual({ scoringMethod: 'mean', perGeneNorm: 'zscore_mad', perGeneClip: 1, aggregation: 'mean' })
    expect(geneSetScoringFor('heatmap', ucell, display)).toEqual(ucell)
    expect(geneSetScoringFor('dotplot', ucell, display)).toEqual(ucell)
  })
})

describe('templateRunProblem', () => {
  it('blocks a run while the plot reloads: the template would be stretched over the old axis (review finding 13)', () => {
    expect(templateRunProblem({ flat: false, updating: true })).toMatch(/updating/)
    expect(templateRunProblem({ flat: true, updating: false })).toMatch(/flat/)
    expect(templateRunProblem({ flat: false, updating: false })).toBeNull()
  })
})
