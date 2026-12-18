import { describe, it, expect } from 'vitest'
import { lineFacets, groupRuns, levelColorMaps, droppedText, fitRowLabel } from './cnvPlot'
import type { CnvPlotData } from './figures'

const CHROMS = [{ name: 'chr1', start: 0, size: 2 }, { name: 'chr2', start: 2, size: 1 }]

function data(levels: CnvPlotData['levels'], rowLevels: string[][], nCells: number[]): CnvPlotData {
  return {
    matrix: rowLevels.map((_, i) => [i, -i, 0]),
    row_labels: rowLevels.map((lv) => lv.join(' | ') || 'all cells'),
    row_groups: rowLevels.map((lv) => (lv.length ? lv.join(' | ') : null)),
    row_levels: rowLevels,
    row_n_cells: nCells,
    groups: [],
    dropped_groups: [],
    min_cells: 10,
    levels,
    column_groups: CHROMS,
    n_cells: nCells.reduce((a, b) => a + b, 0),
    vmax: 1,
    colormap: 'rdbu',
    cnv_key: 'cnv',
    clone_column: null,
    label_columns: [],
    plot_type: 'lines',
    genome_axis: 'x',
  }
}

describe('levelColorMaps', () => {
  it('takes the column colors and fills the rest from a palette in label order', () => {
    const maps = levelColorMaps(data([{ column: 'leiden', labels: ['0', '1', '2'], colors: { '1': '#abcdef' } }], [['0'], ['1'], ['2']], [1, 1, 1]))
    expect(maps[0].get('1')).toBe('#abcdef')
    expect(maps[0].get('0')).toMatch(/^#[0-9a-f]{6}$/i)
    expect(maps[0].get('0')).not.toBe(maps[0].get('2'))
  })
})

describe('lineFacets', () => {
  it('draws one line for all cells without a grouping', () => {
    const f = lineFacets(data([], [[]], [40]))
    expect(f).toHaveLength(1)
    expect(f[0].title).toBeNull()
    expect(f[0].lines.map((l) => l.label)).toEqual(['all cells'])
    expect(f[0].nCells).toBe(40)
  })
  it('draws one panel with a line per group for one level', () => {
    const f = lineFacets(data([{ column: 'leiden', labels: ['0', '1'], colors: null }], [['0'], ['1']], [10, 20]))
    expect(f).toHaveLength(1)
    expect(f[0].lines.map((l) => [l.label, l.nCells])).toEqual([['0', 10], ['1', 20]])
  })
  it('draws a panel per outer group with a line per clone, clone colors shared across panels', () => {
    const levels: CnvPlotData['levels'] = [
      { column: 'sample', labels: ['s1', 's2'], colors: null },
      { column: 'cnv_clone', labels: ['clone_1', 'clone_2'], colors: { clone_1: '#111111', clone_2: '#222222' } },
    ]
    const f = lineFacets(data(levels, [['s1', 'clone_1'], ['s1', 'clone_2'], ['s2', 'clone_2']], [5, 6, 7]))
    expect(f.map((x) => [x.title, x.nCells])).toEqual([['s1', 11], ['s2', 7]])
    expect(f[1].lines.map((l) => [l.label, l.color])).toEqual([['clone_2', '#222222']])
    expect(f[0].lines[1].values).toEqual([1, -1, 0])
  })
})

describe('groupRuns', () => {
  it('finds contiguous runs per level, an inner run breaking where the outer one does', () => {
    const rows = [['a', 'x'], ['a', 'x'], ['a', 'y'], ['b', 'y'], ['b', 'y']]
    expect(groupRuns(rows, 0)).toEqual([{ label: 'a', start: 0, end: 3 }, { label: 'b', start: 3, end: 5 }])
    expect(groupRuns(rows, 1)).toEqual([
      { label: 'x', start: 0, end: 2 }, { label: 'y', start: 2, end: 3 }, { label: 'y', start: 3, end: 5 },
    ])
  })
})

describe('droppedText', () => {
  it('names the groups left under the floor, with their cells', () => {
    const d = data([], [[]], [40])
    expect(droppedText(d)).toBe('')
    d.dropped_groups = [
      { name: 'Ecto | clone_4', levels: ['Ecto', 'clone_4'], n_cells: 1 },
      { name: 'Gut | clone_2', levels: ['Gut', 'clone_2'], n_cells: 3 },
    ]
    expect(droppedText(d)).toBe('Left out, under 10 cells: Ecto | clone_4 (1), Gut | clone_2 (3).')
  })
  it('counts the rest when the list is long', () => {
    const d = data([], [[]], [40])
    d.dropped_groups = Array.from({ length: 9 }, (_, i) => ({ name: `g${i}`, levels: [`g${i}`], n_cells: 1 }))
    expect(droppedText(d)).toBe('Left out, under 10 cells: g0 (1), g1 (1), g2 (1), g3 (1), g4 (1), g5 (1) and 3 more (3 cells).')
  })
})

describe('fitRowLabel', () => {
  it('leaves a label that fits alone', () => {
    expect(fitRowLabel(['PGC', 'clone_2'], '', 20)).toBe('PGC | clone_2')
  })
  it('shortens the outer label first, so the clone stays readable', () => {
    const out = fitRowLabel(['Meso.Nascent', 'clone_1'], ' (12)', 20)
    expect(out.length).toBeLessThanOrEqual(20)
    expect(out.endsWith(' | clone_1 (12)')).toBe(true)
    expect(out.startsWith('Mes')).toBe(true)
  })
  it('cuts the end when even the inner label does not fit', () => {
    const out = fitRowLabel(['a_long_group', 'a_very_long_inner_name'], '', 12)
    expect(out.length).toBeLessThanOrEqual(12)
  })
  it('cuts the end of a single label', () => {
    expect(fitRowLabel(['Meso.Nascent_extra_long'], ' (3)', 14)).toBe('Meso.Nascent_…')
  })
})
