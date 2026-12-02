import { describe, expect, it } from 'vitest'
import { innerGroupLabel, nestedGroupSpans, toggleThenBy } from './heatmapGroups'
import { defaultTitle, dotplotFigureFromConfig, heatmapFigureFromConfig, inputsSummary, thenByFor } from './figures'

const base = {
  selectedGeneSets: [{ name: 'A', genes: ['g1'] }], cellOrdering: 'category', obsColumn: 'cluster',
  lineName: null, geneOrdering: 'as_provided', aggregateGeneSets: false, nBins: 0,
}

describe('nestedGroupSpans', () => {
  const groups = [
    { levels: ['stem', 's1'], start: 0, size: 40 },
    { levels: ['stem', 's2'], start: 40, size: 10 },
    { levels: ['diff', 's1'], start: 50, size: 25 },
  ]
  it('gives one tier per outer level, runs of groups sharing the label', () => {
    expect(nestedGroupSpans(groups)).toEqual([[
      { label: 'stem', start: 0, size: 50, first: 0, count: 2 },
      { label: 'diff', start: 50, size: 25, first: 2, count: 1 },
    ]])
  })
  it('keeps a repeated inner label under different outer labels apart', () => {
    const three = [
      { levels: ['a', 'x', 'p'], start: 0, size: 1 },
      { levels: ['a', 'x', 'q'], start: 1, size: 1 },
      { levels: ['b', 'x', 'p'], start: 2, size: 1 },
    ]
    const tiers = nestedGroupSpans(three)
    expect(tiers).toHaveLength(2)
    expect(tiers[1].map((s) => [s.label, s.start, s.size])).toEqual([['x', 0, 2], ['x', 2, 1]])
  })
  it('is empty for groups that are not nested', () => {
    expect(nestedGroupSpans([{ start: 0, size: 3 }])).toEqual([])
    expect(nestedGroupSpans([{ levels: ['a'], start: 0, size: 3 }])).toEqual([])
    expect(nestedGroupSpans([])).toEqual([])
  })
  it('labels a nested group by its innermost label', () => {
    expect(innerGroupLabel({ name: 'stem | s1', levels: ['stem', 's1'] })).toBe('s1')
    expect(innerGroupLabel({ name: 'stem' })).toBe('stem')
  })
})

describe('thenByFor', () => {
  it('sends the nested columns only while the plot groups by a column', () => {
    expect(thenByFor({ ...base, thenBy: ['sample'] })).toEqual(['sample'])
    expect(thenByFor({ ...base, cellOrdering: 'similarity', thenBy: ['sample'] })).toBeNull()
    expect(thenByFor({ ...base, cellOrdering: 'none', plotType: 'dotplot', thenBy: ['sample'] })).toEqual(['sample'])
    expect(thenByFor({ ...base, obsColumn: null, thenBy: ['sample'] })).toBeNull()
  })
  it('drops the grouping column itself, repeats and an empty pick', () => {
    expect(thenByFor({ ...base, thenBy: ['cluster', 'sample', 'sample'] })).toEqual(['sample'])
    expect(thenByFor({ ...base, thenBy: [] })).toBeNull()
    expect(thenByFor({ ...base })).toBeNull()
  })
  it('keeps pick order when toggled', () => {
    expect(toggleThenBy(['sample'], 'batch')).toEqual(['sample', 'batch'])
    expect(toggleThenBy(['sample', 'batch'], 'sample')).toEqual(['batch'])
  })
})

describe('figures carry then_by', () => {
  it('as an input of both kinds', () => {
    expect(heatmapFigureFromConfig({ ...base, thenBy: ['sample'] }, null).inputs.then_by).toEqual(['sample'])
    expect(heatmapFigureFromConfig({ ...base, cellOrdering: 'none', thenBy: ['sample'] }, null).inputs.then_by).toBeNull()
    expect(dotplotFigureFromConfig({ ...base, cellOrdering: 'none', thenBy: ['sample'] }, null).inputs.then_by).toEqual(['sample'])
  })
  it('in the default title and the inputs line', () => {
    const inputs = { gene_sets: [{ name: 'A', genes: ['g1'] }], obs_column: 'cluster', then_by: ['sample'] }
    expect(defaultTitle('expression_dotplot', inputs, {})).toBe('Dot plot: A by cluster, sample')
    expect(inputsSummary(inputs)).toContain('then by: sample')
  })
})
