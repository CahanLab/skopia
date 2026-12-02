import { describe, expect, it } from 'vitest'
import {
  expectedMetacells, gammaReason, metacellBlocker, metacellRequest, metacellSummaryLines,
  type MetacellDefaults, type MetacellForm, type MetacellSummary,
} from './metacells'

const defaults: MetacellDefaults = {
  n_cells: 9186,
  counts_source: 'counts',
  aggregation: 'sum',
  suggested: { gamma: 20, basis: 'depth', capped_by_size: false, median_counts: 8000, target_counts: 160000, range: [10, 50] },
  has_graph: true,
  default_graph: 'connectivities',
  label_columns: ['celltype', 'sample'],
}

const form: MetacellForm = {
  mode: 'similarity', gamma: null, graphKey: '', within: [], groupBy: [], purityColumns: [],
  aggregation: 'auto', keyAdded: 'metacell',
}

describe('gammaReason', () => {
  it('gives the depth, the target and the range', () => {
    expect(gammaReason(defaults)).toBe(
      'Suggested 20: median 8,000 counts per cell, aiming at 160,000 per metacell, kept within 10 to 50.')
  })
  it('says when the dataset size lowered it, and when there were no counts', () => {
    const small = { ...defaults, n_cells: 700, suggested: { ...defaults.suggested, gamma: 14, capped_by_size: true } }
    expect(gammaReason(small)).toContain('lowered so 700 cells still give about 50 metacells')
    const noCounts = { ...defaults, suggested: { ...defaults.suggested, basis: 'default' as const, median_counts: null } }
    expect(gammaReason(noCounts)).toContain('no raw counts found')
  })
})

describe('metacellBlocker', () => {
  it('waits for the defaults', () => {
    expect(metacellBlocker(form, null)).toMatch(/Reading/)
  })
  it('passes a similarity run on a dataset with a graph', () => {
    expect(metacellBlocker(form, defaults)).toBeNull()
  })
  it('needs a graph for similarity, a column for annotation', () => {
    expect(metacellBlocker(form, { ...defaults, has_graph: false })).toMatch(/Neighbors/)
    expect(metacellBlocker({ ...form, mode: 'annotation' }, { ...defaults, has_graph: false })).toMatch(/at least one column/)
    expect(metacellBlocker({ ...form, mode: 'annotation', groupBy: ['sample'] }, { ...defaults, has_graph: false })).toBeNull()
  })
  it('refuses a gamma of 1 and a dataset too small for the gamma', () => {
    expect(metacellBlocker({ ...form, gamma: 1 }, defaults)).toMatch(/above 1/)
    expect(metacellBlocker({ ...form, gamma: 50 }, { ...defaults, n_cells: 60 })).toMatch(/too few/)
  })
})

describe('metacellRequest', () => {
  it('leaves gamma out so the backend takes its suggestion', () => {
    expect(metacellRequest(form)).toEqual({ mode: 'similarity', aggregation: 'auto', key_added: 'metacell' })
  })
  it('sends the similarity options only in that mode', () => {
    const f = { ...form, gamma: 30, graphKey: 'mes_connectivities', within: ['sample'], groupBy: ['celltype'], purityColumns: ['celltype'] }
    expect(metacellRequest(f)).toEqual({
      mode: 'similarity', aggregation: 'auto', key_added: 'metacell',
      gamma: 30, graph_key: 'mes_connectivities', within: ['sample'], purity_columns: ['celltype'],
    })
    expect(metacellRequest({ ...f, mode: 'annotation' })).toEqual({
      mode: 'annotation', aggregation: 'auto', key_added: 'metacell',
      group_by: ['celltype'], purity_columns: ['celltype'],
    })
  })
  it('falls back to the default column name', () => {
    expect(metacellRequest({ ...form, keyAdded: '  ' }).key_added).toBe('metacell')
  })
})

describe('summary', () => {
  const summary: MetacellSummary = {
    mode: 'similarity', key_added: 'metacell', n_metacells: 459, n_cells: 9186, gamma: 20, gamma_source: 'suggested',
    group_by: null, within: ['sample'], aggregation: 'sum', source_matrix: 'counts',
    sizes: { n_metacells: 459, n_singletons: 2, min: 1, median: 18, mean: 20, max: 71 },
    purity: { celltype: 0.934 }, median_counts: 151234,
  }
  it('reports the reduction, sizes, profiles and purity', () => {
    const text = metacellSummaryLines(summary).join('\n')
    expect(text).toContain('9,186 → 459 metacells')
    expect(text).toContain('20 (suggested), within sample')
    expect(text).toContain('median 18, range 1 to 71, 2 of one cell')
    expect(text).toContain('sum of layer counts, median 151,234 counts per metacell')
    expect(text).toContain('celltype: 93.4%')
  })
  it('names the grouping columns for an annotation run', () => {
    const text = metacellSummaryLines({ ...summary, mode: 'annotation', gamma: null, group_by: ['celltype', 'sample'], within: null }).join('\n')
    expect(text).toContain('grouped by      celltype × sample')
  })
  it('estimates the metacell count', () => {
    expect(expectedMetacells(9186, 20)).toBe(459)
    expect(expectedMetacells(5, 20)).toBe(1)
  })
})
