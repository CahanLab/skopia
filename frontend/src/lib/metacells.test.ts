import { describe, expect, it } from 'vitest'
import {
  expectedMetacells, gammaReason, groupsRequest, metacellBlocker, metacellGroupLines, metacellRequest,
  metacellSummaryLines,
  type MetacellDefaults, type MetacellForm, type MetacellGroups, type MetacellSummary,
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
  minCells: 10, equalCells: false, cellsPerGroup: null, matchDepth: false, seed: 0,
}

const groups: MetacellGroups = {
  group_by: ['celltype', 'sample'], n_groups: 12, n_cells: 67587,
  sizes: { min: 3, median: 180, max: 4210 },
  smallest: [{ name: 'T | s3', n_cells: 3 }, { name: 'B | s1', n_cells: 8 }, { name: 'NK | s2', n_cells: 25 }],
  n_kept: 10, n_left_out: 2, left_out: [{ name: 'T | s3', n_cells: 3 }, { name: 'B | s1', n_cells: 8 }],
  cells_per_group: 25, n_cells_used: 250, depth: null, error: null,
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
      group_by: ['celltype'], purity_columns: ['celltype'], min_cells: 10,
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

describe('balanced annotation runs', () => {
  const ann = { ...form, mode: 'annotation' as const, groupBy: ['celltype', 'sample'] }
  it('sends the balance options only when they are set, and only by annotation', () => {
    // the floor always goes with an annotation run: the form's value is the one used
    expect(metacellRequest(ann)).toMatchObject({ min_cells: 10 })
    expect(metacellRequest({ ...ann, minCells: 1 })).toMatchObject({ min_cells: 1 })
    expect(metacellRequest(ann)).not.toHaveProperty('cells_per_group')
    expect(metacellRequest(ann)).not.toHaveProperty('seed')
    // a blank number means the smallest group
    expect(metacellRequest({ ...ann, equalCells: true, seed: 4 })).toMatchObject({ cells_per_group: 'min', seed: 4 })
    expect(metacellRequest({ ...ann, equalCells: true, cellsPerGroup: 50 })).toMatchObject({ cells_per_group: 50, seed: 0 })
    // the number is remembered but not sent while the box is off
    expect(metacellRequest({ ...ann, cellsPerGroup: 50 })).not.toHaveProperty('cells_per_group')
    expect(metacellRequest({ ...ann, matchDepth: true })).toMatchObject({ match_depth: true, seed: 0 })
    const sim = metacellRequest({ ...form, minCells: 10, equalCells: true, matchDepth: true })
    for (const k of ['min_cells', 'cells_per_group', 'match_depth', 'seed']) expect(sim).not.toHaveProperty(k)
  })
  it('asks for the preview with the same settings as the run', () => {
    const f = { ...ann, minCells: 10, equalCells: true, matchDepth: true, aggregation: 'sum' as const, seed: 2 }
    expect(groupsRequest(f)).toEqual({
      group_by: ['celltype', 'sample'], min_cells: 10, cells_per_group: 'min', match_depth: true,
      aggregation: 'sum', seed: 2,
    })
    expect(groupsRequest(ann)).toEqual({
      group_by: ['celltype', 'sample'], min_cells: 10, cells_per_group: null, match_depth: false,
      aggregation: 'auto', seed: 0,
    })
  })
  it('is blocked by a plan that leaves nothing, with the backend\'s reason', () => {
    expect(metacellBlocker(ann, defaults, groups)).toBeNull()
    expect(metacellBlocker(ann, defaults, { ...groups, error: 'No group has 9,000 cells (the largest has 4,210), so nothing would be left.' }))
      .toMatch(/largest has 4,210/)
    expect(metacellBlocker({ ...ann, minCells: 0 }, defaults, groups)).toMatch(/at least 1/)
    expect(metacellBlocker({ ...ann, equalCells: true, cellsPerGroup: 0 }, defaults, groups)).toMatch(/at least 1/)
  })
  it('describes the groups before the run', () => {
    expect(metacellGroupLines(groups)).toEqual([
      '12 groups of 3 to 4,210 cells (median 180). Smallest: T | s3 (3), B | s1 (8), NK | s2 (25).',
      'This run: 10 groups × 25 cells = 250 of 67,587 cells.',
      'Left out: T | s3 (3), B | s1 (8).',
    ])
    const plain = { ...groups, n_kept: 12, n_left_out: 0, left_out: [], cells_per_group: null, n_cells_used: 67587 }
    expect(metacellGroupLines(plain)).toEqual([
      '12 groups of 3 to 4,210 cells (median 180). Smallest: T | s3 (3), B | s1 (8), NK | s2 (25).',
      'This run: 12 groups, every cell used.',
    ])
    const many = { ...groups, n_left_out: 30 }
    expect(metacellGroupLines(many)[2]).toBe('Left out: T | s3 (3), B | s1 (8) and 28 more.')
    const depth = { ...groups, depth: { target: 41200, median: 180000, max: 2100000 } }
    expect(metacellGroupLines(depth)[3]).toBe(
      'Depth: every profile thinned to 41,200 counts (median 180,000, largest 2,100,000 before).')
    expect(metacellGroupLines({ ...groups, n_kept: null, error: 'nope' })).toHaveLength(1)
  })
  it('reports what a balanced run did', () => {
    const summary: MetacellSummary = {
      mode: 'annotation', key_added: 'metacell', n_metacells: 10, n_cells: 250, n_cells_available: 67587,
      gamma: null, gamma_source: null, group_by: ['celltype', 'sample'], within: null,
      aggregation: 'sum', source_matrix: 'counts',
      sizes: { n_metacells: 10, n_singletons: 0, min: 25, median: 25, mean: 25, max: 25 }, purity: {},
      median_counts: 41200, depth_target: 41200,
      balance: { min_cells: 10, cells_per_group: 25, n_groups: 12, n_kept: 10, n_left_out: 2,
                 left_out: [{ name: 'T | s3', n_cells: 3 }, { name: 'B | s1', n_cells: 8 }] },
    }
    const text = metacellSummaryLines(summary).join('\n')
    expect(text).toContain('cells           250 of 67,587 → 10 metacells')
    expect(text).toContain('balance         25 cells drawn at random per group; 2 of 12 groups left out: T | s3 (3), B | s1 (8)')
    expect(text).toContain('depth           every profile thinned to 41,200 counts')
    const noDraw = metacellSummaryLines({ ...summary, depth_target: null,
      balance: { ...summary.balance!, cells_per_group: null } }).join('\n')
    expect(noDraw).toContain('balance         2 of 12 groups under 10 cells left out: T | s3 (3), B | s1 (8)')
    expect(noDraw).not.toContain('thinned')
  })
})
