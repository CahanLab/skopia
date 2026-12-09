import { describe, expect, it } from 'vitest'
import {
  CELL_CYCLE_VAR, cellCycleBlocker, cellCycleRequest, cellCycleSummaryLines, excludeColumnsAfterRefresh,
  geneTableTsv, hvgExcludedText, listSourceText, listsRequest, toggleColumn,
  type CellCycleForm, type CellCyclePlan, type CellCycleSummary,
} from './cellCycle'

const form = (over: Partial<CellCycleForm> = {}): CellCycleForm => ({
  listMode: 'species', species: '', sColumn: '', g2mColumn: '', findGenes: true, minR: 0.15,
  autoGroups: true, groupColumns: ['sample'], resolution: 0.1, varColumn: 'cell_cycle_related', ...over,
})

const plan = (over: Partial<CellCyclePlan> = {}): CellCyclePlan => ({
  n_cells: 8261, n_genes: 14913, species: 'mouse',
  lists: { source: 'shipped', n_s: 43, n_g2m: 54, error: null },
  label_columns: [{ name: 'sample', n_labels: 3 }, { name: 'leiden', n_labels: 9 }],
  suggested_group_columns: ['sample'], gene_columns: [{ name: 'highly_variable__union', n_genes: 3196 }],
  has_counts: true, x_scale: 'log_normalized', previous: null, ...over,
})

const summary = (over: Partial<CellCycleSummary> = {}): CellCycleSummary => ({
  n_cells: 8261, species: 'mouse', list_source: 'shipped', n_s: 43, n_g2m: 54, n_listed: 97, n_found: 543,
  n_related: 640, n_related_all_cells: 1357, n_groups: 30, min_r: 0.15,
  phase_share: { G1: 0.38, S: 0.29, G2M: 0.34 }, r_s_g2m: 0.4, pct_cell_cycle_median: 0.91,
  pct_cell_cycle_by: { column: 'sample', median: { E11: 1.86, E13: 0.72 } },
  var_column: 'cell_cycle_related', obs_columns: ['S_score', 'G2M_score', 'phase', 'pct_cell_cycle'],
  strongest_unlisted: ['Ccnb1'], hvg_columns: [], genes: [], notes: [], ...over,
})

describe('cellCycleRequest', () => {
  it('sends the species lists by default, null for the guess', () => {
    expect(cellCycleRequest(form())).toEqual({
      species: null, find_genes: true, min_r: 0.15, auto_groups: true, group_columns: ['sample'],
      resolution: 0.1, var_column: 'cell_cycle_related',
    })
    expect(cellCycleRequest(form({ species: 'human' })).species).toBe('human')
  })
  it('sends the two columns instead of a species', () => {
    const body = cellCycleRequest(form({ listMode: 'columns', sColumn: 'my_s', g2mColumn: 'my_g', species: 'human' }))
    expect(body.s_column).toBe('my_s')
    expect(body.g2m_column).toBe('my_g')
    expect('species' in body).toBe(false)
  })
  it('trims the flag name', () => {
    expect(cellCycleRequest(form({ varColumn: ' cc ' })).var_column).toBe('cc')
  })
  it('asks the plan for the same lists the run will read', () => {
    expect(listsRequest(form({ species: 'mouse' }))).toEqual({ species: 'mouse' })
    expect(listsRequest(form({ listMode: 'columns', sColumn: 'a' }))).toEqual({ s_column: 'a', g2m_column: null })
  })
})

describe('cellCycleBlocker', () => {
  it('lets a sound form run', () => {
    expect(cellCycleBlocker(form(), plan())).toBeNull()
    expect(cellCycleBlocker(form({ autoGroups: false }), plan())).toBeNull()
  })
  it('waits for the plan', () => {
    expect(cellCycleBlocker(form(), null)).toMatch(/Reading/)
  })
  it('refuses values that are not log-normalized', () => {
    expect(cellCycleBlocker(form(), plan({ x_scale: 'raw_counts' }))).toMatch(/Log1p/)
  })
  it('passes on what is wrong with the lists', () => {
    const lists = { source: null, n_s: 0, n_g2m: 0, error: 'Could not tell the species' }
    expect(cellCycleBlocker(form(), plan({ lists }))).toBe('Could not tell the species')
  })
  it('needs both columns, and two different ones', () => {
    expect(cellCycleBlocker(form({ listMode: 'columns', sColumn: 'a' }), plan())).toMatch(/Pick a column/)
    expect(cellCycleBlocker(form({ listMode: 'columns', sColumn: 'a', g2mColumn: 'a' }), plan())).toMatch(/different/)
  })
  it('needs some grouping when genes are searched for', () => {
    const none = form({ autoGroups: false, groupColumns: [] })
    expect(cellCycleBlocker(none, plan())).toMatch(/automatic groups/)
    expect(cellCycleBlocker({ ...none, findGenes: false }, plan())).toBeNull()
  })
  it('checks the threshold, the resolution and the name', () => {
    expect(cellCycleBlocker(form({ minR: 1 }), plan())).toMatch(/between 0 and 1/)
    expect(cellCycleBlocker(form({ resolution: 0 }), plan())).toMatch(/resolution/)
    expect(cellCycleBlocker(form({ varColumn: ' ' }), plan())).toMatch(/name/)
  })
})

describe('toggleColumn', () => {
  it('keeps the offered order', () => {
    expect(toggleColumn(['leiden'], 'sample', ['sample', 'leiden'])).toEqual(['sample', 'leiden'])
    expect(toggleColumn(['sample', 'leiden'], 'sample', ['sample', 'leiden'])).toEqual(['leiden'])
  })
})

describe('cellCycleSummaryLines', () => {
  it('reports cells, phase, counts and genes with their conditions', () => {
    const lines = cellCycleSummaryLines(summary())
    expect(lines[0]).toBe('8,261 cells scored with 43 S and 54 G2/M genes from the shipped mouse lists (Tirosh et al. 2016)')
    expect(lines[1]).toBe("phase by scanpy's rule: G1 38%, S 29%, G2M 34%")
    expect(lines[2]).toBe("counts in the listed genes: median 0.91% of a cell's counts")
    expect(lines[3]).toBe('  by sample: E11 1.86%, E13 0.72%')
    expect(lines[4]).toBe("640 cell-cycle-related genes in .var['cell_cycle_related']: 97 listed, 543 found (r > 0.15 within 30 groups)")
    expect(lines[5]).toBe('  over all cells, without groups, 1,357 genes would pass')
  })
  it('says when only the listed genes were flagged and counts were absent', () => {
    const lines = cellCycleSummaryLines(summary({
      n_groups: 0, n_found: 0, n_related: 97, pct_cell_cycle_median: null, pct_cell_cycle_by: null,
      n_related_all_cells: null }))
    expect(lines).toHaveLength(3)
    expect(lines[2]).toBe("97 listed genes flagged in .var['cell_cycle_related']; no search for more")
  })
  it('names other list sources', () => {
    expect(listSourceText('columns', null)).toBe('two .var columns')
    expect(listSourceText('file', 'mouse')).toMatch(/file's own/)
  })
})

describe('geneTableTsv', () => {
  it('writes one row per gene with blanks for missing values', () => {
    const text = geneTableTsv([
      { gene: 'Top2a', listed: 'G2/M', r_s: 0.1, r_g2m: 0.61234, r_s_all: 0.2, r_g2m_all: 0.7 },
      { gene: 'Ccnb1', listed: null, r_s: null, r_g2m: null, r_s_all: null, r_g2m_all: null },
    ])
    const rows = text.split('\n')
    expect(rows[0].split('\t')).toHaveLength(6)
    expect(rows[1]).toBe('Top2a\tG2/M\t0.100\t0.612\t0.200\t0.700')
    expect(rows[2]).toBe('Ccnb1\t\t\t\t\t')
  })
})

describe('excludeColumnsAfterRefresh', () => {
  it('leaves the cell-cycle flag out by default once it exists', () => {
    expect(excludeColumnsAfterRefresh([], ['highly_variable'], false)).toEqual([])
    expect(excludeColumnsAfterRefresh([], ['highly_variable', CELL_CYCLE_VAR], false)).toEqual([CELL_CYCLE_VAR])
  })
  it('keeps a touched selection, less the columns that are gone', () => {
    expect(excludeColumnsAfterRefresh([], ['highly_variable', CELL_CYCLE_VAR], true)).toEqual([])
    expect(excludeColumnsAfterRefresh(['stress', CELL_CYCLE_VAR], [CELL_CYCLE_VAR], true)).toEqual([CELL_CYCLE_VAR])
  })
  it('is idempotent', () => {
    const once = excludeColumnsAfterRefresh([], [CELL_CYCLE_VAR], false)
    expect(excludeColumnsAfterRefresh(once, [CELL_CYCLE_VAR], false)).toEqual(once)
  })
})

describe('hvgExcludedText', () => {
  it('names the count and the columns', () => {
    expect(hvgExcludedText(614, ['cell_cycle_related'])).toBe('614 genes in cell_cycle_related were left out of the candidates.')
    expect(hvgExcludedText(1, ['a', 'b'])).toBe('1 gene in a or b was left out of the candidates.')
    expect(hvgExcludedText(1234, ['a'])).toMatch(/^1,234 genes/)
  })
})
