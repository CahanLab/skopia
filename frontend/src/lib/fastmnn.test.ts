import { describe, expect, it } from 'vitest'
import {
  currentOrder, fastMnnBlocker, fastMnnRequest, fastMnnSummaryLines, geneSubsetText, lostVarText, mergeMaxLost, mergeSetLabel,
  mergeTreeText, moveItem, planRequest,
  type FastMnnForm, type FastMnnPlan, type FastMnnSummary,
} from './fastmnn'

const plan: FastMnnPlan = {
  n_cells: 740, n_genes: 150,
  label_columns: [{ name: 'sample', n_labels: 5 }, { name: 'stage', n_labels: 3 }],
  gene_columns: [{ name: 'highly_variable', n_genes: 120 }],
  default_gene_subset: 'highly_variable', layers: [], x_scale: 'log_normalized',
  suggested_batch_key: 'sample', cell_subset: null, default_key: 'fastmnn',
  batches: [
    { label: 's1', n_cells: 120, group: null }, { label: 's2', n_cells: 180, group: null },
    { label: 's3', n_cells: 180, group: null },
  ],
  groups: [], merge_tree: [['s1', 's2'], 's3'], error: null,
}

const form: FastMnnForm = {
  batchKey: 'sample', orderMode: 'listed', batchOrder: null, groupKey: '', groupOrder: null,
  genes: 'highly_variable', k: 20, propK: null, d: 50, ndist: 3, cosNorm: true, minBatchSkip: 0,
  layer: '', keyAdded: 'fastmnn',
}

describe('mergeTreeText', () => {
  it('writes nested pairs as sums, the reference on the left', () => {
    expect(mergeTreeText([[['s4', 's5'], 's3'], ['s2', 's1']])).toBe('((s4 + s5) + s3) + (s2 + s1)')
    expect(mergeTreeText(['a', 'b'])).toBe('a + b')
    expect(mergeTreeText('a')).toBe('a')
  })
})

describe('currentOrder and moveItem', () => {
  it('keeps a saved order for the labels still there and appends new ones', () => {
    expect(currentOrder(null, ['a', 'b', 'c'])).toEqual(['a', 'b', 'c'])
    expect(currentOrder(['c', 'gone', 'a'], ['a', 'b', 'c'])).toEqual(['c', 'a', 'b'])
  })
  it('moves one item and stops at the ends', () => {
    expect(moveItem(['a', 'b', 'c'], 2, -1)).toEqual(['a', 'c', 'b'])
    expect(moveItem(['a', 'b', 'c'], 0, 2)).toEqual(['b', 'c', 'a'])
    expect(moveItem(['a', 'b', 'c'], 0, -1)).toEqual(['a', 'b', 'c'])
    expect(moveItem(['a', 'b', 'c'], 2, 5)).toEqual(['a', 'b', 'c'])
  })
})

describe('requests', () => {
  it('sends the defaults as a plain progressive merge in the column order', () => {
    expect(fastMnnRequest(form)).toEqual({
      batch_key: 'sample', k: 20, prop_k: null, d: 50, ndist: 3, cos_norm: true, min_batch_skip: 0,
      gene_subset: 'highly_variable', layer: null, key_added: 'fastmnn',
    })
    expect(planRequest(form)).toEqual({ batch_key: 'sample', k: 20 })
  })
  it('sends a hand order only in listed mode', () => {
    const ordered = { ...form, batchOrder: ['s3', 's1', 's2'], groupKey: 'stage', groupOrder: ['E8.0', 'E7.0'] }
    expect(fastMnnRequest(ordered).merge_order).toEqual(['s3', 's1', 's2'])
    expect(fastMnnRequest(ordered)).not.toHaveProperty('group_key')
    const grouped = fastMnnRequest({ ...ordered, orderMode: 'grouped' })
    expect(grouped).toMatchObject({ group_key: 'stage', group_order: ['E8.0', 'E7.0'] })
    expect(grouped).not.toHaveProperty('merge_order')
    const auto = fastMnnRequest({ ...ordered, orderMode: 'auto' })
    expect(auto.auto_merge).toBe(true)
    expect(auto).not.toHaveProperty('merge_order')
    expect(auto).not.toHaveProperty('group_key')
  })
  it('asks the preview for the same order the run will send', () => {
    for (const mode of ['listed', 'grouped', 'auto'] as const) {
      const f = { ...form, orderMode: mode, batchOrder: ['s3', 's1', 's2'], groupKey: 'stage', groupOrder: ['b', 'a'] }
      const run = fastMnnRequest(f)
      const preview = planRequest(f)
      for (const key of ['merge_order', 'group_key', 'group_order', 'auto_merge']) {
        expect(preview[key]).toEqual(run[key])
      }
    }
  })
  it('says every gene outright when no column is picked', () => {
    const all = fastMnnRequest({ ...form, genes: '' })
    expect(all.use_all_genes).toBe(true)
    expect(all).not.toHaveProperty('gene_subset')
    expect(fastMnnRequest({ ...form, layer: 'lognorm', keyAdded: ' by stage ' })).toMatchObject({
      layer: 'lognorm', key_added: 'by stage' })
  })
})

describe('fastMnnBlocker', () => {
  it('walks the form in the order the user fills it', () => {
    expect(fastMnnBlocker(form, null)).toMatch(/Reading/)
    expect(fastMnnBlocker({ ...form, batchKey: '' }, plan)).toMatch(/names each cell's batch/)
    expect(fastMnnBlocker({ ...form, orderMode: 'grouped' }, plan)).toMatch(/groups the batches/)
    expect(fastMnnBlocker({ ...form, k: 0 }, plan)).toMatch(/k must be/)
    expect(fastMnnBlocker({ ...form, d: 1 }, plan)).toMatch(/2 components/)
    expect(fastMnnBlocker({ ...form, propK: 1.2 }, plan)).toMatch(/between 0 and 1/)
    expect(fastMnnBlocker({ ...form, keyAdded: '  ' }, plan)).toMatch(/needs a name/)
    expect(fastMnnBlocker(form, plan)).toBeNull()
  })
  it("passes on the backend's own objection", () => {
    expect(fastMnnBlocker(form, { ...plan, error: '1 batch has fewer than k = 20 cells: s9 (4).' }))
      .toBe('1 batch has fewer than k = 20 cells: s9 (4).')
  })
})

const summary: FastMnnSummary = {
  embedding_name: 'X_fastmnn', key_added: 'fastmnn', batch_key: 'sample', group_key: null,
  n_cells: 8261, n_batches: 3, n_genes_used: 2000, gene_subset_type: 'highly_variable (auto)', d: 50,
  variance_explained: 0.4132,
  batches: [
    { label: 's1', n_cells: 2882, group: null, max_lost_var: 0.012 },
    { label: 's2', n_cells: 3000, group: null, max_lost_var: 0.154 },
    { label: 's3', n_cells: 2379, group: null, max_lost_var: null },
  ],
  merges: [
    { left: ['s1'], right: ['s2'], n_left_cells: 2882, n_right_cells: 3000, n_pairs: 9120, batch_size: 0.8,
      skipped: false, lost_var: { s1: 0.012, s2: 0.154 } },
    { left: ['s1', 's2'], right: ['s3'], n_left_cells: 5882, n_right_cells: 2379, n_pairs: 4000, batch_size: 0.1,
      skipped: true, lost_var: { s1: 0, s2: 0, s3: null } },
  ],
  merge_tree: [['s1', 's2'], 's3'], auto_merge: false, notes: [],
}

describe('result text', () => {
  it('states cells, genes, order, loss and where the result went', () => {
    expect(fastMnnSummaryLines(summary)).toEqual([
      '8,261 cells from 3 batches of sample',
      '50 components of a PCA on 2,000 genes (highly_variable (auto)), holding 41% of their variance',
      'Merged as (s1 + s2) + s3',
      '1 merge skipped: no consistent difference between the two sides',
      "Largest share of a batch's variance removed in one merge: 15%",
      'Written to X_fastmnn; the expression matrix is unchanged',
    ])
    expect(fastMnnSummaryLines({ ...summary, auto_merge: true, cell_subset: 'late' }).slice(0, 3)).toEqual([
      '8,261 cells from 3 batches of sample (subset late)',
      '50 components of a PCA on 2,000 genes (highly_variable (auto)), holding 41% of their variance',
      'Merged, most similar first, as (s1 + s2) + s3',
    ])
  })
  it('names the gene set without the backend prefix', () => {
    expect(geneSubsetText('column:highly_variable__union')).toBe('highly_variable__union')
    expect(geneSubsetText('highly_variable (auto)')).toBe('highly_variable (auto)')
    expect(geneSubsetText('all')).toBe('every gene')
    expect(fastMnnSummaryLines({ ...summary, gene_subset_type: 'column:hvg' })[1])
      .toBe('50 components of a PCA on 2,000 genes (hvg), holding 41% of their variance')
  })
  it('shortens long sets and reads a merge at its worst batch', () => {
    expect(mergeSetLabel(['s1'])).toBe('s1')
    expect(mergeSetLabel(['s1', 's2'])).toBe('s1 + s2')
    expect(mergeSetLabel(['s1', 's2', 's3', 's4'])).toBe('s1 + 3 more')
    expect(mergeMaxLost(summary.merges[0])).toBe(0.154)
    expect(mergeMaxLost({ ...summary.merges[0], lost_var: { s1: null } })).toBeNull()
    expect(lostVarText(0.012)).toBe('1.2%')
    expect(lostVarText(0.154)).toBe('15%')
    expect(lostVarText(null)).toBe('n/a')
  })
})
