import { describe, it, expect } from 'vitest'
import {
  defaultPcSource, integrationsInScope, mergePcaSubsetLists, pcSourceOptions,
  type IntegrationSummary, type PCASubsetSummary,
} from './pcaSubsets'

// With a saved subset active, PCA Loadings creates X_pca_<name>_<suffix> —
// and the Neighbors PC-source picker then has to offer it. The picker's list
// was refreshed without the subset scope, so the subset's PC subsets vanished
// the moment Neighbors was selected. These pin what the store holds and what
// the picker offers.

const sub = (obsmKey: string, cellSubset: string | null = null): PCASubsetSummary =>
  ({ obsmKey, suffix: obsmKey.replace(/^X_pca_(chondro_)?/, ''), droppedPcs: [1], nPcsKept: 4, cellSubset })

describe('mergePcaSubsetLists', () => {
  it("puts the subset's own first, then the dataset's, each tagged with its owner", () => {
    const merged = mergePcaSubsetLists(
      [sub('X_pca_chondro_noPC1')], [sub('X_pca_noPC2'), sub('X_pca_noPC3')], 'chondro')
    expect(merged.map((s) => [s.obsmKey, s.cellSubset])).toEqual([
      ['X_pca_chondro_noPC1', 'chondro'], ['X_pca_noPC2', null], ['X_pca_noPC3', null],
    ])
  })
  it('with no subset active is just the dataset list', () => {
    expect(mergePcaSubsetLists([], [sub('X_pca_noPC2')], null).map((s) => s.cellSubset)).toEqual([null])
  })
})

describe('pcSourceOptions', () => {
  const list = [sub('X_pca_chondro_noPC1', 'chondro'), sub('X_pca_noPC2')]

  it("offers the subset's PCA, its PC subsets, then the dataset's PCA and PC subsets", () => {
    expect(pcSourceOptions('X_pca_chondro', list).map((o) => o.value)).toEqual([
      'X_pca_chondro', 'X_pca_chondro_noPC1', 'X_pca', 'X_pca_noPC2',
    ])
  })
  it('labels which is which', () => {
    const labels = Object.fromEntries(pcSourceOptions('X_pca_chondro', list).map((o) => [o.value, o.label]))
    expect(labels['X_pca_chondro']).toMatch(/this subset's PCA/)
    expect(labels['X_pca_chondro_noPC1']).toMatch(/this subset/)
    expect(labels['X_pca_chondro_noPC1']).toMatch(/4 kept/)
    expect(labels['X_pca']).toMatch(/all PCs/)
    expect(labels['X_pca_noPC2']).toMatch(/4 kept/)
  })
  it('with no subset active leads with the dataset PCA', () => {
    expect(pcSourceOptions(null, [sub('X_pca_noPC2')]).map((o) => o.value)).toEqual(['X_pca', 'X_pca_noPC2'])
  })
})

// fastMNN writes corrected PCs to their own .obsm key; Neighbors has to offer
// them, and start on them, or the graph is built on the uncorrected PCA.
describe('integrated embeddings in the PC-source picker', () => {
  const mnn: IntegrationSummary = { key: 'X_fastmnn', n_dims: 50, batch_key: 'sample', cell_subset: null }
  const mnnLate: IntegrationSummary = { key: 'X_fastmnn_late', n_dims: 30, batch_key: 'sample', cell_subset: 'late' }
  const other: IntegrationSummary = { key: 'X_fastmnn_chondro', n_dims: 30, batch_key: 'sample', cell_subset: 'chondro' }

  it("keeps the dataset's and the active subset's own, not another subset's", () => {
    expect(integrationsInScope([mnn, mnnLate, other], 'late').map((i) => i.key)).toEqual(['X_fastmnn', 'X_fastmnn_late'])
    expect(integrationsInScope([mnn, mnnLate, other], null).map((i) => i.key)).toEqual(['X_fastmnn'])
    expect(integrationsInScope(undefined, null)).toEqual([])
  })
  it('lists them before the PCA they stand in for, labelled', () => {
    const options = pcSourceOptions(null, [], [mnn])
    expect(options.map((o) => o.value)).toEqual(['X_fastmnn', 'X_pca'])
    expect(options[0].label).toBe('X_fastmnn (integrated by sample, 50 dims)')
    expect(pcSourceOptions('X_pca_late', [], [mnn, mnnLate]).map((o) => o.value)).toEqual([
      'X_fastmnn_late', 'X_pca_late', 'X_fastmnn', 'X_pca'])
  })
  it('does not offer a PCA the dataset does not have', () => {
    expect(pcSourceOptions(null, [], [mnn], false).map((o) => o.value)).toEqual(['X_fastmnn'])
    expect(pcSourceOptions(null, [], [], false).map((o) => o.value)).toEqual(['X_pca'])
  })
  it('starts Neighbors on the integrated embedding', () => {
    expect(defaultPcSource(null, [])).toBe('X_pca')
    expect(defaultPcSource(null, [mnn])).toBe('X_fastmnn')
    expect(defaultPcSource('X_pca_late', [mnn])).toBe('X_pca_late')
    expect(defaultPcSource('X_pca_late', [mnn, mnnLate])).toBe('X_fastmnn_late')
    const second = { ...mnn, key: 'X_by_stage' }
    expect(defaultPcSource(null, [mnn, second])).toBe('X_by_stage')
  })
})
