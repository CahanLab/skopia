import { describe, expect, it } from 'vitest'
import { coreClustersMessage, type CoreClustersResult } from './coreClusters'

const result: CoreClustersResult = {
  key_added: 'core',
  score_column: 'core_stability',
  graph_key: null,
  n_cores: 8,
  n_cells: 9186,
  n_assigned: 1470,
  fraction_assigned: 0.16,
  curve: [
    { threshold: 0.8, n_cores: 10, fraction: 0.36 },
    { threshold: 0.9, n_cores: 8, fraction: 0.16 },
    { threshold: 0.95, n_cores: 6, fraction: 0.06 },
  ],
  clusters_per_partition: [9, 9, 12, 11, 12, 12, 12, 14, 12, 15],
}

describe('coreClustersMessage', () => {
  it('states cores, coverage, the columns and the partitions', () => {
    const m = coreClustersMessage(result)
    expect(m).toContain('8 cores holding 1,470 of 9,186 cells (16%)')
    expect(m).toContain('.obs["core"]')
    expect(m).toContain('.obs["core_stability"]')
    expect(m).toContain('10 Leiden partitions had 9 to 15 clusters')
  })

  it('lists what each threshold would give, with one decimal under 10%', () => {
    const m = coreClustersMessage(result)
    expect(m).toContain('0.8: 10 (36%), 0.9: 8 (16%), 0.95: 6 (6.0%)')
  })

  it('carries the backend note and handles a single core', () => {
    const m = coreClustersMessage({ ...result, n_cores: 1, note: 'Few cells are stable.', clusters_per_partition: [3, 3] })
    expect(m).toContain('1 core holding')
    expect(m).toContain('Few cells are stable.')
    expect(m).toContain('2 Leiden partitions had 3 clusters each')
  })
})
