import { describe, it, expect } from 'vitest'
import {
  resolveTarget,
  sampleWithoutReplacement,
  seededRng,
  poolIndices,
  availablePools,
  parseSeed,
  columnLabels,
  groupPool,
  resolveGroupTarget,
  sampleBalanced,
  balanceSummary,
} from './downsample'

describe('resolveTarget', () => {
  it('takes a count as-is', () => {
    expect(resolveTarget('count', 250, 1000)).toEqual({ n: 250 })
    expect(resolveTarget('count', '250', 1000)).toEqual({ n: 250 })
  })

  it('turns a percent of the pool into a count', () => {
    expect(resolveTarget('percent', 10, 1000)).toEqual({ n: 100 })
    expect(resolveTarget('percent', '12.5', 1000)).toEqual({ n: 125 })
  })

  it('never rounds a percent down to nothing', () => {
    expect(resolveTarget('percent', 0.01, 1000)).toEqual({ n: 1 })
  })

  it('refuses a target that would not thin the pool', () => {
    expect(resolveTarget('count', 1000, 1000).n).toBeNull()
    expect(resolveTarget('count', 5000, 1000).n).toBeNull()
    expect(resolveTarget('percent', 100, 1000).n).toBeNull()
    expect(resolveTarget('percent', 150, 1000).n).toBeNull()
  })

  it('refuses blanks, nonsense, zero and negatives with a reason', () => {
    for (const raw of ['', null, undefined, 'abc', 0, -3, '0.4']) {
      const r = resolveTarget('count', raw, 1000)
      expect(r.n).toBeNull()
      expect(r.reason).toBeTruthy()
    }
    expect(resolveTarget('percent', 0, 1000).n).toBeNull()
    expect(resolveTarget('percent', -1, 1000).n).toBeNull()
  })

  it('truncates a fractional count', () => {
    expect(resolveTarget('count', 12.7, 1000)).toEqual({ n: 12 })
  })

  it('handles an empty pool', () => {
    expect(resolveTarget('count', 5, 0).n).toBeNull()
    expect(resolveTarget('percent', 50, 0).n).toBeNull()
  })
})

describe('sampleWithoutReplacement', () => {
  const pool = Array.from({ length: 200 }, (_, i) => i * 3 + 7)

  it('returns exactly n distinct members of the pool, in ascending order', () => {
    const out = sampleWithoutReplacement(pool, 50, seededRng(1))
    expect(out).toHaveLength(50)
    expect(new Set(out).size).toBe(50)
    const members = new Set(pool)
    for (const v of out) expect(members.has(v)).toBe(true)
    expect(out).toEqual([...out].sort((a, b) => a - b))
  })

  it('is reproducible for a seed and different across seeds', () => {
    const a = sampleWithoutReplacement(pool, 50, seededRng(42))
    const b = sampleWithoutReplacement(pool, 50, seededRng(42))
    const c = sampleWithoutReplacement(pool, 50, seededRng(43))
    expect(a).toEqual(b)
    expect(a).not.toEqual(c)
  })

  it('does not mutate the pool', () => {
    const copy = [...pool]
    sampleWithoutReplacement(pool, 50, seededRng(1))
    expect(pool).toEqual(copy)
  })

  it('samples uniformly — every member is picked about n/N of the time', () => {
    const small = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
    const counts = new Array(10).fill(0)
    const rng = seededRng(7)
    const runs = 4000
    for (let r = 0; r < runs; r++) {
      for (const v of sampleWithoutReplacement(small, 3, rng)) counts[v]++
    }
    // expected 0.3 * 4000 = 1200 each; a biased partial shuffle would show
    // a clear gradient across positions, far outside ±10%.
    for (const c of counts) {
      expect(c).toBeGreaterThan(1080)
      expect(c).toBeLessThan(1320)
    }
  })

  it('returns the whole pool when n equals its size, and nothing for n <= 0', () => {
    expect(sampleWithoutReplacement([5, 3, 9], 3, seededRng(1))).toEqual([3, 5, 9])
    expect(sampleWithoutReplacement([5, 3, 9], 0, seededRng(1))).toEqual([])
  })
})

describe('poolIndices', () => {
  const mask = [true, false, true, true, false]

  it('selection is the selection', () => {
    expect(poolIndices('selection', [4, 1], mask, 5)).toEqual([4, 1])
  })

  it('active is every unmasked cell', () => {
    expect(poolIndices('active', [4, 1], mask, 5)).toEqual([0, 2, 3])
  })

  it('active with no mask is every cell', () => {
    expect(poolIndices('active', [], null, 4)).toEqual([0, 1, 2, 3])
  })

  it('all ignores both', () => {
    expect(poolIndices('all', [4, 1], mask, 5)).toEqual([0, 1, 2, 3, 4])
  })
})

describe('availablePools', () => {
  it('offers only pools that exist, most specific first', () => {
    expect(availablePools(0, false)).toEqual(['all'])
    expect(availablePools(0, true)).toEqual(['active', 'all'])
    expect(availablePools(12, false)).toEqual(['selection', 'all'])
    expect(availablePools(12, true)).toEqual(['selection', 'active', 'all'])
  })
})

describe('parseSeed', () => {
  it('blank means draw one', () => {
    expect(parseSeed('')).toBeNull()
    expect(parseSeed('  ')).toBeNull()
  })
  it('accepts an integer and rejects the rest', () => {
    expect(parseSeed('123')).toBe(123)
    expect(parseSeed('1.5')).toBeNull()
    expect(parseSeed('abc')).toBeNull()
  })
})

describe('columnLabels', () => {
  it('turns category codes into labels and a missing code into no label', () => {
    expect(columnLabels({ name: 'c', dtype: 'category', values: [1, 0, -1, 1], categories: ['a', 'b'] }))
      .toEqual(['b', 'a', null, 'b'])
  })
  it('takes a string column as it is', () => {
    expect(columnLabels({ name: 'c', dtype: 'string', values: ['x', 'y', null] })).toEqual(['x', 'y', null])
  })
})

describe('groupPool', () => {
  const labels = ['a', 'b', 'a', null, 'b', 'a', 'c']
  it('splits the pool by label, in the given label order, leaving unlabelled cells out', () => {
    expect(groupPool([0, 1, 2, 3, 4, 5, 6], labels, ['c', 'a', 'b'])).toEqual([
      { label: 'c', cells: [6] }, { label: 'a', cells: [0, 2, 5] }, { label: 'b', cells: [1, 4] },
    ])
  })
  it('counts only cells in the pool and drops labels the pool does not hold', () => {
    expect(groupPool([1, 2, 4], labels, ['c', 'a', 'b'])).toEqual([
      { label: 'a', cells: [2] }, { label: 'b', cells: [1, 4] },
    ])
  })
  it('sorts labels when no order is given', () => {
    expect(groupPool([6, 1, 0], labels).map((g) => g.label)).toEqual(['a', 'b', 'c'])
  })
})

describe('resolveGroupTarget', () => {
  const sizes = [300, 250, 40, 10]
  it('defaults to the smallest group, so every group stays and all are equal', () => {
    expect(resolveGroupTarget('', sizes, 'drop', 600)).toEqual({ n: 10, kept: 4, whole: 0, dropped: 0, total: 40 })
  })
  it('leaves out groups that cannot supply the number asked for', () => {
    expect(resolveGroupTarget('100', sizes, 'drop', 600)).toEqual({ n: 100, kept: 2, whole: 0, dropped: 2, total: 200 })
  })
  it('or keeps them whole when asked to', () => {
    expect(resolveGroupTarget(100, sizes, 'keep', 600)).toEqual({ n: 100, kept: 4, whole: 2, dropped: 0, total: 250 })
  })
  it('refuses a number no group reaches', () => {
    expect(resolveGroupTarget('301', sizes, 'drop', 600)).toMatchObject({ n: null, reason: 'No group has 301 cells (the largest has 300)' })
  })
  it('refuses what would not thin the pool', () => {
    expect(resolveGroupTarget('300', sizes, 'keep', 600).n).toBeNull()
    expect(resolveGroupTarget('', [20, 20], 'drop', 40)).toMatchObject({ n: null, reason: 'Every group already has 20 cells' })
    // unlabelled cells in the pool are left out, which is a thinning of its own
    expect(resolveGroupTarget('', [20, 20], 'drop', 50).n).toBe(20)
  })
  it('refuses nonsense and an empty grouping with a reason', () => {
    expect(resolveGroupTarget('abc', sizes, 'drop', 600)).toMatchObject({ n: null, reason: 'Enter a positive number' })
    expect(resolveGroupTarget('0', sizes, 'drop', 600).n).toBeNull()
    expect(resolveGroupTarget('', [], 'drop', 0)).toMatchObject({ n: null, reason: 'No labelled cells to sample from' })
  })
  it('truncates a fractional count', () => {
    expect(resolveGroupTarget('12.9', sizes, 'keep', 600).n).toBe(12)
  })
})

describe('sampleBalanced', () => {
  const groups = [
    { label: 'a', cells: Array.from({ length: 300 }, (_, i) => i) },
    { label: 'b', cells: Array.from({ length: 40 }, (_, i) => 300 + i) },
    { label: 'c', cells: Array.from({ length: 10 }, (_, i) => 340 + i) },
  ]
  const count = (picked: number[]) => [
    picked.filter((i) => i < 300).length,
    picked.filter((i) => i >= 300 && i < 340).length,
    picked.filter((i) => i >= 340).length,
  ]
  it('takes the same number from every group that has it and drops the rest', () => {
    const picked = sampleBalanced(groups, 40, 'drop', seededRng(1))
    expect(count(picked)).toEqual([40, 40, 0])
    expect(new Set(picked).size).toBe(80)
    expect([...picked].sort((x, y) => x - y)).toEqual(picked)
  })
  it('keeps smaller groups whole when asked to', () => {
    expect(count(sampleBalanced(groups, 40, 'keep', seededRng(1)))).toEqual([40, 40, 10])
  })
  it('is reproducible for a seed and different across seeds', () => {
    const a = sampleBalanced(groups, 10, 'drop', seededRng(7))
    expect(sampleBalanced(groups, 10, 'drop', seededRng(7))).toEqual(a)
    expect(sampleBalanced(groups, 10, 'drop', seededRng(8))).not.toEqual(a)
    expect(count(a)).toEqual([10, 10, 10])
  })
})

describe('balanceSummary', () => {
  it('says what the selection will hold', () => {
    expect(balanceSummary({ n: 100, kept: 2, whole: 0, dropped: 2, total: 200 }))
      .toBe('→ 2 groups × 100 = 200 cells; 2 groups under 100 left out')
    expect(balanceSummary({ n: 10, kept: 4, whole: 0, dropped: 0, total: 40 })).toBe('→ 4 groups × 10 = 40 cells')
    expect(balanceSummary({ n: 100, kept: 4, whole: 2, dropped: 0, total: 250 }))
      .toBe('→ 250 cells: 2 groups of 100, 2 smaller kept whole')
    expect(balanceSummary({ n: 100, kept: 1, whole: 0, dropped: 1, total: 100 }))
      .toBe('→ 1 group × 100 = 100 cells; 1 group under 100 left out')
  })
})
