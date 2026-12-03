/** Downsample: pick a random subset of a pool of cells and make it the
 *  selection. Everything here is pure so the sampling contract — uniform,
 *  without replacement, reproducible from a seed — is pinned by tests rather
 *  than by reading the modal.
 */

export type Pool = 'selection' | 'active' | 'all'
export type TargetMode = 'count' | 'percent'

export interface ResolvedTarget {
  n: number | null
  reason?: string
}

/** Turn the user's number into a cell count against the pool size. A target
 *  that would not thin the pool is refused rather than silently selecting
 *  everything, since the point is to end up with fewer cells. */
export function resolveTarget(mode: TargetMode, raw: unknown, poolSize: number): ResolvedTarget {
  if (poolSize <= 0) return { n: null, reason: 'Nothing to sample from' }
  if (raw === '' || raw === null || raw === undefined) return { n: null, reason: 'Enter a target' }
  const value = typeof raw === 'number' ? raw : Number(String(raw).trim())
  if (!Number.isFinite(value) || value <= 0) return { n: null, reason: 'Enter a positive number' }

  let n: number
  if (mode === 'count') {
    n = Math.floor(value)
    if (n < 1) return { n: null, reason: 'Enter at least 1 cell' }
  } else {
    if (value >= 100) return { n: null, reason: 'Percent must be below 100' }
    // Round, but never to zero: asking for 0.01% of a small pool still means
    // "give me something", not "give me nothing".
    n = Math.max(1, Math.round((value / 100) * poolSize))
  }
  if (n >= poolSize) {
    return { n: null, reason: `Target must be smaller than the pool (${poolSize.toLocaleString()} cells)` }
  }
  return { n }
}

/** mulberry32 — a small, decent 32-bit PRNG. Math.random cannot be seeded,
 *  and a downsample that cannot be reproduced cannot be written up. */
export function seededRng(seed: number): () => number {
  let a = seed >>> 0
  return () => {
    a = (a + 0x6d2b79f5) >>> 0
    let t = a
    t = Math.imul(t ^ (t >>> 15), t | 1)
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61)
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296
  }
}

/** Partial Fisher–Yates: the first n positions of a shuffled copy. Result is
 *  sorted ascending so the selection reads like any other index list. */
export function sampleWithoutReplacement(pool: readonly number[], n: number, rng: () => number): number[] {
  const k = Math.max(0, Math.min(n, pool.length))
  const arr = [...pool]
  for (let i = 0; i < k; i++) {
    const j = i + Math.floor(rng() * (arr.length - i))
    const tmp = arr[i]; arr[i] = arr[j]; arr[j] = tmp
  }
  return arr.slice(0, k).sort((a, b) => a - b)
}

export function poolIndices(kind: Pool, selected: readonly number[], mask: readonly boolean[] | null, nCells: number): number[] {
  if (kind === 'selection') return [...selected]
  if (kind === 'active' && mask) {
    const out: number[] = []
    for (let i = 0; i < mask.length; i++) if (mask[i]) out.push(i)
    return out
  }
  return Array.from({ length: nCells }, (_, i) => i)
}

/** Which pools make sense right now, most specific first — the first entry
 *  is the default, so a lassoed cluster is what gets thinned, not the dataset. */
export function availablePools(selectedCount: number, hasMask: boolean): Pool[] {
  const out: Pool[] = []
  if (selectedCount > 0) out.push('selection')
  if (hasMask) out.push('active')
  out.push('all')
  return out
}

// --- balanced by a label column -------------------------------------------

/** What happens to a group with fewer cells than the number asked for:
 *  left out (every group in the result is the same size) or kept whole. */
export type SmallGroups = 'drop' | 'keep'

export interface PoolGroup { label: string; cells: number[] }

export interface GroupTarget {
  n: number | null
  reason?: string
  /** groups in the result, `whole` of them smaller than n and kept as they are */
  kept?: number
  whole?: number
  dropped?: number
  total?: number
}

/** Per-cell labels from an /api/obs/<column> payload; null = no label. */
export function columnLabels(col: {
  name: string; dtype: string; values: readonly (number | string | null)[]; categories?: readonly string[]
}): (string | null)[] {
  if (col.dtype === 'category' && col.categories) {
    const cats = col.categories
    return col.values.map((v) => (typeof v === 'number' && v >= 0 && v < cats.length ? cats[v] : null))
  }
  return col.values.map((v) => (v === null || v === undefined ? null : String(v)))
}

/** The pool's cells by label. Cells without a label belong to no group, and
 *  a label the pool does not hold makes none. Order: `order` (the column's
 *  categories) when given, else sorted, so a seed draws the same cells
 *  whatever order the pool arrived in. */
export function groupPool(
  pool: readonly number[], labels: readonly (string | null)[], order?: readonly string[],
): PoolGroup[] {
  const by = new Map<string, number[]>()
  for (const i of pool) {
    const label = labels[i]
    if (label === null || label === undefined) continue
    const cells = by.get(label)
    if (cells) cells.push(i)
    else by.set(label, [i])
  }
  const names = order ? order.filter((l) => by.has(l)) : []
  const listed = new Set(names)
  names.push(...[...by.keys()].filter((l) => !listed.has(l)).sort())
  return names.map((label) => ({ label, cells: by.get(label)!.slice().sort((a, b) => a - b) }))
}

/** Cells per group for a balanced sample. Blank means the smallest group,
 *  which keeps every group and makes them equal. As with resolveTarget, a
 *  target that would select the whole pool is refused. */
export function resolveGroupTarget(
  raw: unknown, sizes: readonly number[], small: SmallGroups, poolSize: number,
): GroupTarget {
  if (sizes.length === 0) return { n: null, reason: 'No labelled cells to sample from' }
  let largest = 0
  let smallest = Infinity
  for (const s of sizes) { if (s > largest) largest = s; if (s < smallest) smallest = s }
  let n: number
  if (raw === '' || raw === null || raw === undefined) {
    n = smallest
  } else {
    const value = typeof raw === 'number' ? raw : Number(String(raw).trim())
    if (!Number.isFinite(value) || value < 1) return { n: null, reason: 'Enter a positive number' }
    n = Math.floor(value)
  }
  if (small === 'drop' && n > largest) {
    return { n: null, reason: `No group has ${n.toLocaleString()} cells (the largest has ${largest.toLocaleString()})` }
  }
  let kept = 0, whole = 0, dropped = 0, total = 0
  for (const s of sizes) {
    if (s >= n) { kept++; total += n }
    else if (small === 'keep') { kept++; whole++; total += s }
    else dropped++
  }
  if (total >= poolSize) {
    return {
      n: null,
      reason: smallest === largest && n >= largest
        ? `Every group already has ${largest.toLocaleString()} cells`
        : `That keeps every cell: enter fewer than ${largest.toLocaleString()}`,
    }
  }
  return { n, kept, whole, dropped, total }
}

/** n cells from every group that has them, uniformly without replacement;
 *  smaller groups are dropped or kept whole. Ascending, like any selection. */
export function sampleBalanced(
  groups: readonly PoolGroup[], n: number, small: SmallGroups, rng: () => number,
): number[] {
  const out: number[] = []
  for (const g of groups) {
    if (g.cells.length >= n) out.push(...sampleWithoutReplacement(g.cells, n, rng))
    else if (small === 'keep') out.push(...g.cells)
  }
  return out.sort((a, b) => a - b)
}

/** The line beside the target: what the selection will hold. */
export function balanceSummary(t: GroupTarget): string {
  if (t.n === null || t.kept === undefined) return t.reason ?? ''
  const fmt = (v: number) => v.toLocaleString()
  const groups = (k: number) => `${fmt(k)} group${k === 1 ? '' : 's'}`
  if (t.whole) {
    return `→ ${fmt(t.total ?? 0)} cells: ${groups(t.kept - t.whole)} of ${fmt(t.n)}, ${fmt(t.whole)} smaller kept whole`
  }
  const base = `→ ${groups(t.kept)} × ${fmt(t.n)} = ${fmt(t.total ?? 0)} cells`
  return t.dropped ? `${base}; ${groups(t.dropped)} under ${fmt(t.n)} left out` : base
}

export function parseSeed(raw: string): number | null {
  const s = raw.trim()
  if (!/^\d+$/.test(s)) return null
  return Number(s)
}

export function drawSeed(): number {
  return Math.floor(Math.random() * 1_000_000_000)
}
