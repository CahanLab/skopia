/** Layout helpers for the CNV plot (Figures tab): colors per grouping level,
 *  line-plot panels, and the contiguous runs a heatmap's group bars draw. */

import type { CnvPlotData } from './figures'

/** Used for labels whose column carries no colors of its own. */
export const CNV_GROUP_PALETTE = [
  '#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
  '#8c564b', '#e377c2', '#bcbd22', '#17becf', '#aec7e8',
]

/** Per level, label → color: the column's own colors first, then the
 *  palette by the label's position in the level, so one label keeps its
 *  color in every panel. */
export function levelColorMaps(data: CnvPlotData): Map<string, string>[] {
  return data.levels.map((level) => {
    const m = new Map<string, string>()
    level.labels.forEach((label, i) => {
      m.set(label, level.colors?.[label] ?? CNV_GROUP_PALETTE[i % CNV_GROUP_PALETTE.length])
    })
    return m
  })
}

export interface CnvLine { label: string; levels: string[]; color: string; values: number[]; nCells: number }
export interface CnvFacet { title: string | null; nCells: number; lines: CnvLine[] }

const ALL_CELLS_COLOR = '#4ecdc4'

/** The line plot's panels. Two levels: a panel per outer group with a line
 *  per inner group (the clones). One level: one panel, a line per group.
 *  None: one line for all cells. Lines are colored by the innermost level. */
export function lineFacets(data: CnvPlotData): CnvFacet[] {
  const depth = data.levels.length
  const colors = levelColorMaps(data)
  const inner = depth - 1
  const facets: CnvFacet[] = []
  const byTitle = new Map<string, CnvFacet>()
  data.matrix.forEach((values, r) => {
    const lv = data.row_levels[r] ?? []
    const title = depth >= 2 ? lv[0] : null
    let facet = title != null ? byTitle.get(title) : facets[0]
    if (!facet) {
      facet = { title, nCells: 0, lines: [] }
      facets.push(facet)
      if (title != null) byTitle.set(title, facet)
    }
    const label = depth === 0 ? 'all cells' : lv[inner]
    const color = depth === 0 ? ALL_CELLS_COLOR : colors[inner].get(label) ?? CNV_GROUP_PALETTE[0]
    const nCells = data.row_n_cells[r] ?? 0
    facet.lines.push({ label, levels: lv, color, values, nCells })
    facet.nCells += nCells
  })
  return facets
}

export interface GroupRun { label: string; start: number; end: number }

/** Contiguous runs of rows that share their labels down to ``depth``, so an
 *  inner run also ends where its outer one does. ``end`` is exclusive. */
export function groupRuns(rowLevels: string[][], depth: number): GroupRun[] {
  const runs: GroupRun[] = []
  const key = (lv: string[]) => JSON.stringify(lv.slice(0, depth + 1))
  let prev: string | null = null
  rowLevels.forEach((lv, r) => {
    const k = key(lv)
    if (k !== prev) {
      runs.push({ label: lv[depth], start: r, end: r + 1 })
      prev = k
    } else {
      runs[runs.length - 1].end = r + 1
    }
  })
  return runs
}

const DROPPED_SHOWN = 6

/** A line naming the groups left out under the floor; '' when none were. */
export function droppedText(data: CnvPlotData): string {
  const dropped = data.dropped_groups ?? []
  if (!dropped.length) return ''
  const shown = dropped.slice(0, DROPPED_SHOWN).map((g) => `${g.name} (${g.n_cells.toLocaleString()})`)
  const rest = dropped.slice(DROPPED_SHOWN)
  const tail = rest.length
    ? ` and ${rest.length} more (${rest.reduce((a, g) => a + g.n_cells, 0).toLocaleString()} cells)`
    : ''
  return `Left out, under ${data.min_cells.toLocaleString()} cells: ${shown.join(', ')}${tail}.`
}

const clipEnd = (s: string, n: number) => (s.length > n ? `${s.slice(0, Math.max(1, n - 1))}…` : s)

/** A heatmap row label in at most `maxChars`. Nested labels give up the
 *  outer part first: the bar beside the rows already shows the outer group,
 *  and the clone is what tells nested rows apart. */
export function fitRowLabel(levels: string[], suffix: string, maxChars: number): string {
  const full = levels.join(' | ') + suffix
  if (full.length <= maxChars) return full
  if (levels.length < 2) return clipEnd(full, maxChars)
  const tail = ` | ${levels[levels.length - 1]}${suffix}`
  const outer = levels.slice(0, -1)
  // Room for the outer labels and their separators, at least two characters each.
  const budget = maxChars - tail.length - 3 * (outer.length - 1)
  const each = Math.floor(budget / outer.length)
  if (each < 2) return clipEnd(full, maxChars)
  return outer.map((o) => clipEnd(o, each)).join(' | ') + tail
}
