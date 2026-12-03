/** Metacells tool: request building and the text around its numbers. */

export type MetacellMode = 'similarity' | 'annotation'
export type MetacellAggregation = 'auto' | 'sum' | 'mean'

export interface GammaSuggestion {
  gamma: number
  basis: 'depth' | 'default'
  capped_by_size: boolean
  median_counts: number | null
  target_counts: number
  range: [number, number]
}

export interface MetacellDefaults {
  n_cells: number
  counts_source: string | null
  aggregation: 'sum' | 'mean'
  suggested: GammaSuggestion
  has_graph: boolean
  default_graph: string | null
  label_columns: string[]
}

export interface GroupSize { name: string; n_cells: number }

/** POST /api/metacells/groups: what grouping by annotation would make. The
 *  plan fields are null, and `error` says why, when the settings leave no
 *  group. */
export interface MetacellGroups {
  group_by: string[]
  n_groups: number
  n_cells: number
  sizes: { min: number; median: number; max: number }
  smallest: GroupSize[]
  n_kept: number | null
  n_left_out: number | null
  left_out: GroupSize[]
  cells_per_group: number | null
  n_cells_used: number | null
  depth: { target: number; median: number; max: number } | null
  error: string | null
}

export interface MetacellBalance {
  min_cells: number
  cells_per_group: number | null
  n_groups: number
  n_kept: number
  n_left_out: number
  left_out: GroupSize[]
}

export interface MetacellSummary {
  mode: MetacellMode
  key_added: string
  n_metacells: number
  /** cells that went into a metacell; fewer than n_cells_available after a balanced run */
  n_cells: number
  n_cells_available?: number
  balance?: MetacellBalance | null
  depth_target?: number | null
  gamma: number | null
  gamma_source: 'given' | 'suggested' | null
  group_by: string[] | null
  within: string[] | null
  aggregation: 'sum' | 'mean'
  source_matrix: string
  sizes: { n_metacells: number; n_singletons: number; min: number; median: number; mean: number; max: number }
  purity: Record<string, number>
  median_counts?: number
}

export interface MetacellForm {
  mode: MetacellMode
  /** null = use the suggestion */
  gamma: number | null
  graphKey: string
  within: string[]
  groupBy: string[]
  purityColumns: string[]
  aggregation: MetacellAggregation
  keyAdded: string
  /** By annotation: a combination with fewer cells makes no metacell. */
  minCells: number
  /** By annotation: draw the same number of cells from every combination. */
  equalCells: boolean
  /** null = as many as the smallest combination that passed minCells */
  cellsPerGroup: number | null
  /** By annotation, summed counts: thin every profile to the shallowest total. */
  matchDepth: boolean
  seed: number
}

const num = (v: number) => Math.round(v).toLocaleString()

/** Why the suggested cells-per-metacell is what it is, with its numbers. */
export function gammaReason(d: MetacellDefaults): string {
  const s = d.suggested
  const [lo, hi] = s.range
  const base = s.basis === 'depth' && s.median_counts != null
    ? `median ${num(s.median_counts)} counts per cell, aiming at ${num(s.target_counts)} per metacell, kept within ${lo} to ${hi}`
    : `no raw counts found, so the SuperCell default`
  const cap = s.capped_by_size
    ? `; lowered so ${num(d.n_cells)} cells still give about ${num(d.n_cells / s.gamma)} metacells`
    : ''
  return `Suggested ${s.gamma}: ${base}${cap}.`
}

/** How many metacells a similarity run will make, about. */
export function expectedMetacells(nCells: number, gamma: number): number {
  return gamma > 1 ? Math.max(1, Math.round(nCells / gamma)) : nCells
}

/** Why the form cannot run yet, or null. `groups` is the preview for the
 *  form as it stands, when one has arrived. */
export function metacellBlocker(
  form: MetacellForm, d: MetacellDefaults | null, groups?: MetacellGroups | null,
): string | null {
  if (!d) return 'Reading the dataset…'
  if (form.mode === 'annotation') {
    if (form.groupBy.length === 0) return 'Pick at least one column to group the cells by.'
    if (!(form.minCells >= 1)) return 'The smallest group allowed must be at least 1 cell.'
    if (form.equalCells && form.cellsPerGroup != null && !(form.cellsPerGroup >= 1)) {
      return 'Cells per group must be at least 1.'
    }
    return groups?.error ?? null
  }
  if (!d.has_graph && !form.graphKey) return 'Grouping by similarity reads a neighbor graph: run Neighbors first, or group by annotation.'
  const gamma = form.gamma ?? d.suggested.gamma
  if (!(gamma > 1)) return 'Cells per metacell must be above 1.'
  if (d.n_cells < 2 * gamma) return `Only ${num(d.n_cells)} cells: too few for metacells of ${gamma}.`
  return null
}

/** The POST /api/metacells body (without the slot and the cell mask). */
export function metacellRequest(form: MetacellForm): Record<string, unknown> {
  const body: Record<string, unknown> = {
    mode: form.mode,
    aggregation: form.aggregation,
    key_added: form.keyAdded.trim() || 'metacell',
  }
  if (form.mode === 'annotation') {
    body.group_by = form.groupBy
    if (form.minCells > 1) body.min_cells = form.minCells
    if (form.equalCells) body.cells_per_group = form.cellsPerGroup ?? 'min'
    if (form.matchDepth) body.match_depth = true
    if (form.equalCells || form.matchDepth) body.seed = form.seed
  } else {
    if (form.gamma != null) body.gamma = form.gamma
    if (form.graphKey) body.graph_key = form.graphKey
    if (form.within.length) body.within = form.within
  }
  if (form.purityColumns.length) body.purity_columns = form.purityColumns
  return body
}

/** The POST /api/metacells/groups body (without the cell mask): the form's
 *  balance settings in full, so the preview is of the run the form would make. */
export function groupsRequest(form: MetacellForm): Record<string, unknown> {
  return {
    group_by: form.groupBy,
    min_cells: form.minCells,
    cells_per_group: form.equalCells ? (form.cellsPerGroup ?? 'min') : null,
    match_depth: form.matchDepth,
    aggregation: form.aggregation,
    seed: form.seed,
  }
}

const sized = (rows: GroupSize[]) => rows.map((g) => `${g.name} (${num(g.n_cells)})`).join(', ')

const leftOutNames = (rows: GroupSize[], total: number) =>
  sized(rows) + (total > rows.length ? ` and ${num(total - rows.length)} more` : '')

/** What grouping by annotation would make, as lines under the column pills. */
export function metacellGroupLines(g: MetacellGroups): string[] {
  const lines = [
    `${num(g.n_groups)} group${g.n_groups === 1 ? '' : 's'} of ${num(g.sizes.min)} to ${num(g.sizes.max)} cells ` +
      `(median ${num(g.sizes.median)}). Smallest: ${sized(g.smallest)}.`,
  ]
  if (g.n_kept == null || g.n_cells_used == null) return lines
  lines.push(g.cells_per_group != null
    ? `This run: ${num(g.n_kept)} group${g.n_kept === 1 ? '' : 's'} × ${num(g.cells_per_group)} cells = ` +
      `${num(g.n_cells_used)} of ${num(g.n_cells)} cells.`
    : g.n_cells_used === g.n_cells
      ? `This run: ${num(g.n_kept)} group${g.n_kept === 1 ? '' : 's'}, every cell used.`
      : `This run: ${num(g.n_kept)} group${g.n_kept === 1 ? '' : 's'}, ${num(g.n_cells_used)} of ${num(g.n_cells)} cells.`)
  if (g.n_left_out) lines.push(`Left out: ${leftOutNames(g.left_out, g.n_left_out)}.`)
  if (g.depth) {
    lines.push(`Depth: every profile thinned to ${num(g.depth.target)} counts ` +
      `(median ${num(g.depth.median)}, largest ${num(g.depth.max)} before).`)
  }
  return lines
}

/** The finished run, as lines for a <pre>. */
export function metacellSummaryLines(s: MetacellSummary): string[] {
  const lines = [
    `cells           ${num(s.n_cells)}` +
      (s.n_cells_available != null && s.n_cells_available > s.n_cells ? ` of ${num(s.n_cells_available)}` : '') +
      ` → ${num(s.n_metacells)} metacells`,
    s.mode === 'annotation'
      ? `grouped by      ${(s.group_by ?? []).join(' × ')}`
      : `cells/metacell  ${s.gamma}${s.gamma_source === 'suggested' ? ' (suggested)' : ''}` +
        (s.within?.length ? `, within ${s.within.join(' × ')}` : ''),
    `sizes           median ${num(s.sizes.median)}, range ${num(s.sizes.min)} to ${num(s.sizes.max)}` +
      (s.sizes.n_singletons ? `, ${num(s.sizes.n_singletons)} of one cell` : ''),
    `profiles        ${s.aggregation} of ${s.source_matrix === 'X' ? 'X' : `layer ${s.source_matrix}`}` +
      (s.median_counts != null ? `, median ${num(s.median_counts)} counts per metacell` : ''),
  ]
  if (s.balance) {
    const b = s.balance
    const out = b.n_left_out
      ? `${num(b.n_left_out)} of ${num(b.n_groups)} groups` +
        (b.cells_per_group == null ? ` under ${num(b.min_cells)} cells` : '') +
        ` left out: ${leftOutNames(b.left_out, b.n_left_out)}`
      : b.cells_per_group == null ? `no group under ${num(b.min_cells)} cells` : ''
    lines.push('balance         ' + [
      b.cells_per_group != null ? `${num(b.cells_per_group)} cells drawn at random per group` : '', out,
    ].filter(Boolean).join('; '))
  }
  if (s.depth_target != null) {
    lines.push(`depth           every profile thinned to ${num(s.depth_target)} counts`)
  }
  for (const [col, p] of Object.entries(s.purity)) {
    lines.push(`purity          ${col}: ${(p * 100).toFixed(1)}% (mean share of the majority label)`)
  }
  lines.push(`membership      .obs["${s.key_added}"] in the source dataset`)
  return lines
}
