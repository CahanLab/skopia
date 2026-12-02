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

export interface MetacellSummary {
  mode: MetacellMode
  key_added: string
  n_metacells: number
  n_cells: number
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

/** Why the form cannot run yet, or null. */
export function metacellBlocker(form: MetacellForm, d: MetacellDefaults | null): string | null {
  if (!d) return 'Reading the dataset…'
  if (form.mode === 'annotation') {
    return form.groupBy.length === 0 ? 'Pick at least one column to group the cells by.' : null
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
  } else {
    if (form.gamma != null) body.gamma = form.gamma
    if (form.graphKey) body.graph_key = form.graphKey
    if (form.within.length) body.within = form.within
  }
  if (form.purityColumns.length) body.purity_columns = form.purityColumns
  return body
}

/** The finished run, as lines for a <pre>. */
export function metacellSummaryLines(s: MetacellSummary): string[] {
  const lines = [
    `cells           ${num(s.n_cells)} → ${num(s.n_metacells)} metacells`,
    s.mode === 'annotation'
      ? `grouped by      ${(s.group_by ?? []).join(' × ')}`
      : `cells/metacell  ${s.gamma}${s.gamma_source === 'suggested' ? ' (suggested)' : ''}` +
        (s.within?.length ? `, within ${s.within.join(' × ')}` : ''),
    `sizes           median ${num(s.sizes.median)}, range ${num(s.sizes.min)} to ${num(s.sizes.max)}` +
      (s.sizes.n_singletons ? `, ${num(s.sizes.n_singletons)} of one cell` : ''),
    `profiles        ${s.aggregation} of ${s.source_matrix === 'X' ? 'X' : `layer ${s.source_matrix}`}` +
      (s.median_counts != null ? `, median ${num(s.median_counts)} counts per metacell` : ''),
  ]
  for (const [col, p] of Object.entries(s.purity)) {
    lines.push(`purity          ${col}: ${(p * 100).toFixed(1)}% (mean share of the majority label)`)
  }
  lines.push(`membership      .obs["${s.key_added}"] in the source dataset`)
  return lines
}
