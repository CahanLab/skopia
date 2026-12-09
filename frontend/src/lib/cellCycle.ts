/** Cell cycle: the request, the result text and the exclusion Highly
 *  Variable Genes takes from it. Pure, so the dialog only holds state.
 *
 *  The step scores every cell for S and G2/M and flags the genes that follow
 *  the scores (backend/skopia/cell_cycle.py, a port of cryten's handling).
 *  Nothing is regressed out and no gene is removed: Highly Variable Genes
 *  leaves the flagged genes out, and PCA and fastMNN inherit that through the
 *  HVG column.
 */

/** The .var flag the step writes; the adaptor's CELL_CYCLE_VAR. */
export const CELL_CYCLE_VAR = 'cell_cycle_related'

export const CELL_CYCLE_DEFAULTS = { minR: 0.15, resolution: 0.1 } as const

/** Genes of each list a run needs to find detected; cell_cycle.MIN_LISTED. */
export const MIN_LISTED = 5

export interface CellCycleLists {
  source: 'shipped' | 'file' | 'columns' | null
  n_s: number
  n_g2m: number
  error: string | null
}

export interface CellCycleGene {
  gene: string
  listed: 'S' | 'G2/M' | null
  r_s: number | null
  r_g2m: number | null
  r_s_all: number | null
  r_g2m_all: number | null
}

export interface CellCycleSummary {
  n_cells: number
  species: string | null
  list_source: 'shipped' | 'file' | 'columns'
  n_s: number
  n_g2m: number
  n_listed: number
  n_found: number
  n_related: number
  n_related_all_cells: number | null
  n_groups: number
  min_r: number
  phase_share: Record<string, number>
  r_s_g2m: number | null
  pct_cell_cycle_median: number | null
  pct_cell_cycle_by: { column: string; median: Record<string, number> } | null
  var_column: string
  obs_columns: string[]
  strongest_unlisted: string[]
  hvg_columns: { column: string; n_genes: number; n_related: number }[]
  genes: CellCycleGene[]
  notes: string[]
}

export interface CellCyclePlan {
  n_cells: number
  n_genes: number
  species: string | null
  lists: CellCycleLists
  label_columns: { name: string; n_labels: number }[]
  suggested_group_columns: string[]
  gene_columns: { name: string; n_genes: number }[]
  has_counts: boolean
  x_scale: string | null
  previous: (Omit<CellCycleSummary, 'genes'> & { created_at: string }) | null
}

export type CellCycleListMode = 'species' | 'columns'

export interface CellCycleForm {
  listMode: CellCycleListMode
  /** '' follows the guess. */
  species: string
  sColumn: string
  g2mColumn: string
  findGenes: boolean
  minR: number
  autoGroups: boolean
  groupColumns: string[]
  resolution: number
  varColumn: string
}

/** The part of the form that decides which gene lists are read. */
export function listsRequest(form: Pick<CellCycleForm, 'listMode' | 'species' | 'sColumn' | 'g2mColumn'>): Record<string, unknown> {
  if (form.listMode === 'columns') {
    return { s_column: form.sColumn || null, g2m_column: form.g2mColumn || null }
  }
  return { species: form.species || null }
}

/** The body of POST /api/cell_cycle, without the cell scope. */
export function cellCycleRequest(form: CellCycleForm): Record<string, unknown> {
  return {
    ...listsRequest(form),
    find_genes: form.findGenes,
    min_r: form.minR,
    auto_groups: form.autoGroups,
    group_columns: form.groupColumns,
    resolution: form.resolution,
    var_column: form.varColumn.trim(),
  }
}

/** Why the form cannot run, or null. */
export function cellCycleBlocker(form: CellCycleForm, plan: CellCyclePlan | null): string | null {
  if (!plan) return 'Reading the dataset…'
  if (plan.x_scale === 'raw_counts' || plan.x_scale === 'normalized_linear') {
    return 'The scores read log-normalized expression. Run Normalize Total and Log1p first.'
  }
  if (form.listMode === 'columns' && !(form.sColumn && form.g2mColumn)) {
    return 'Pick a column of S genes and a column of G2/M genes.'
  }
  if (form.listMode === 'columns' && form.sColumn === form.g2mColumn) {
    return 'The S and G2/M genes need two different columns.'
  }
  if (plan.lists.error) return plan.lists.error
  if (!form.varColumn.trim()) return 'The gene flag needs a column name.'
  if (form.findGenes) {
    if (!(form.minR > 0 && form.minR < 1)) return 'The correlation threshold must be between 0 and 1.'
    if (!form.autoGroups && form.groupColumns.length === 0) {
      return 'Keep the automatic groups on or pick a label column: over all cells, the markers of a cell type '
        + 'that divides more than the others are taken for cell-cycle genes.'
    }
    if (form.autoGroups && !(form.resolution > 0)) return 'The resolution must be positive.'
  }
  return null
}

/** Add or remove a column, keeping the order the columns are offered in. */
export function toggleColumn(selected: string[], column: string, offered: string[]): string[] {
  const next = selected.includes(column) ? selected.filter((c) => c !== column) : [...selected, column]
  return offered.filter((c) => next.includes(c)).concat(next.filter((c) => !offered.includes(c)))
}

const pct = (v: number) => `${(100 * v).toFixed(0)}%`

/** Where the lists came from, in words. */
export function listSourceText(source: CellCycleLists['source'], species: string | null): string {
  if (source === 'columns') return 'two .var columns'
  if (source === 'file') return "the file's own cell_cycle_s and cell_cycle_g2m columns"
  return `the shipped ${species ?? ''} lists (Tirosh et al. 2016)`.replace('  ', ' ')
}

/** The result panel's lines. */
export function cellCycleSummaryLines(s: CellCycleSummary): string[] {
  const lines = [
    `${s.n_cells.toLocaleString()} cells scored with ${s.n_s} S and ${s.n_g2m} G2/M genes from `
      + `${listSourceText(s.list_source, s.species)}`,
    `phase by scanpy's rule: G1 ${pct(s.phase_share.G1 ?? 0)}, S ${pct(s.phase_share.S ?? 0)}, `
      + `G2M ${pct(s.phase_share.G2M ?? 0)}`,
  ]
  if (s.pct_cell_cycle_median != null) {
    lines.push(`counts in the listed genes: median ${s.pct_cell_cycle_median.toFixed(2)}% of a cell's counts`)
  }
  if (s.pct_cell_cycle_by) {
    const parts = Object.entries(s.pct_cell_cycle_by.median).map(([k, v]) => `${k} ${v.toFixed(2)}%`)
    lines.push(`  by ${s.pct_cell_cycle_by.column}: ${parts.join(', ')}`)
  }
  if (s.n_groups > 0) {
    lines.push(
      `${s.n_related.toLocaleString()} cell-cycle-related genes in .var['${s.var_column}']: `
        + `${s.n_listed.toLocaleString()} listed, ${s.n_found.toLocaleString()} found `
        + `(r > ${s.min_r} within ${s.n_groups.toLocaleString()} groups)`)
    if (s.n_related_all_cells != null) {
      lines.push(`  over all cells, without groups, ${s.n_related_all_cells.toLocaleString()} genes would pass`)
    }
  } else {
    lines.push(`${s.n_listed.toLocaleString()} listed genes flagged in .var['${s.var_column}']; no search for more`)
  }
  return lines
}

const cell = (v: number | null) => (v == null ? '' : v.toFixed(3))

/** The gene table as tab-separated text, for the clipboard or a file. */
export function geneTableTsv(genes: CellCycleGene[]): string {
  const rows = genes.map((g) => [
    g.gene, g.listed ?? '', cell(g.r_s), cell(g.r_g2m), cell(g.r_s_all), cell(g.r_g2m_all)].join('\t'))
  return ['gene\tlisted\tr_s_within_groups\tr_g2m_within_groups\tr_s_all_cells\tr_g2m_all_cells', ...rows].join('\n') + '\n'
}

/** The columns Highly Variable Genes leaves out, after the boolean .var
 *  columns were re-read. Until the user touches the pills, the cell-cycle
 *  flag is left out whenever it exists, so a run after the Cell cycle step
 *  excludes its genes without anyone remembering to ask; after a touch the
 *  picks stay, less any column that is gone. Idempotent (StrictMode). */
export function excludeColumnsAfterRefresh(selected: string[], available: string[], touched: boolean): string[] {
  if (!touched) return available.includes(CELL_CYCLE_VAR) ? [CELL_CYCLE_VAR] : []
  return selected.filter((c) => available.includes(c))
}

/** What an HVG run left out, for its result line. */
export function hvgExcludedText(nExcluded: number, columns: string[]): string {
  return `${nExcluded.toLocaleString()} gene${nExcluded === 1 ? '' : 's'} in ${columns.join(' or ')} `
    + `${nExcluded === 1 ? 'was' : 'were'} left out of the candidates.`
}
