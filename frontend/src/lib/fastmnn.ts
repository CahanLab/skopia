/** fastMNN tool: request building and the text around its numbers.
 *
 *  The batches and the merge order shown before a run are the backend's own
 *  (POST /api/fastmnn/plan); nothing here counts cells or builds a tree. */

/** A merge order as nested pairs; the left side of each pair is the reference. */
export type MergeTree = string | MergeTree[]

export interface FastMnnBatch { label: string; n_cells: number; group: string | null }

export interface FastMnnPlan {
  n_cells: number
  n_genes: number
  label_columns: { name: string; n_labels: number }[]
  gene_columns: { name: string; n_genes: number }[]
  default_gene_subset: string | null
  layers: string[]
  /** null when the request skipped the matrix read (assess_scale false) */
  x_scale: string | null
  suggested_batch_key: string | null
  cell_subset: string | null
  default_key: string
  batches: FastMnnBatch[]
  groups: string[]
  merge_tree: MergeTree | null
  error: string | null
}

export interface FastMnnMerge {
  left: string[]
  right: string[]
  n_left_cells: number
  n_right_cells: number
  n_pairs: number
  batch_size: number | null
  skipped: boolean
  lost_var: Record<string, number | null>
}

export interface FastMnnSummary {
  embedding_name: string
  key_added: string
  batch_key: string
  group_key: string | null
  n_cells: number
  n_batches: number
  n_genes_used: number
  gene_subset_type: string
  d: number
  variance_explained: number
  batches: (FastMnnBatch & { max_lost_var: number | null })[]
  merges: FastMnnMerge[]
  merge_tree: MergeTree
  auto_merge: boolean
  notes: string[]
  cell_subset?: string
}

/** How the merge order is chosen: the batches as listed, a coarser column's
 *  groups first (a stage holding several samples), or by similarity. */
export type FastMnnOrderMode = 'listed' | 'grouped' | 'auto'

export interface FastMnnForm {
  batchKey: string
  orderMode: FastMnnOrderMode
  /** null = the column's own order */
  batchOrder: string[] | null
  groupKey: string
  /** null = the group column's own order */
  groupOrder: string[] | null
  /** a boolean .var column, or '' for every gene */
  genes: string
  k: number
  /** null = k neighbors whatever the batch size */
  propK: number | null
  d: number
  ndist: number
  cosNorm: boolean
  minBatchSkip: number
  /** '' = .X */
  layer: string
  keyAdded: string
}

/** batchelor's defaults; a backend test pins the same numbers. */
export const FASTMNN_DEFAULTS = { k: 20, d: 50, ndist: 3, minBatchSkip: 0 } as const

/** The share of a batch's variance removed in one merge above which the
 *  batchelor documentation says to look closer. */
export const LOST_VAR_CONCERN = 0.1

const num = (v: number) => Math.round(v).toLocaleString()
const pct = (v: number) => `${(v * 100).toFixed(v < 0.0995 ? 1 : 0)}%`

/** The run's gene set as the backend names it (`column:hvg`, `all`,
 *  `hvg (auto)`), in words. */
export function geneSubsetText(type: string): string {
  if (type === 'all') return 'every gene'
  if (type === 'gene_list') return 'a gene list'
  return type.replace(/^column:/, '')
}

/** ((s4 + s5) + s3) + (s2 + s1): each sum's left side is the reference. */
export function mergeTreeText(tree: MergeTree): string {
  const text = (node: MergeTree, top: boolean): string => {
    if (!Array.isArray(node)) return node
    const inner = node.map((child) => text(child, false)).join(' + ')
    return top ? inner : `(${inner})`
  }
  return text(tree, true)
}

/** A saved order applied to what the column holds now: saved labels still
 *  present keep their place, labels the order never saw go last. */
export function currentOrder(saved: readonly string[] | null, present: readonly string[]): string[] {
  if (!saved) return [...present]
  const have = new Set(present)
  const kept = saved.filter((label) => have.has(label))
  const seen = new Set(kept)
  return [...kept, ...present.filter((label) => !seen.has(label))]
}

/** The list with the item at `index` moved by `delta` places (clamped). */
export function moveItem<T>(list: readonly T[], index: number, delta: number): T[] {
  const to = Math.max(0, Math.min(list.length - 1, index + delta))
  if (index < 0 || index >= list.length || to === index) return [...list]
  const next = [...list]
  const [item] = next.splice(index, 1)
  next.splice(to, 0, item)
  return next
}

/** What the order part of a request says, shared by the preview and the run
 *  so the tree shown is the tree run. */
function orderFields(form: FastMnnForm): Record<string, unknown> {
  if (form.orderMode === 'auto') return { auto_merge: true }
  if (form.orderMode === 'grouped') {
    return {
      group_key: form.groupKey || null,
      ...(form.groupOrder ? { group_order: form.groupOrder } : {}),
    }
  }
  return form.batchOrder ? { merge_order: form.batchOrder } : {}
}

/** The POST /api/fastmnn/plan body (without the cell scope). */
export function planRequest(form: FastMnnForm): Record<string, unknown> {
  return { batch_key: form.batchKey || null, k: form.k, ...orderFields(form) }
}

/** The POST /api/fastmnn body (without the cell scope). */
export function fastMnnRequest(form: FastMnnForm): Record<string, unknown> {
  return {
    batch_key: form.batchKey,
    ...orderFields(form),
    k: form.k,
    prop_k: form.propK,
    d: form.d,
    ndist: form.ndist,
    cos_norm: form.cosNorm,
    min_batch_skip: form.minBatchSkip,
    ...(form.genes ? { gene_subset: form.genes } : { use_all_genes: true }),
    layer: form.layer || null,
    key_added: form.keyAdded.trim(),
  }
}

/** Why the form cannot run yet, or null. `plan` is the preview for the form
 *  as it stands. */
export function fastMnnBlocker(form: FastMnnForm, plan: FastMnnPlan | null): string | null {
  if (!plan) return 'Reading the dataset…'
  if (!form.batchKey) return 'Pick the column that names each cell\'s batch.'
  if (form.orderMode === 'grouped' && !form.groupKey) return 'Pick the column that groups the batches.'
  if (!(form.k >= 1)) return 'k must be at least 1.'
  if (!(form.d >= 2)) return 'At least 2 components are needed.'
  if (form.propK != null && !(form.propK > 0 && form.propK < 1)) return 'The share of cells must be between 0 and 1.'
  if (!(form.ndist > 0)) return 'The bandwidth must be positive.'
  if (!form.keyAdded.trim()) return 'The embedding needs a name.'
  return plan.error
}

/** A set of merged batches, short: one name, or the first and how many more. */
export function mergeSetLabel(labels: readonly string[]): string {
  if (labels.length <= 2) return labels.join(' + ')
  return `${labels[0]} + ${labels.length - 1} more`
}

/** The largest share of variance one merge removed from any batch in it. */
export function mergeMaxLost(merge: FastMnnMerge): number | null {
  const values = Object.values(merge.lost_var).filter((v): v is number => typeof v === 'number')
  return values.length ? Math.max(...values) : null
}

export function lostVarText(v: number | null): string {
  return v == null ? 'n/a' : pct(v)
}

/** What a finished run did, in lines. */
export function fastMnnSummaryLines(s: FastMnnSummary): string[] {
  const lines = [
    `${num(s.n_cells)} cells from ${num(s.n_batches)} batches of ${s.batch_key}`
      + (s.cell_subset ? ` (subset ${s.cell_subset})` : ''),
    `${s.d} components of a PCA on ${num(s.n_genes_used)} genes (${geneSubsetText(s.gene_subset_type)}), `
      + `holding ${pct(s.variance_explained)} of their variance`,
    `${s.auto_merge ? 'Merged, most similar first, as' : 'Merged as'} ${mergeTreeText(s.merge_tree)}`,
  ]
  const skipped = s.merges.filter((m) => m.skipped).length
  if (skipped) lines.push(`${skipped} merge${skipped > 1 ? 's' : ''} skipped: no consistent difference between the two sides`)
  const worst = s.batches.reduce<number | null>(
    (acc, b) => (b.max_lost_var == null ? acc : Math.max(acc ?? 0, b.max_lost_var)), null)
  if (worst != null) lines.push(`Largest share of a batch's variance removed in one merge: ${pct(worst)}`)
  lines.push(`Written to ${s.embedding_name}; the expression matrix is unchanged`)
  return lines
}
