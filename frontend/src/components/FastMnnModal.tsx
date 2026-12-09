/** fastMNN: integrate the batches of one dataset (the samples of a combined
 *  file, say) into a shared, batch-corrected PCA space.
 *
 *  The user picks the column naming each cell's batch and the order the
 *  batches are merged in: as listed, group by group (the samples of one
 *  developmental stage first, then the stages), or by similarity. The result
 *  is a new embedding, X_fastmnn, that Neighbors then reads; the expression
 *  matrix is not changed.
 *
 *  The batches, their sizes and the merge order shown are the backend's own
 *  plan for the form as it stands (POST /api/fastmnn/plan), never a count or
 *  a tree made here.
 */

import { useCallback, useEffect, useMemo, useRef, useState } from 'react'
import { useStore } from '../store'
import { appendDataset, cancelTask, pollTask, refreshSchema } from '../hooks/useData'
import { indicesFromMask } from '../lib/cellSubsets'
import NumberInput from './NumberInput'
import TaskProgress from './TaskProgress'
import {
  FASTMNN_DEFAULTS, LOST_VAR_CONCERN, currentOrder, fastMnnBlocker, fastMnnRequest, fastMnnSummaryLines,
  lostVarText, mergeMaxLost, mergeSetLabel, mergeTreeText, moveItem, planRequest,
  type FastMnnForm, type FastMnnOrderMode, type FastMnnPlan, type FastMnnSummary,
} from '../lib/fastmnn'

const dark = {
  overlay: {
    position: 'fixed' as const, inset: 0, background: 'rgba(0,0,0,0.6)',
    display: 'flex', alignItems: 'center', justifyContent: 'center', zIndex: 1000,
  },
  panel: {
    background: '#16213e', border: '1px solid #0f3460', borderRadius: 8,
    width: 'min(640px, 94vw)', maxHeight: '90vh', display: 'flex',
    flexDirection: 'column' as const, boxShadow: '0 8px 32px rgba(0,0,0,0.5)',
  },
  header: {
    display: 'flex', alignItems: 'center', justifyContent: 'space-between',
    padding: '12px 16px', borderBottom: '1px solid #0f3460',
  },
  title: { margin: 0, fontSize: 15, color: '#e94560', fontWeight: 600 },
  close: {
    background: 'transparent', border: 'none', color: '#888',
    fontSize: 20, cursor: 'pointer', lineHeight: 1,
  },
  body: { padding: '14px 16px', overflowY: 'auto' as const },
  label: {
    fontSize: 10, textTransform: 'uppercase' as const, letterSpacing: 0.6,
    color: '#666', marginBottom: 6, marginTop: 14,
  },
  row: { display: 'flex', alignItems: 'center', gap: 8, marginBottom: 8, fontSize: 12, color: '#ccc', flexWrap: 'wrap' as const },
  input: {
    background: '#0f1625', border: '1px solid #0f3460', borderRadius: 4,
    color: '#ddd', fontSize: 12, padding: '5px 8px', outline: 'none', width: 70,
  },
  select: {
    background: '#0f1625', border: '1px solid #0f3460', borderRadius: 4,
    color: '#ddd', fontSize: 12, padding: '5px 8px', outline: 'none', maxWidth: '100%',
  },
  hint: { fontSize: 11, color: '#888', marginBottom: 8, lineHeight: 1.45 },
  notice: { marginTop: 8, padding: '8px 10px', borderRadius: 4, fontSize: 11.5, lineHeight: 1.45 },
  pre: {
    background: '#0a0f1a', borderRadius: 6, padding: '10px 12px',
    fontSize: 11.5, color: '#bbb', margin: 0, whiteSpace: 'pre-wrap' as const,
  },
  list: {
    border: '1px solid #0f3460', borderRadius: 4, background: '#0f1625',
    maxHeight: 190, overflowY: 'auto' as const, marginBottom: 6,
  },
  listRow: {
    display: 'flex', alignItems: 'center', gap: 8, padding: '4px 8px',
    fontSize: 12, color: '#ccc', borderBottom: '1px solid #16213e',
  },
  arrow: {
    background: 'transparent', border: '1px solid #0f3460', borderRadius: 3, color: '#aaa',
    fontSize: 10, lineHeight: 1, padding: '2px 5px', cursor: 'pointer',
  },
  link: { color: '#4ecdc4', cursor: 'pointer', fontSize: 11 },
  actions: {
    display: 'flex', gap: 8, padding: '12px 16px', borderTop: '1px solid #0f3460',
  },
  primary: {
    flex: 1, padding: '8px 12px', borderRadius: 4, border: '1px solid #4ecdc4',
    background: '#4ecdc4', color: '#000', fontSize: 12, fontWeight: 600, cursor: 'pointer',
  },
  ghost: {
    flex: 1, padding: '8px 12px', borderRadius: 4, border: '1px solid #0f3460',
    background: 'transparent', color: '#aaa', fontSize: 12, cursor: 'pointer',
  },
  th: { textAlign: 'left' as const, fontWeight: 400, color: '#777', padding: '3px 8px 3px 0', fontSize: 10.5 },
  td: { padding: '3px 8px 3px 0', fontSize: 11.5, color: '#ccc', verticalAlign: 'top' as const },
}

const tab = (on: boolean) => ({
  flex: 1, padding: '7px 10px', fontSize: 12, cursor: 'pointer', borderRadius: 4,
  border: `1px solid ${on ? '#4ecdc4' : '#0f3460'}`,
  background: on ? 'rgba(78,205,196,0.15)' : 'transparent',
  color: on ? '#bfeae6' : '#aaa',
})

const ORDER_HINT: Record<FastMnnOrderMode, string> = {
  listed: 'The first batch is the reference; each next one is merged onto everything before it. '
    + 'Put first a large batch that holds every cell type, and keep batches that share cell types next to each other.',
  grouped: 'For batches nested in a coarser column, such as samples within developmental stages. The samples of a '
    + 'stage are merged first (largest first), then the stages in the order below, so each merge is between '
    + 'neighboring stages that share cell types. Pijuan-Sala et al. merged from the latest stage to the earliest.',
  auto: 'At every step the two sets with the most mutual nearest neighbors are merged. A sound choice when nothing '
    + 'orders the batches; for a time course use the stage order, since the most similar pair is not always the '
    + 'right one to start from. Slower: every pair of batches is searched first.',
}

/** A reorderable list: arrows on each row move it one place. */
function OrderList({ items, detail, onChange, disabled, testId }: {
  items: string[]; detail: (label: string) => string; onChange: (next: string[]) => void
  disabled: boolean; testId: string
}) {
  return (
    <div style={dark.list} data-testid={testId}>
      {items.map((label, i) => (
        <div key={label} style={dark.listRow}>
          <span style={{ color: '#666', width: 22, textAlign: 'right' }}>{i + 1}.</span>
          <span style={{ flex: 1, overflow: 'hidden', textOverflow: 'ellipsis', whiteSpace: 'nowrap' }} title={label}>
            {label}
          </span>
          <span style={{ color: '#888', fontSize: 11 }}>{detail(label)}</span>
          <button style={{ ...dark.arrow, opacity: i === 0 ? 0.3 : 1 }} disabled={disabled || i === 0}
                  title="Earlier" onClick={() => onChange(moveItem(items, i, -1))}>▲</button>
          <button style={{ ...dark.arrow, opacity: i === items.length - 1 ? 0.3 : 1 }}
                  disabled={disabled || i === items.length - 1}
                  title="Later" onClick={() => onChange(moveItem(items, i, 1))}>▼</button>
        </div>
      ))}
    </div>
  )
}

type Scope = { slot: string; indices: number[] | null; cellSubset: string | null }

export default function FastMnnModal() {
  const isOpen = useStore((s) => s.isFastMnnModalOpen)
  const setOpen = useStore((s) => s.setFastMnnModalOpen)

  const [batchKey, setBatchKey] = useState('')
  const [orderMode, setOrderMode] = useState<FastMnnOrderMode>('listed')
  const [batchOrder, setBatchOrder] = useState<string[] | null>(null)
  const [groupKey, setGroupKey] = useState('')
  const [groupOrder, setGroupOrder] = useState<string[] | null>(null)
  const [genes, setGenes] = useState('')
  const [k, setK] = useState<number>(FASTMNN_DEFAULTS.k)
  const [propK, setPropK] = useState<number | null>(null)
  const [d, setD] = useState<number>(FASTMNN_DEFAULTS.d)
  const [ndist, setNdist] = useState<number>(FASTMNN_DEFAULTS.ndist)
  const [cosNorm, setCosNorm] = useState(true)
  const [minBatchSkip, setMinBatchSkip] = useState<number>(FASTMNN_DEFAULTS.minBatchSkip)
  const [layer, setLayer] = useState('')
  const [keyAdded, setKeyAdded] = useState('fastmnn')
  const [showMore, setShowMore] = useState(false)

  const [plan, setPlan] = useState<FastMnnPlan | null>(null)
  const [busy, setBusy] = useState(false)
  const [taskId, setTaskId] = useState<string | null>(null)
  const [progress, setProgress] = useState<{ fraction: number | null; message: string | null; startedAt: number } | null>(null)
  const [error, setError] = useState<string | null>(null)
  const [summary, setSummary] = useState<FastMnnSummary | null>(null)

  // The dataset and cells the tool was opened on; nothing below follows
  // activeSlot, so switching tabs under an open dialog cannot redirect a run.
  const source = useRef<Scope>({ slot: 'primary', indices: null, cellSubset: null })

  const close = useCallback(() => {
    if (busy) return
    setOpen(false)
  }, [busy, setOpen])

  const fetchPlan = useCallback(async (body: Record<string, unknown>): Promise<FastMnnPlan> => {
    const { slot, indices, cellSubset } = source.current
    const res = await fetch(appendDataset('/api/fastmnn/plan', slot), {
      method: 'POST', headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        ...body,
        ...(cellSubset ? { cell_subset: cellSubset } : { active_cell_indices: indices }),
      }),
    })
    const data = await res.json()
    if (!res.ok) throw new Error(typeof data.detail === 'string' ? data.detail : `HTTP ${res.status}`)
    return data as FastMnnPlan
  }, [])

  // The modal never unmounts, so every open starts from a clean slate and
  // re-reads the dataset: the batches depend on the cells in the mask.
  useEffect(() => {
    if (!isOpen) return
    setError(null); setSummary(null); setProgress(null); setTaskId(null); setBusy(false)
    setPlan(null); setBatchKey(''); setOrderMode('listed'); setBatchOrder(null); setGroupKey(''); setGroupOrder(null)
    setGenes(''); setK(FASTMNN_DEFAULTS.k); setPropK(null); setD(FASTMNN_DEFAULTS.d); setNdist(FASTMNN_DEFAULTS.ndist)
    setCosNorm(true); setMinBatchSkip(FASTMNN_DEFAULTS.minBatchSkip); setLayer(''); setKeyAdded('fastmnn')
    setShowMore(false)
    let stale = false
    const opened = useStore.getState()
    const masked = !!opened.activeCellMask
    source.current = {
      slot: opened.activeSlot,
      // A saved subset scopes by name, so its embedding gets the subset's
      // own key; an unsaved mask scopes by its cells.
      cellSubset: masked && opened.activeSubsetName ? opened.activeSubsetName : null,
      indices: masked && !opened.activeSubsetName ? indicesFromMask(opened.activeCellMask!) : null,
    }
    fetchPlan({})
      .then((p) => {
        if (stale) return
        setPlan(p)
        setBatchKey(p.suggested_batch_key ?? '')
        setGenes(p.default_gene_subset ?? '')
        setKeyAdded(p.default_key)
      })
      .catch((e) => { if (!stale) setError((e as Error).message) })
    return () => { stale = true }
  }, [isOpen, fetchPlan])

  useEffect(() => {
    if (!isOpen) return
    const onKey = (e: KeyboardEvent) => { if (e.key === 'Escape') close() }
    window.addEventListener('keydown', onKey)
    return () => window.removeEventListener('keydown', onKey)
  }, [isOpen, close])

  const form: FastMnnForm = useMemo(
    () => ({ batchKey, orderMode, batchOrder, groupKey, groupOrder, genes, k, propK, d, ndist, cosNorm,
             minBatchSkip, layer, keyAdded }),
    [batchKey, orderMode, batchOrder, groupKey, groupOrder, genes, k, propK, d, ndist, cosNorm,
     minBatchSkip, layer, keyAdded])

  // The batches and the merge order for the form as it stands. Keyed on the
  // request body, so an edit that does not alter the plan (the genes, the
  // name) does not refetch. A grouped form waits for its group column.
  const waitingForGroup = orderMode === 'grouped' && !groupKey
  const planBody = isOpen && batchKey && !summary
    ? JSON.stringify(planRequest(waitingForGroup ? { ...form, orderMode: 'listed', batchOrder: null } : form))
    : null
  useEffect(() => {
    if (planBody === null) return
    let stale = false
    const timer = setTimeout(() => {
      // The matrix scale was read when the dialog opened and cannot have
      // changed under it; reading it again is most of this request's time.
      fetchPlan({ ...JSON.parse(planBody), assess_scale: false })
        .then((p) => { if (!stale) { setPlan((prev) => ({ ...p, x_scale: prev?.x_scale ?? null })); setError(null) } })
        .catch((e) => { if (!stale) setError((e as Error).message) })
    }, 200)
    return () => { stale = true; clearTimeout(timer) }
  }, [planBody, fetchPlan])

  const blocker = fastMnnBlocker(form, plan)

  const run = useCallback(async () => {
    const { slot, indices, cellSubset } = source.current
    setBusy(true); setError(null); setSummary(null)
    setProgress({ fraction: null, message: 'Starting…', startedAt: Date.now() })
    try {
      const res = await fetch(appendDataset('/api/fastmnn', slot), {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          ...fastMnnRequest(form),
          ...(cellSubset ? { cell_subset: cellSubset } : { active_cell_indices: indices }),
        }),
      })
      const data = await res.json()
      if (!res.ok) throw new Error(typeof data.detail === 'string' ? data.detail : `HTTP ${res.status}`)
      setTaskId(data.task_id)
      const task = await pollTask(data.task_id, slot, (s) => {
        setProgress((prev) => prev && {
          ...prev,
          fraction: typeof s.progress === 'number' ? s.progress : prev.fraction,
          message: s.message ?? prev.message,
        })
      })
      if (task.status === 'cancelled') return
      if (task.status === 'error') throw new Error(task.error || 'Integration failed')
      // The new embedding, and its place in the Neighbors PC-source list.
      await refreshSchema(slot)
      setSummary(task.result as unknown as FastMnnSummary)
    } catch (e) {
      setError((e as Error).message)
    } finally {
      setBusy(false); setTaskId(null); setProgress(null)
    }
  }, [form])

  const cancel = useCallback(() => {
    if (taskId) cancelTask(taskId, source.current.slot).catch(() => { /* the poll reports the outcome */ })
  }, [taskId])

  if (!isOpen) return null

  const columns = plan?.label_columns ?? []
  const batches = plan?.batches ?? []
  const sizeOf = new Map(batches.map((b) => [b.label, b.n_cells]))
  const batchLabels = batches.map((b) => b.label)
  const listed = currentOrder(batchOrder, batchLabels)
  const groups = currentOrder(groupOrder, plan?.groups ?? [])
  const groupDetail = (g: string) => {
    const members = batches.filter((b) => b.group === g).sort((a, b) => b.n_cells - a.n_cells)
    return `${mergeSetLabel(members.map((b) => b.label))} · ${members.reduce((n, b) => n + b.n_cells, 0).toLocaleString()} cells`
  }
  const notLog = plan && !layer && (plan.x_scale === 'raw_counts' || plan.x_scale === 'normalized_linear')
  const scopeNote = plan && (source.current.cellSubset
    ? ` Runs on the ${plan.n_cells.toLocaleString()} cells of the subset ${source.current.cellSubset}.`
    : source.current.indices ? ` Runs on the ${plan.n_cells.toLocaleString()} cells in the cell mask.` : '')

  return (
    <div style={dark.overlay} onClick={close}>
      <div style={dark.panel} onClick={(e) => e.stopPropagation()}>
        <div style={dark.header}>
          <h2 style={dark.title}>Integrate batches (fastMNN)</h2>
          <button style={dark.close} onClick={close}>&times;</button>
        </div>

        <div style={dark.body}>
          {summary ? (
            <>
              <div style={{ ...dark.notice, marginTop: 0, background: 'rgba(78,205,196,0.12)', color: '#bfeae6' }}>
                Next: Analyze → Cells → Neighbors. Its PC source now starts on {summary.embedding_name}; then UMAP and
                Leiden as usual. Color the new UMAP by {summary.batch_key} to see the batches mix, and by a marker
                gene to check that cell types are still apart.
              </div>
              <div style={dark.label}>Result</div>
              <pre style={dark.pre} data-testid="fastmnn-summary">{fastMnnSummaryLines(summary).join('\n')}</pre>
              {summary.notes.map((note, i) => (
                <div key={i} style={{ ...dark.notice, background: 'rgba(233,162,59,0.14)', color: '#f0c987' }}
                     data-testid="fastmnn-note">{note}</div>
              ))}

              <div style={dark.label}>Merges, in the order performed</div>
              <table style={{ borderCollapse: 'collapse', width: '100%' }} data-testid="fastmnn-merges">
                <thead>
                  <tr>
                    <th style={dark.th}>Reference</th>
                    <th style={dark.th}>Merged onto it</th>
                    <th style={dark.th}>Pairs</th>
                    <th style={dark.th}>Agreement</th>
                    <th style={dark.th}>Variance lost</th>
                  </tr>
                </thead>
                <tbody>
                  {summary.merges.map((m, i) => {
                    const lost = mergeMaxLost(m)
                    return (
                      <tr key={i}>
                        <td style={dark.td} title={m.left.join(', ')}>
                          {mergeSetLabel(m.left)} <span style={{ color: '#777' }}>({m.n_left_cells.toLocaleString()})</span>
                        </td>
                        <td style={dark.td} title={m.right.join(', ')}>
                          {mergeSetLabel(m.right)} <span style={{ color: '#777' }}>({m.n_right_cells.toLocaleString()})</span>
                        </td>
                        <td style={dark.td}>{m.n_pairs.toLocaleString()}</td>
                        <td style={dark.td}>{m.batch_size == null ? 'n/a' : m.batch_size.toFixed(2)}{m.skipped ? ' (skipped)' : ''}</td>
                        <td style={{ ...dark.td, color: lost != null && lost > LOST_VAR_CONCERN ? '#f0c987' : '#ccc' }}
                            title={Object.entries(m.lost_var).map(([b, v]) => `${b}: ${lostVarText(v)}`).join('\n')}>
                          {lostVarText(lost)}
                        </td>
                      </tr>
                    )
                  })}
                </tbody>
              </table>
              <div style={{ ...dark.hint, marginTop: 10 }}>
                Pairs are the mutual nearest neighbors found between the two sides. Agreement (batchelor's batch.size)
                is near 1 when their differences point the same way and near 0 when they do not (no consistent batch
                difference). Variance lost (lost.var) is the largest share of any one batch's variance that lay along the batch difference
                and was removed (hover for each batch); above {LOST_VAR_CONCERN * 100}% look closer, because it
                means the two sides differed in more than batch.
              </div>
            </>
          ) : (
            <>
              <div style={{ ...dark.hint, marginTop: 0 }}>
                Finds cells that are each other's nearest neighbors across batches and moves each batch onto the
                others in a shared PCA space, so the same cell type from different samples sits together. Reads
                log-normalized expression; writes a new embedding and changes nothing else.{scopeNote}
              </div>

              <div style={dark.label}>Batch column</div>
              <div style={dark.row}>
                <select style={dark.select} value={batchKey} disabled={busy || !plan} data-testid="fastmnn-batch-key"
                        onChange={(e) => {
                          setBatchKey(e.target.value); setBatchOrder(null); setGroupOrder(null)
                          if (e.target.value === groupKey) setGroupKey('')
                        }}>
                  <option value="">{plan ? 'Pick a column…' : 'Reading the dataset…'}</option>
                  {columns.map((c) => <option key={c.name} value={c.name}>{c.name} ({c.n_labels} labels)</option>)}
                </select>
                <span style={{ color: '#888' }}>which sample, run or donor each cell came from</span>
              </div>
              {plan && !batchKey && (
                <div style={dark.hint} data-testid="fastmnn-batch-hint">
                  Only label columns are listed. Sample numbers stored as numbers are not: convert that column to
                  categorical in the .obs manager first.
                </div>
              )}

              {batchKey && (
                <>
                  <div style={dark.label}>Merge order</div>
                  <div style={{ display: 'flex', gap: 8 }}>
                    <button style={tab(orderMode === 'listed')} disabled={busy} data-testid="fastmnn-mode-listed"
                            onClick={() => setOrderMode('listed')}>As listed</button>
                    <button style={tab(orderMode === 'grouped')} disabled={busy} data-testid="fastmnn-mode-grouped"
                            onClick={() => setOrderMode('grouped')}>Group by group</button>
                    <button style={tab(orderMode === 'auto')} disabled={busy} data-testid="fastmnn-mode-auto"
                            onClick={() => setOrderMode('auto')}>Automatic</button>
                  </div>
                  <div style={{ ...dark.hint, marginTop: 8 }}>{ORDER_HINT[orderMode]}</div>

                  {orderMode === 'grouped' && columns.length < 2 && (
                    <div style={{ ...dark.hint, color: '#f0c987' }} data-testid="fastmnn-no-group-column">
                      This dataset has no other label column. With one batch per stage, use As listed and put the
                      batches in stage order; otherwise add a column (for example stage) in the Cells panel first.
                    </div>
                  )}
                  {orderMode === 'grouped' && columns.length >= 2 && (
                    <div style={dark.row}>
                      <span>Group the batches by</span>
                      <select style={dark.select} value={groupKey} disabled={busy} data-testid="fastmnn-group-key"
                              onChange={(e) => { setGroupKey(e.target.value); setGroupOrder(null) }}>
                        <option value="">Pick a column…</option>
                        {columns.filter((c) => c.name !== batchKey).map((c) => (
                          <option key={c.name} value={c.name}>{c.name} ({c.n_labels} labels)</option>
                        ))}
                      </select>
                    </div>
                  )}

                  {orderMode === 'listed' && batches.length > 0 && (
                    <>
                      <OrderList items={listed} disabled={busy} testId="fastmnn-batch-order"
                                 detail={(b) => `${(sizeOf.get(b) ?? 0).toLocaleString()} cells`}
                                 onChange={setBatchOrder} />
                      <div style={{ ...dark.row, gap: 14 }}>
                        <span style={dark.link} onClick={() => setBatchOrder(null)}>column order</span>
                        <span style={dark.link} onClick={() => setBatchOrder([...listed].reverse())}>reverse</span>
                        <span style={dark.link} onClick={() => setBatchOrder(
                          [...batchLabels].sort((a, b) => (sizeOf.get(b) ?? 0) - (sizeOf.get(a) ?? 0)))}>
                          largest first
                        </span>
                      </div>
                    </>
                  )}
                  {orderMode === 'grouped' && groupKey && groups.length > 0 && (
                    <>
                      <OrderList items={groups} disabled={busy} testId="fastmnn-group-order"
                                 detail={groupDetail} onChange={setGroupOrder} />
                      <div style={{ ...dark.row, gap: 14 }}>
                        <span style={dark.link} onClick={() => setGroupOrder(null)}>column order</span>
                        <span style={dark.link} onClick={() => setGroupOrder([...groups].reverse())}>reverse</span>
                      </div>
                    </>
                  )}
                  {orderMode === 'auto' && batches.length > 0 && (
                    <div style={dark.hint} data-testid="fastmnn-batch-count">
                      {batches.length} batches, {Math.min(...batches.map((b) => b.n_cells)).toLocaleString()} to{' '}
                      {Math.max(...batches.map((b) => b.n_cells)).toLocaleString()} cells each.
                    </div>
                  )}
                  {plan?.merge_tree && !waitingForGroup && (
                    <div style={{ ...dark.hint, color: '#9fb8c9' }} data-testid="fastmnn-tree">
                      Merges as {mergeTreeText(plan.merge_tree)}. The left side of each + stays put; the right side is
                      moved onto it.
                    </div>
                  )}
                  {plan?.error && (
                    <div style={{ ...dark.hint, color: '#ff8fa3' }} data-testid="fastmnn-plan-error">{plan.error}</div>
                  )}
                </>
              )}

              <div style={dark.label}>Genes</div>
              <div style={dark.row}>
                <select style={dark.select} value={genes} disabled={busy || !plan} data-testid="fastmnn-genes"
                        onChange={(e) => setGenes(e.target.value)}>
                  {(plan?.gene_columns ?? []).map((c) => (
                    <option key={c.name} value={c.name}>{c.name} ({c.n_genes.toLocaleString()} genes)</option>
                  ))}
                  <option value="">All genes{plan ? ` (${plan.n_genes.toLocaleString()})` : ''}</option>
                </select>
              </div>
              <div style={dark.hint}>
                {plan && !plan.default_gene_subset
                  ? 'No highly variable genes are marked. Running Highly Variable Genes first, within each batch '
                    + '(Detect within groups of) with the union column, gives the PCA less noise to fit.'
                  : 'Highly variable genes found within each batch and pooled (the union column of Highly Variable '
                    + 'Genes) suit integration: a gene variable in one batch only still counts.'}
              </div>
              {notLog && (
                <div style={{ ...dark.notice, background: 'rgba(233,162,59,0.14)', color: '#f0c987' }}
                     data-testid="fastmnn-scale">
                  X does not look log-normalized. Run Normalize Total and Log1p first{plan.layers.length ? ', or pick a layer below' : ''}.
                </div>
              )}

              <div style={dark.label}>Settings</div>
              <div style={dark.row}>
                <span>Components</span>
                <NumberInput style={dark.input} min={2} step={1} value={d} disabled={busy} data-testid="fastmnn-d"
                             onChange={(e) => { const v = Math.floor(Number(e.target.value)); setD(Number.isFinite(v) ? v : 0) }} />
                <span style={{ marginLeft: 12 }}>Neighbors (k)</span>
                <NumberInput style={dark.input} min={1} step={1} value={k} disabled={busy} data-testid="fastmnn-k"
                             onChange={(e) => { const v = Math.floor(Number(e.target.value)); setK(Number.isFinite(v) ? v : 0) }} />
                <span style={{ ...dark.link, marginLeft: 'auto' }} onClick={() => setShowMore((v) => !v)}
                      data-testid="fastmnn-more">
                  {showMore ? 'fewer settings' : 'more settings'}
                </span>
              </div>
              <div style={dark.hint}>
                k is roughly the smallest group of shared cells a batch is expected to hold. Raise it when the same
                cell type stays split by batch; lower it when distinct cell types get pulled together.
              </div>
              {showMore && (
                <>
                  <div style={dark.row}>
                    <label style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: 'pointer' }}>
                      <input type="checkbox" checked={propK != null} disabled={busy} data-testid="fastmnn-propk-on"
                             onChange={(e) => setPropK(e.target.checked ? 0.05 : null)} />
                      Scale k with batch size:
                    </label>
                    {propK != null && (
                      <>
                        <NumberInput style={dark.input} min={0} max={1} step={0.01} value={propK} disabled={busy}
                                     onChange={(e) => { const v = Number(e.target.value); setPropK(Number.isFinite(v) ? v : 0) }} />
                        <span style={{ color: '#888' }}>of each side's cells, never fewer than k</span>
                      </>
                    )}
                  </div>
                  <div style={dark.row}>
                    <label style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: 'pointer' }}>
                      <input type="checkbox" checked={cosNorm} disabled={busy}
                             onChange={(e) => setCosNorm(e.target.checked)} />
                      Cosine-normalize each cell
                    </label>
                    <span style={{ color: '#888' }}>puts batches normalized separately on one scale</span>
                  </div>
                  <div style={dark.row}>
                    <span>Smoothing bandwidth</span>
                    <NumberInput style={dark.input} min={0.1} step={0.5} value={ndist} disabled={busy}
                                 onChange={(e) => { const v = Number(e.target.value); setNdist(Number.isFinite(v) ? v : 0) }} />
                    <span style={{ color: '#888' }}>× the distance to a cell's middle paired neighbor</span>
                  </div>
                  <div style={dark.row}>
                    <span>Skip a merge when agreement is under</span>
                    <NumberInput style={dark.input} min={0} step={0.05} value={minBatchSkip} disabled={busy}
                                 onChange={(e) => { const v = Number(e.target.value); setMinBatchSkip(Number.isFinite(v) && v >= 0 ? v : 0) }} />
                    <span style={{ color: '#888' }}>0 never skips</span>
                  </div>
                  {plan && plan.layers.length > 0 && (
                    <div style={dark.row}>
                      <span>Read expression from</span>
                      <select style={dark.select} value={layer} disabled={busy} data-testid="fastmnn-layer"
                              onChange={(e) => setLayer(e.target.value)}>
                        <option value="">.X</option>
                        {plan.layers.map((name) => <option key={name} value={name}>layer {name}</option>)}
                      </select>
                    </div>
                  )}
                  <div style={dark.row}>
                    <span>Embedding name</span>
                    <span style={{ color: '#888' }}>X_</span>
                    <input style={{ ...dark.input, width: 160 }} value={keyAdded} disabled={busy}
                           data-testid="fastmnn-key" onChange={(e) => setKeyAdded(e.target.value)} />
                    <span style={{ color: '#888' }}>a run under an existing name replaces it</span>
                  </div>
                </>
              )}
            </>
          )}

          {error && (
            <div style={{ ...dark.notice, background: 'rgba(233,69,96,0.15)', color: '#ff8fa3' }}
                 data-testid="fastmnn-error">{error}</div>
          )}
          {busy && progress && (
            <div style={{ marginTop: 10 }}>
              <TaskProgress progress={progress.fraction} message={progress.message} startedAt={progress.startedAt} />
            </div>
          )}
        </div>

        <div style={dark.actions}>
          {summary ? (
            <button style={dark.primary} onClick={close}>Close</button>
          ) : (
            <>
              <button style={dark.ghost} onClick={busy ? cancel : close}>{busy ? 'Cancel' : 'Close'}</button>
              <button style={{ ...dark.primary, opacity: busy || blocker ? 0.5 : 1 }} data-testid="fastmnn-run"
                      onClick={run} disabled={busy || !!blocker}
                      title={blocker ?? 'Integrate the batches into a new embedding'}>
                {/* The plan's own objection is already shown in the form. */}
                {busy ? 'Integrating…' : blocker && blocker !== plan?.error ? blocker : 'Integrate'}
              </button>
            </>
          )}
        </div>
      </div>
    </div>
  )
}
