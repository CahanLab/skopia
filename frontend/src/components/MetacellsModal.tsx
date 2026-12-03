/** Metacells: group highly similar cells and aggregate their profiles into a
 *  new dataset.
 *
 *  Two ways of grouping. By similarity (SuperCell's walktrap on the kNN graph
 *  the dataset already has, n / gamma groups, optionally kept inside a label
 *  such as the sample), or by annotation (one metacell per combination of
 *  labels: a pseudobulk). Either way the result opens in its own tab as an
 *  ordinary dataset, and the source gains only the membership column.
 *
 *  Label combinations differ in size by orders of magnitude, so by
 *  annotation the dialog shows the group sizes as soon as columns are
 *  picked and offers a floor, an equal number of cells per group and a
 *  common depth. The preview is the backend's own plan for the form as it
 *  stands (POST /api/metacells/groups), never a count made here.
 */

import { useCallback, useEffect, useMemo, useRef, useState } from 'react'
import { useStore } from '../store'
import { appendDataset, cancelTask, pollTask, refreshSchema } from '../hooks/useData'
import { nextSlotKey } from '../lib/datasetSlots'
import { indicesFromMask } from '../lib/cellSubsets'
import NumberInput from './NumberInput'
import TaskProgress from './TaskProgress'
import {
  expectedMetacells, gammaReason, groupsRequest, metacellBlocker, metacellGroupLines, metacellRequest,
  metacellSummaryLines, type MetacellGroups,
  type MetacellAggregation, type MetacellDefaults, type MetacellForm, type MetacellMode, type MetacellSummary,
} from '../lib/metacells'

const dark = {
  overlay: {
    position: 'fixed' as const, inset: 0, background: 'rgba(0,0,0,0.6)',
    display: 'flex', alignItems: 'center', justifyContent: 'center', zIndex: 1000,
  },
  panel: {
    background: '#16213e', border: '1px solid #0f3460', borderRadius: 8,
    width: 'min(600px, 94vw)', maxHeight: '90vh', display: 'flex',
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
    color: '#ddd', fontSize: 12, padding: '5px 8px', outline: 'none', width: 90,
  },
  select: {
    background: '#0f1625', border: '1px solid #0f3460', borderRadius: 4,
    color: '#ddd', fontSize: 12, padding: '5px 8px', outline: 'none',
  },
  hint: { fontSize: 11, color: '#888', marginBottom: 8, lineHeight: 1.45 },
  notice: { marginTop: 8, padding: '8px 10px', borderRadius: 4, fontSize: 11.5 },
  pre: {
    background: '#0a0f1a', borderRadius: 6, padding: '10px 12px',
    fontSize: 11.5, color: '#bbb', margin: 0, whiteSpace: 'pre-wrap' as const,
  },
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
}

const pill = (on: boolean) => ({
  padding: '3px 9px', borderRadius: 12, fontSize: 11.5, cursor: 'pointer',
  border: `1px solid ${on ? '#4ecdc4' : '#0f3460'}`,
  background: on ? 'rgba(78,205,196,0.18)' : '#0f1625',
  color: on ? '#bfeae6' : '#aaa',
})

const tab = (on: boolean) => ({
  flex: 1, padding: '7px 10px', fontSize: 12, cursor: 'pointer', borderRadius: 4,
  border: `1px solid ${on ? '#4ecdc4' : '#0f3460'}`,
  background: on ? 'rgba(78,205,196,0.15)' : 'transparent',
  color: on ? '#bfeae6' : '#aaa',
})

type GraphInfo = { key: string; label: string }

/** The floor a fresh dialog starts from; equals the backend's `min_cells`
 *  default (prepare_metacells), which a test pins to the route's. */
const DEFAULT_MIN_CELLS = 10

/** Ordered multi-pick over label columns: the order clicked is the order used. */
function ColumnPills({ columns, picked, onChange, testId }: {
  columns: string[]; picked: string[]; onChange: (next: string[]) => void; testId: string
}) {
  if (columns.length === 0) return <div style={dark.hint}>This dataset has no label columns.</div>
  return (
    <div style={{ display: 'flex', flexWrap: 'wrap', gap: 6, marginBottom: 8 }} data-testid={testId}>
      {columns.map((c) => {
        const at = picked.indexOf(c)
        return (
          <span key={c} style={pill(at >= 0)}
                onClick={() => onChange(at >= 0 ? picked.filter((p) => p !== c) : [...picked, c])}>
            {at >= 0 && picked.length > 1 ? `${at + 1}. ` : ''}{c}
          </span>
        )
      })}
    </div>
  )
}

export default function MetacellsModal() {
  const isOpen = useStore((s) => s.isMetacellsModalOpen)
  const setOpen = useStore((s) => s.setMetacellsModalOpen)
  const activeSlot = useStore((s) => s.activeSlot)
  const activeCellMask = useStore((s) => s.activeCellMask)
  const datasets = useStore((s) => s.datasets)
  const loadDatasetIntoSlot = useStore((s) => s.loadDatasetIntoSlot)
  const setActiveSlot = useStore((s) => s.setActiveSlot)
  const refreshObsSummaries = useStore((s) => s.refreshObsSummaries)

  const [mode, setMode] = useState<MetacellMode>('similarity')
  const [gamma, setGamma] = useState<number | null>(null)
  const [graphKey, setGraphKey] = useState('')
  const [within, setWithin] = useState<string[]>([])
  const [groupBy, setGroupBy] = useState<string[]>([])
  const [purityColumns, setPurityColumns] = useState<string[]>([])
  const [aggregation, setAggregation] = useState<MetacellAggregation>('auto')
  const [keyAdded, setKeyAdded] = useState('metacell')
  const [minCells, setMinCells] = useState(DEFAULT_MIN_CELLS)
  const [equalCells, setEqualCells] = useState(false)
  const [cellsPerGroup, setCellsPerGroup] = useState<number | null>(null)
  const [matchDepth, setMatchDepth] = useState(false)
  const [seed, setSeed] = useState(0)
  const [groups, setGroups] = useState<MetacellGroups | null>(null)
  const [groupsError, setGroupsError] = useState<string | null>(null)

  const [defaults, setDefaults] = useState<MetacellDefaults | null>(null)
  const [graphs, setGraphs] = useState<GraphInfo[]>([])
  const [busy, setBusy] = useState(false)
  const [taskId, setTaskId] = useState<string | null>(null)
  const [progress, setProgress] = useState<{ fraction: number | null; message: string | null; startedAt: number } | null>(null)
  const [error, setError] = useState<string | null>(null)
  const [summary, setSummary] = useState<MetacellSummary | null>(null)

  // The dataset and cell mask the tool was opened on. A finished run makes
  // the new dataset the active one while the modal still shows its summary,
  // so nothing below may follow activeSlot.
  const source = useRef<{ slot: typeof activeSlot; indices: number[] | null }>({ slot: activeSlot, indices: null })

  const close = useCallback(() => {
    if (busy) return
    setOpen(false)
  }, [busy, setOpen])

  // The modal never unmounts, so every open starts from a clean slate and
  // re-reads the dataset: the suggestion depends on the cells in the mask.
  useEffect(() => {
    if (!isOpen) return
    // An open that follows a finished run on this same mount keeps nothing.
    setError(null); setSummary(null); setProgress(null); setTaskId(null); setBusy(false)
    setDefaults(null); setGamma(null); setWithin([]); setGroupBy([]); setPurityColumns([])
    setGraphKey(''); setAggregation('auto'); setKeyAdded('metacell'); setMode('similarity')
    setMinCells(DEFAULT_MIN_CELLS); setEqualCells(false); setCellsPerGroup(null); setMatchDepth(false); setSeed(0)
    setGroups(null); setGroupsError(null)
    let stale = false
    const opened = useStore.getState()
    const slot = opened.activeSlot
    const indices = opened.activeCellMask ? indicesFromMask(opened.activeCellMask) : null
    source.current = { slot, indices }
    fetch(appendDataset('/api/metacells/defaults', slot), {
      method: 'POST', headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ active_cell_indices: indices }),
    })
      .then(async (res) => {
        const data = await res.json()
        if (!res.ok) throw new Error(data.detail || `HTTP ${res.status}`)
        return data as MetacellDefaults
      })
      .then((d) => {
        if (stale) return
        setDefaults(d)
        if (!d.has_graph) setMode('annotation')
      })
      .catch((e) => { if (!stale) setError((e as Error).message) })
    fetch(appendDataset('/api/scanpy/neighbor_graphs', slot))
      .then((res) => (res.ok ? res.json() : { graphs: [] }))
      .then((data) => { if (!stale) setGraphs(data.graphs || []) })
      .catch(() => { if (!stale) setGraphs([]) })
    return () => { stale = true }
  }, [isOpen])

  useEffect(() => {
    if (!isOpen) return
    const onKey = (e: KeyboardEvent) => { if (e.key === 'Escape') close() }
    window.addEventListener('keydown', onKey)
    return () => window.removeEventListener('keydown', onKey)
  }, [isOpen, close])

  const sums = defaults ? (aggregation === 'auto' ? defaults.aggregation : aggregation) === 'sum' : true

  // Depth matching thins counts, so a ticked box means nothing while the run
  // averages: the form carries it only when the run sums.
  const form: MetacellForm = useMemo(
    () => ({
      mode, gamma, graphKey, within, groupBy, purityColumns, aggregation, keyAdded,
      minCells, equalCells, cellsPerGroup, matchDepth: matchDepth && sums, seed,
    }),
    [mode, gamma, graphKey, within, groupBy, purityColumns, aggregation, keyAdded,
     minCells, equalCells, cellsPerGroup, matchDepth, sums, seed])

  // The group sizes and the plan for the form as it stands. Keyed on the
  // request body, so a change that does not alter the request (the column
  // name, a similarity option) does not refetch; reads the pinned source,
  // never activeSlot, for the reason given above.
  const groupsBody = isOpen && mode === 'annotation' && groupBy.length > 0 && !summary
    ? JSON.stringify(groupsRequest(form)) : null
  useEffect(() => {
    if (groupsBody === null) { setGroups(null); setGroupsError(null); return }
    let stale = false
    const timer = setTimeout(() => {
      const { slot, indices } = source.current
      fetch(appendDataset('/api/metacells/groups', slot), {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ ...JSON.parse(groupsBody), active_cell_indices: indices }),
      })
        .then(async (res) => {
          const data = await res.json()
          if (!res.ok) throw new Error(typeof data.detail === 'string' ? data.detail : `HTTP ${res.status}`)
          return data as MetacellGroups
        })
        .then((g) => { if (!stale) { setGroups(g); setGroupsError(null) } })
        .catch((e) => { if (!stale) { setGroups(null); setGroupsError((e as Error).message) } })
    }, 200)
    return () => { stale = true; clearTimeout(timer) }
  }, [groupsBody])

  const blocker = metacellBlocker(form, defaults, groups)

  const run = useCallback(async () => {
    const { slot: from, indices } = source.current
    setBusy(true); setError(null); setSummary(null)
    setProgress({ fraction: null, message: 'Starting…', startedAt: Date.now() })
    try {
      const slot = nextSlotKey(Object.keys(datasets))
      const res = await fetch(appendDataset('/api/metacells', from), {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ ...metacellRequest(form), active_cell_indices: indices, slot }),
      })
      const data = await res.json()
      if (!res.ok) throw new Error(data.detail || `HTTP ${res.status}`)
      setTaskId(data.task_id)
      const task = await pollTask(data.task_id, from, (s) => {
        setProgress((prev) => prev && {
          ...prev,
          fraction: typeof s.progress === 'number' ? s.progress : prev.fraction,
          message: s.message ?? prev.message,
        })
      })
      if (task.status === 'cancelled') return
      if (task.status === 'error') throw new Error(task.error || 'Building metacells failed')
      const result = task.result as { slot: string; metacells: MetacellSummary } & Record<string, unknown>
      const { slot: madeSlot, metacells, ...schema } = result
      // The source gained the membership column; refresh it while it is
      // still the active dataset, then show the new one.
      await refreshSchema(from)
      refreshObsSummaries()
      loadDatasetIntoSlot(madeSlot, schema as never)
      setActiveSlot(madeSlot)
      setSummary(metacells)
    } catch (e) {
      setError((e as Error).message)
    } finally {
      setBusy(false); setTaskId(null); setProgress(null)
    }
  }, [datasets, form, loadDatasetIntoSlot, setActiveSlot, refreshObsSummaries])

  const cancel = useCallback(() => {
    if (taskId) cancelTask(taskId, source.current.slot).catch(() => { /* the poll reports the outcome */ })
  }, [taskId])

  if (!isOpen) return null

  const columns = defaults?.label_columns ?? []
  const usedGamma = gamma ?? defaults?.suggested.gamma ?? 20
  const purityChoices = columns.filter((c) => !(mode === 'annotation' ? groupBy : within).includes(c))

  return (
    <div style={dark.overlay} onClick={close}>
      <div style={dark.panel} onClick={(e) => e.stopPropagation()}>
        <div style={dark.header}>
          <h2 style={dark.title}>Metacells</h2>
          <button style={dark.close} onClick={close}>&times;</button>
        </div>

        <div style={dark.body}>
          {summary ? (
            <>
              <div style={{ ...dark.notice, marginTop: 0, background: 'rgba(78,205,196,0.12)', color: '#bfeae6' }}>
                The metacells are a new dataset, open in its own tab. It has not been saved: use File → Save to keep it.
                {summary.aggregation === 'sum'
                  ? ' It holds summed raw counts, so start at Normalize as with any dataset.'
                  : ' It holds means of the matrix as it stood, so it is already on that scale.'}
              </div>
              <div style={dark.label}>Result</div>
              <pre style={dark.pre} data-testid="metacells-summary">{metacellSummaryLines(summary).join('\n')}</pre>
              <div style={{ ...dark.hint, marginTop: 10 }}>
                Each metacell carries n_cells. Metacells of very different size are not equally reliable; skopia's
                tests do not weight by size, so check that a result does not hinge on the smallest ones.
                {summary.balance?.cells_per_group != null
                  ? ' Each profile here is one random draw of its group: a different seed gives a different draw, and the spread between draws is the noise of this choice.'
                  : ''}
              </div>
            </>
          ) : (
            <>
              <div style={{ display: 'flex', gap: 8 }}>
                <button style={tab(mode === 'similarity')} onClick={() => setMode('similarity')} disabled={busy}>
                  By similarity
                </button>
                <button style={tab(mode === 'annotation')} onClick={() => setMode('annotation')} disabled={busy}>
                  By annotation
                </button>
              </div>
              <div style={{ ...dark.hint, marginTop: 8 }}>
                {mode === 'similarity'
                  ? 'Groups each cell with its nearest neighbors on the kNN graph (walktrap, as SuperCell does), so a metacell is a handful of near-identical cells.'
                  : 'One metacell per combination of the labels you pick, for example each cell type in each sample (a pseudobulk).'}
                {defaults && activeCellMask
                  ? ` Runs on the ${defaults.n_cells.toLocaleString()} cells in the cell mask.`
                  : ''}
              </div>

              {mode === 'similarity' ? (
                <>
                  <div style={dark.label}>Cells per metacell</div>
                  <div style={dark.row}>
                    <NumberInput style={dark.input} min={2} step={1} value={usedGamma} disabled={busy}
                                 data-testid="metacells-gamma"
                                 onChange={(e) => {
                                   const v = Number(e.target.value)
                                   setGamma(Number.isFinite(v) && v > 0 ? v : null)
                                 }} />
                    {defaults && (
                      <span style={{ color: '#888' }}>
                        about {expectedMetacells(defaults.n_cells, usedGamma).toLocaleString()} metacells
                      </span>
                    )}
                    {gamma != null && defaults && gamma !== defaults.suggested.gamma && (
                      <span style={{ ...pill(false), marginLeft: 'auto' }} onClick={() => setGamma(null)}>
                        use suggested
                      </span>
                    )}
                  </div>
                  {defaults && <div style={dark.hint}>{gammaReason(defaults)}</div>}

                  <div style={dark.label}>kNN graph</div>
                  <div style={dark.row}>
                    <select style={dark.select} value={graphKey} disabled={busy}
                            onChange={(e) => setGraphKey(e.target.value)}>
                      <option value="">
                        {defaults?.default_graph ? `Dataset default (${defaults.default_graph})` : 'Dataset default graph'}
                      </option>
                      {graphs.map((g) => <option key={g.key} value={g.key}>{g.label || g.key}</option>)}
                    </select>
                  </div>

                  <div style={dark.label}>Keep each metacell within (optional)</div>
                  <ColumnPills columns={columns} picked={within} onChange={setWithin} testId="metacells-within" />
                  <div style={dark.hint}>
                    No metacell will mix labels of these columns. Pick the sample when samples will be compared;
                    pick an annotation to keep cell types apart.
                  </div>
                </>
              ) : (
                <>
                  <div style={dark.label}>Group cells by</div>
                  <ColumnPills columns={columns} picked={groupBy} onChange={setGroupBy} testId="metacells-groupby" />
                  {groupBy.length > 0 && (
                    <div style={{ ...dark.hint, color: groupsError || groups?.error ? '#ff8fa3' : '#9fb8c9' }}
                         data-testid="metacells-groups">
                      {groupsError ?? (groups
                        ? [...metacellGroupLines(groups), ...(groups.error ? [groups.error] : [])].map((line, i) => (
                          <div key={i} style={i === 0 ? { color: '#9fb8c9' } : undefined}>{line}</div>
                        ))
                        : 'Counting the cells in each group…')}
                    </div>
                  )}

                  <div style={dark.label}>Group size</div>
                  <div style={dark.row}>
                    <span>Leave out groups under</span>
                    <NumberInput style={{ ...dark.input, width: 70 }} min={1} step={1} value={minCells} disabled={busy}
                                 data-testid="metacells-min-cells"
                                 onChange={(e) => {
                                   const v = Math.floor(Number(e.target.value))
                                   setMinCells(Number.isFinite(v) && v >= 1 ? v : 1)
                                 }} />
                    <span>cells</span>
                  </div>
                  <div style={dark.row}>
                    <label style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: 'pointer' }}>
                      <input type="checkbox" checked={equalCells} disabled={busy} data-testid="metacells-equal-cells"
                             onChange={(e) => setEqualCells(e.target.checked)} />
                      Same number of cells in every group
                    </label>
                    {equalCells && (
                      <>
                        <NumberInput style={{ ...dark.input, width: 70 }} min={1} step={1} disabled={busy}
                                     data-testid="metacells-cells-per-group"
                                     value={cellsPerGroup ?? groups?.cells_per_group ?? ''}
                                     onChange={(e) => {
                                       const v = Math.floor(Number(e.target.value))
                                       setCellsPerGroup(Number.isFinite(v) && v >= 1 ? v : null)
                                     }} />
                        <span>cells</span>
                        {cellsPerGroup != null && (
                          <span style={{ ...pill(false), marginLeft: 'auto' }} onClick={() => setCellsPerGroup(null)}>
                            use smallest group
                          </span>
                        )}
                      </>
                    )}
                  </div>
                  <div style={dark.hint}>
                    {equalCells
                      ? 'That many cells are drawn at random from each group, by default as many as the smallest group has; '
                        + 'a group with fewer is left out. The membership column marks the cells that went in.'
                      : 'Off, every cell of a group goes into its profile, so a group of 5 cells and one of 5,000 are '
                        + 'not equally deep or equally reliable.'}
                  </div>
                  <div style={dark.row}>
                    <label style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: sums ? 'pointer' : 'default',
                                    opacity: sums ? 1 : 0.5 }}>
                      <input type="checkbox" checked={matchDepth && sums} disabled={busy || !sums}
                             data-testid="metacells-match-depth"
                             onChange={(e) => setMatchDepth(e.target.checked)} />
                      Same total counts in every profile
                    </label>
                  </div>
                  <div style={dark.hint}>
                    {sums
                      ? 'Counts are removed at random from each summed profile until all match the shallowest, as if '
                        + 'each had been sequenced to that depth. Equal cells do not give equal depth: cell types '
                        + 'differ in RNA content and samples in sequencing depth.'
                      : 'Needs summed raw counts: this run averages the matrix.'}
                  </div>
                  {(equalCells || (matchDepth && sums)) && (
                    <div style={dark.row}>
                      <span>Seed</span>
                      <NumberInput style={{ ...dark.input, width: 70 }} min={0} step={1} value={seed} disabled={busy}
                                   data-testid="metacells-seed"
                                   onChange={(e) => {
                                     const v = Math.floor(Number(e.target.value))
                                     setSeed(Number.isFinite(v) && v >= 0 ? v : 0)
                                   }} />
                      <span style={{ color: '#888' }}>same seed, same cells and counts</span>
                    </div>
                  )}
                </>
              )}

              <div style={dark.label}>Aggregate</div>
              <div style={dark.row}>
                <select style={dark.select} value={aggregation} disabled={busy} data-testid="metacells-aggregation"
                        onChange={(e) => setAggregation(e.target.value as MetacellAggregation)}>
                  <option value="auto">
                    Automatic{defaults ? ` (${defaults.aggregation === 'sum' ? `sum of raw counts in ${defaults.counts_source === 'X' ? 'X' : `layer ${defaults.counts_source}`}` : 'mean of X: no raw counts found'})` : ''}
                  </option>
                  <option value="sum">Sum of raw counts</option>
                  <option value="mean">Mean of X as it stands</option>
                </select>
              </div>
              <div style={dark.hint}>
                {sums
                  ? 'Summed counts suit any downstream analysis: the new dataset is normalized like any other.'
                  : 'Means of the current matrix suit display and scoring. For differential expression, sum raw counts instead.'}
              </div>

              {purityChoices.length > 0 && (
                <>
                  <div style={dark.label}>Report purity for (optional)</div>
                  <ColumnPills columns={purityChoices} picked={purityColumns.filter((c) => purityChoices.includes(c))}
                               onChange={setPurityColumns} testId="metacells-purity" />
                  <div style={dark.hint}>
                    Every label column is carried over as each metacell's majority label. For these, the share of the
                    metacell's cells with that label is kept too.
                  </div>
                </>
              )}

              <div style={dark.label}>Membership column in this dataset</div>
              <div style={dark.row}>
                <input style={{ ...dark.input, width: 160 }} value={keyAdded} disabled={busy}
                       onChange={(e) => setKeyAdded(e.target.value)} />
                <span style={{ color: '#888' }}>each cell's metacell id</span>
              </div>
            </>
          )}

          {error && (
            <div style={{ ...dark.notice, background: 'rgba(233,69,96,0.15)', color: '#ff8fa3' }}>{error}</div>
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
              <button style={{ ...dark.primary, opacity: busy || blocker ? 0.5 : 1 }} data-testid="metacells-run"
                      onClick={run} disabled={busy || !!blocker} title={blocker ?? 'Build the metacells and open them in a new tab'}>
                {busy ? 'Building…' : blocker ?? 'Create metacell dataset'}
              </button>
            </>
          )}
        </div>
      </div>
    </div>
  )
}
