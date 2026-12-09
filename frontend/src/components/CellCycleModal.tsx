/** Cell cycle: score every cell for S and G2/M and flag the genes that follow
 *  the scores, so the division program can be kept out of feature selection.
 *
 *  The method is cryten's (backend/skopia/cell_cycle.py). The step writes
 *  scores and a phase to .obs and a True/False flag to .var; it regresses
 *  nothing out and removes no gene. Highly Variable Genes then leaves the
 *  flagged genes out, and PCA and fastMNN follow through the HVG column.
 *
 *  Which gene lists a run would read, and how many of their genes these
 *  cells express, is the backend's own answer for the form as it stands
 *  (POST /api/cell_cycle/plan), never a count made here.
 */

import { useCallback, useEffect, useMemo, useRef, useState } from 'react'
import { useStore } from '../store'
import { appendDataset, cancelTask, colorByColumn, pollTask, refreshSchema } from '../hooks/useData'
import { indicesFromMask } from '../lib/cellSubsets'
import NumberInput from './NumberInput'
import TaskProgress from './TaskProgress'
import {
  CELL_CYCLE_DEFAULTS, CELL_CYCLE_VAR, cellCycleBlocker, cellCycleRequest, cellCycleSummaryLines,
  geneTableTsv, listSourceText, listsRequest, toggleColumn,
  type CellCycleForm, type CellCycleListMode, type CellCyclePlan, type CellCycleSummary,
} from '../lib/cellCycle'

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
  link: { color: '#4ecdc4', cursor: 'pointer', fontSize: 11, background: 'transparent', border: 'none', padding: 0 },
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
  th: { textAlign: 'left' as const, fontWeight: 400, color: '#777', padding: '3px 10px 3px 0', fontSize: 10.5,
        position: 'sticky' as const, top: 0, background: '#0f1625' },
  td: { padding: '2px 10px 2px 0', fontSize: 11.5, color: '#ccc' },
}

const pill = (on: boolean) => ({
  padding: '4px 10px', fontSize: 11, borderRadius: 12, cursor: 'pointer',
  background: on ? '#4ecdc4' : '#0f1625', color: on ? '#000' : '#aaa',
  border: `1px solid ${on ? '#4ecdc4' : '#0f3460'}`,
})

const r = (v: number | null) => (v == null ? '' : v.toFixed(2))

type Scope = { slot: string; indices: number[] | null }

export default function CellCycleModal() {
  const isOpen = useStore((s) => s.isCellCycleModalOpen)
  const setOpen = useStore((s) => s.setCellCycleModalOpen)
  const setScanpyModalOpen = useStore((s) => s.setScanpyModalOpen)

  const [listMode, setListMode] = useState<CellCycleListMode>('species')
  const [species, setSpecies] = useState('')
  const [sColumn, setSColumn] = useState('')
  const [g2mColumn, setG2mColumn] = useState('')
  const [findGenes, setFindGenes] = useState(true)
  const [minR, setMinR] = useState<number>(CELL_CYCLE_DEFAULTS.minR)
  const [autoGroups, setAutoGroups] = useState(true)
  const [groupColumns, setGroupColumns] = useState<string[]>([])
  const [resolution, setResolution] = useState<number>(CELL_CYCLE_DEFAULTS.resolution)
  const [varColumn, setVarColumn] = useState<string>(CELL_CYCLE_VAR)
  const [showMore, setShowMore] = useState(false)

  const [plan, setPlan] = useState<CellCyclePlan | null>(null)
  const [busy, setBusy] = useState(false)
  const [taskId, setTaskId] = useState<string | null>(null)
  const [progress, setProgress] = useState<{ fraction: number | null; message: string | null; startedAt: number } | null>(null)
  const [error, setError] = useState<string | null>(null)
  const [summary, setSummary] = useState<CellCycleSummary | null>(null)
  const [copied, setCopied] = useState(false)

  // The dataset and cells the tool was opened on; nothing below follows
  // activeSlot, so switching tabs under an open dialog cannot redirect a run.
  const source = useRef<Scope>({ slot: 'primary', indices: null })
  // The lists request the plan on screen answers.
  const answeredKey = useRef<string | null>(null)

  const close = useCallback(() => {
    if (busy) return
    setOpen(false)
  }, [busy, setOpen])

  const fetchPlan = useCallback(async (body: Record<string, unknown>): Promise<CellCyclePlan> => {
    const { slot, indices } = source.current
    const res = await fetch(appendDataset('/api/cell_cycle/plan', slot), {
      method: 'POST', headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ ...body, active_cell_indices: indices }),
    })
    const data = await res.json()
    if (!res.ok) throw new Error(typeof data.detail === 'string' ? data.detail : `HTTP ${res.status}`)
    return data as CellCyclePlan
  }, [])

  // The modal never unmounts, so every open starts from a clean slate and
  // re-reads the dataset: the detected genes depend on the cells in the mask.
  useEffect(() => {
    if (!isOpen) return
    setError(null); setSummary(null); setProgress(null); setTaskId(null); setBusy(false); setCopied(false)
    setPlan(null); setListMode('species'); setSpecies(''); setSColumn(''); setG2mColumn('')
    setFindGenes(true); setMinR(CELL_CYCLE_DEFAULTS.minR); setAutoGroups(true); setGroupColumns([])
    setResolution(CELL_CYCLE_DEFAULTS.resolution); setVarColumn(CELL_CYCLE_VAR); setShowMore(false)
    answeredKey.current = JSON.stringify(listsRequest({ listMode: 'species', species: '', sColumn: '', g2mColumn: '' }))
    let stale = false
    const opened = useStore.getState()
    source.current = {
      slot: opened.activeSlot,
      indices: opened.activeCellMask ? indicesFromMask(opened.activeCellMask) : null,
    }
    fetchPlan({})
      .then((p) => {
        if (stale) return
        setPlan(p)
        setGroupColumns(p.suggested_group_columns)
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

  const form: CellCycleForm = useMemo(
    () => ({ listMode, species, sColumn, g2mColumn, findGenes, minR, autoGroups, groupColumns, resolution, varColumn }),
    [listMode, species, sColumn, g2mColumn, findGenes, minR, autoGroups, groupColumns, resolution, varColumn])

  // Only the choice of lists changes the plan, so only it refetches. Column
  // mode waits for both columns: one alone is a refusal, not a question.
  const listsReady = listMode === 'species' || (!!sColumn && !!g2mColumn && sColumn !== g2mColumn)
  const listsKey = isOpen && plan && !summary && listsReady
    ? JSON.stringify(listsRequest({ listMode, species, sColumn, g2mColumn }))
    : null
  useEffect(() => {
    // The opening fetch answered the untouched form; ask again only when
    // the choice of lists differs from the one last answered.
    if (listsKey === null || listsKey === answeredKey.current) return
    answeredKey.current = listsKey
    let stale = false
    const timer = setTimeout(() => {
      fetchPlan(JSON.parse(listsKey))
        .then((p) => { if (!stale) { setPlan(p); setError(null) } })
        .catch((e) => { if (!stale) setError((e as Error).message) })
    }, 200)
    return () => { stale = true; clearTimeout(timer) }
  }, [listsKey, fetchPlan])

  const blocker = cellCycleBlocker(form, plan)

  const run = useCallback(async () => {
    const { slot, indices } = source.current
    setBusy(true); setError(null); setSummary(null)
    setProgress({ fraction: null, message: 'Starting…', startedAt: Date.now() })
    try {
      const res = await fetch(appendDataset('/api/cell_cycle', slot), {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ ...cellCycleRequest(form), active_cell_indices: indices }),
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
      if (task.status === 'error') throw new Error(task.error || 'Cell cycle scoring failed')
      // New .obs columns need both channels: the schema and the column lists.
      await refreshSchema(slot)
      useStore.getState().refreshObsSummaries()
      setSummary(task.result as unknown as CellCycleSummary)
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

  const labelColumns = plan?.label_columns ?? []
  const geneColumns = plan?.gene_columns ?? []
  const notLog = plan && (plan.x_scale === 'raw_counts' || plan.x_scale === 'normalized_linear')
  const scopeNote = plan && source.current.indices
    ? ` Runs on the ${plan.n_cells.toLocaleString()} cells in the cell mask; the others get no score.` : ''
  const previous = plan?.previous

  return (
    <div style={dark.overlay} onClick={close}>
      <div style={dark.panel} onClick={(e) => e.stopPropagation()}>
        <div style={dark.header}>
          <h2 style={dark.title}>Cell cycle</h2>
          <button style={dark.close} onClick={close}>&times;</button>
        </div>

        <div style={dark.body}>
          {summary ? (
            <>
              <div style={{ ...dark.notice, marginTop: 0, background: 'rgba(78,205,196,0.12)', color: '#bfeae6' }}>
                Next: Analyze → Preprocess → Highly Variable Genes. It now leaves out the genes in {summary.var_column}
                {summary.var_column === CELL_CYCLE_VAR ? ' by default' : ' when you pick that column under "Leave out genes in"'}
                ; PCA and Integrate batches then read the new HVG column. Nothing was regressed out and no gene was
                removed.
              </div>
              <div style={dark.label}>Result</div>
              <pre style={dark.pre} data-testid="cellcycle-summary">{cellCycleSummaryLines(summary).join('\n')}</pre>
              {summary.notes.map((note, i) => (
                <div key={i} style={{ ...dark.notice, background: 'rgba(233,162,59,0.14)', color: '#f0c987' }}
                     data-testid="cellcycle-note">{note}</div>
              ))}
              <div style={{ ...dark.row, marginTop: 10 }}>
                <button style={dark.link} data-testid="cellcycle-color-phase"
                        onClick={() => { colorByColumn('phase'); setOpen(false) }}>Color cells by phase</button>
                <span style={{ color: '#555' }}>·</span>
                <button style={dark.link} data-testid="cellcycle-open-hvg"
                        onClick={() => { setOpen(false); setScanpyModalOpen(true) }}>Open Analyze</button>
              </div>

              {summary.genes.length > 0 && (
                <>
                  <div style={{ ...dark.label, display: 'flex', gap: 10, alignItems: 'baseline' }}>
                    <span>Cell-cycle-related genes ({summary.genes.length.toLocaleString()})</span>
                    <button
                      style={{ ...dark.link, textTransform: 'none', letterSpacing: 0 }} data-testid="cellcycle-copy"
                      onClick={() => {
                        navigator.clipboard.writeText(geneTableTsv(summary.genes))
                          .then(() => setCopied(true)).catch(() => setCopied(false))
                      }}>{copied ? 'copied' : 'copy table'}</button>
                  </div>
                  <div style={dark.hint}>
                    Read this once per tissue. r is the correlation with the S and the G2/M score within the groups;
                    "all cells" is the same without groups. A cell type marker among the found genes means the groups
                    were too coarse: add a label column or raise the threshold.
                  </div>
                  <div style={{ maxHeight: 230, overflowY: 'auto', background: '#0f1625', border: '1px solid #0f3460',
                                borderRadius: 4, padding: '0 10px' }}>
                    <table style={{ borderCollapse: 'collapse', width: '100%' }} data-testid="cellcycle-genes">
                      <thead>
                        <tr>
                          <th style={dark.th}>gene</th><th style={dark.th}>listed</th>
                          <th style={dark.th}>r S</th><th style={dark.th}>r G2/M</th>
                          <th style={dark.th}>r S, all cells</th><th style={dark.th}>r G2/M, all cells</th>
                        </tr>
                      </thead>
                      <tbody>
                        {summary.genes.map((g) => (
                          <tr key={g.gene}>
                            <td style={dark.td}>{g.gene}</td>
                            <td style={{ ...dark.td, color: g.listed ? '#888' : '#f0c987' }}>{g.listed ?? 'found'}</td>
                            <td style={dark.td}>{r(g.r_s)}</td><td style={dark.td}>{r(g.r_g2m)}</td>
                            <td style={{ ...dark.td, color: '#888' }}>{r(g.r_s_all)}</td>
                            <td style={{ ...dark.td, color: '#888' }}>{r(g.r_g2m_all)}</td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                </>
              )}
            </>
          ) : (
            <>
              <div style={dark.hint}>
                Dividing cells of any type share a large gene program. This step scores every cell for S and G2/M and
                flags the genes that follow the scores, so that Highly Variable Genes can leave them out. Nothing is
                regressed out and no gene is removed.{scopeNote}
              </div>
              {notLog && (
                <div style={{ ...dark.notice, background: 'rgba(233,69,96,0.15)', color: '#ff8fa3' }}
                     data-testid="cellcycle-not-log">
                  The scores read log-normalized expression, and .X does not hold it. Run Normalize Total and Log1p
                  first.
                </div>
              )}
              {previous && (
                <div style={{ ...dark.notice, background: 'rgba(159,184,201,0.12)', color: '#9fb8c9' }}
                     data-testid="cellcycle-previous">
                  An earlier run flagged {previous.n_related.toLocaleString()} genes in {previous.var_column} (
                  {previous.n_listed} listed, {previous.n_found.toLocaleString()} found at r &gt; {previous.min_r}).
                  Running again replaces its columns.
                </div>
              )}

              <div style={dark.label}>S and G2/M gene lists</div>
              <div style={dark.row}>
                <button style={pill(listMode === 'species')} disabled={busy} data-testid="cellcycle-mode-species"
                        onClick={() => setListMode('species')}>Shipped lists</button>
                <button style={pill(listMode === 'columns')} disabled={busy} data-testid="cellcycle-mode-columns"
                        onClick={() => setListMode('columns')}>Two .var columns</button>
              </div>
              {listMode === 'species' ? (
                <div style={dark.row}>
                  <span>Species</span>
                  <select style={dark.select} value={species} disabled={busy} data-testid="cellcycle-species"
                          onChange={(e) => setSpecies(e.target.value)}>
                    <option value="">
                      {plan?.species && !species ? `guessed from the gene names: ${plan.species}` : 'guess from the gene names'}
                    </option>
                    <option value="mouse">mouse</option>
                    <option value="human">human</option>
                  </select>
                </div>
              ) : (
                <div style={dark.row}>
                  <span>S genes</span>
                  <select style={dark.select} value={sColumn} disabled={busy} data-testid="cellcycle-s-column"
                          onChange={(e) => setSColumn(e.target.value)}>
                    <option value="">column…</option>
                    {geneColumns.map((c) => <option key={c.name} value={c.name}>{c.name} ({c.n_genes})</option>)}
                  </select>
                  <span>G2/M genes</span>
                  <select style={dark.select} value={g2mColumn} disabled={busy} data-testid="cellcycle-g2m-column"
                          onChange={(e) => setG2mColumn(e.target.value)}>
                    <option value="">column…</option>
                    {geneColumns.map((c) => <option key={c.name} value={c.name}>{c.name} ({c.n_genes})</option>)}
                  </select>
                </div>
              )}
              {plan && listsReady && (plan.lists.error ? (
                <div style={{ ...dark.hint, color: '#ff8fa3' }} data-testid="cellcycle-lists-error">{plan.lists.error}</div>
              ) : (
                <div style={dark.hint} data-testid="cellcycle-lists">
                  {plan.lists.n_s} S and {plan.lists.n_g2m} G2/M genes detected in these cells, from{' '}
                  {listSourceText(plan.lists.source, plan.species)}.
                </div>
              ))}
              {listMode === 'columns' && geneColumns.length === 0 && (
                <div style={{ ...dark.hint, color: '#f0c987' }}>
                  This dataset has no True/False .var column. A gene set's ⋯ → Save as .var column writes one.
                </div>
              )}

              <div style={dark.label}>Genes that follow the scores</div>
              <label style={{ ...dark.row, cursor: 'pointer' }}>
                <input type="checkbox" checked={findGenes} disabled={busy} data-testid="cellcycle-find"
                       onChange={(e) => setFindGenes(e.target.checked)} />
                <span>Also flag genes that rise with a score</span>
              </label>
              <div style={dark.hint}>
                The lists name about a hundred genes; the program is several times larger. Off, only the listed genes
                are flagged.
              </div>
              {findGenes && (
                <>
                  <div style={dark.row}>
                    <span>Correlation above</span>
                    <NumberInput style={dark.input} value={minR} min={0.01} max={0.99} step={0.05} disabled={busy}
                                 data-testid="cellcycle-min-r"
                                 onChange={(e) => setMinR(parseFloat(e.target.value) || CELL_CYCLE_DEFAULTS.minR)} />
                    <span style={{ color: '#888' }}>with the S or the G2/M score; genes that fall are kept</span>
                  </div>
                  <label style={{ ...dark.row, cursor: 'pointer' }}>
                    <input type="checkbox" checked={autoGroups} disabled={busy} data-testid="cellcycle-auto-groups"
                           onChange={(e) => setAutoGroups(e.target.checked)} />
                    <span>Within groups of similar cells, found automatically</span>
                  </label>
                  <div style={dark.hint}>
                    A marker of a cell type that divides more than the others follows the scores across all cells
                    without belonging to the program. Inside groups of similar cells it does not. The groups come from
                    a clustering made without any gene that follows the scores over all cells.
                  </div>
                  <div style={dark.row}>
                    <span>{autoGroups ? 'And within' : 'Within'}</span>
                    {labelColumns.length === 0 && <span style={{ color: '#888' }}>no label column in .obs</span>}
                    {labelColumns.map((c) => (
                      <button key={c.name} style={pill(groupColumns.includes(c.name))} disabled={busy}
                              data-testid={`cellcycle-group-${c.name}`}
                              onClick={() => setGroupColumns(toggleColumn(groupColumns, c.name, labelColumns.map((x) => x.name)))}>
                        {c.name} ({c.n_labels})
                      </button>
                    ))}
                  </div>
                  <div style={dark.hint}>
                    Pick the sample column of a combined dataset, so that a difference between samples is not read as
                    a correlation{plan && plan.suggested_group_columns.length > 0 ? ' (preselected here)' : ''}.
                  </div>
                </>
              )}

              <div style={{ ...dark.row, marginTop: 10 }}>
                <button style={dark.link} onClick={() => setShowMore((v) => !v)} data-testid="cellcycle-more">
                  {showMore ? 'Fewer settings' : 'More settings'}
                </button>
              </div>
              {showMore && (
                <>
                  {findGenes && autoGroups && (
                    <div style={dark.row}>
                      <span>Resolution of the automatic groups</span>
                      <NumberInput style={dark.input} value={resolution} min={0.01} step={0.05} disabled={busy}
                                   data-testid="cellcycle-resolution"
                                   onChange={(e) => setResolution(parseFloat(e.target.value) || CELL_CYCLE_DEFAULTS.resolution)} />
                      <span style={{ color: '#888' }}>Leiden; low on purpose, the groups only keep cell types apart</span>
                    </div>
                  )}
                  <div style={dark.row}>
                    <span>Gene flag</span>
                    <span style={{ color: '#888' }}>.var[</span>
                    <input style={{ ...dark.input, width: 170 }} value={varColumn} disabled={busy}
                           data-testid="cellcycle-var-column" onChange={(e) => setVarColumn(e.target.value)} />
                    <span style={{ color: '#888' }}>]</span>
                  </div>
                  <div style={dark.hint}>
                    Highly Variable Genes leaves out {CELL_CYCLE_VAR} by default; under another name, pick the column
                    there yourself.
                  </div>
                </>
              )}
              <div style={dark.hint}>
                Writes S_score, G2M_score and phase to .obs{plan?.has_counts ? ', and pct_cell_cycle (percent of a '
                  + "cell's counts in the listed genes)" : ' (no counts layer, so no percent of counts)'}. The scores
                are relative to the cells scored, so they cannot say how many cells divide; the percent of counts can.
              </div>
            </>
          )}

          {error && (
            <div style={{ ...dark.notice, background: 'rgba(233,69,96,0.15)', color: '#ff8fa3' }}
                 data-testid="cellcycle-error">{error}</div>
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
              <button style={{ ...dark.primary, opacity: busy || blocker ? 0.5 : 1 }} data-testid="cellcycle-run"
                      onClick={run} disabled={busy || !!blocker}
                      title={blocker ?? 'Score the cells and flag the genes'}>
                {/* What is wrong with the lists is already shown in the form. */}
                {busy ? 'Scoring…' : blocker && blocker !== plan?.lists.error ? blocker : 'Run'}
              </button>
            </>
          )}
        </div>
      </div>
    </div>
  )
}
