/** Under a trend plot: draw the expression pattern you are looking for along
 *  the plot's x axis (or start from a preset, or from a plotted line), and
 *  rank every gene by how closely its profile over the plot's points
 *  follows it (`POST /api/trends/template_match`, a background task). */

import { useEffect, useMemo, useRef, useState } from 'react'
import { useStore, type HeatmapConfig } from '../store'
import { runTemplateMatch, cancelTask, type TaskStatus } from '../hooks/useData'
import GeneSubsetPicker, { useGeneSubset } from './GeneSubsetPicker'
import NumberInput from './NumberInput'
import { downloadText } from '../lib/svgExport'
import {
  TEMPLATE_PRESETS, shapeFromLine, templateAtPoints, templateMatchCsv, templateMatchRequest, templatePreset, templateRunProblem, templateSetName,
  type TemplateMatchResult, type TemplateOrigin, type TemplatePresetKind, type TrendData, type TrendLine,
} from '../lib/trends'

/** Control points over a continuous axis; a groups axis has one per label. */
const CONTINUOUS_POINTS = 11
const EDITOR_H = 96

interface Props {
  data: TrendData
  config: HeatmapConfig
  cells: number[] | null
  lineCells: (name: string) => number[] | undefined
  transform: 'log1p' | null
  width: number
  /** A plotted line the user clicked, to start the template from. */
  seed: { line: TrendLine; nonce: number } | null
  /** The template at each plotted point, drawn over the plot. */
  onTemplate: (values: number[] | null) => void
  onPlotGenes: (genes: string[]) => void
  onGeneClick: (gene: string) => void
  /** The plot is reloading: its data is the previous request's. */
  updating: boolean
}

type Shape = { x: number[]; y: number[] }

const evenShape = (n: number, f: (x: number) => number): Shape => {
  const x = Array.from({ length: n }, (_, i) => (n > 1 ? i / (n - 1) : 0))
  return { x, y: x.map(f) }
}

export default function TemplateMatchPanel({ data, config, cells, lineCells, transform, width, seed, onTemplate, onPlotGenes, onGeneClick, updating }: Props) {
  const activeSlot = useStore((s) => s.activeSlot)
  const addFolderToCategory = useStore((s) => s.addFolderToCategory)
  const groups = data.x.kind === 'groups'
  const nControl = groups ? data.x.points.length : CONTINUOUS_POINTS
  const axisKey = `${data.x.kind}:${groups ? data.x.points.map((p) => p.label).join('\u0000') : data.x.label}`

  const [open, setOpen] = useState(false)
  const [preset, setPreset] = useState<TemplatePresetKind>('peak')
  const [center, setCenter] = useState(0.5)
  const [shape, setShape] = useState<Shape>(() => {
    const p = templatePreset('peak', 0.5, CONTINUOUS_POINTS)
    return groups ? evenShape(nControl, (x) => Math.exp(-(((x - 0.5) / 0.3) ** 2))) : p
  })
  const [method, setMethod] = useState<'pearson' | 'spearman'>('pearson')
  const [direction, setDirection] = useState<'similar' | 'opposite' | 'both'>('similar')
  const [maxQ, setMaxQ] = useState<number | null>(0.05)
  const [topN, setTopN] = useState(100)
  const [minExpr, setMinExpr] = useState(10)
  const geneSubset = useGeneSubset()
  const [running, setRunning] = useState(false)
  const [progress, setProgress] = useState<{ fraction: number; message: string } | null>(null)
  const [taskId, setTaskId] = useState<string | null>(null)
  const [error, setError] = useState<string | null>(null)
  const [result, setResult] = useState<TemplateMatchResult | null>(null)
  const [resultKey, setResultKey] = useState<string | null>(null)
  const [resultShape, setResultShape] = useState<string | null>(null)
  const [origin, setOrigin] = useState<TemplateOrigin>({ kind: 'preset', preset: 'peak', center: 0.5 })
  const [resultOrigin, setResultOrigin] = useState<TemplateOrigin | null>(null)
  const [picked, setPicked] = useState<Set<string>>(new Set())
  const [savedAs, setSavedAs] = useState<string | null>(null)

  // A new axis (another column, other labels) starts a fresh shape.
  const lastAxis = useRef(axisKey)
  useEffect(() => {
    if (lastAxis.current === axisKey) return
    lastAxis.current = axisKey
    applyPreset(preset, center)
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [axisKey])

  // A clicked line becomes the template.
  useEffect(() => {
    if (!seed) return
    setOpen(true)
    setShape(shapeFromLine(data, seed.line, CONTINUOUS_POINTS))
    setOrigin({ kind: 'line', label: seed.line.label })
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [seed?.nonce])

  const applyPreset = (kind: TemplatePresetKind, c: number) => {
    const p = templatePreset(kind, c, groups ? Math.max(2, nControl) : CONTINUOUS_POINTS)
    setShape(groups && nControl === 1 ? { x: [0], y: [p.y[0]] } : p)
    setOrigin({ kind: 'preset', preset: kind, center: c })
  }

  // The overlay follows the shape while the panel is open.
  const overlay = useMemo(() => (open ? templateAtPoints(data, shape) : null), [open, data, shape])
  useEffect(() => { onTemplate(overlay) }, [overlay, onTemplate])

  let lo = Infinity, hi = -Infinity
  for (const v of shape.y) { if (v < lo) lo = v; if (v > hi) hi = v }
  const flat = !(hi - lo > 1e-6)
  const runProblem = templateRunProblem({ flat, updating })
  const opts = { geneSubset: geneSubset.spec, method, direction, maxQ, topN, minCellsExpressing: minExpr }
  // What the ranking depends on besides the template: results from another axis or cells are marked stale.
  const axisRequestKey = useMemo(() => {
    try {
      const { template: _t, ...rest } = templateMatchRequest(config, cells, lineCells, transform, data, shape, opts)
      return JSON.stringify({ position: rest.position, cells: rest.cell_indices?.length ?? null, binning: [rest.binning, rest.n_points, rest.window_fraction, rest.n_bins, rest.bin_spacing, rest.min_cells], transform })
    } catch { return '' }
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [config, cells, lineCells, transform, data])

  const run = async () => {
    setError(null); setRunning(true); setProgress(null); setSavedAs(null)
    try {
      const body = templateMatchRequest(config, cells, lineCells, transform, data, shape, opts)
      const res = await runTemplateMatch(body, activeSlot, setTaskId, (st: TaskStatus) => {
        if (st.progress != null) setProgress({ fraction: st.progress, message: st.message ?? '' })
      })
      setResult(res)
      setResultKey(axisRequestKey)
      setResultShape(JSON.stringify(shape))
      setResultOrigin(origin)
      setPicked(new Set(res.genes.slice(0, 10).map((g) => g.gene)))
    } catch (e) {
      const msg = (e as Error).message
      if (msg !== 'cancelled') setError(msg)
    } finally {
      setRunning(false); setTaskId(null); setProgress(null)
    }
  }

  const cancel = async () => {
    if (taskId) { try { await cancelTask(taskId, activeSlot) } catch { /* it may have finished */ } }
  }

  // Editor geometry: the plot's own x positions for groups, evenly spaced otherwise.
  const editorW = Math.max(240, Math.min(width - 32, 900))
  const padX = 16
  const ex = (x: number) => padX + x * (editorW - 2 * padX)
  const ey = (y: number) => 8 + (1 - y) * (EDITOR_H - 16)
  const svgRef = useRef<SVGSVGElement>(null)
  const dragIndex = useRef<number | null>(null)
  const onMove = (e: React.PointerEvent) => {
    if (dragIndex.current == null || !svgRef.current) return
    const r = svgRef.current.getBoundingClientRect()
    const y = Math.min(1, Math.max(0, 1 - (e.clientY - r.top - 8) / (EDITOR_H - 16)))
    const i = dragIndex.current
    setShape((s) => ({ x: s.x, y: s.y.map((v, k) => (k === i ? Math.round(y * 1000) / 1000 : v)) }))
    setOrigin({ kind: 'drawn' })
  }

  const stale = Boolean(result && resultKey !== axisRequestKey)
  const otherTemplate = Boolean(result && !stale && resultShape !== JSON.stringify(shape))
  const toggle = (g: string) => setPicked((p) => { const n = new Set(p); if (n.has(g)) n.delete(g); else n.add(g); return n })

  if (!open) {
    return (
      <div style={styles.closed}>
        <button type="button" style={styles.button} onClick={() => setOpen(true)} data-template-open>
          Find genes that follow a pattern…
        </button>
        <span style={styles.hint}>Draw the pattern along this x axis, or click a plotted line to start from it.</span>
      </div>
    )
  }

  return (
    <div style={styles.panel} data-template-panel>
      <div style={styles.headRow}>
        <span style={styles.title}>Template matching</span>
        <span style={styles.hint}>Drag the points up and down; the dashed line on the plot is the template.</span>
        <div style={{ flex: 1 }} />
        <button type="button" style={styles.link} onClick={() => setOpen(false)}>hide</button>
      </div>

      <div style={styles.row}>
        <span style={styles.label}>Start from</span>
        <select style={styles.select} value={preset} onChange={(e) => { const k = e.target.value as TemplatePresetKind; setPreset(k); applyPreset(k, center) }} data-template-preset>
          {TEMPLATE_PRESETS.map((p) => <option key={p.value} value={p.value}>{p.label}</option>)}
        </select>
        <span style={styles.label}>at</span>
        <input type="range" min={0} max={1} step={0.01} value={center} onChange={(e) => { const c = parseFloat(e.target.value); setCenter(c); applyPreset(preset, c) }} style={{ width: '140px' }} data-template-center />
        <span style={styles.hint}>{Math.round(center * 100)}% along x</span>
        <span style={styles.hint}>· or click a line in the plot</span>
      </div>

      <svg ref={svgRef} width={editorW} height={EDITOR_H} style={{ display: 'block', background: '#0f1625', borderRadius: '4px', touchAction: 'none' }}
        onPointerMove={onMove} onPointerUp={() => { dragIndex.current = null }} onPointerLeave={() => { dragIndex.current = null }} data-template-editor>
        <line x1={padX} x2={editorW - padX} y1={ey(0)} y2={ey(0)} stroke="#0f3460" />
        <line x1={padX} x2={editorW - padX} y1={ey(1)} y2={ey(1)} stroke="#0f3460" />
        <polyline fill="none" stroke="#4ecdc4" strokeWidth={2} points={shape.x.map((x, i) => `${ex(x)},${ey(shape.y[i])}`).join(' ')} />
        {shape.x.map((x, i) => (
          <circle key={i} cx={ex(x)} cy={ey(shape.y[i])} r={6} fill="#16213e" stroke="#4ecdc4" strokeWidth={2} style={{ cursor: 'ns-resize' }}
            onPointerDown={(e) => {
              dragIndex.current = i
              try { (e.target as Element).setPointerCapture(e.pointerId) } catch { /* a synthetic pointer has no capture */ }
            }}>
            <title>{groups ? data.x.points[i]?.label : `${Math.round(x * 100)}% along x`}</title>
          </circle>
        ))}
        {groups && data.x.points.map((p, i) => (
          <text key={`l${i}`} x={ex(shape.x[i] ?? 0)} y={EDITOR_H - 1} textAnchor="middle" fill="#666" fontSize={9}>{(p.label ?? '').slice(0, 10)}</text>
        ))}
      </svg>
      {flat && <div style={styles.warn}>A flat template matches nothing: give it a rise, a fall or a peak.</div>}

      <div style={{ ...styles.row, marginTop: '8px' }}>
        <span style={styles.label}>Score</span>
        <select style={styles.select} value={method} onChange={(e) => setMethod(e.target.value as typeof method)} title="Pearson follows the shape's values; Spearman only its order">
          <option value="pearson">Pearson r</option>
          <option value="spearman">Spearman r</option>
        </select>
        <select style={styles.select} value={direction} onChange={(e) => setDirection(e.target.value as typeof direction)} data-template-direction>
          <option value="similar">genes that follow it</option>
          <option value="opposite">genes that mirror it</option>
          <option value="both">both</option>
        </select>
        <span style={styles.label} title="Benjamini-Hochberg over the genes tested; blank ranks every tested gene">q ≤</span>
        <NumberInput min={0} max={1} step={0.01} value={maxQ == null ? '' : maxQ} placeholder="all"
          onChange={(e) => { const v = parseFloat(e.target.value); setMaxQ(Number.isFinite(v) && v > 0 ? Math.min(1, v) : null) }} style={styles.number} />
        <span style={styles.label}>top</span>
        <NumberInput min={1} value={topN} onChange={(e) => setTopN(Math.max(1, parseInt(e.target.value) || 1))} style={styles.number} />
        <span style={styles.label} title="A gene detected in fewer of the plotted cells is not tested">expressed in ≥</span>
        <NumberInput min={1} value={minExpr} onChange={(e) => setMinExpr(Math.max(1, parseInt(e.target.value) || 1))} style={styles.number} />
        <span style={styles.label}>cells</span>
      </div>
      <div style={{ marginTop: '6px' }}><GeneSubsetPicker control={geneSubset} /></div>

      <div style={{ ...styles.row, marginTop: '8px' }}>
        {running ? (
          <>
            <button type="button" style={styles.button} onClick={cancel}>Cancel</button>
            <div style={styles.bar}><div style={{ ...styles.barFill, width: `${Math.round((progress?.fraction ?? 0) * 100)}%` }} /></div>
            <span style={styles.hint}>{progress?.message || 'Starting…'}</span>
          </>
        ) : (
          <button type="button" style={{ ...styles.primary, opacity: runProblem ? 0.4 : 1 }} disabled={Boolean(runProblem)}
            title={runProblem ?? undefined} onClick={run} data-template-run>
            Find matching genes
          </button>
        )}
        <span style={styles.hint}>{updating ? runProblem : "Uses the plot's x axis, points and cells; its split is pooled."}</span>
      </div>
      {error && <div style={styles.error}>{error}</div>}

      {result && (
        <div style={{ marginTop: '10px' }} data-template-results>
          <div style={styles.row}>
            <span style={{ fontSize: '12px', color: '#ccc' }}>
              {result.n_passing.toLocaleString()} of {result.n_tested.toLocaleString()} tested genes
              {result.max_q != null ? ` at q ≤ ${result.max_q}` : ''}{result.genes.length < result.n_passing ? `, top ${result.genes.length} listed` : ''}
            </span>
            <span style={styles.hint} title="Detected in too few of the plotted cells, or constant over them">
              · {result.n_skipped.toLocaleString()} not tested · {result.n_cells.toLocaleString()} cells, {result.points.length} points
            </span>
            {stale && <span style={styles.warnInline}>· the plot's axis or cells changed since this ran</span>}
            {otherTemplate && <span style={styles.warnInline}>· the template changed since this ran</span>}
          </div>
          <div style={{ ...styles.row, marginTop: '4px' }}>
            <button type="button" style={styles.link} onClick={() => setPicked(new Set(result.genes.map((g) => g.gene)))}>all</button>
            <button type="button" style={styles.link} onClick={() => setPicked(new Set())}>none</button>
            <span style={styles.hint}>{picked.size} ticked</span>
            <div style={{ flex: 1 }} />
            <button type="button" style={styles.button} disabled={!picked.size} onClick={() => onPlotGenes(result.genes.filter((g) => picked.has(g.gene)).map((g) => g.gene))} data-template-plot>
              Plot ticked
            </button>
            <button type="button" style={styles.button} disabled={!picked.size} data-template-save
              onClick={() => {
                const genes = result.genes.filter((g) => picked.has(g.gene)).map((g) => g.gene)
                const folder = `Template: ${result.x_label}`
                // The template as it was when the ranking ran, not as the editor shows it now.
                const name = templateSetName(result.direction, resultOrigin ?? { kind: 'drawn' })
                addFolderToCategory('template_match', folder, [{ name, genes }])
                setSavedAs(`${folder} / ${name}`)
              }}>
              Save as gene set
            </button>
            <button type="button" style={styles.button} onClick={() => downloadText(`template_match_${result.x_label.replace(/[^\w.-]+/g, '_')}.csv`, templateMatchCsv(result), 'text/csv')}>
              CSV
            </button>
          </div>
          {savedAs && <div style={styles.hint}>Saved in the Gene Panel under Template Match: {savedAs}</div>}
          <div style={styles.table}>
            {result.genes.map((g) => (
              <div key={g.gene} style={styles.resultRow}>
                <input type="checkbox" checked={picked.has(g.gene)} onChange={() => toggle(g.gene)} />
                <span style={styles.gene} onClick={() => onGeneClick(g.gene)} title="Color the embedding by this gene">{g.gene}</span>
                <Sparkline profile={g.profile} template={result.template} />
                <span style={styles.num} title="Correlation of the gene's point means with the template">r {g.r == null ? '–' : g.r.toFixed(2)}</span>
                <span style={styles.num} title="Benjamini-Hochberg q">q {g.q == null ? '–' : g.q < 1e-3 ? g.q.toExponential(1) : g.q.toFixed(3)}</span>
                <span style={styles.hint}>peak {result.x_kind === 'groups' ? g.peak_label : g.peak_x == null ? '–' : Number(g.peak_x.toPrecision(3))}</span>
              </div>
            ))}
            {result.genes.length === 0 && <div style={styles.hint}>No gene passed. Loosen q, or check that the template has the shape you meant.</div>}
          </div>
        </div>
      )}
    </div>
  )
}

/** A gene's point means (solid) against the template (dashed), each scaled to its own range. */
function Sparkline({ profile, template }: { profile: (number | null)[]; template: number[] }) {
  const w = 90, h = 22
  const scale = (vs: (number | null)[]) => {
    let lo = Infinity, hi = -Infinity
    for (const v of vs) if (v != null) { if (v < lo) lo = v; if (v > hi) hi = v }
    return vs.map((v) => (v == null ? null : hi > lo ? (v - lo) / (hi - lo) : 0.5))
  }
  const path = (vs: (number | null)[]) => {
    const n = vs.length
    return scale(vs).map((v, i) => (v == null ? null : `${((i / Math.max(1, n - 1)) * (w - 2) + 1).toFixed(1)},${(h - 2 - v * (h - 4)).toFixed(1)}`))
      .filter(Boolean).join(' ')
  }
  return (
    <svg width={w} height={h} style={{ flexShrink: 0 }}>
      <polyline fill="none" stroke="#888" strokeWidth={1} strokeDasharray="3 2" points={path(template)} />
      <polyline fill="none" stroke="#4ecdc4" strokeWidth={1.5} points={path(profile)} />
    </svg>
  )
}

const styles: Record<string, React.CSSProperties> = {
  closed: { display: 'flex', alignItems: 'center', gap: '10px', padding: '8px 12px', borderTop: '1px solid #0f3460' },
  panel: { padding: '10px 12px', borderTop: '1px solid #0f3460' },
  headRow: { display: 'flex', alignItems: 'center', gap: '10px', marginBottom: '6px' },
  title: { fontSize: '12px', fontWeight: 600, color: '#aaa', textTransform: 'uppercase' },
  row: { display: 'flex', alignItems: 'center', gap: '6px', flexWrap: 'wrap' },
  label: { fontSize: '12px', color: '#aaa' },
  hint: { fontSize: '11px', color: '#777' },
  select: { padding: '3px 6px', fontSize: '12px', backgroundColor: '#0f3460', color: '#eee', border: '1px solid #1a1a2e', borderRadius: '4px' },
  number: { width: '56px', padding: '3px 6px', fontSize: '12px', backgroundColor: '#0f3460', color: '#eee', border: '1px solid #1a1a2e', borderRadius: '4px' },
  button: { padding: '4px 10px', fontSize: '12px', backgroundColor: '#0f3460', color: '#aaa', border: '1px solid #1a1a2e', borderRadius: '4px', cursor: 'pointer' },
  primary: { padding: '5px 12px', fontSize: '12px', backgroundColor: '#4ecdc4', color: '#0f1625', border: 'none', borderRadius: '4px', cursor: 'pointer', fontWeight: 600 },
  link: { background: 'none', border: 'none', color: '#4ecdc4', cursor: 'pointer', fontSize: '11px', padding: 0 },
  warn: { fontSize: '11px', color: '#e9a23b', marginTop: '4px' },
  warnInline: { fontSize: '11px', color: '#e9a23b' },
  error: { fontSize: '12px', color: '#e94560', marginTop: '6px' },
  bar: { width: '160px', height: '6px', background: '#0f1625', borderRadius: '3px', overflow: 'hidden' },
  barFill: { height: '100%', background: '#4ecdc4' },
  table: { marginTop: '6px', maxHeight: '320px', overflowY: 'auto', border: '1px solid #0f3460', borderRadius: '4px', padding: '4px' },
  resultRow: { display: 'flex', alignItems: 'center', gap: '8px', padding: '2px 4px', fontSize: '12px', color: '#ccc' },
  gene: { width: '110px', cursor: 'pointer', color: '#ddd', overflow: 'hidden', textOverflow: 'ellipsis', whiteSpace: 'nowrap' },
  num: { width: '76px', flexShrink: 0, whiteSpace: 'nowrap', fontFamily: 'monospace', fontSize: '11px', color: '#bbb' },
}
