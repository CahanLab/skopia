/** The CNV plot (Figures tab), as a heatmap or as lines.
 *
 *  Heatmap: a canvas, because hundreds of rows × thousands of genome windows
 *  is too many cells for SVG; it exports as PNG. Rows are cells binned within
 *  their group, or one mean row per group; windows run in karyotype order
 *  with chromosome separators, along x or (genome_axis 'y') down the page.
 *  One color bar per grouping level, outermost first. Diverging ramp centred
 *  on 0, so a gain is warm and a loss cool whatever the colormap.
 *
 *  Lines: SVG (exports SVG and PNG). Each line is one group's mean; with a
 *  group and clones, one panel per group with a line per clone
 *  (`lineFacets`). */

import { useState, useEffect, useRef, useCallback, forwardRef, useMemo } from 'react'
import { divergingColor, type CnvPlotData, type CanvasLegend } from '../../lib/figures'
import { droppedText, fitRowLabel, groupRuns, levelColorMaps, lineFacets } from '../../lib/cnvPlot'

const RAMP_STOPS: Record<string, string[]> = {
  rdbu: ['rgb(5,48,97)', 'rgb(103,169,207)', 'rgb(247,247,247)', 'rgb(239,138,98)', 'rgb(103,0,31)'],
  prgn: ['rgb(64,0,75)', 'rgb(175,141,195)', 'rgb(247,247,247)', 'rgb(127,191,123)', 'rgb(0,68,27)'],
  roma: ['rgb(126,23,0)', 'rgb(219,165,95)', 'rgb(247,247,247)', 'rgb(96,176,176)', 'rgb(1,51,80)'],
}

const VALUE_LABEL = 'CNV (log expression vs reference)'
const BAR = 8
const CHROM_LABEL_HEIGHT = 22
const CHROM_LABEL_WIDTH = 34
const ROTATED_LABEL_HEIGHT = 90
const MIN_ROW = 2
const MAX_ROW_ALONG_Y = 14
// Genome down the page: few groups would otherwise be hairline columns.
const MAX_ROW_ALONG_X = 60
// A narrow pane scrolls rather than collapsing 2,000 windows into 300 px.
const MIN_WINDOW = 1.5
const MAX_EXTENT = 700

const fmtVmax = (v: number) => (v >= 1 ? v.toFixed(1) : v.toPrecision(2))
const clip = (s: string, n: number) => (s.length > n ? `${s.slice(0, Math.max(1, n - 1))}…` : s)

/** The legend a PNG export should carry for this data. */
export function cnvPlotLegendFor(data: CnvPlotData): CanvasLegend {
  const maps = levelColorMaps(data)
  return {
    gradient: RAMP_STOPS[data.colormap] ?? RAMP_STOPS.rdbu,
    gradientLabel: VALUE_LABEL,
    gradientRange: `−${fmtVmax(data.vmax)} … +${fmtVmax(data.vmax)}`,
    groups: data.levels.flatMap((level, d) => level.labels.map((name) => ({
      name: data.levels.length > 1 ? `${level.column}: ${name}` : name, color: maps[d].get(name)!,
    }))),
  }
}

function useContainerWidth(): [React.RefObject<HTMLDivElement>, number] {
  const ref = useRef<HTMLDivElement>(null)
  const [w, setW] = useState(800)
  useEffect(() => {
    const el = ref.current
    if (!el) return
    const ro = new ResizeObserver(() => setW(el.clientWidth || 800))
    ro.observe(el)
    setW(el.clientWidth || 800)
    return () => ro.disconnect()
  }, [])
  return [ref, w]
}

function LevelLegend({ data }: { data: CnvPlotData }) {
  const maps = levelColorMaps(data)
  return (
    <>
      {data.levels.map((level, d) => (
        <div key={level.column}>
          <div style={{ fontSize: '10px', color: '#aaa', marginBottom: '2px' }}>{level.column}</div>
          {level.labels.map((g) => (
            <div key={g} style={{ display: 'flex', alignItems: 'center', gap: '6px', marginBottom: '2px' }}>
              <div style={{ width: '10px', height: '10px', borderRadius: '2px', backgroundColor: maps[d].get(g) }} />
              <span style={{ fontSize: '10px', color: '#aaa' }}>{g}</span>
            </div>
          ))}
        </div>
      ))}
    </>
  )
}

export interface CnvHeatmapProps {
  data: CnvPlotData
  legends?: 'inline' | 'none'
}

export const CnvHeatmapCanvas = forwardRef<HTMLCanvasElement, CnvHeatmapProps>(function CnvHeatmapCanvas(
  { data, legends = 'inline' },
  ref,
) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null)
  const setCanvas = useCallback((el: HTMLCanvasElement | null) => {
    canvasRef.current = el
    if (typeof ref === 'function') ref(el)
    else if (ref) (ref as React.MutableRefObject<HTMLCanvasElement | null>).current = el
  }, [ref])
  const [containerRef, containerWidth] = useContainerWidth()
  const [tooltip, setTooltip] = useState<{ x: number; y: number; text: string } | null>(null)

  const nRows = data.matrix.length
  const nCols = nRows > 0 ? data.matrix[0].length : 0
  const vertical = data.genome_axis === 'y'
  const tiers = data.levels.length
  const maps = useMemo(() => levelColorMaps(data), [data])
  const runs = useMemo(() => data.levels.map((_, d) => groupRuns(data.row_levels, d)), [data])

  // Geometry. "row" is a heatmap row (bin or group), "window" a genome window.
  const labelWidth = tiers >= 2 ? 130 : 96
  const barsExtent = tiers * (BAR + 2)
  const left = vertical ? CHROM_LABEL_WIDTH : labelWidth + barsExtent
  const top = vertical ? ROTATED_LABEL_HEIGHT + barsExtent : 0
  const rowSize = nRows
    ? vertical
      ? Math.max(MIN_ROW, Math.min(MAX_ROW_ALONG_X, Math.floor((containerWidth - left - 20) / nRows)))
      : Math.max(MIN_ROW, Math.min(MAX_ROW_ALONG_Y, Math.floor(MAX_EXTENT / nRows)))
    : MAX_ROW_ALONG_Y
  const windowSize = nCols
    ? Math.max(MIN_WINDOW, vertical ? MAX_EXTENT / nCols : (containerWidth - left - 20) / nCols)
    : 1
  const rowsExtent = nRows * rowSize
  const windowsExtent = windowSize * nCols
  const width = vertical ? left + rowsExtent : left + windowsExtent
  const height = vertical ? top + windowsExtent : rowsExtent + CHROM_LABEL_HEIGHT
  const showRowLabels = rowSize >= 9

  useEffect(() => {
    const canvas = canvasRef.current
    if (!canvas || nRows === 0 || nCols === 0) return
    const dpr = window.devicePixelRatio || 1
    canvas.width = width * dpr
    canvas.height = height * dpr
    canvas.style.width = `${width}px`
    canvas.style.height = `${height}px`
    const ctx = canvas.getContext('2d')
    if (!ctx) return
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0)
    ctx.fillStyle = '#1a1a2e'
    ctx.fillRect(0, 0, width, height)

    // Cells. Windows are pixel-aligned: under a pixel each, so each is drawn
    // from its rounded edge to the next one's, never leaving hairline gaps.
    for (let r = 0; r < nRows; r++) {
      const row = data.matrix[r]
      for (let c = 0; c < nCols; c++) {
        const w0 = Math.floor(c * windowSize)
        const w1 = Math.max(w0 + 1, Math.floor((c + 1) * windowSize))
        ctx.fillStyle = divergingColor(row[c], data.vmax, data.colormap)
        if (vertical) ctx.fillRect(left + r * rowSize, top + w0, rowSize, w1 - w0)
        else ctx.fillRect(left + w0, r * rowSize, w1 - w0, rowSize)
      }
    }

    // Group bars, outermost first, and separators: solid between outer
    // groups, faint between the groups nested inside them.
    runs.forEach((levelRuns, d) => {
      for (const run of levelRuns) {
        ctx.fillStyle = maps[d].get(run.label) ?? '#888'
        const a = run.start * rowSize
        const len = (run.end - run.start) * rowSize
        if (vertical) ctx.fillRect(left + a, ROTATED_LABEL_HEIGHT + d * (BAR + 2), len, BAR)
        else ctx.fillRect(labelWidth + d * (BAR + 2), a, BAR, len)
        if (run.start > 0) {
          ctx.strokeStyle = d === 0 ? 'rgba(255,255,255,0.7)' : 'rgba(255,255,255,0.3)'
          ctx.lineWidth = 1
          ctx.beginPath()
          if (vertical) { ctx.moveTo(left + a + 0.5, top); ctx.lineTo(left + a + 0.5, height) }
          else { ctx.moveTo(left, a + 0.5); ctx.lineTo(width, a + 0.5) }
          ctx.stroke()
        }
      }
    })

    // Row labels when rows are wide enough, else each outer group once.
    ctx.fillStyle = '#ccc'
    ctx.textBaseline = 'middle'
    const maxChars = vertical ? 14 : Math.floor((labelWidth - 6) / 6.2)
    const drawLabel = (text: string, center: number) => {
      if (vertical) {
        ctx.save()
        ctx.translate(left + center, ROTATED_LABEL_HEIGHT - 4)
        ctx.rotate(-Math.PI / 2)
        ctx.textAlign = 'left'
        ctx.fillText(text, 0, 0)
        ctx.restore()
      } else {
        ctx.textAlign = 'left'
        ctx.fillText(text, 4, center)
      }
    }
    if (showRowLabels) {
      ctx.font = '10px monospace'
      for (let r = 0; r < nRows; r++) {
        const group = data.row_groups[r]
        // The backend's label is the group name plus a bin's cell count, if any.
        const suffix = group != null ? data.row_labels[r].slice(group.length) : ''
        const text = group != null ? fitRowLabel(data.row_levels[r], suffix, maxChars) : clip(data.row_labels[r], maxChars)
        drawLabel(text, r * rowSize + rowSize / 2)
      }
    } else if (tiers > 0) {
      ctx.font = '10px sans-serif'
      for (const run of runs[0]) {
        if ((run.end - run.start) * rowSize >= 10) drawLabel(clip(run.label, maxChars), ((run.start + run.end) / 2) * rowSize)
      }
    }

    // Chromosome separators and labels.
    ctx.font = '10px sans-serif'
    for (const grp of data.column_groups) {
      const a = Math.floor(grp.start * windowSize)
      const len = grp.size * windowSize
      if (grp.start > 0) {
        ctx.strokeStyle = '#1a1a2e'
        ctx.lineWidth = 1
        ctx.beginPath()
        if (vertical) { ctx.moveTo(left, top + a + 0.5); ctx.lineTo(width, top + a + 0.5) }
        else { ctx.moveTo(left + a + 0.5, 0); ctx.lineTo(left + a + 0.5, rowsExtent) }
        ctx.stroke()
      }
      const name = grp.name.replace(/^chr/, '')
      ctx.fillStyle = '#ccc'
      if (vertical) {
        if (len >= 10) {
          ctx.textAlign = 'right'
          ctx.textBaseline = 'middle'
          ctx.fillText(name, left - 4, top + a + len / 2)
        }
      } else if (len >= name.length * 6.5) {
        ctx.textAlign = 'center'
        ctx.textBaseline = 'top'
        ctx.fillText(name, left + a + len / 2, rowsExtent + 5)
      }
    }
    ctx.textAlign = 'left'
    ctx.textBaseline = 'alphabetic'
  }, [data, nRows, nCols, width, height, left, top, rowSize, windowSize, rowsExtent, vertical, tiers, maps, runs, labelWidth, showRowLabels])

  const dropped = droppedText(data)

  const handleMouseMove = useCallback((e: React.MouseEvent) => {
    const canvas = canvasRef.current
    if (!canvas) return
    const rect = canvas.getBoundingClientRect()
    const x = e.clientX - rect.left
    const y = e.clientY - rect.top
    const row = Math.floor(vertical ? (x - left) / rowSize : y / rowSize)
    const col = Math.floor(vertical ? (y - top) / windowSize : (x - left) / windowSize)
    if (row >= 0 && row < nRows && col >= 0 && col < nCols) {
      const chrom = data.column_groups.find((g) => col >= g.start && col < g.start + g.size)
      const val = data.matrix[row][col]
      setTooltip({ x: e.clientX, y: e.clientY, text: `${data.row_labels[row]} | ${chrom?.name ?? `window ${col + 1}`} | ${val >= 0 ? '+' : ''}${val.toFixed(3)}` })
    } else {
      setTooltip(null)
    }
  }, [data, nRows, nCols, windowSize, rowSize, left, top, vertical])

  const stops = RAMP_STOPS[data.colormap] ?? RAMP_STOPS.rdbu

  return (
    <div ref={containerRef} style={{ flex: 1, overflow: 'auto', padding: '8px', position: 'relative' }}>
      <canvas ref={setCanvas} data-figure-canvas onMouseMove={handleMouseMove} onMouseLeave={() => setTooltip(null)} />
      {tooltip && (
        <div style={{
          position: 'fixed', left: tooltip.x + 12, top: tooltip.y - 8, padding: '4px 8px', backgroundColor: 'rgba(0,0,0,0.85)',
          color: '#eee', fontSize: '11px', fontFamily: 'monospace', borderRadius: '4px', pointerEvents: 'none', zIndex: 1000, whiteSpace: 'nowrap',
        }}>
          {tooltip.text}
        </div>
      )}
      {legends === 'inline' && (
        <div style={{ display: 'flex', gap: '18px', alignItems: 'flex-start', padding: '6px 2px', flexWrap: 'wrap' }}>
          <div>
            <div style={{ fontSize: '10px', color: '#aaa', marginBottom: '2px' }}>{VALUE_LABEL}</div>
            <div style={{ width: '120px', height: '10px', borderRadius: '2px', background: `linear-gradient(to right, ${stops.join(', ')})` }} />
            <div style={{ display: 'flex', justifyContent: 'space-between', fontSize: '9px', color: '#888', marginTop: '2px' }}>
              <span>−{fmtVmax(data.vmax)}</span><span>0</span><span>+{fmtVmax(data.vmax)}</span>
            </div>
            <div style={{ fontSize: '9px', color: '#777', marginTop: '2px' }}>{data.n_cells.toLocaleString()} cells in {nRows} rows; {nCols} windows</div>
          </div>
          <LevelLegend data={data} />
        </div>
      )}
      {dropped && <div style={{ fontSize: '10px', color: '#888', padding: '2px' }} data-cnv-dropped>{dropped}</div>}
    </div>
  )
})

export interface CnvLinesProps {
  data: CnvPlotData
  title?: string
  width: number
  background: string
}

const PANEL_ALONG_X = 150
const PANEL_GAP = 28
const AXIS_LEFT = 52
const LINE_PANEL_MIN = 72
const LINE_PANEL_MAX = 220
const LEGEND_ITEM_WIDTH = 150

/** Group means as lines, one panel per outer group when clones nest inside. */
export const CnvLinesPlot = forwardRef<SVGSVGElement, CnvLinesProps>(function CnvLinesPlot(
  { data, title, width, background },
  ref,
) {
  const facets = useMemo(() => lineFacets(data), [data])
  const maps = useMemo(() => levelColorMaps(data), [data])
  const nWin = data.matrix[0]?.length ?? 0
  const vmax = data.vmax > 0 ? data.vmax : 1
  const vertical = data.genome_axis === 'y'
  const titleH = title ? 24 : 0
  const facetTitleH = facets.some((f) => f.title != null) ? 16 : 0
  const inner = data.levels.length - 1
  const legendItems = inner >= 0
    ? data.levels[inner].labels.map((label) => ({ label, color: maps[inner].get(label)! }))
    : [{ label: `all cells (${data.n_cells.toLocaleString()})`, color: '#4ecdc4' }]

  // Geometry. Along x: panels stacked, genome left to right. Along y: panels
  // side by side, genome top to bottom.
  const plotLen = vertical
    ? Math.max(420, Math.min(900, nWin * 0.6))
    : Math.max(200, width - AXIS_LEFT - 16)
  const panelBreadth = vertical
    ? Math.max(LINE_PANEL_MIN, Math.min(LINE_PANEL_MAX, Math.floor((width - CHROM_LABEL_WIDTH - 16) / facets.length) - PANEL_GAP))
    : PANEL_ALONG_X
  const top0 = titleH + 8
  const svgWidth = vertical ? Math.max(width, CHROM_LABEL_WIDTH + facets.length * (panelBreadth + PANEL_GAP) + 8) : width
  const perRow = Math.max(1, Math.floor((svgWidth - 24) / LEGEND_ITEM_WIDTH))
  const dropped = droppedText(data)
  const legendH = 18 + Math.ceil(legendItems.length / perRow) * 16 + (dropped ? 16 : 0)
  const panelsExtent = vertical
    ? facetTitleH + plotLen + 30
    : facets.length * (facetTitleH + PANEL_ALONG_X + PANEL_GAP) + CHROM_LABEL_HEIGHT
  const svgHeight = top0 + panelsExtent + legendH

  const along = (i: number) => ((i + 0.5) / Math.max(1, nWin)) * plotLen
  const across = (v: number) => ((Math.max(-vmax, Math.min(vmax, v)) + vmax) / (2 * vmax)) * panelBreadth
  const tick = (v: number) => (v === 0 ? '0' : `${v > 0 ? '+' : '−'}${fmtVmax(Math.abs(v))}`)

  return (
    <svg ref={ref} width={svgWidth} height={svgHeight} xmlns="http://www.w3.org/2000/svg" style={{ display: 'block' }} data-cnv-lines>
      <rect x={0} y={0} width={svgWidth} height={svgHeight} fill={background} />
      {title && <text x={12} y={16} fill="#eee" fontSize={13} fontWeight={600} fontFamily="sans-serif">{title}</text>}
      {facets.map((facet, fi) => {
        // Panel origin: top-left of the plotting area.
        const ox = vertical ? CHROM_LABEL_WIDTH + fi * (panelBreadth + PANEL_GAP) : AXIS_LEFT
        const oy = vertical ? top0 + facetTitleH : top0 + fi * (facetTitleH + PANEL_ALONG_X + PANEL_GAP) + facetTitleH
        const pw = vertical ? panelBreadth : plotLen
        const ph = vertical ? plotLen : PANEL_ALONG_X
        // Value → position across the panel (up, along x; right, along y).
        const vPos = (v: number) => (vertical ? ox + across(v) : oy + ph - across(v))
        const wPos = (i: number) => (vertical ? oy + along(i) : ox + along(i))
        const zero = vPos(0)
        const isLast = fi === facets.length - 1
        return (
          <g key={facet.title ?? `facet-${fi}`} data-cnv-facet={facet.title ?? ''}>
            {facet.title != null && (
              <text x={ox} y={oy - 5} fill="#ddd" fontSize={11} fontFamily="sans-serif">
                {clip(facet.title, vertical ? Math.floor(pw / 6.5) : 60)} ({facet.nCells.toLocaleString()} cells)
              </text>
            )}
            <rect x={ox} y={oy} width={pw} height={ph} fill="#0f1625" />
            {data.column_groups.map((g, gi) => {
              const a = (g.start / Math.max(1, nWin)) * plotLen
              const len = (g.size / Math.max(1, nWin)) * plotLen
              return gi % 2 === 1 ? (
                <rect key={g.name} x={vertical ? ox : ox + a} y={vertical ? oy + a : oy} width={vertical ? pw : len} height={vertical ? len : ph} fill="rgba(255,255,255,0.05)" />
              ) : null
            })}
            {vertical
              ? <line x1={zero} x2={zero} y1={oy} y2={oy + ph} stroke="#666" strokeDasharray="3 3" />
              : <line x1={ox} x2={ox + pw} y1={zero} y2={zero} stroke="#666" strokeDasharray="3 3" />}
            {facet.lines.map((line) => (
              <polyline
                key={line.levels.join('\u0000') || 'all'}
                fill="none" stroke={line.color} strokeWidth={1.4} strokeLinejoin="round"
                points={line.values.map((v, i) => (vertical
                  ? `${vPos(v).toFixed(1)},${wPos(i).toFixed(1)}`
                  : `${wPos(i).toFixed(1)},${vPos(v).toFixed(1)}`)).join(' ')}
              >
                <title>{`${line.levels.join(' | ') || 'all cells'} (${line.nCells.toLocaleString()} cells)`}</title>
              </polyline>
            ))}
            {[-vmax, 0, vmax].map((v) => (vertical ? (
              <text key={v} x={vPos(v)} y={oy + ph + 12} textAnchor="middle" fill="#888" fontSize={9} fontFamily="sans-serif">{tick(v)}</text>
            ) : (
              <text key={v} x={ox - 6} y={vPos(v) + 3} textAnchor="end" fill="#888" fontSize={9} fontFamily="sans-serif">{tick(v)}</text>
            )))}
            {/* Chromosome names: beside the first panel along y, under the last along x. */}
            {(vertical ? fi === 0 : isLast) && data.column_groups.map((g) => {
              const mid = ((g.start + g.size / 2) / Math.max(1, nWin)) * plotLen
              const len = (g.size / Math.max(1, nWin)) * plotLen
              const name = g.name.replace(/^chr/, '')
              if (vertical ? len < 10 : len < name.length * 6.5) return null
              return vertical
                ? <text key={g.name} x={ox - 4} y={oy + mid + 3} textAnchor="end" fill="#ccc" fontSize={10} fontFamily="sans-serif">{name}</text>
                : <text key={g.name} x={ox + mid} y={oy + ph + 14} textAnchor="middle" fill="#ccc" fontSize={10} fontFamily="sans-serif">{name}</text>
            })}
          </g>
        )
      })}
      {vertical
        ? <text x={CHROM_LABEL_WIDTH} y={top0 + panelsExtent - 4} fill="#888" fontSize={10} fontFamily="sans-serif">{VALUE_LABEL}</text>
        : <text transform={`translate(12 ${top0 + (panelsExtent - CHROM_LABEL_HEIGHT) / 2}) rotate(-90)`} textAnchor="middle" fill="#888" fontSize={10} fontFamily="sans-serif">{VALUE_LABEL}</text>}
      <g transform={`translate(12 ${top0 + panelsExtent + 4})`}>
        {inner >= 0 && <text x={0} y={8} fill="#aaa" fontSize={10} fontFamily="sans-serif">{data.levels[inner].column}</text>}
        {legendItems.map((item, i) => (
          <g key={item.label} transform={`translate(${(i % perRow) * LEGEND_ITEM_WIDTH} ${14 + Math.floor(i / perRow) * 16})`}>
            <line x1={0} x2={14} y1={6} y2={6} stroke={item.color} strokeWidth={2} />
            <text x={18} y={9} fill="#aaa" fontSize={10} fontFamily="sans-serif">{clip(item.label, 20)}</text>
          </g>
        ))}
        {dropped && (
          <text x={0} y={14 + Math.ceil(legendItems.length / perRow) * 16 + 8} fill="#888" fontSize={10} fontFamily="sans-serif" data-cnv-dropped>
            {clip(dropped, Math.floor((svgWidth - 24) / 5.6))}
            <title>{dropped}</title>
          </text>
        )}
      </g>
    </svg>
  )
})
