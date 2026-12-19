/** The trend plot: expression on y against a cell position on x, one panel
 *  per split or per row (lib/trends.trendPanels). SVG, so it exports as SVG
 *  and PNG. Drawn in the Expression tab and the Figures tab. */

import { forwardRef, useMemo } from 'react'
import { figureInk, truncate } from '../../lib/figures'
import { finiteRuns, niceTicks, trendPanels, type TrendData, type TrendLine, type TrendPanel } from '../../lib/trends'

const PANEL_MIN_WIDTH = 340
const GAP = 18
const PLOT_H = 190
const LEFT = 46
const RIGHT = 10
const PANEL_TITLE_H = 18
const LEGEND_ITEM_W = 150
const FONT = 'sans-serif'

interface Props {
  data: TrendData
  title?: string | null
  width: number
  /** Clicking a line (the Expression tab uses it as a template). */
  onLineClick?: (line: TrendLine, panel: TrendPanel) => void
  /** A template at each point, drawn dashed over every panel on its own range. */
  template?: number[] | null
}

const fmt = (v: number) => {
  const a = Math.abs(v)
  if (a === 0) return '0'
  if (a >= 1000 || a < 0.01) return v.toExponential(0)
  return String(Number(v.toPrecision(3)))
}

export const ExpressionTrendFigure = forwardRef<SVGSVGElement, Props>(function ExpressionTrendFigure(
  { data, title, width, onLineClick, template },
  ref,
) {
  const ink = figureInk(data.background)
  const lightInk = ink.title === figureInk('#000000').title
  const panels = useMemo(() => trendPanels(data, ink.title), [data, ink.title])
  const pts = data.x.points
  const groups = data.x.kind === 'groups'

  const cols = Math.max(1, Math.min(panels.length, Math.floor((width - 16) / PANEL_MIN_WIDTH)))
  const panelW = Math.floor((width - 16 - 16 - (cols - 1) * GAP) / cols)
  const plotW = Math.max(120, panelW - LEFT - RIGHT)

  // x: a continuous axis spans every cell the windows or bins hold; groups are evenly spaced.
  let xlo = Infinity, xhi = -Infinity
  if (!groups) {
    for (const p of pts) {
      if (p.lo != null && p.lo < xlo) xlo = p.lo
      if (p.hi != null && p.hi > xhi) xhi = p.hi
    }
    if (!Number.isFinite(xlo)) { xlo = 0; xhi = 1 }
    if (xhi === xlo) { xlo -= 0.5; xhi += 0.5 }
  }
  const xAt = (i: number) => (groups
    ? ((i + 0.5) / Math.max(1, pts.length)) * plotW
    : (((pts[i].x ?? xlo) - xlo) / (xhi - xlo)) * plotW)
  const xOf = (v: number) => ((v - xlo) / (xhi - xlo)) * plotW

  // y: one range for every panel so panels compare; 0..1 always shown for a 0..1 scale.
  let [ylo, yhi] = data.value_range
  if (data.y_scale === 'minmax') { ylo = Math.min(0, ylo); yhi = Math.max(1, yhi) }
  if (yhi === ylo) { ylo -= 0.5; yhi += 0.5 }
  const pad = (yhi - ylo) * 0.04
  ylo -= pad; yhi += pad
  const yOf = (v: number) => PLOT_H - ((v - ylo) / (yhi - ylo)) * PLOT_H
  const yTicks = niceTicks(ylo, yhi, 4)
  const xTicks = groups ? [] : niceTicks(xlo, xhi, Math.max(2, Math.min(6, Math.floor(plotW / 70))))

  // Group labels lean when they would collide.
  const longest = groups ? Math.max(...pts.map((p) => (p.label ?? '').length), 1) : 0
  const lean = groups && longest * 6 > plotW / Math.max(1, pts.length)
  const xAxisH = groups ? (lean ? Math.min(90, 14 + Math.min(longest, 18) * 4.6) : 20) : 20
  const panelH = PANEL_TITLE_H + PLOT_H + xAxisH
  const nRows = Math.ceil(panels.length / cols)
  const titleH = title ? 26 : 4
  const gridH = nRows * panelH + (nRows - 1) * GAP

  // Template overlay: the template's own range onto the panel's y range.
  const tpl = template && template.length === pts.length ? template : null
  let tlo = Infinity, thi = -Infinity
  for (const v of tpl ?? []) { if (v < tlo) tlo = v; if (v > thi) thi = v }
  const tY = (v: number) => (thi > tlo ? PLOT_H - 0.06 * PLOT_H - ((v - tlo) / (thi - tlo)) * PLOT_H * 0.88 : PLOT_H / 2)

  // Legend: one entry per label and color, in the order lines are drawn.
  const legend: { label: string; color: string }[] = []
  const seen = new Set<string>()
  for (const p of panels) {
    for (const l of p.lines) {
      const k = `${l.legend}\u0000${l.color}`
      if (!seen.has(k)) { seen.add(k); legend.push({ label: l.legend, color: l.color }) }
    }
  }
  const shown = legend.slice(0, 60)
  const perRow = Math.max(1, Math.floor((width - 32) / LEGEND_ITEM_W))
  const legendItemsH = Math.ceil((shown.length + (legend.length > shown.length ? 1 : 0)) / perRow) * 16
  // Panels in more than one row put the legend on top: below them, the
  // colors would be explained only after scrolling past every panel.
  const legendAbove = nRows > 1
  const gridTop = legendAbove ? titleH + 6 + legendItemsH + 10 : titleH + 6
  const legendTop = legendAbove ? titleH + 6 : gridTop + gridH + 24
  const notesTop = legendAbove ? gridTop + gridH + 30 : legendTop + legendItemsH + 22
  const dropped = data.dropped_splits.length
    ? `Left out, too few cells at every point: ${data.dropped_splits.map((d) => `${d.label ?? 'all cells'} (${d.n_cells} cells)`).join(', ')}`
    : null
  const notes = [...data.notes, ...(dropped ? [dropped] : [])]
  const noteChars = Math.max(40, Math.floor((width - 32) / 5.6))
  const height = notesTop + notes.length * 15 + 2

  return (
    <svg ref={ref} width={width} height={height} xmlns="http://www.w3.org/2000/svg" style={{ display: 'block' }} data-trend-figure>
      <rect x={0} y={0} width={width} height={height} fill={data.background} />
      {title && <text x={16} y={18} fill={ink.title} fontSize={13} fontWeight={600} fontFamily={FONT}>{title}</text>}
      <text transform={`translate(11 ${gridTop + gridH / 2}) rotate(-90)`} textAnchor="middle" fill={ink.muted} fontSize={10} fontFamily={FONT}>
        {data.y_label}
      </text>
      {panels.map((panel, pi) => {
        const ox = 16 + (pi % cols) * (panelW + GAP) + LEFT
        const oy = gridTop + Math.floor(pi / cols) * (panelH + GAP) + PANEL_TITLE_H
        const name = panel.title ?? (data.splits.length > 1 ? 'all cells' : null)
        return (
          <g key={`${panel.title ?? 'all'}-${pi}`} transform={`translate(${ox} ${oy})`} data-trend-panel={panel.title ?? ''}>
            <text x={0} y={-6} fill={ink.text} fontSize={11} fontFamily={FONT}>
              {name ? `${truncate(name, Math.floor(plotW / 6.5) - 12)} ` : ''}({panel.nCells.toLocaleString()} cells)
            </text>
            <rect x={0} y={0} width={plotW} height={PLOT_H} fill={lightInk ? 'rgba(0,0,0,0.22)' : 'rgba(0,0,0,0.04)'} />
            {yTicks.map((v) => (
              <g key={`y${v}`}>
                <line x1={0} x2={plotW} y1={yOf(v)} y2={yOf(v)} stroke={ink.grid} strokeWidth={0.5} />
                <text x={-5} y={yOf(v) + 3} textAnchor="end" fill={ink.muted} fontSize={9} fontFamily={FONT}>{fmt(v)}</text>
              </g>
            ))}
            {xTicks.map((v) => (
              <text key={`x${v}`} x={xOf(v)} y={PLOT_H + 12} textAnchor="middle" fill={ink.muted} fontSize={9} fontFamily={FONT}>{fmt(v)}</text>
            ))}
            {groups && pts.map((p, i) => (lean ? (
              <text key={`g${i}`} transform={`translate(${xAt(i) + 3} ${PLOT_H + 8}) rotate(-40)`} textAnchor="end" fill={ink.muted} fontSize={9} fontFamily={FONT}>
                {truncate(p.label ?? '', 18)}<title>{p.label}</title>
              </text>
            ) : (
              <text key={`g${i}`} x={xAt(i)} y={PLOT_H + 12} textAnchor="middle" fill={ink.muted} fontSize={9} fontFamily={FONT}>{p.label}</text>
            )))}
            {/* Cells under the lines. */}
            {panel.lines.map((l) => l.cells && (
              <g key={`c${l.key}`} fill={l.color} fillOpacity={0.22}>
                {l.cells.x.map((x, i) => {
                  const y = l.cells!.y[i]
                  return x == null || y == null ? null : <circle key={i} cx={xOf(x)} cy={yOf(y)} r={1.4} />
                })}
              </g>
            ))}
            {panel.lines.map((l) => l.lo && l.hi && finiteRuns(l.lo.map((v, i) => (v == null || l.hi![i] == null ? null : v))).map((run, ri) => (
              <polygon
                key={`b${l.key}-${ri}`} fill={l.color} fillOpacity={0.16} stroke="none"
                points={[...run.map((i) => `${xAt(i).toFixed(1)},${yOf(l.hi![i] as number).toFixed(1)}`),
                  ...[...run].reverse().map((i) => `${xAt(i).toFixed(1)},${yOf(l.lo![i] as number).toFixed(1)}`)].join(' ')}
              />
            )))}
            {tpl && (
              <polyline fill="none" stroke={ink.title} strokeWidth={1.5} strokeDasharray="5 4" opacity={0.8}
                points={tpl.map((v, i) => `${xAt(i).toFixed(1)},${tY(v).toFixed(1)}`).join(' ')} data-trend-template>
                <title>template</title>
              </polyline>
            )}
            {panel.lines.map((l) => {
              const runs = finiteRuns(l.values)
              const tip = `${l.label}${panel.title ? ` | ${panel.title}` : ''}`
              const click = onLineClick ? () => onLineClick(l, panel) : undefined
              return (
                <g key={l.key} style={click ? { cursor: 'pointer' } : undefined} onClick={click} data-trend-line={l.label}>
                  {runs.map((run, ri) => (run.length === 1 ? (
                    <circle key={ri} cx={xAt(run[0])} cy={yOf(l.values[run[0]] as number)} r={2.2} fill={l.color} opacity={l.opacity} />
                  ) : (
                    <polyline key={ri} fill="none" stroke={l.color} strokeWidth={l.width} strokeOpacity={l.opacity} strokeLinejoin="round"
                      points={run.map((i) => `${xAt(i).toFixed(1)},${yOf(l.values[i] as number).toFixed(1)}`).join(' ')} />
                  )))}
                  {click && runs.map((run, ri) => (
                    <polyline key={`h${ri}`} fill="none" stroke="transparent" strokeWidth={8}
                      points={run.map((i) => `${xAt(i).toFixed(1)},${yOf(l.values[i] as number).toFixed(1)}`).join(' ')} />
                  ))}
                  <title>{onLineClick ? `${tip} (click to use as a template)` : tip}</title>
                </g>
              )
            })}
          </g>
        )
      })}
      <text x={16 + LEFT + (cols * (panelW + GAP) - GAP - LEFT) / 2} y={gridTop + gridH + 12} textAnchor="middle" fill={ink.muted} fontSize={10} fontFamily={FONT}>
        {data.x.label}
      </text>
      <g transform={`translate(16 ${legendTop})`}>
        {shown.map((item, i) => (
          <g key={`${item.label}-${item.color}`} transform={`translate(${(i % perRow) * LEGEND_ITEM_W} ${Math.floor(i / perRow) * 16})`}>
            <line x1={0} x2={14} y1={6} y2={6} stroke={item.color} strokeWidth={2.5} />
            <text x={18} y={9} fill={ink.text} fontSize={10} fontFamily={FONT}>{truncate(item.label, 22)}<title>{item.label}</title></text>
          </g>
        ))}
        {legend.length > shown.length && (
          <text x={(shown.length % perRow) * LEGEND_ITEM_W} y={Math.floor(shown.length / perRow) * 16 + 9} fill={ink.muted} fontSize={10} fontFamily={FONT}>
            and {legend.length - shown.length} more
          </text>
        )}
      </g>
      {notes.map((n, i) => (
        <text key={i} x={16} y={notesTop + i * 15} fill={ink.muted} fontSize={10} fontFamily={FONT} data-trend-note>
          {truncate(n, noteChars)}<title>{n}</title>
        </text>
      ))}
    </svg>
  )
})

export default ExpressionTrendFigure
