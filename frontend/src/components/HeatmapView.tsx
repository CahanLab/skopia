/**
 * HeatmapView — the Expression tab of the center panel: a canvas expression
 * heatmap (genes × ordered cells), an SVG scanpy-style dot plot (genes ×
 * groups), from gene sets and/or the top marker genes of a stored marker
 * run, or an SVG trend plot (expression against a cell position, from gene
 * sets and typed genes). All read the same config; the plot type decides
 * the request and the renderer.
 *
 * Rollback: delete this file, HeatmapConfigModal.tsx, and remove imports
 * from App.tsx plus the heatmap state from store.ts.
 */

import { useState, useEffect, useCallback, useMemo, useRef } from 'react'
import { useStore, HeatmapConfig } from '../store'
import { useDataActions, appendDataset, createFigure, fetchDotplotData, fetchTrendData, syncLinesToBackend } from '../hooks/useData'
import { heatmapFigureFromConfig, dotplotFigureFromConfig, trendFigureFromConfig, heatmapGroupsFor, groupColumnsFor, scaleRowsFor, thenByFor } from '../lib/figures'
import { heatmapCellScope } from '../lib/heatmapCells'
import { markerSummary, normalizeHeatmapConfig, rowsFromConfig } from '../lib/markerSelection'
import { DEFAULT_GENE_SET_SCORING, scoringParams, scoringSummary } from '../lib/geneSetScoring'
import HeatmapConfigModal from './HeatmapConfigModal'
import ExpressionHeatmapFigure from './figures/ExpressionHeatmapFigure'
import ExpressionDotplotFigure from './figures/ExpressionDotplotFigure'
import { ExpressionTrendFigure } from './figures/ExpressionTrendFigure'
import TemplateMatchPanel from './TemplateMatchPanel'
import type { ExpressionHeatmapData as HeatmapData, ExpressionDotplotData } from '../lib/figures'
import { trendOptionsOf, trendRequest, type TrendData, type TrendLine } from '../lib/trends'

// ---------------------------------------------------------------------------
// HeatmapView (main component)
// ---------------------------------------------------------------------------

export default function HeatmapView() {
  const rawConfig = useStore((s) => s.heatmapConfig)
  const setHeatmapConfig = useStore((s) => s.setHeatmapConfig)
  const drawnLines = useStore((s) => s.drawnLines)
  const displayPreferences = useStore((s) => s.displayPreferences)
  const activeSlot = useStore((s) => s.activeSlot)
  const refreshFigures = useStore((s) => s.refreshFigures)
  const setActiveFigureId = useStore((s) => s.setActiveFigureId)
  const setCenterPanelView = useStore((s) => s.setCenterPanelView)
  const activeCellMask = useStore((s) => s.activeCellMask)
  const activeSubsetName = useStore((s) => s.activeSubsetName)
  // A config saved before plot types and marker sources is a gene-set heatmap.
  const heatmapConfig = useMemo(() => (rawConfig ? normalizeHeatmapConfig(rawConfig) : null), [rawConfig])
  const cellScope = useMemo(
    () => heatmapCellScope(heatmapConfig?.cellIndices, activeCellMask, activeSubsetName),
    [heatmapConfig?.cellIndices, activeCellMask, activeSubsetName],
  )
  // The drawn cells alone: saving the mask as a subset renames it without
  // changing a cell, and must not recompute the plot.
  const drawnCells = useMemo(
    () => heatmapCellScope(heatmapConfig?.cellIndices, activeCellMask, null).indices,
    [heatmapConfig?.cellIndices, activeCellMask],
  )
  // A line's own cells (its selection along it, Shapes → Select cells), or
  // undefined for every plotted cell; the backend narrows them by the mask.
  const lineCells = useCallback((name: string) => {
    const line = drawnLines.find((l) => l.name === name)
    return line && line.projections.length ? line.projections.map((p) => p.cellIndex) : undefined
  }, [drawnLines])
  // What of the drawn lines a trend plot reads: refetch when a line it uses
  // moves or its selection changes, not on every edit of another shape.
  const trendLineKey = useMemo(() => {
    const pos = heatmapConfig?.plotType === 'trend' ? heatmapConfig.trend?.position : null
    if (!pos || pos.source !== 'line') return ''
    return pos.lines.map((entry) => {
      const l = drawnLines.find((d) => d.name === entry.name)
      return l ? `${l.name}:${l.closed}:${JSON.stringify(l.smoothedPoints ?? l.points)}:${l.projections.length}:${l.projections[0]?.cellIndex ?? ''}` : `${entry.name}:gone`
    }).join('|')
  }, [heatmapConfig, drawnLines])
  // Mask changes can overlap requests; only the latest may land.
  const requestSeq = useRef(0)
  const saveAsFigure = useCallback(async () => {
    if (!heatmapConfig) return
    try {
      // What the tab drew: the config's cells narrowed by the mask, under the display transform.
      const transform = displayPreferences.expressionTransform === 'log1p' ? 'log1p' as const : null
      const cfg = { ...heatmapConfig, cellIndices: cellScope.indices }
      const body = heatmapConfig.plotType === 'dotplot'
        ? dotplotFigureFromConfig(cfg, cellScope.subset, transform)
        : heatmapConfig.plotType === 'trend'
          ? trendFigureFromConfig(cfg, cellScope.subset, cellScope.indices, lineCells, transform)
          : heatmapFigureFromConfig(cfg, cellScope.subset, transform)
      const rec = await createFigure(body, activeSlot)
      refreshFigures(); setActiveFigureId(rec.id); setCenterPanelView('figures')
    } catch (e) {
      setError((e as Error).message)
    }
  }, [heatmapConfig, cellScope, lineCells, displayPreferences.expressionTransform, activeSlot, refreshFigures, setActiveFigureId, setCenterPanelView])
  const { colorByGene } = useDataActions()

  const [configOpen, setConfigOpen] = useState(!heatmapConfig)
  const [data, setData] = useState<HeatmapData | null>(null)
  const [dotData, setDotData] = useState<ExpressionDotplotData | null>(null)
  const [trendData, setTrendData] = useState<TrendData | null>(null)
  // Template matching under a trend plot: its dashed overlay, and a clicked line to start from.
  const [templateOverlay, setTemplateOverlay] = useState<number[] | null>(null)
  const [templateSeed, setTemplateSeed] = useState<{ line: TrendLine; nonce: number } | null>(null)
  const [loading, setLoading] = useState(false)
  const [error, setError] = useState<string | null>(null)
  const plotRef = useRef<HTMLDivElement>(null)
  const [plotWidth, setPlotWidth] = useState(720)
  useEffect(() => {
    const el = plotRef.current
    if (!el) return
    const ro = new ResizeObserver(() => setPlotWidth(Math.max(320, el.clientWidth - 16)))
    ro.observe(el)
    return () => ro.disconnect()
  }, [data, dotData, trendData])

  // Fetch when the config or the cells it draws change
  useEffect(() => {
    if (!heatmapConfig) return
    fetchPlotData(heatmapConfig, drawnCells)
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [heatmapConfig, drawnCells, trendLineKey])

  const fetchPlotData = async (config: ReturnType<typeof normalizeHeatmapConfig>, cellIndices: number[] | null) => {
    const seq = ++requestSeq.current
    if (cellIndices && cellIndices.length === 0) {
      // An older request still in flight is now ignored, so its finally
      // will not clear the spinner — clear it here.
      setLoading(false)
      setData(null); setDotData(null); setTrendData(null)
      setError(config.cellIndices?.length
        ? 'The cell mask excludes every cell this plot is restricted to. Reset the mask or reconfigure.'
        : 'The cell mask has no active cells. Reset the mask.')
      return
    }
    setLoading(true)
    setError(null)
    try {
      // The backend must hold the lines this plot reads. The whole list, as
      // the shapes sync sends it: a partial copy (no dimX/dimY, closed or
      // colors) replaced the stored shapes, and drew against the wrong axes.
      const readsLines = (config.plotType === 'heatmap' && config.lineName)
        || (config.plotType === 'trend' && config.trend?.position.source === 'line')
      if (readsLines && drawnLines.length > 0) await syncLinesToBackend(drawnLines, activeSlot)

      const transform = displayPreferences.expressionTransform === 'log1p' ? 'log1p' : null

      if (config.plotType === 'trend') {
        if (!(config.selectedGeneSets ?? []).length && !(config.trend?.genes ?? []).length) {
          setTrendData(null)
          throw new Error('Nothing to plot yet: pick gene sets or type genes in the settings.')
        }
        const result = await fetchTrendData(trendRequest(config, cellIndices, lineCells, transform), activeSlot)
        if (seq !== requestSeq.current) return
        setData(null); setDotData(null)
        setTrendData(result)
        return
      }

      const rows = rowsFromConfig(config)

      if (config.plotType === 'dotplot') {
        const d = config.dotplot
        const result = await fetchDotplotData({
          ...rows,
          obs_column: config.obsColumn,
          transform,
          cell_indices: cellIndices,
          expression_cutoff: d.expressionCutoff,
          color_by: d.colorBy,
          standard_scale: d.standardScale,
          gene_ordering: d.geneOrdering,
          groups: d.groups && d.groups.length ? d.groups : null,
          group_ordering: d.groupOrdering,
          then_by: thenByFor(config),
        }, activeSlot)
        if (seq !== requestSeq.current) return
        setData(null); setTrendData(null)
        setDotData(result)
        return
      }

      const response = await fetch(appendDataset('/api/heatmap/data'), {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          ...rows,
          aggregate_gene_sets: config.aggregateGeneSets,
          // a config saved before the option scores as the Display defaults, as its figure does
          ...scoringParams(config.geneSetScoring ?? DEFAULT_GENE_SET_SCORING),
          group_columns: groupColumnsFor(config),
          scale_rows: scaleRowsFor(config),
          cell_ordering: config.cellOrdering,
          obs_column: config.obsColumn,
          line_name: config.lineName,
          gene_ordering: config.geneOrdering,
          n_bins: config.nBins,
          transform,
          cell_indices: cellIndices,
          groups: heatmapGroupsFor(config),
          then_by: thenByFor(config),
        }),
      })

      if (!response.ok) {
        const err = await response.json().catch(() => ({ detail: 'Unknown error' }))
        throw new Error(err.detail || `HTTP ${response.status}`)
      }

      const result: HeatmapData = await response.json()
      if (seq !== requestSeq.current) return
      setDotData(null); setTrendData(null)
      setData(result)
    } catch (err) {
      if (seq !== requestSeq.current) return
      setError((err as Error).message)
      setData(null); setDotData(null); setTrendData(null)
    } finally {
      if (seq === requestSeq.current) setLoading(false)
    }
  }

  const handleGeneClick = useCallback((gene: string) => {
    colorByGene(gene)
  }, [colorByGene])

  // Show config panel
  if (configOpen || !heatmapConfig) {
    return (
      <HeatmapConfigModal
        config={heatmapConfig}
        onApply={(config: HeatmapConfig) => {
          setHeatmapConfig(config)
          setConfigOpen(false)
        }}
        onCancel={() => setConfigOpen(false)}
      />
    )
  }

  const isDotplot = heatmapConfig.plotType === 'dotplot'
  const isTrend = heatmapConfig.plotType === 'trend'

  // A trend plot stays up while it reloads, so the template panel under it
  // keeps its results when "Plot ticked" changes the rows.
  if (loading && !(isTrend && trendData)) {
    return (
      <div style={hmStyles.centered}>
        <div style={{ color: '#aaa', fontSize: '14px' }}>Computing {isDotplot ? 'dot plot' : isTrend ? 'trend plot' : 'heatmap'}...</div>
      </div>
    )
  }

  if (error) {
    return (
      <div style={hmStyles.centered}>
        <div style={{ color: '#e94560', fontSize: '13px', marginBottom: '12px' }}>{error}</div>
        <button style={hmStyles.settingsButton} onClick={() => setConfigOpen(true)}>
          Reconfigure
        </button>
      </div>
    )
  }

  const empty = isTrend ? (!trendData || trendData.series.length === 0)
    : isDotplot ? (!dotData || dotData.genes.length === 0) : (!data || data.matrix.length === 0)
  const nHidden = isDotplot ? dotData?.n_genes_hidden : data?.n_genes_hidden
  if (empty) {
    return (
      <div style={hmStyles.centered}>
        <div style={{ color: '#888', fontSize: '13px', marginBottom: '12px' }}>
          {nHidden
            ? `${nHidden === 1 ? 'The selected gene is' : `All ${nHidden} selected genes are`} hidden by the active gene mask (Genes ⋯ → Gene mask…).`
            : heatmapConfig.markerSource
              ? 'No marker gene passed the filters. Loosen them or raise Top N.'
              : 'No data to display. Check that selected gene sets contain valid genes.'}
        </div>
        <button style={hmStyles.settingsButton} onClick={() => setConfigOpen(true)}>
          Settings
        </button>
      </div>
    )
  }

  const markerNote = heatmapConfig.markerSource ? ` · ${markerSummary(heatmapConfig.markerSource)}` : ''
  const aggregateNote = !isDotplot && heatmapConfig.aggregateGeneSets
    ? ` · set rows: ${scoringSummary(heatmapConfig.geneSetScoring ?? DEFAULT_GENE_SET_SCORING)}${scaleRowsFor(heatmapConfig) ? '' : ', raw group means'}` : ''

  return (
    <div style={hmStyles.wrapper}>
      {/* Toolbar */}
      <div style={hmStyles.toolbar}>
        <button style={hmStyles.settingsButton} onClick={() => setConfigOpen(true)}>
          Settings
        </button>
        <button style={hmStyles.settingsButton} onClick={saveAsFigure} title="Keep this plot as a figure record (Figures tab): editable, exportable, with provenance">
          Save as figure
        </button>
        <span style={hmStyles.info}>
          {isTrend && trendData ? (
            <>
              {trendData.rows.length} {trendData.rows.length === 1 ? 'row' : 'rows'} against {trendData.x.label} · {trendData.x.points.length} points
              {trendData.splits.length > 1 && ` · ${trendData.splits.length} splits`} ({trendData.n_cells.toLocaleString()} cells)
            </>
          ) : isDotplot && dotData ? (
            <>
              {dotData.genes.length} genes &times; {dotData.categories.length} groups of {(dotData.group_levels ?? [dotData.obs_column]).join(' × ')} ({dotData.n_cells.toLocaleString()} cells)
            </>
          ) : data ? (
            <>
              {data.row_labels.length} {heatmapConfig.aggregateGeneSets ? 'sets' : 'genes'} &times; {data.n_bins} {data.group_columns ? 'groups' : data.n_bins < data.n_cells ? 'bins' : 'cells'}
              {data.n_bins < data.n_cells && ` (${data.n_cells.toLocaleString()} cells)`}
            </>
          ) : null}
          {markerNote}{aggregateNote}
          {heatmapConfig?.cellLabel && ` · ${heatmapConfig.cellLabel}`}
          {activeCellMask && ` · cell mask${activeSubsetName ? ` (${activeSubsetName})` : ''}`}
          {data?.cell_ordering_method === 'centroids' && (
            <span
              style={{ color: '#e9a23b' }}
              title="Too many cells for exact hierarchical clustering: the cells were collapsed to 500 k-means centroids, the centroids were clustered, and each centroid's cells were laid out along the axis to the next one."
            >
              {' · cells clustered via centroids'}
            </span>
          )}
          {!!nHidden && (
            <span
              style={{ color: '#e9a23b' }}
              title="These genes are in the chosen sets but hidden by the active gene mask (Genes ⋯ → Gene mask…)."
            >
              {` · ${nHidden} hidden by gene mask`}
            </span>
          )}
        </span>
        {!isTrend && <span style={hmStyles.hint}>Click a gene {isDotplot ? 'label' : 'row'} to color scatter plot</span>}
      </div>

      {isTrend && trendData ? (
        <div ref={plotRef} style={hmStyles.svgContainer} data-trend-view>
          {loading && <div style={{ color: '#aaa', fontSize: '12px', padding: '4px 0' }}>Updating…</div>}
          <ExpressionTrendFigure
            data={trendData} width={plotWidth} template={templateOverlay}
            onLineClick={(line) => setTemplateSeed({ line, nonce: Date.now() })}
          />
          <TemplateMatchPanel
            data={trendData} config={heatmapConfig} cells={drawnCells} lineCells={lineCells}
            transform={displayPreferences.expressionTransform === 'log1p' ? 'log1p' : null}
            width={plotWidth} seed={templateSeed} onTemplate={setTemplateOverlay} onGeneClick={handleGeneClick}
            onPlotGenes={(genes) => {
              const t = trendOptionsOf(heatmapConfig)
              if (t) setHeatmapConfig({ ...heatmapConfig, trend: { ...t, genes } })
            }}
          />
        </div>
      ) : isDotplot && dotData ? (
        <div ref={plotRef} style={hmStyles.svgContainer}>
          <ExpressionDotplotFigure data={dotData} params={dotplotFigureFromConfig(heatmapConfig, null).params} width={plotWidth} onGeneClick={handleGeneClick} />
        </div>
      ) : data ? (
        <ExpressionHeatmapFigure data={data} onGeneClick={handleGeneClick} legends="floating" />
      ) : null}
    </div>
  )
}

// ---------------------------------------------------------------------------
// Styles
// ---------------------------------------------------------------------------

const hmStyles: Record<string, React.CSSProperties> = {
  wrapper: {
    display: 'flex',
    flexDirection: 'column',
    height: '100%',
    overflow: 'hidden',
  },
  toolbar: {
    display: 'flex',
    alignItems: 'center',
    gap: '12px',
    padding: '8px 12px',
    borderBottom: '1px solid #0f3460',
    flexShrink: 0,
  },
  settingsButton: {
    padding: '4px 12px',
    fontSize: '12px',
    whiteSpace: 'nowrap',
    flexShrink: 0,
    backgroundColor: '#0f3460',
    color: '#aaa',
    border: '1px solid #1a1a2e',
    borderRadius: '4px',
    cursor: 'pointer',
  },
  info: {
    fontSize: '12px',
    color: '#888',
  },
  hint: {
    fontSize: '11px',
    color: '#555',
    marginLeft: 'auto',
  },
  centered: {
    display: 'flex',
    flexDirection: 'column',
    alignItems: 'center',
    justifyContent: 'center',
    height: '100%',
    padding: '20px',
  },
  svgContainer: {
    flex: 1,
    overflow: 'auto',
    padding: '8px',
  },
}
