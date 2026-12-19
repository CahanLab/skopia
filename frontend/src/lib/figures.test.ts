import { describe, it, expect } from 'vitest'
import { defaultTitle, divergingColor, truncate, figureFilename, figureInk, labelLeaderStroke, trendFigureFromConfig, type FigureRecord } from './figures'
import { TREND_DEFAULTS } from './trends'

const rec = (over: Partial<FigureRecord> = {}): FigureRecord => ({
  id: 'fig_3', kind: 'enrichment_heatmap', title: 'Programs by cluster', caption: '', created_at: 't', updated_at: 't',
  inputs: { enrichment_keys: ['gsea_leiden_batch'] }, params: { padj_max: 0.05 },
  provenance: { steps: [4], created_step: 5, source: '' }, ...over,
})

describe('defaultTitle', () => {
  it('names enrichment figures after their inputs and barplots after their columns', () => {
    expect(defaultTitle('enrichment_heatmap', { enrichment_keys: ['gsea_leiden_batch'] }, { gsea_leiden_batch: 'GSEA: leiden (5 groups vs rest)' }))
      .toBe('Enrichment heatmap: GSEA: leiden (5 groups vs rest)')
    expect(defaultTitle('enrichment_network', { enrichment_keys: ['k'] }, {})).toBe('Enrichment network: k')
    expect(defaultTitle('composition_barplot', { column_a: 'leiden', column_b: 'sample' }, {})).toBe('Composition of leiden by sample')
  })
  it('names a trend figure as the backend does: its rows, then its axis', () => {
    const line = { source: 'line', lines: [{ name: 'L1' }, { name: 'L2' }] }
    expect(defaultTitle('expression_trend', { gene_sets: [{ name: 'S' }], genes: ['g0'], position: line }, {}))
      .toBe('Trend: S, g0 along L1, L2')
    expect(defaultTitle('expression_trend', { gene_sets: [], genes: ['a', 'b', 'c', 'd', 'e'], position: { source: 'groups', column: 'stage' } }, {}))
      .toBe('Trend: a, b, c and 2 more by stage')
    expect(defaultTitle('expression_trend', { genes: ['a'], position: { source: 'embedding', embedding: 'X_umap', dim: 1 } }, {}))
      .toBe('Trend: a along X_umap 2')
    expect(defaultTitle('expression_trend', { genes: ['a'], position: { source: 'obs', column: 'dpt' } }, {}))
      .toBe('Trend: a along dpt')
  })
})

describe('divergingColor', () => {
  it('is white at zero, red-ish positive and blue-ish negative for rdbu, clamped at vmax', () => {
    expect(divergingColor(0, 2, 'rdbu')).toBe('rgb(247,247,247)')
    const pos = divergingColor(2, 2, 'rdbu')
    const neg = divergingColor(-2, 2, 'rdbu')
    const [pr, , pb] = pos.match(/\d+/g)!.map(Number)
    const [nr, , nb] = neg.match(/\d+/g)!.map(Number)
    expect(pr).toBeGreaterThan(pb)
    expect(nb).toBeGreaterThan(nr)
    expect(divergingColor(99, 2, 'rdbu')).toBe(pos)
    expect(divergingColor(1, 0, 'rdbu')).toBe('rgb(247,247,247)')   // vmax 0 never divides by zero
  })
})

describe('truncate + figureFilename', () => {
  it('truncates with an ellipsis and makes a safe filename', () => {
    expect(truncate('HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION', 20)).toBe('HALLMARK_EPITHELIAL…')
    expect(truncate('short', 20)).toBe('short')
    expect(figureFilename(rec(), 'svg')).toBe('fig_3_Programs_by_cluster.svg')
    expect(figureFilename(rec({ title: '  a/b:c  ' }), 'png')).toBe('fig_3_a_b_c.png')
  })
})

describe('tab configs become figure records', () => {
  it('maps a barplot config, preferring a named subset over indices', async () => {
    const { barplotFigureFromConfig } = await import('./figures')
    const cfg = { columnA: 'leiden', columnB: 'sample', order: 'share' as const, shareOf: 'A', normalize: false, minCells: 5, showValues: true }
    expect(barplotFigureFromConfig(cfg, 'chondro', [1, 2])).toEqual({
      kind: 'composition_barplot',
      inputs: { column_a: 'leiden', column_b: 'sample', cell_subset: 'chondro', cell_indices: null },
      params: { order: 'share', share_of: 'A', normalize: false, min_cells: 5, show_values: true },
    })
    expect(barplotFigureFromConfig({ ...cfg, shareOf: null }, null, [1, 2]).inputs).toEqual({ column_a: 'leiden', column_b: 'sample', cell_subset: null, cell_indices: [1, 2] })
    expect(barplotFigureFromConfig(cfg, null, null).params.share_of).toBe('A')
  })
  it('maps a heatmap config to gene sets {name, genes} and display params', async () => {
    const { heatmapFigureFromConfig } = await import('./figures')
    const cfg = {
      selectedGeneSets: [{ id: 'x', name: 'collagen', genes: ['Col1a1', 'Col1a2'] }], cellOrdering: 'line_position' as const,
      obsColumn: 'leiden', lineName: 'L1', geneOrdering: 'peak_position' as const, aggregateGeneSets: true, nBins: 20, cellIndices: [3, 4],
    }
    expect(heatmapFigureFromConfig(cfg, null, 'log1p')).toEqual({
      kind: 'expression_heatmap',
      inputs: { gene_sets: [{ name: 'collagen', genes: ['Col1a1', 'Col1a2'] }], marker_key: null, marker_restrict: null, marker_group_order: null, obs_column: 'leiden', line_name: 'L1', transform: 'log1p', groups: null, then_by: null, cell_subset: null, cell_indices: [3, 4] },
      params: {
        cell_ordering: 'line_position', gene_ordering: 'peak_position', aggregate_gene_sets: true, n_bins: 20, group_columns: false, scale_rows: true,
        // no geneSetScoring on the config: the Display defaults
        gene_set_scoring_method: 'mean', gene_set_per_gene_norm: 'zscore_mad', gene_set_per_gene_clip: 1, gene_set_aggregation: 'mean',
      },
    })
    // the tab never draws with the active subset, so callers pass null; the helper still honours one if given
    expect(heatmapFigureFromConfig({ ...cfg, cellIndices: null }, 'chondro').inputs.cell_subset).toBe('chondro')
    expect(heatmapFigureFromConfig(cfg, null).inputs.transform).toBeNull()
  })
  it('sends the heatmap groups only when the cells are grouped by the column', async () => {
    const { heatmapFigureFromConfig, heatmapGroupsFor } = await import('./figures')
    const base = {
      selectedGeneSets: [{ name: 's', genes: ['A'] }], obsColumn: 'leiden', lineName: null,
      geneOrdering: 'as_provided', aggregateGeneSets: false, nBins: 0, groups: ['2', '0'],
    }
    for (const ordering of ['category', 'category_then_similarity', 'category_then_position']) {
      expect(heatmapGroupsFor({ ...base, cellOrdering: ordering })).toEqual(['2', '0'])
    }
    expect(heatmapFigureFromConfig({ ...base, cellOrdering: 'category' }, null).inputs.groups).toEqual(['2', '0'])
    // an ordering that ignores the column ignores a pick left over from it
    expect(heatmapGroupsFor({ ...base, cellOrdering: 'similarity' })).toBeNull()
    expect(heatmapGroupsFor({ ...base, cellOrdering: 'category', groups: [] })).toBeNull()
    expect(heatmapGroupsFor({ ...base, cellOrdering: 'category', obsColumn: null })).toBeNull()
    expect(heatmapGroupsFor({ ...base, cellOrdering: 'category', groups: undefined })).toBeNull()
  })
})

describe('figureInk', () => {
  it('keeps the light ink the dark panel has always drawn with', () => {
    expect(figureInk('#16213e')).toEqual({ title: '#eee', text: '#ccc', muted: '#aaa', grid: '#0f3460', mark: '#ccc', warn: '#e9a23b' })
  })
  it('switches to dark ink on a light background, three- or six-digit hex, either case', () => {
    const dark = { title: '#111', text: '#333', muted: '#555', grid: '#d0d0d0', mark: '#666', warn: '#a66300' }
    expect(figureInk('#ffffff')).toEqual(dark)
    expect(figureInk('#FFF')).toEqual(dark)
    expect(figureInk('#f5f0e1')).toEqual(dark)
  })
  it('picks whichever ink contrasts more: dark on yellow, light on black', () => {
    expect(figureInk('#ffff00').text).toBe('#333')
    expect(figureInk('#000000').text).toBe('#ccc')
  })
  it('falls back to the dark-panel ink for anything that is not hex', () => {
    expect(figureInk('white').text).toBe('#ccc')
    expect(figureInk(undefined).text).toBe('#ccc')
  })
})

describe('one heatmap column per group', () => {
  const base = {
    selectedGeneSets: [{ name: 's', genes: ['A', 'B'] }], obsColumn: 'leiden', lineName: null,
    geneOrdering: 'as_provided', aggregateGeneSets: true, nBins: 50, groupColumns: true,
  }
  it('applies to aggregate rows under a category ordering only', async () => {
    const { groupColumnsFor } = await import('./figures')
    for (const ordering of ['category', 'category_then_similarity', 'category_then_position']) {
      expect(groupColumnsFor({ ...base, cellOrdering: ordering })).toBe(true)
    }
    expect(groupColumnsFor({ ...base, cellOrdering: 'similarity' })).toBe(false)
    expect(groupColumnsFor({ ...base, cellOrdering: 'category', obsColumn: null })).toBe(false)
    expect(groupColumnsFor({ ...base, cellOrdering: 'category', aggregateGeneSets: false })).toBe(false)
    expect(groupColumnsFor({ ...base, cellOrdering: 'category', groupColumns: undefined })).toBe(false)
  })
  it('a figure records it as a param', async () => {
    const { heatmapFigureFromConfig } = await import('./figures')
    expect(heatmapFigureFromConfig({ ...base, cellOrdering: 'category' }, null).params.group_columns).toBe(true)
    expect(heatmapFigureFromConfig({ ...base, cellOrdering: 'similarity' }, null).params.group_columns).toBe(false)
  })
})

describe('raw values in the per-group view', () => {
  const base = {
    selectedGeneSets: [{ name: 's', genes: ['A', 'B'] }], obsColumn: 'leiden', lineName: null, cellOrdering: 'category',
    geneOrdering: 'as_provided', aggregateGeneSets: true, nBins: 50, groupColumns: true,
  }
  it('are sent only with one column per group', async () => {
    const { scaleRowsFor } = await import('./figures')
    expect(scaleRowsFor({ ...base, scaleRows: false })).toBe(false)
    expect(scaleRowsFor({ ...base, scaleRows: true })).toBe(true)
    expect(scaleRowsFor(base)).toBe(true)
    expect(scaleRowsFor({ ...base, scaleRows: false, groupColumns: false })).toBe(true)
    expect(scaleRowsFor({ ...base, scaleRows: false, cellOrdering: 'similarity' })).toBe(true)
  })
  it('a figure records scale_rows', async () => {
    const { heatmapFigureFromConfig } = await import('./figures')
    expect(heatmapFigureFromConfig({ ...base, scaleRows: false }, null).params.scale_rows).toBe(false)
    expect(heatmapFigureFromConfig(base, null).params.scale_rows).toBe(true)
  })
})

describe('labelLeaderStroke', () => {
  it('draws leader lines light on a dark background and dark on a light one', () => {
    expect(labelLeaderStroke('#16213e')).toBe('rgba(255,255,255,0.55)')
    expect(labelLeaderStroke('#000000')).toBe('rgba(255,255,255,0.55)')
    expect(labelLeaderStroke('#ffffff')).toBe('rgba(0,0,0,0.55)')
    expect(labelLeaderStroke('#f5f0e1')).toBe('rgba(0,0,0,0.55)')
  })
  it('keeps the light line for anything that is not hex', () => {
    expect(labelLeaderStroke('white')).toBe('rgba(255,255,255,0.55)')
    expect(labelLeaderStroke(undefined)).toBe('rgba(255,255,255,0.55)')
  })
})

describe('trendFigureFromConfig', () => {
  const cfg = {
    selectedGeneSets: [{ name: 'S', genes: ['a', 'b'] }], plotType: 'trend' as const,
    cellOrdering: 'none', obsColumn: null, lineName: null, geneOrdering: 'as_provided', aggregateGeneSets: false, nBins: 50,
    trend: {
      position: { source: 'line' as const, lines: [{ name: 'L1' }, { name: 'L2', reversed: true }], measure: 'position' as const },
      genes: ['Sox2'], params: { ...TREND_DEFAULTS, split_by: ['stage'] },
    },
  }
  it('freezes each line\'s cells and the mask, as the tab drew them', () => {
    const body = trendFigureFromConfig(cfg, null, [1, 2, 3], (n) => (n === 'L1' ? [4, 5] : undefined), 'log1p')
    expect(body.kind).toBe('expression_trend')
    expect(body.inputs).toEqual({
      gene_sets: [{ name: 'S', genes: ['a', 'b'] }], genes: ['Sox2'], transform: 'log1p', cell_subset: null, cell_indices: [1, 2, 3],
      position: { source: 'line', measure: 'position', lines: [{ name: 'L1', reversed: false, cell_indices: [4, 5] }, { name: 'L2', reversed: true, cell_indices: null }] },
    })
    expect(body.params.split_by).toEqual(['stage'])
    expect(body.params.gene_set_scoring_method).toBe('mean')
  })
  it('a named subset is sent by name, not as indices', () => {
    const body = trendFigureFromConfig(cfg, 'mes', [1, 2, 3], () => undefined, null)
    expect(body.inputs.cell_subset).toBe('mes')
    expect(body.inputs.cell_indices).toBeNull()
  })
})
