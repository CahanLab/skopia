import { describe, it, expect } from 'vitest'
import { FIGURE_SCHEMAS, coerceParams, visibleFields, fieldOptions, blankLabel } from './figureSchemas'

// A literal copy of backend/skopia/config.yaml `figures:` — the schema must
// name exactly the params the backend accepts, or a form field would 400.
const BACKEND_DEFAULTS: Record<string, Record<string, unknown>> = {
  enrichment_heatmap: {
    value: 'nes', padj_max: 0.05, top_n: 5, direction: 'both', collapse_jaccard: 0.5, row_order: 'peak',
    col_order: 'input', row_custom_order: null, col_custom_order: null, colormap: 'rdbu', vmax: null, show_values: false, label_max_chars: 40, cell_size: 14,
  },
  enrichment_network: {
    value: 'nes', padj_max: 0.05, top_n: 5, direction: 'both', set_edge_jaccard: 0.3, layout: 'force', seed: 0,
    node_size_by: 'degree', edge_width_by: 'value', label_max_chars: 30, colormap: 'rdbu',
  },
  composition_barplot: { order: 'category', share_of: null, normalize: true, min_cells: 0, show_values: false },
  expression_heatmap: {
    cell_ordering: 'category', gene_ordering: 'as_provided', aggregate_gene_sets: false, n_bins: 50, group_columns: false, scale_rows: true,
    marker_top_n: 5, marker_min_pct_in: null, marker_max_pct_out: null, marker_min_log2fc: null, marker_max_padj: null, marker_rank_by: 'score',
    gene_set_scoring_method: 'mean', gene_set_per_gene_norm: 'zscore_mad', gene_set_per_gene_clip: 1.0, gene_set_aggregation: 'mean',
  },
  cnv_plot: {
    plot_type: 'heatmap', genome_axis: 'x', group_by: null, nest_clones: true, min_cells: 10,
    row_mode: 'cells', max_rows: 400, group_order: 'cnv_score', vmax: null, colormap: 'rdbu',
  },
  expression_dotplot: {
    marker_top_n: 5, marker_min_pct_in: null, marker_max_pct_out: null, marker_min_log2fc: null, marker_max_padj: null, marker_rank_by: 'score',
    color_by: 'mean', standard_scale: 'none', expression_cutoff: 0.0, gene_ordering: 'as_provided', group_ordering: 'as_given',
    swap_axes: false, colormap: 'viridis', vmax: null, dot_max: null, background: '#16213e',
  },
  expression_trend: {
    binning: 'window', n_points: 50, window_fraction: 0.1, n_bins: 20, bin_spacing: 'width', min_cells: 10,
    split_by: null, set_values: 'both', layout: 'auto', y_scale: 'minmax', band: 'none', show_cells: false,
    background: '#16213e', gene_set_scoring_method: 'mean', gene_set_per_gene_norm: 'zscore_mad',
    gene_set_per_gene_clip: 1.0, gene_set_aggregation: 'mean',
  },
}

describe('FIGURE_SCHEMAS', () => {
  it('covers every backend param for every kind, and nothing else', () => {
    for (const [kind, defaults] of Object.entries(BACKEND_DEFAULTS)) {
      const names = FIGURE_SCHEMAS[kind as keyof typeof FIGURE_SCHEMAS].map((f) => f.name).sort()
      expect(names).toEqual(Object.keys(defaults).sort())
    }
  })
  it('every select field lists its default among its options', () => {
    for (const [kind, defaults] of Object.entries(BACKEND_DEFAULTS)) {
      for (const f of FIGURE_SCHEMAS[kind as keyof typeof FIGURE_SCHEMAS]) {
        // share_of's options are the live categories of column B; its default is null
        if (f.type === 'select' && defaults[f.name] !== null) expect(f.options!.map((o) => o.value)).toContain(defaults[f.name])
      }
    }
  })
})

describe('FIGURE_SCHEMAS for a Panels figure', () => {
  it('has no form: its params are the Panels tab\'s own spec, saved from there', () => {
    expect(FIGURE_SCHEMAS.embedding_panels).toEqual([])
  })
})

describe('FIGURE_SCHEMAS marker fields', () => {
  it('marker fields are gated on the marker_key input for both expression kinds', () => {
    for (const kind of ['expression_heatmap', 'expression_dotplot'] as const) {
      for (const f of FIGURE_SCHEMAS[kind]) {
        expect(f.whenInput ?? null).toBe(f.name.startsWith('marker_') ? 'marker_key' : null)
      }
    }
  })
})

describe('coerceParams', () => {
  it('passes a colour field through as the string the picker gave', () => {
    expect(coerceParams('expression_dotplot', { background: '#ffffff' })).toEqual({ background: '#ffffff' })
    expect(FIGURE_SCHEMAS.expression_dotplot.find((f) => f.name === 'background')?.type).toBe('color')
  })
  it('rounds integer fields, nulls blank nullable numbers, keeps booleans', () => {
    const out = coerceParams('enrichment_heatmap', { top_n: '3.7', padj_max: '0.1', vmax: '', show_values: true, cell_size: 12.4, value: 'nes' })
    expect(out).toEqual({ top_n: 4, padj_max: 0.1, vmax: null, show_values: true, cell_size: 12, value: 'nes' })
    expect(coerceParams('enrichment_network', { seed: -3, set_edge_jaccard: '0.4' })).toEqual({ seed: 0, set_edge_jaccard: 0.4 })
  })
})

describe('visibleFields for a CNV plot', () => {
  const names = (params: Record<string, unknown>, data: Record<string, unknown> | null) =>
    visibleFields('cnv_plot', params, {}, data).map((f) => f.name)
  it('shows the heatmap-only fields only for a heatmap', () => {
    const heat = names({ plot_type: 'heatmap' }, { clone_column: 'cnv_clone' })
    expect(heat).toEqual(expect.arrayContaining(['row_mode', 'max_rows', 'colormap', 'nest_clones']))
    const lines = names({ plot_type: 'lines' }, { clone_column: 'cnv_clone' })
    expect(lines).not.toContain('row_mode')
    expect(lines).not.toContain('max_rows')
    expect(lines).not.toContain('colormap')
    expect(lines).toEqual(expect.arrayContaining(['plot_type', 'genome_axis', 'group_by', 'group_order', 'vmax']))
  })
  it('offers clone nesting only when the run called clones', () => {
    expect(names({ plot_type: 'heatmap' }, { clone_column: null })).not.toContain('nest_clones')
    // Before the first data arrives nothing is known; keep the field.
    expect(names({ plot_type: 'heatmap' }, null)).toContain('nest_clones')
  })
  it('still gates the marker fields on the marker_key input', () => {
    const f = visibleFields('expression_dotplot', {}, {}, null).map((x) => x.name)
    expect(f).not.toContain('marker_top_n')
    expect(visibleFields('expression_dotplot', {}, { marker_key: 'markers_x' }, null).map((x) => x.name)).toContain('marker_top_n')
  })
})

describe('fieldOptions', () => {
  it('reads live options from the data the field names', () => {
    const groupBy = FIGURE_SCHEMAS.cnv_plot.find((f) => f.name === 'group_by')!
    expect(fieldOptions(groupBy, { label_columns: ['leiden', 'sample'] })).toEqual(['leiden', 'sample'])
    expect(fieldOptions(groupBy, null)).toEqual([])
    const shareOf = FIGURE_SCHEMAS.composition_barplot.find((f) => f.name === 'share_of')!
    expect(fieldOptions(shareOf, { b_categories: ['a', 'b'] })).toEqual(['a', 'b'])
  })
  it('keeps a saved choice the data no longer lists, so the select shows it', () => {
    const groupBy = FIGURE_SCHEMAS.cnv_plot.find((f) => f.name === 'group_by')!
    expect(fieldOptions(groupBy, { label_columns: ['leiden'] }, 'sample')).toEqual(['leiden', 'sample'])
  })
})

describe('blankLabel', () => {
  const field = (kind: string, name: string) => FIGURE_SCHEMAS[kind as keyof typeof FIGURE_SCHEMAS].find((f) => f.name === name)!
  it('says what a blank limit means instead of calling it off', () => {
    expect(blankLabel(field('cnv_plot', 'vmax'))).toBe(' (blank = automatic)')
    expect(blankLabel(field('expression_dotplot', 'vmax'))).toBe(' (blank = automatic)')
    expect(blankLabel(field('expression_dotplot', 'dot_max'))).toBe(' (blank = 1.0)')
  })
  it('keeps off for a filter or an option a blank turns off', () => {
    expect(blankLabel(field('enrichment_heatmap', 'collapse_jaccard'))).toBe(' (blank = off)')
    expect(blankLabel(field('cnv_plot', 'min_cells'))).toBe('')
  })
})

describe('a columns field (a trend plot\'s split_by)', () => {
  it('sends a list of column names, or null when none is lit', () => {
    expect(coerceParams('expression_trend', { split_by: [] })).toEqual({ split_by: null })
    expect(coerceParams('expression_trend', { split_by: ['stage', 'cluster'] })).toEqual({ split_by: ['stage', 'cluster'] })
    expect(coerceParams('expression_trend', { split_by: null })).toEqual({ split_by: null })
  })
  it('takes its options from the live label columns', () => {
    const f = FIGURE_SCHEMAS.expression_trend.find((x) => x.name === 'split_by')!
    expect(f.type).toBe('columns')
    expect(fieldOptions(f, { label_columns: ['stage', 'cluster'] })).toEqual(['stage', 'cluster'])
  })
  it('shows the window fields only for windows and the bin fields only for bins', () => {
    const names = (binning: string) => visibleFields('expression_trend', { binning }, {}, null).map((f) => f.name)
    expect(names('window')).toContain('window_fraction')
    expect(names('window')).not.toContain('n_bins')
    expect(names('bins')).toContain('bin_spacing')
    expect(names('bins')).not.toContain('n_points')
  })
})
