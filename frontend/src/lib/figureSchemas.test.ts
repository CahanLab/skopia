import { describe, it, expect } from 'vitest'
import { FIGURE_SCHEMAS, coerceParams } from './figureSchemas'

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
  cnv_heatmap: { row_mode: 'cells', max_rows: 400, group_order: 'cnv_score', vmax: null, colormap: 'rdbu' },
  expression_dotplot: {
    marker_top_n: 5, marker_min_pct_in: null, marker_max_pct_out: null, marker_min_log2fc: null, marker_max_padj: null, marker_rank_by: 'score',
    color_by: 'mean', standard_scale: 'none', expression_cutoff: 0.0, gene_ordering: 'as_provided', group_ordering: 'as_given',
    swap_axes: false, colormap: 'viridis', vmax: null, dot_max: null, background: '#16213e',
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
