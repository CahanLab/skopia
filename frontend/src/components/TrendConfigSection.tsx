/** The trend plot's settings in the Expression tab's dialog: what goes on x
 *  (a drawn line, a numeric column, an embedding dimension or the groups of
 *  a label column), how cells become points, the split and how lines are
 *  drawn. The rows are the dialog's gene sets plus the genes typed here. */

import { useMemo, useState } from 'react'
import DragOrderList from './DragOrderList'
import NumberInput from './NumberInput'
import { useObsSummaries } from '../hooks/useData'
import { groupDisplayOrder, pickInOrder, toggleGroupPick, toggleThenBy } from '../lib/heatmapGroups'
import { parseGenes, type TrendOptions, type TrendParams, type TrendPosition } from '../lib/trends'

interface Props {
  value: TrendOptions
  onChange: (next: TrendOptions) => void
  lineNames: string[]
  labelColumns: string[]
  numericColumns: string[]
  embeddings: string[]
  embeddingDims: Record<string, number>
}

const MEASURES: { value: 'position' | 'distance' | 'signed_distance'; label: string; title: string }[] = [
  { value: 'position', label: 'position along it', title: 'Each cell at its nearest point on the line, 0 at the start, 1 at the end' },
  { value: 'distance', label: 'distance from it', title: 'How far each cell is from the line, in embedding units' },
  { value: 'signed_distance', label: 'signed distance', title: 'Distance with a side: left of a line (walking from its start), or outside a closed shape, is positive' },
]

export default function TrendConfigSection({ value, onChange, lineNames, labelColumns, numericColumns, embeddings, embeddingDims }: Props) {
  const { position, params } = value
  const setParams = (patch: Partial<TrendParams>) => onChange({ ...value, params: { ...params, ...patch } })
  const setPosition = (next: TrendPosition) => onChange({ ...value, position: next })
  const [genesText, setGenesText] = useState(value.genes.join(', '))
  const [groupDrag, setGroupDrag] = useState<string[] | null>(null)
  const { summaries } = useObsSummaries()
  const groupColumn = position.source === 'groups' ? position.column : null
  const groupValues = useMemo(
    () => (groupColumn ? summaries?.find((s) => s.name === groupColumn)?.categories?.map((c) => c.value) ?? [] : []),
    [summaries, groupColumn],
  )
  const continuous = position.source !== 'groups'

  const pickSource = (source: TrendPosition['source']) => {
    if (source === position.source) return
    setGroupDrag(null)
    if (source === 'line') setPosition({ source, lines: lineNames.length ? [{ name: lineNames[0] }] : [], measure: 'position' })
    else if (source === 'obs') setPosition({ source, column: numericColumns[0] ?? '' })
    else if (source === 'embedding') setPosition({ source, embedding: embeddings[0] ?? '', dim: 0 })
    else setPosition({ source, column: labelColumns[0] ?? '', groups: null })
  }

  const sourceRadio = (source: TrendPosition['source'], label: string, disabled: boolean, title: string) => (
    <label style={styles.radioRow} title={title}>
      <input type="radio" name="trendSource" checked={position.source === source} disabled={disabled} onChange={() => pickSource(source)} />
      <span style={disabled ? { color: '#666' } : undefined}>{label}</span>
    </label>
  )

  return (
    <>
      <div style={styles.section} data-trend-axis>
        <div style={styles.sectionTitle}>X axis</div>
        <div style={styles.radioGroup}>
          {sourceRadio('line', 'A drawn line or shape', lineNames.length === 0, lineNames.length ? 'Cells placed by where they fall relative to the line' : 'Draw a line on the embedding first')}
          {position.source === 'line' && (
            <div style={styles.indent}>
              {lineNames.map((name) => {
                const entry = position.lines.find((l) => l.name === name)
                return (
                  <div key={name} style={{ display: 'flex', alignItems: 'center', gap: '10px', fontSize: '12px', color: '#ccc' }}>
                    <label style={{ cursor: 'pointer' }}>
                      <input
                        type="checkbox" checked={Boolean(entry)} data-trend-line-pick={name}
                        onChange={(e) => setPosition({
                          ...position,
                          lines: e.target.checked ? [...position.lines, { name }] : position.lines.filter((l) => l.name !== name),
                        })}
                        style={{ marginRight: '5px' }}
                      />{name}
                    </label>
                    {entry && position.measure !== 'distance' && (
                      <label style={{ cursor: 'pointer', color: '#888', fontSize: '11px' }} title="Read the line from its end to its start">
                        <input
                          type="checkbox" checked={Boolean(entry.reversed)}
                          onChange={(e) => setPosition({ ...position, lines: position.lines.map((l) => (l.name === name ? { ...l, reversed: e.target.checked } : l)) })}
                          style={{ marginRight: '4px' }}
                        />reversed
                      </label>
                    )}
                  </div>
                )
              })}
              {position.lines.length > 1 && <div style={styles.hint}>Lines are pooled: each line's cells at their own position, on one axis.</div>}
              <div style={{ marginTop: '4px' }}>
                <select style={styles.select} value={position.measure} onChange={(e) => setPosition({ ...position, measure: e.target.value as typeof position.measure })} data-trend-measure>
                  {MEASURES.map((m) => <option key={m.value} value={m.value} title={m.title}>{m.label}</option>)}
                </select>
              </div>
              <div style={styles.hint}>A line's selected cells (Shapes → Select cells) are used when it has them, else every plotted cell.</div>
            </div>
          )}
          {sourceRadio('obs', 'A numeric .obs column', numericColumns.length === 0, 'Pseudotime, a score, a count: any number per cell')}
          {position.source === 'obs' && (
            <div style={styles.indent}>
              <select style={styles.select} value={position.column} onChange={(e) => setPosition({ source: 'obs', column: e.target.value })} data-trend-obs-column>
                {numericColumns.map((c) => <option key={c} value={c}>{c}</option>)}
              </select>
            </div>
          )}
          {sourceRadio('embedding', 'An embedding dimension', embeddings.length === 0, 'One column of an .obsm matrix, such as a diffusion component')}
          {position.source === 'embedding' && (
            <div style={{ ...styles.indent, display: 'flex', gap: '6px' }}>
              <select style={styles.select} value={position.embedding} onChange={(e) => setPosition({ source: 'embedding', embedding: e.target.value, dim: 0 })}>
                {embeddings.map((m) => <option key={m} value={m}>{m}</option>)}
              </select>
              <select style={styles.select} value={position.dim} onChange={(e) => setPosition({ ...position, dim: parseInt(e.target.value) || 0 })} data-trend-dim>
                {Array.from({ length: Math.max(1, embeddingDims[position.embedding] ?? 2) }, (_, i) => <option key={i} value={i}>dimension {i + 1}</option>)}
              </select>
            </div>
          )}
          {sourceRadio('groups', 'The groups of a label column', labelColumns.length === 0, 'One point per label, in the order you set: stages, for example')}
          {position.source === 'groups' && (
            <div style={styles.indent}>
              <select style={styles.select} value={position.column} onChange={(e) => { setGroupDrag(null); setPosition({ source: 'groups', column: e.target.value, groups: null }) }} data-trend-groups-column>
                {labelColumns.map((c) => <option key={c} value={c}>{c}</option>)}
              </select>
              {groupValues.length > 0 && (() => {
                const pick = position.groups ?? null
                const order = groupDisplayOrder(groupDrag, pick, groupValues)
                const ticked = new Set(pick ?? groupValues)
                return (
                  <div style={{ marginTop: '6px' }}>
                    <div style={styles.hint}>{ticked.size === groupValues.length ? `all ${groupValues.length}` : `${ticked.size} of ${groupValues.length}`} · drag into the order they go along x</div>
                    {ticked.size === 0 && <div style={{ fontSize: '11px', color: '#e9a23b' }}>Tick at least one group.</div>}
                    <DragOrderList
                      attr="trend-groups"
                      items={order.map((v) => ({ key: v, label: v, checked: ticked.has(v) }))}
                      onToggle={(v) => setPosition({ ...position, groups: toggleGroupPick(pick, groupValues, v, order) })}
                      onReorder={(next) => { setGroupDrag(next); setPosition({ ...position, groups: pickInOrder(pick, next, groupValues) }) }}
                    />
                  </div>
                )
              })()}
            </div>
          )}
        </div>
      </div>

      {continuous && (
        <div style={styles.section}>
          <div style={styles.sectionTitle}>Points along x</div>
          <div style={styles.radioGroup}>
            <label style={styles.radioRow} title="Windows of cells ordered by x, each holding a share of the cells; a dense stretch of x gets more points">
              <input type="radio" name="trendBinning" checked={params.binning === 'window'} onChange={() => setParams({ binning: 'window' })} />
              <span>Sliding windows of cells</span>
            </label>
            {params.binning === 'window' && (
              <div style={{ ...styles.indent, ...styles.inline }}>
                <NumberInput min={3} max={500} value={params.n_points} onChange={(e) => setParams({ n_points: Math.max(3, Math.min(500, parseInt(e.target.value) || 3)) })} style={styles.number} />
                <span>windows, each</span>
                <NumberInput min={1} max={100} step={1} value={Math.round(params.window_fraction * 1000) / 10} onChange={(e) => setParams({ window_fraction: Math.max(0.01, Math.min(1, (parseFloat(e.target.value) || 1) / 100)) })} style={styles.number} />
                <span>% of the cells</span>
              </div>
            )}
            <label style={styles.radioRow} title="Bins of x: equal width, or equal numbers of cells">
              <input type="radio" name="trendBinning" checked={params.binning === 'bins'} onChange={() => setParams({ binning: 'bins' })} />
              <span>Bins</span>
            </label>
            {params.binning === 'bins' && (
              <div style={{ ...styles.indent, ...styles.inline }}>
                <NumberInput min={2} max={500} value={params.n_bins} onChange={(e) => setParams({ n_bins: Math.max(2, Math.min(500, parseInt(e.target.value) || 2)) })} style={styles.number} />
                <span>bins of</span>
                <select style={styles.select} value={params.bin_spacing} onChange={(e) => setParams({ bin_spacing: e.target.value as TrendParams['bin_spacing'] })}>
                  <option value="width">equal width</option>
                  <option value="cells">equal cell counts</option>
                </select>
              </div>
            )}
          </div>
        </div>
      )}

      <div style={styles.section}>
        <div style={styles.sectionTitle}>Split cells by</div>
        <div style={{ display: 'flex', flexWrap: 'wrap', gap: '4px' }} data-trend-split>
          {labelColumns.filter((c) => c !== groupColumn).map((c) => {
            const picked = params.split_by ?? []
            const at = picked.indexOf(c)
            return (
              <button
                key={c} type="button" data-trend-split-column={c}
                style={{ ...styles.chip, ...(at >= 0 ? styles.chipOn : {}) }}
                onClick={() => { const next = toggleThenBy(picked, c); setParams({ split_by: next.length ? next : null }) }}
              >
                {at >= 0 && picked.length > 1 ? `${at + 1}. ` : ''}{c}
              </button>
            )
          })}
        </div>
        <div style={styles.hint}>
          {params.split_by?.length ? `A line per ${params.split_by.join(' × ')} combination.` : 'Optional: a line per label, or per combination (stage × cluster).'}
        </div>
        <div style={{ ...styles.inline, marginTop: '6px' }} title="A point holding fewer of a line's cells is left as a gap: the mean of a few cells is noise">
          <span>Gap under</span>
          <NumberInput min={1} value={params.min_cells} onChange={(e) => setParams({ min_cells: Math.max(1, parseInt(e.target.value) || 1) })} style={styles.number} />
          <span>cells at a point</span>
        </div>
      </div>

      <div style={styles.section}>
        <div style={styles.sectionTitle}>Lines</div>
        <div style={styles.grid}>
          <span>Gene sets as</span>
          <select style={styles.select} value={params.set_values} onChange={(e) => setParams({ set_values: e.target.value as TrendParams['set_values'] })} data-trend-set-values>
            <option value="both">each member and the set's score</option>
            <option value="genes">each member</option>
            <option value="score">the set's score</option>
          </select>
          <span>Panels</span>
          <select style={styles.select} value={params.layout} onChange={(e) => setParams({ layout: e.target.value as TrendParams['layout'] })}>
            <option value="auto">automatic</option>
            <option value="by_split">one per split, rows colored</option>
            <option value="by_row">one per set or gene, splits colored</option>
          </select>
          <span>y</span>
          <select style={styles.select} value={params.y_scale} onChange={(e) => setParams({ y_scale: e.target.value as TrendParams['y_scale'] })} data-trend-y-scale>
            <option value="minmax">each line scaled 0..1 (compare shapes)</option>
            <option value="zscore">each line as a z-score</option>
            <option value="values">expression values</option>
          </select>
          <span>Band</span>
          <select style={styles.select} value={params.band} onChange={(e) => setParams({ band: e.target.value as TrendParams['band'] })}
            title="Over cells, which are not independent within a sample: a SEM over cells is narrower than the uncertainty between samples">
            <option value="none">none</option>
            <option value="sem">± SEM of the cells</option>
            <option value="sd">± SD of the cells</option>
          </select>
        </div>
        <label style={{ ...styles.radioRow, marginTop: '6px', fontSize: '12px' }} title={continuous && params.y_scale === 'values' ? 'A sample of cells as dots under the lines' : 'Needs a continuous x and expression values on y'}>
          <input type="checkbox" checked={params.show_cells} disabled={!continuous || params.y_scale !== 'values'} onChange={(e) => setParams({ show_cells: e.target.checked })} />
          <span>Show cells as dots</span>
        </label>
      </div>

      <div style={styles.section}>
        <div style={styles.sectionTitle}>Single genes</div>
        <textarea
          style={styles.textarea} rows={2} value={genesText} placeholder="Sox2, Pax6 …  each its own line, besides the gene sets above"
          onChange={(e) => { setGenesText(e.target.value); onChange({ ...value, genes: parseGenes(e.target.value) }) }}
          data-trend-genes
        />
        {value.genes.length > 0 && <div style={styles.hint}>{value.genes.length} gene{value.genes.length === 1 ? '' : 's'}; names the dataset lacks are named under the plot.</div>}
      </div>
    </>
  )
}

const styles: Record<string, React.CSSProperties> = {
  section: { marginBottom: '16px' },
  sectionTitle: { fontSize: '12px', fontWeight: 600, color: '#aaa', textTransform: 'uppercase', marginBottom: '8px' },
  radioGroup: { display: 'flex', flexDirection: 'column', gap: '6px' },
  radioRow: { display: 'flex', alignItems: 'center', gap: '8px', fontSize: '13px', color: '#ccc', cursor: 'pointer' },
  indent: { marginLeft: '24px', display: 'flex', flexDirection: 'column', gap: '4px' },
  inline: { display: 'flex', flexDirection: 'row', flexWrap: 'wrap', alignItems: 'center', gap: '6px', fontSize: '12px', color: '#ccc' },
  grid: { display: 'grid', gridTemplateColumns: 'auto 1fr', alignItems: 'center', gap: '6px 10px', fontSize: '12px', color: '#ccc' },
  select: { padding: '4px 8px', fontSize: '12px', backgroundColor: '#0f3460', color: '#eee', border: '1px solid #1a1a2e', borderRadius: '4px', cursor: 'pointer' },
  number: { width: '64px', padding: '4px 6px', fontSize: '12px', backgroundColor: '#0f3460', color: '#eee', border: '1px solid #1a1a2e', borderRadius: '4px' },
  hint: { fontSize: '11px', color: '#777' },
  chip: { padding: '2px 8px', fontSize: '11px', backgroundColor: '#0f3460', color: '#aaa', border: '1px solid #1a1a2e', borderRadius: '10px', cursor: 'pointer' },
  chipOn: { backgroundColor: 'rgba(78,205,196,0.2)', border: '1px solid #4ecdc4', color: '#bfeae6' },
  textarea: { width: '100%', boxSizing: 'border-box', padding: '6px 8px', fontSize: '12px', backgroundColor: '#0f3460', color: '#eee', border: '1px solid #1a1a2e', borderRadius: '4px', fontFamily: 'monospace', resize: 'vertical' },
}
