import type { PanelsSummaryData } from '../../lib/figures'

/** A saved Panels figure in the Figures tab: what it shows, and the way back
 *  to the Panels tab, which draws it. */
export default function PanelsFigureSummary({ data, title, onOpen, opening }: {
  data: PanelsSummaryData
  title: string
  onOpen: () => void
  opening: boolean
}) {
  return (
    <div data-panels-summary style={{ maxWidth: '560px', color: '#ccc', fontSize: '12px' }}>
      <div style={{ fontSize: '13px', color: '#eee', fontWeight: 600, marginBottom: '6px' }}>{title}</div>
      <div style={{ color: '#aaa', marginBottom: '10px' }}>
        {data.rows}×{data.cols} panels of {data.n_cells.toLocaleString()} cells on {data.embedding}
        {' '}(dims {data.dim_x + 1} and {data.dim_y + 1})
        {data.n_overlay > 0 ? `, ${data.n_overlay} overlay layer${data.n_overlay === 1 ? '' : 's'}` : ''}.
      </div>
      <ol style={{ margin: '0 0 10px', paddingLeft: '20px' }}>
        {data.panels.map((p, i) => (
          <li key={i} style={{ marginBottom: '2px' }}>
            {p.color_mode === 'none' ? <span style={{ color: '#888' }}>empty</span> : (
              <>
                <span style={{ color: '#eee' }}>{p.title || p.source}</span>
                {p.title && p.source && p.title !== p.source && <span style={{ color: '#888' }}> ({p.source})</span>}
                <span style={{ color: '#888' }}> · {p.color_mode}</span>
              </>
            )}
          </li>
        ))}
      </ol>
      {data.note && <div style={{ color: '#e9a23b', marginBottom: '10px' }}>Changed since it was saved: {data.note}.</div>}
      <button
        data-open-in-panels
        onClick={onOpen}
        disabled={opening}
        style={{ padding: '6px 14px', backgroundColor: '#4ecdc4', color: '#0f1625', border: 'none', borderRadius: '4px', fontSize: '12px', fontWeight: 600, cursor: opening ? 'default' : 'pointer' }}
      >
        {opening ? 'Opening…' : 'Open in Panels'}
      </button>
      <div style={{ color: '#888', marginTop: '6px' }}>Panels draws it, colours it from the panes, saves it back here, and exports the PNG.</div>
    </div>
  )
}
