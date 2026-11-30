import { describe, it, expect, beforeEach, afterEach, vi } from 'vitest'
import { useStore, Schema } from '../store'
import { addGeneSetHighlightLayer, colorByColumn, showEmbeddingColoredBy } from './useData'

// While Panels shows a figure of the active dataset, the panes colour its
// active panel instead of the Embedding (lib/figurePanels.panelRouteTarget).
// These pin the colour paths that live outside the useDataActions hook: the
// analysis modals' "colour by the result", Show UMAP, and a gene-set
// highlight whose score arrives after the user may have switched view.

function makeSchema(embeddings: string[], nCells: number): Schema {
  return { n_cells: nCells, n_genes: 100, embeddings, obs_columns: [], obs_dtypes: {} }
}

const pristine = useStore.getState()

beforeEach(() => {
  useStore.setState(pristine, true)
  const s = useStore.getState()
  s.loadDatasetIntoSlot('primary', makeSchema(['X_pca', 'X_umap'], 3))
  s.loadDatasetIntoSlot('secondary', makeSchema(['X_umap'], 5))
  s.setActiveSlot('primary')
})

afterEach(() => {
  vi.unstubAllGlobals()
})

function showPanels() {
  useStore.getState().createFigure([0, 1, 2], [[0, 0], [1, 1], [2, 2]], 'X_umap')
  useStore.setState({ centerPanelView: 'figure' })
  return useStore.getState().activeFigure!
}

describe('colouring by a column from outside the hook', () => {
  it('colours the active panel while Panels shows, and leaves the Embedding alone', () => {
    useStore.getState().setSelectedColorColumn('leiden')
    const fig = showPanels()
    colorByColumn('dpt_pseudotime')
    expect(useStore.getState().activeFigure!.panels[0].selectedColorColumn).toBe('dpt_pseudotime')
    expect(useStore.getState().selectedColorColumn).toBe('leiden')
    expect(fig.panels[0].selectedColorColumn).not.toBe('dpt_pseudotime')
  })

  it('colours the Embedding otherwise', () => {
    useStore.getState().setColorMode('expression')
    colorByColumn('cnv_clone')
    const s = useStore.getState()
    expect(s.selectedColorColumn).toBe('cnv_clone')
    expect(s.colorMode).toBe('metadata')
    expect(s.datasets.primary!.selectedColorColumn).toBe('cnv_clone')
  })
})

describe('Show UMAP', () => {
  it('brings the Embedding forward with the new UMAP coloured, and leaves the panel alone', () => {
    const fig = showPanels()
    const before = fig.panels[0].selectedColorColumn
    showEmbeddingColoredBy('X_umap_geneset', 'geneset_clusters')
    const s = useStore.getState()
    expect(s.centerPanelView).toBe('scatter')
    expect(s.selectedEmbedding).toBe('X_umap_geneset')
    expect(s.selectedColorColumn).toBe('geneset_clusters')
    expect(s.colorMode).toBe('metadata')
    expect(s.activeFigure!.panels[0].selectedColorColumn).toBe(before)
  })
})

describe('a gene-set highlight lands where it was asked for', () => {
  // A fetch that resolves only when the test says so, so the test can change
  // the view while the score is in flight.
  function deferredFetch() {
    let resolve!: () => void
    const gate = new Promise<void>((r) => { resolve = r })
    const body = { genes: ['Myl7'], values: [0, 1, 2], min: 0, max: 2 }
    vi.stubGlobal('fetch', vi.fn(async () => {
      await gate
      return new Response(JSON.stringify(body), { status: 200, headers: { 'Content-Type': 'application/json' } })
    }))
    return resolve
  }

  it('on the figure when asked from Panels, though the user left Panels meanwhile', async () => {
    showPanels()
    const release = deferredFetch()
    const pending = addGeneSetHighlightLayer(['Myl7'], 'heart', { intensity: 1 })
    useStore.setState({ centerPanelView: 'scatter' })
    release()
    expect(await pending).not.toBeNull()
    expect(useStore.getState().activeFigure!.overlayLayers.map((l) => l.source.label)).toEqual(['heart'])
    expect(useStore.getState().highlightLayers).toEqual([])
  })

  it('on the Embedding when asked from there, though the user opened Panels meanwhile', async () => {
    useStore.getState().createFigure([0, 1, 2], [[0, 0], [1, 1], [2, 2]], 'X_umap')
    useStore.setState({ centerPanelView: 'scatter' })
    const release = deferredFetch()
    const pending = addGeneSetHighlightLayer(['Myl7'], 'heart', { intensity: 1 })
    useStore.setState({ centerPanelView: 'figure' })
    release()
    expect(await pending).not.toBeNull()
    expect(useStore.getState().highlightLayers.map((l) => l.source.label)).toEqual(['heart'])
    expect(useStore.getState().activeFigure!.overlayLayers).toEqual([])
  })

  it('on the dataset it was scored on, though another one became active meanwhile', async () => {
    const release = deferredFetch()
    const pending = addGeneSetHighlightLayer(['Myl7'], 'heart', { intensity: 1 })
    useStore.getState().setActiveSlot('secondary')
    release()
    expect(await pending).not.toBeNull()
    expect(useStore.getState().datasets.primary!.highlightLayers.map((l) => l.source.label)).toEqual(['heart'])
    expect(useStore.getState().datasets.secondary!.highlightLayers).toEqual([])
  })
})
