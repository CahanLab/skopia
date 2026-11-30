import { describe, it, expect, beforeEach, afterEach, vi } from 'vitest'
import { useStore, Schema } from '../store'
import { addGeneSetHighlightLayer, colorByColumn, savePanelsFigure, showEmbeddingColoredBy } from './useData'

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

describe('saving the Panels figure', () => {
  type Call = { method: string; url: string; body: Record<string, unknown> | null }
  function stubFigureApi(putStatus = 200) {
    const calls: Call[] = []
    vi.stubGlobal('fetch', vi.fn(async (url: string, init?: RequestInit) => {
      const method = init?.method ?? 'GET'
      const body = init?.body ? JSON.parse(String(init.body)) : null
      calls.push({ method, url, body })
      if (method === 'PUT' && putStatus !== 200) {
        return new Response(JSON.stringify({ detail: 'No figure' }), { status: putStatus, headers: { 'Content-Type': 'application/json' } })
      }
      const id = method === 'PUT' ? url.split('/').pop() : 'fig_7'
      return new Response(JSON.stringify({ id, kind: 'embedding_panels', ...body }), { status: 200, headers: { 'Content-Type': 'application/json' } })
    }))
    return calls
  }

  it('creates a record the first time and remembers it as saved', async () => {
    showPanels()
    const calls = stubFigureApi()
    const id = await savePanelsFigure()
    expect(id).toBe('fig_7')
    expect(calls).toHaveLength(1)
    expect(calls[0]).toMatchObject({ method: 'POST', url: '/api/figures' })
    expect(calls[0].body).toMatchObject({ kind: 'embedding_panels', inputs: { embedding: 'X_umap', cell_indices: null } })
    expect(useStore.getState().activeFigure!.savedId).toBe('fig_7')
    expect(useStore.getState().activeFigure!.savedSignature).not.toBeNull()
  })

  it('updates its record after that, inputs included', async () => {
    showPanels()
    useStore.getState().markFigureSaved('fig_3', 'old')
    const calls = stubFigureApi()
    expect(await savePanelsFigure()).toBe('fig_3')
    expect(calls[0]).toMatchObject({ method: 'PUT', url: '/api/figures/fig_3' })
    expect(calls[0].body).toHaveProperty('inputs')
    expect(useStore.getState().activeFigure!.savedSignature).not.toBe('old')
  })

  it('makes a new record when its old one was deleted', async () => {
    showPanels()
    useStore.getState().markFigureSaved('fig_3', 'old')
    const calls = stubFigureApi(404)
    expect(await savePanelsFigure()).toBe('fig_7')
    expect(calls.map((c) => c.method)).toEqual(['PUT', 'POST'])
  })

  it('saves to the dataset the figure was made on', async () => {
    useStore.getState().setActiveSlot('secondary')
    useStore.getState().createFigure([0, 1], [[0, 0], [1, 1]], 'X_umap')
    useStore.getState().setActiveSlot('primary')
    const calls = stubFigureApi()
    await savePanelsFigure()
    expect(calls[0].url).toBe('/api/figures?dataset=secondary')
  })
})
