import { describe, it, expect, beforeEach, afterEach, vi } from 'vitest'
import { useStore, Schema } from '../store'
import { addGeneSetHighlightLayer, colorByColumn, openPanelsFigure, savePanelsFigure, showEmbeddingColoredBy } from './useData'
import { figureHasUnsavedChanges, figureToRecord, scoringSnapshot } from '../lib/panelsFigureRecord'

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

describe('opening a saved Panels figure', () => {
  // A record as the backend stores it, made from a real figure.
  function storedRecord(over: { cell_indices?: number[] | null; n_cells?: number } = {}) {
    useStore.getState().createFigure([0, 1, 2], [[0, 0], [1, 1], [2, 2]], 'X_umap')
    useStore.setState({ centerPanelView: 'figure' })   // so the layer lands on the figure
    const s = useStore.getState()
    const id = s.activeFigure!.panels[0].id
    s.colorFigurePanel(id, { ...s.activeFigure!.panels[0], colorMode: 'metadata', selectedColorColumn: 'grp' })
    s.updateFigure({ title: 'Limb' })
    s.addHighlightLayer({ id: 'g', color: '#ff0000', intensity: 1, source: { kind: 'geneset', label: 'heart', genes: ['Myl7'], values: [0, 0, 0], min: 0, max: 0, thresholdMode: 'above', lo: 0.5, hi: 2 } })
    const scoring = { ...scoringSnapshot(s.displayPreferences, 'X'), geneSetScoringMethod: 'mean' as const, expressionTransform: 'log1p' as const }
    const { title, inputs, params } = figureToRecord(useStore.getState().activeFigure!, scoring)
    s.closeFigure()
    return { id: 'fig_4', kind: 'embedding_panels', title, inputs: { ...inputs, cell_subset: null, n_cells: 3, ...over }, params }
  }

  function stubOpenApi(record: unknown) {
    const calls: { method: string; url: string; body: Record<string, unknown> | null }[] = []
    vi.stubGlobal('fetch', vi.fn(async (url: string, init?: RequestInit) => {
      const method = init?.method ?? 'GET'
      const body = init?.body ? JSON.parse(String(init.body)) : null
      calls.push({ method, url, body })
      const json = (x: unknown) => new Response(JSON.stringify(x), { status: 200, headers: { 'Content-Type': 'application/json' } })
      if (url.startsWith('/api/figures/')) return json(record)
      if (url.startsWith('/api/embedding/')) return json({ name: 'X_umap', coordinates: [[0, 0], [5, 5], [2, 2]], dim_x: 0, dim_y: 1 })
      if (url.startsWith('/api/expression/multi')) return json({ genes: ['Myl7'], values: [0, 1, 2], min: 0, max: 2 })
      throw new Error(`unexpected ${url}`)
    }))
    return calls
  }

  it('rebuilds it in Panels, coordinates from the embedding, overlay rescored with its saved settings', async () => {
    const record = storedRecord()
    const calls = stubOpenApi(record)
    useStore.setState({ centerPanelView: 'scatter' })
    const notes = await openPanelsFigure('fig_4')
    expect(notes).toEqual([])
    const s = useStore.getState()
    expect(s.centerPanelView).toBe('figure')
    const fig = s.activeFigure!
    expect(fig).toMatchObject({ title: 'Limb', savedId: 'fig_4', allCells: true, slot: 'primary', embeddingName: 'X_umap' })
    expect(fig.coordinates).toEqual([[0, 0], [5, 5], [2, 2]])
    expect(fig.panels[0]).toMatchObject({ colorMode: 'metadata', selectedColorColumn: 'grp' })
    expect(fig.scoring?.expressionTransform).toBe('log1p')
    const layer = fig.overlayLayers[0]
    expect(layer.source).toMatchObject({ kind: 'geneset', genes: ['Myl7'], values: [0, 1, 2], lo: 0.5, hi: 2 })
    const score = calls.find((c) => c.url.startsWith('/api/expression/multi'))!
    expect(score.body).toMatchObject({ genes: ['Myl7'], transform: 'log1p' })
    expect(calls.find((c) => c.url.startsWith('/api/embedding/'))!.url).toContain('dim_x=0&dim_y=1')
  })

  it('rescores a gene-set layer with the scoring it was saved with, and a record without scoring with Display', async () => {
    const record = storedRecord()
    const g = record.params.overlay.find((o) => o.kind === 'geneset')!
    ;(g as { scoring?: unknown }).scoring = { ...record.params.scoring, expressionTransform: 'none' }
    let calls = stubOpenApi(record)
    await openPanelsFigure('fig_4')
    expect(calls.find((c) => c.url.startsWith('/api/expression/multi'))!.body).toMatchObject({ transform: 'none' })
    const layer = useStore.getState().activeFigure!.overlayLayers[0]
    expect((layer.source as { scoring?: { expressionTransform: string } }).scoring?.expressionTransform).toBe('none')

    const bare = storedRecord()
    ;(bare.params as { scoring: unknown }).scoring = null
    delete (bare.params.overlay.find((o) => o.kind === 'geneset') as { scoring?: unknown }).scoring
    calls = stubOpenApi(bare)
    await openPanelsFigure('fig_4')
    const live = useStore.getState().displayPreferences.expressionTransform
    expect(calls.find((c) => c.url.startsWith('/api/expression/multi'))!.body).toMatchObject({ transform: live })
    const st = useStore.getState()
    expect(figureHasUnsavedChanges(st.activeFigure!, st.displayPreferences, 'X')).toBe(false)
  })

  it('shows a figure whose overlay layer could not be rescored as unsaved', async () => {
    const record = storedRecord()
    vi.stubGlobal('fetch', vi.fn(async (url: string) => {
      const json = (x: unknown, status = 200) => new Response(JSON.stringify(x), { status, headers: { 'Content-Type': 'application/json' } })
      if (url.startsWith('/api/figures/')) return json(record)
      if (url.startsWith('/api/embedding/')) return json({ name: 'X_umap', coordinates: [[0, 0], [5, 5], [2, 2]], dim_x: 0, dim_y: 1 })
      return json({ detail: 'no such gene' }, 400)
    }))
    const notes = await openPanelsFigure('fig_4')
    expect(notes[0]).toMatch(/heart/)
    const st = useStore.getState()
    expect(st.activeFigure!.overlayLayers).toHaveLength(0)
    expect(figureHasUnsavedChanges(st.activeFigure!, st.displayPreferences, 'X')).toBe(true)
  })

  it('refuses an all-cells figure whose cell-set overlay was numbered against another cell count', async () => {
    const record = storedRecord({ n_cells: 4000 })
    record.params.overlay.push({ kind: 'cellset', label: 'sel', color: '#00ff00', intensity: 1, size: 1, cell_indices: [1] })
    stubOpenApi(record)
    await expect(openPanelsFigure('fig_4')).rejects.toThrow(/4000 cells/)
  })

  it('refuses a crop whose dataset has a different cell count now', async () => {
    const record = storedRecord({ cell_indices: [0, 2], n_cells: 4000 })
    stubOpenApi(record)
    await expect(openPanelsFigure('fig_4')).rejects.toThrow(/4000 cells/)
    expect(useStore.getState().activeFigure).toBeNull()
  })
})
