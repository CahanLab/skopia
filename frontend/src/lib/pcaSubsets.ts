/**
 * PC subsets — which ones the store holds and which the Neighbors picker offers.
 *
 * A PC subset drops chosen components from a PCA. The dataset's live at
 * `X_pca_<suffix>`; a saved subset's, made from its own PCA, at
 * `X_pca_<name>_<suffix>` and the backend lists them separately. The store
 * keeps one combined list, each entry tagged with its owner, so the PCA
 * Loadings list can show only the current scope's while the Neighbors picker
 * offers everything a run on the current cells could use.
 */

export interface PCASubsetSummary {
  obsmKey: string       // e.g. 'X_pca_noPC2_5' or 'X_pca_chondro_noPC2_5'
  suffix: string        // e.g. 'noPC2_5'
  droppedPcs: number[]  // 1-indexed
  nPcsKept: number
  cellSubset: string | null  // the saved subset whose PCA it was made from; null = the dataset's
}

/** The subset's own PC subsets first, then the dataset's, each tagged. */
export function mergePcaSubsetLists(
  subsetList: readonly PCASubsetSummary[],
  datasetList: readonly PCASubsetSummary[],
  scope: string | null,
): PCASubsetSummary[] {
  return [
    ...(scope ? subsetList.map((s) => ({ ...s, cellSubset: scope })) : []),
    ...datasetList.map((s) => ({ ...s, cellSubset: null })),
  ]
}

export interface PcSourceOption {
  value: string
  label: string
}

/** An integrated embedding (fastMNN's corrected PCs), as /api/schema lists
 *  it. `cell_subset` is the saved subset it was computed on, null for the
 *  dataset's. */
export interface IntegrationSummary {
  key: string
  n_dims: number
  batch_key: string | null
  cell_subset: string | null
}

/** The integrated embeddings a run on the current cells can read: the
 *  dataset's, and the active subset's own. */
export function integrationsInScope(
  all: readonly IntegrationSummary[] | undefined, scope: string | null,
): IntegrationSummary[] {
  return (all ?? []).filter((i) => i.cell_subset == null || i.cell_subset === scope)
}

/** What the Neighbors PC-source picker offers, in order: the active subset's
 * own integrated embeddings, PCA and PC subsets, then the dataset's
 * integrated embeddings, PCA and PC subsets. `hasPca` false (a dataset
 * integrated without a plain PCA) leaves `X_pca` out when there is anything
 * else to pick. */
export function pcSourceOptions(
  subsetPca: string | null, list: readonly PCASubsetSummary[],
  integrations: readonly IntegrationSummary[] = [], hasPca = true,
): PcSourceOption[] {
  const out: PcSourceOption[] = []
  const integrated = (i: IntegrationSummary, mine: boolean) => ({
    value: i.key,
    label: `${i.key} (${mine ? 'this subset, ' : ''}integrated${i.batch_key ? ` by ${i.batch_key}` : ''}, ${i.n_dims} dims)`,
  })
  for (const i of integrations) if (i.cell_subset) out.push(integrated(i, true))
  if (subsetPca) out.push({ value: subsetPca, label: `${subsetPca} (this subset's PCA)` })
  for (const s of list) {
    if (s.cellSubset) out.push({ value: s.obsmKey, label: `${s.obsmKey} (this subset, ${s.nPcsKept} kept)` })
  }
  for (const i of integrations) if (!i.cell_subset) out.push(integrated(i, false))
  if (hasPca || out.length === 0) out.push({ value: 'X_pca', label: 'X_pca (all PCs)' })
  for (const s of list) {
    if (!s.cellSubset) out.push({ value: s.obsmKey, label: `${s.obsmKey} (${s.nPcsKept} kept)` })
  }
  return out
}

/** The PC source Neighbors starts on. Someone who integrated did it to build
 * the graph on the result, so an integrated embedding leads: the subset's
 * own, then the subset's PCA, then the dataset's integrated embedding (the
 * most recent), and `X_pca` when there is none. */
export function defaultPcSource(
  subsetPca: string | null, integrations: readonly IntegrationSummary[],
): string {
  const own = integrations.filter((i) => i.cell_subset)
  if (own.length) return own[own.length - 1].key
  if (subsetPca) return subsetPca
  const shared = integrations.filter((i) => !i.cell_subset)
  return shared.length ? shared[shared.length - 1].key : 'X_pca'
}
