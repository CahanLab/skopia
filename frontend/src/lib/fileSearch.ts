/** Finding a file in the pickers: the filter for the folder shown, and the
 *  subfolder search's wording. The matching rule is the backend's
 *  (`skopia/browse.py`): every word of the query in the name, case ignored. */

export function queryWords(query: string): string[] {
  return query.toLowerCase().split(/\s+/).filter(Boolean)
}

export function nameMatches(name: string, query: string): boolean {
  const low = name.toLowerCase()
  return queryWords(query).every((w) => low.includes(w))
}

/** The entries the query names, in their order; the same array when blank. */
export function filterEntries<T extends { name: string }>(entries: T[], query: string): T[] {
  if (!queryWords(query).length) return entries
  return entries.filter((e) => nameMatches(e.name, query))
}

export interface SearchLimits { max_depth: number; max_results: number; max_dirs: number; time_budget: number }

export interface SearchResponse<T> {
  root: string
  query: string
  results: (T & { folder: string })[]
  limits_hit: string[]
  limits: SearchLimits
}

/** What stopped a search early, in a line; '' when it walked everything. A
 *  cap on results matters most (the list is incomplete), then whatever cut
 *  the walk short, then the depth. */
export function limitsText(limitsHit: string[], limits: SearchLimits): string {
  if (limitsHit.includes('results')) return `Showing the first ${limits.max_results.toLocaleString()} matches; add a word to narrow the search.`
  if (limitsHit.includes('time')) return `Stopped after ${limits.time_budget} seconds; folders further down were not searched.`
  if (limitsHit.includes('folders')) return `Stopped after ${limits.max_dirs.toLocaleString()} folders; folders further down were not searched.`
  if (limitsHit.includes('depth')) return `Folders more than ${limits.max_depth} levels down were not searched.`
  return ''
}

export function folderText(folder: string): string {
  return folder ? `in ${folder}` : 'in this folder'
}

/** The *Search subfolders* box is remembered across pickers and sessions. */
export const SEARCH_SUBFOLDERS_KEY = 'skopia_browseSearchSubfolders'

export function readSearchSubfolders(): boolean {
  try { return localStorage.getItem(SEARCH_SUBFOLDERS_KEY) === '1' } catch { return false }
}

export function writeSearchSubfolders(on: boolean): void {
  try { localStorage.setItem(SEARCH_SUBFOLDERS_KEY, on ? '1' : '0') } catch { /* private mode */ }
}
