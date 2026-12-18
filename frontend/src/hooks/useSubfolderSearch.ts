import { useEffect, useRef, useState } from 'react'
import { queryWords, type SearchResponse } from '../lib/fileSearch'

const DEBOUNCE_MS = 300

/** Search below `root` for `query` while `enabled`, debounced; a reply to an
 *  older query is dropped, so typing fast never shows a stale list. */
export function useSubfolderSearch<T>(root: string | null, query: string, kind: string, enabled: boolean) {
  const [response, setResponse] = useState<SearchResponse<T> | null>(null)
  const [loading, setLoading] = useState(false)
  const [error, setError] = useState<string | null>(null)
  const seq = useRef(0)
  const active = enabled && root != null && queryWords(query).length > 0

  useEffect(() => {
    const mine = ++seq.current
    if (!active) {
      setResponse(null); setLoading(false); setError(null)
      return
    }
    setLoading(true)
    const t = setTimeout(async () => {
      try {
        const params = new URLSearchParams({ q: query, kind, path: root! })
        const resp = await fetch(`/api/browse/search?${params}`)
        if (!resp.ok) {
          const err = await resp.json().catch(() => ({ detail: resp.statusText }))
          throw new Error(err.detail || `HTTP ${resp.status}`)
        }
        const body = await resp.json() as SearchResponse<T>
        if (mine === seq.current) { setResponse(body); setError(null) }
      } catch (e) {
        if (mine === seq.current) { setResponse(null); setError((e as Error).message) }
      } finally {
        if (mine === seq.current) setLoading(false)
      }
    }, DEBOUNCE_MS)
    return () => clearTimeout(t)
  }, [active, root, query, kind])

  return { active, response, loading, error }
}
