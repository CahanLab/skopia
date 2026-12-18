import { useCallback, useEffect, useMemo, useRef, useState } from 'react'
import { assertJsonResponse } from '../lib/foreignServer'
import { filterEntries, folderText, limitsText, readSearchSubfolders, writeSearchSubfolders } from '../lib/fileSearch'
import { useSubfolderSearch } from '../hooks/useSubfolderSearch'

/**
 * Pick a server-side file by browsing the filesystem.
 *
 * Typing an absolute path from memory is the worst part of any "where is your
 * file?" field, so anything asking for one should offer this instead.
 *
 * `kind` selects what the backend surfaces — `data` for loadable datasets,
 * `classifier` for pickled PySingleCellNet classifiers — while navigation,
 * shortcuts and the remembered last directory stay identical either way.
 *
 * The Load dialog in App.tsx still has its own copy of this UI. It carries
 * combine-mode multi-select and dataset-specific entry types (10x folders and
 * file trios) that this component deliberately does not model; folding the two
 * together means generalizing selection semantics, which is worth doing
 * separately rather than as a side effect of adding a second caller.
 */

// Mirrors BROWSE_KINDS in the backend's routes.py: each kind decides which
// files are surfaced and which directory is remembered for next time.
export type BrowseKind = 'data' | 'classifier' | 'tabular' | 'geneset'

export interface BrowseEntry {
  name: string
  type: string
  path: string
  size?: number
}

/** Remembered per kind — where you keep classifiers is not where you keep data. */
const lastDirKey = (kind: BrowseKind) => `skopia_lastBrowseDir_${kind}`

export function formatSize(bytes: number): string {
  const KB = 1024, MB = KB * 1024, GB = MB * 1024
  if (bytes < MB) return `${(bytes / KB).toFixed(0)} KB`
  if (bytes < GB) return `${(bytes / MB).toFixed(1)} MB`
  return `${(bytes / GB).toFixed(2)} GB`
}

export default function FileBrowser({
  kind,
  selectedPath,
  onSelect,
  onError,
  onNavigate,
  emptyMessage = 'No folders or matching files here',
  height = 240,
}: {
  kind: BrowseKind
  selectedPath?: string
  onSelect: (path: string) => void
  onError?: (message: string | null) => void
  /**
   * Fires on every successful navigation with the directory now shown and its
   * contents. A "save as" caller needs the directory (that is what the user is
   * choosing) and the listing (to warn before clobbering an existing file).
   */
  onNavigate?: (dir: string, entries: BrowseEntry[]) => void
  emptyMessage?: string
  height?: number
}) {
  const [entries, setEntries] = useState<BrowseEntry[]>([])
  const [current, setCurrent] = useState<string | null>(null)
  const [shortcuts, setShortcuts] = useState<{ name: string; path: string }[]>([])
  const [loading, setLoading] = useState(false)
  const [filter, setFilter] = useState('')
  const [searchSubfolders, setSearchSubfolders] = useState(readSearchSubfolders)
  const lastDir = useRef<string | null>(localStorage.getItem(lastDirKey(kind)))
  // Held in a ref so a caller passing an inline callback doesn't restart
  // navigation on every render.
  const onNavigateRef = useRef(onNavigate)
  onNavigateRef.current = onNavigate

  const browse = useCallback(async (dirPath?: string) => {
    setLoading(true)
    try {
      const target = dirPath ?? lastDir.current
      const params = new URLSearchParams({ kind })
      if (target) params.set('path', target)
      const resp = await fetch(`/api/browse?${params}`)
      if (!resp.ok) {
        const err = await resp.json().catch(() => ({ detail: resp.statusText }))
        throw new Error(err.detail || `HTTP ${resp.status}`)
      }
      await assertJsonResponse(resp)
      const data = await resp.json()
      setEntries(data.entries)
      setCurrent(data.current)
      // A filter describes the folder you were in.
      setFilter('')
      if (data.shortcuts) setShortcuts(data.shortcuts)
      lastDir.current = data.current
      localStorage.setItem(lastDirKey(kind), data.current)
      onError?.(null)
      onNavigateRef.current?.(data.current, data.entries)
    } catch (err) {
      // A directory that vanished or is unreadable shouldn't strand the user
      // in an empty pane with no way back.
      onError?.((err as Error).message)
      if (dirPath) {
        lastDir.current = null
        localStorage.removeItem(lastDirKey(kind))
      }
    } finally {
      setLoading(false)
    }
    // onError identity changes per render in most callers; re-creating browse
    // on it would restart navigation.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [kind])

  useEffect(() => { browse() }, [browse])

  const crumbs = (current ?? '').split('/').filter(Boolean)
  const search = useSubfolderSearch<BrowseEntry>(current, filter, kind, searchSubfolders)
  const shown: (BrowseEntry & { folder?: string })[] = useMemo(
    () => (search.active ? search.response?.results ?? [] : filterEntries(entries, filter)),
    [search.active, search.response, entries, filter])
  const limitsNote = search.active && search.response ? limitsText(search.response.limits_hit, search.response.limits) : ''

  return (
    <div style={{ display: 'flex', gap: 10, minHeight: 0 }}>
      <div style={{ width: 110, flexShrink: 0, display: 'flex', flexDirection: 'column', gap: 2 }}>
        {shortcuts.map((sc) => (
          <div
            key={sc.path}
            onClick={() => browse(sc.path)}
            style={{
              padding: '4px 8px', fontSize: 11, borderRadius: 4, cursor: 'pointer',
              color: current === sc.path ? '#e94560' : '#aaa',
              backgroundColor: current === sc.path ? 'rgba(233,69,96,0.1)' : 'transparent',
              whiteSpace: 'nowrap', overflow: 'hidden', textOverflow: 'ellipsis',
            }}
          >
            {sc.name}
          </div>
        ))}
      </div>

      <div style={{ flex: 1, minWidth: 0, display: 'flex', flexDirection: 'column', gap: 4 }}>
        {/* Breadcrumb — every segment navigable, so you can jump back up. */}
        <div style={{ fontSize: 10, color: '#888', display: 'flex', flexWrap: 'wrap', gap: 2 }}>
          <span onClick={() => browse('/')} style={{ cursor: 'pointer' }}>/</span>
          {crumbs.map((part, i) => (
            <span key={i}>
              <span
                onClick={() => browse('/' + crumbs.slice(0, i + 1).join('/'))}
                style={{ cursor: 'pointer', color: i === crumbs.length - 1 ? '#ddd' : '#888' }}
              >
                {part}
              </span>
              {i < crumbs.length - 1 && <span style={{ color: '#555' }}>{' / '}</span>}
            </span>
          ))}
        </div>

        <div style={{ display: 'flex', gap: 8, alignItems: 'center' }}>
          <input
            type="text" value={filter} onChange={(e) => setFilter(e.target.value)} data-browse-filter
            placeholder={searchSubfolders ? 'Search this folder and below' : 'Filter this folder'}
            style={{
              flex: 1, minWidth: 0, padding: '4px 7px', fontSize: 11, backgroundColor: '#1a1a2e', color: '#eee',
              border: '1px solid #0f3460', borderRadius: 4, outline: 'none',
            }}
          />
          <label style={{ display: 'flex', alignItems: 'center', gap: 4, fontSize: 10.5, color: '#aaa', whiteSpace: 'nowrap', cursor: 'pointer' }}
                 title="Also look in the folders below this one (up to 8 levels, 3 seconds)">
            <input type="checkbox" checked={searchSubfolders} data-browse-subfolders
                   onChange={(e) => { setSearchSubfolders(e.target.checked); writeSearchSubfolders(e.target.checked) }} />
            Search subfolders
          </label>
        </div>

        <div style={{
          height, overflowY: 'auto', backgroundColor: '#0d1b30',
          border: '1px solid #1a1a2e', borderRadius: 4,
        }}>
          {loading || (search.active && search.loading && !search.response) ? (
            <div style={centeredNote}>{loading ? 'Loading…' : 'Searching…'}</div>
          ) : search.active && search.error ? (
            <div style={{ ...centeredNote, color: '#e94560' }}>{search.error}</div>
          ) : shown.length === 0 ? (
            <div style={{ ...centeredNote, color: '#666' }}>
              {search.active ? `Nothing in or below this folder matches “${filter}”` : filter ? `Nothing here matches “${filter}”` : emptyMessage}
            </div>
          ) : (
            shown.map((entry) => {
              const isDir = entry.type === 'directory'
              const isSelected = entry.path === selectedPath
              return (
                <div
                  key={entry.path}
                  onClick={() => {
                    if (isDir) { browse(entry.path); return }
                    // A hit in a subfolder opens that folder first, so what is
                    // shown is where the choice lives (a save picker's
                    // overwrite warning reads the folder shown).
                    if (entry.folder) {
                      browse(entry.path.slice(0, entry.path.lastIndexOf('/')) || '/').then(() => onSelect(entry.path))
                      return
                    }
                    onSelect(entry.path)
                  }}
                  style={{
                    padding: '4px 9px', fontSize: 12, cursor: 'pointer',
                    color: isDir ? '#aaa' : '#e94560',
                    display: 'flex', alignItems: 'center', justifyContent: 'space-between',
                    backgroundColor: isSelected ? 'rgba(233,69,96,0.15)' : 'transparent',
                    borderBottom: '1px solid #1a1a2e',
                  }}
                  onMouseEnter={(e) => {
                    if (!isSelected) e.currentTarget.style.backgroundColor = 'rgba(255,255,255,0.03)'
                  }}
                  onMouseLeave={(e) => {
                    if (!isSelected) e.currentTarget.style.backgroundColor = 'transparent'
                  }}
                >
                  <span style={{ display: 'flex', alignItems: 'center', gap: 6, overflow: 'hidden' }}>
                    <span style={{ flexShrink: 0 }}>{isDir ? '📁' : '📄'}</span>
                    <span style={{ display: 'flex', flexDirection: 'column', overflow: 'hidden' }}>
                      <span style={{ overflow: 'hidden', textOverflow: 'ellipsis', whiteSpace: 'nowrap' }}>
                        {entry.name}
                      </span>
                      {entry.folder !== undefined && (
                        <span style={{ fontSize: 10, color: '#777', overflow: 'hidden', textOverflow: 'ellipsis', whiteSpace: 'nowrap' }} title={entry.folder}>
                          {folderText(entry.folder)}
                        </span>
                      )}
                    </span>
                  </span>
                  {entry.size != null && (
                    <span style={{ fontSize: 10, color: '#666', flexShrink: 0, marginLeft: 8 }}>
                      {formatSize(entry.size)}
                    </span>
                  )}
                </div>
              )
            })
          )}
        </div>
        {limitsNote && <div style={{ fontSize: 10, color: '#e9a23b' }} data-browse-limits>{limitsNote}</div>}
      </div>
    </div>
  )
}

const centeredNote: React.CSSProperties = {
  padding: 20, textAlign: 'center', color: '#888', fontSize: 12,
}
