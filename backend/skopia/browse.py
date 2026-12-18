"""What the file pickers show: one folder's listing, and a search below it.

Pure: takes paths, returns JSON-ready dicts; ``api/routes.py`` maps errors.
The listing and the search share ``_classify``, so a search hit is exactly
the entry the folder's own listing would show.
"""
from __future__ import annotations

import os
import re
import threading
import time
from pathlib import Path
from typing import Any

# Each kind decides which files are surfaced (and the browser remembers a
# directory per kind). Everything else is hidden: a home directory's worth of
# unrelated files would bury the handful that matter.
BROWSE_KINDS: dict[str, tuple[str, ...]] = {
    'data': ('.h5ad', '.h5', '.rds'),
    'classifier': ('.pkl', '.pickle'),
    # Export targets. Each kind remembers its own directory, so where you keep
    # exported tables is not forced to be where you keep h5ads.
    'tabular': ('.tsv', '.csv', '.txt'),
    'geneset': ('.json', '.gmt'),
}

_TRIO_MATRIX = re.compile(r'^(.+)_matrix\.mtx(\.gz)?$')

# A search stops at whichever comes first. A home directory in Dropbox holds
# tens of thousands of folders; a picker should answer in seconds, and a
# result list longer than a few hundred is not read.
SEARCH_MAX_DEPTH = 8
SEARCH_MAX_RESULTS = 200
SEARCH_MAX_DIRS = 5000
SEARCH_TIME_BUDGET = 3.0
# A folder whose listing never returns cannot be interrupted, so the walk runs
# in a thread and the caller stops waiting this long after the budget.
SEARCH_GRACE = 0.5

# ~/Library holds app sandboxes, and on recent macOS listing one asks the user
# for consent, a dialog the walk would wait on (found on his MacBook: a search
# of home hung in Group Containers). They hold no datasets. Cloud drives mount
# in Library/CloudStorage and iCloud Drive in Library/Mobile Documents, so
# from above Library only those are walked; from inside it, all but the sandboxes.
_LIBRARY_SANDBOXES = frozenset({'Containers', 'Group Containers', 'Daemon Containers'})
_LIBRARY_CLOUD = frozenset({'CloudStorage', 'Mobile Documents'})


def _child_names(path: Path) -> set[str]:
    # A child dir we can't read (e.g. macOS TCC-protected ~/Documents) must
    # not abort the whole listing: treat it as a plain directory instead.
    try:
        return {c.name for c in path.iterdir()}
    except (PermissionError, OSError):
        return set()


def _is_10x_folder(children: set[str]) -> bool:
    return (bool(children & {'matrix.mtx', 'matrix.mtx.gz'})
            and bool(children & {'barcodes.tsv', 'barcodes.tsv.gz'})
            and bool(children & {'features.tsv', 'features.tsv.gz', 'genes.tsv', 'genes.tsv.gz'}))


def _classify(directory: Path, kind: str, skip=None) -> list[tuple[dict[str, Any], bool]]:
    """Each entry the listing shows, with whether a search walks into it (a
    plain folder that is not a link). ``skip(path)`` names folders a search
    must not open at all: listed as plain folders, not looked into for a 10x
    matrix, not walked. Raises PermissionError when the folder itself cannot
    be read."""
    suffixes = BROWSE_KINDS[kind]
    # 10x matrix folders and file trios are datasets; irrelevant otherwise.
    detect_10x = kind == 'data'
    items = list(directory.iterdir())
    file_names = {item.name for item in items if item.is_file()}
    # Prefixes that form complete trios, so they are listed once, as a trio.
    trio_matrix_names: set[str] = set()
    for name in file_names:
        m = _TRIO_MATRIX.match(name)
        if not m:
            continue
        prefix = m.group(1)
        has_bar = any(f'{prefix}_barcodes{ext}' in file_names for ext in ('.tsv.gz', '.tsv'))
        has_feat = any(f'{prefix}_{f}{ext}' in file_names for f in ('features', 'genes') for ext in ('.tsv.gz', '.tsv'))
        if has_bar and has_feat:
            trio_matrix_names.add(name)

    out: list[tuple[dict[str, Any], bool]] = []
    for item in sorted(items, key=lambda p: (not p.is_dir(), p.name.lower())):
        if item.name.startswith('.'):
            continue
        if item.is_dir():
            if skip is not None and skip(item):
                out.append(({'name': item.name, 'type': 'directory', 'path': str(item)}, False))
            elif detect_10x and _is_10x_folder(_child_names(item)):
                out.append(({'name': item.name, 'type': '10x_mtx', 'path': str(item)}, False))
            else:
                out.append(({'name': item.name, 'type': 'directory', 'path': str(item)}, not item.is_symlink()))
        elif detect_10x and item.name in trio_matrix_names:
            # Prefixed 10x file trio (e.g. GSM1234_matrix.mtx.gz with companions)
            prefix = _TRIO_MATRIX.match(item.name).group(1)
            out.append(({'name': prefix, 'type': '10x_mtx_trio', 'path': str(item)}, False))
        elif item.suffix in suffixes:
            try:
                size = item.stat().st_size
            except OSError:
                size = None
            out.append(({'name': item.name, 'type': 'file', 'path': str(item), 'size': size}, False))
    return out


def list_directory(directory: Path, kind: str) -> list[dict[str, Any]]:
    """One folder as the picker lists it: folders first, then datasets."""
    return [entry for entry, _ in _classify(directory, kind)]


def query_words(query: str) -> list[str]:
    """The words a name must all contain, case ignored."""
    return [w for w in query.lower().split() if w]


def name_matches(name: str, words: list[str]) -> bool:
    low = name.lower()
    return all(w in low for w in words)


def _library_skip(root: Path, home: Path):
    library = home / 'Library'
    above = library != root and library not in root.parents and root in library.parents

    def skip(path: Path) -> bool:
        if path.parent != library:
            return False
        if path.name in _LIBRARY_SANDBOXES:
            return True
        return above and path.name not in _LIBRARY_CLOUD
    return skip


def search(root: Path, query: str, kind: str, *, max_depth: int = SEARCH_MAX_DEPTH,
           max_results: int = SEARCH_MAX_RESULTS, max_dirs: int = SEARCH_MAX_DIRS,
           time_budget: float = SEARCH_TIME_BUDGET, home: Path | None = None) -> dict[str, Any]:
    """Entries below ``root`` whose names hold every word of ``query``.

    Breadth first, so nearer results come first; hidden entries, links to
    folders and unreadable folders are skipped, and 10x folders are results,
    not folders to walk. Each result is its listing entry plus ``folder``,
    its folder relative to ``root`` ('' for the root itself).
    ``limits_hit`` names what stopped the walk early: ``depth`` (folders left
    below ``max_depth``), ``results``, ``folders`` or ``time``. App sandboxes
    under ``home``/Library are never opened (``_LIBRARY_SANDBOXES``).
    """
    if kind not in BROWSE_KINDS:
        raise ValueError(f"Unknown kind '{kind}'. Expected one of: {', '.join(sorted(BROWSE_KINDS))}.")
    words = query_words(query)
    if not words:
        raise ValueError('Type something to search for')
    root = Path(root)
    skip = _library_skip(root, Path(home) if home is not None else Path.home())
    deadline = time.monotonic() + time_budget
    lock = threading.Lock()
    stop = threading.Event()
    results: list[dict[str, Any]] = []
    limits: list[str] = []
    counted = {'dirs': 0}
    failure: list[BaseException] = []

    def note(limit: str) -> None:
        with lock:
            if limit not in limits:
                limits.append(limit)

    def walk() -> None:
        queue: list[tuple[Path, int]] = [(root, 0)]
        while queue and not stop.is_set():
            if counted['dirs'] >= max_dirs:
                note('folders')
                return
            if time.monotonic() >= deadline:
                note('time')
                return
            directory, depth = queue.pop(0)
            counted['dirs'] += 1
            try:
                entries = _classify(directory, kind, skip)
            except (PermissionError, OSError):
                continue
            folder = '' if directory == root else os.path.relpath(directory, root)
            for entry, walk_in in entries:
                if name_matches(entry['name'], words):
                    with lock:
                        if stop.is_set():
                            return
                        if len(results) >= max_results:
                            limits.append('results')
                            return
                        results.append({**entry, 'folder': folder})
                if walk_in:
                    if depth + 1 <= max_depth:
                        queue.append((Path(entry['path']), depth + 1))
                    else:
                        note('depth')

    def run() -> None:
        try:
            walk()
        except BaseException as exc:  # handed to the caller below
            failure.append(exc)

    worker = threading.Thread(target=run, name='skopia-browse-search', daemon=True)
    worker.start()
    worker.join(time_budget + SEARCH_GRACE)
    with lock:
        if worker.is_alive():
            # Stuck in one folder's listing: answer with what was found. The
            # thread ends when the listing returns, or with the process.
            stop.set()
            if 'time' not in limits:
                limits.append('time')
        found, hit = list(results), list(limits)
    if failure:
        raise failure[0]
    return {'root': str(root), 'query': query, 'results': found, 'limits_hit': hit, 'n_dirs': counted['dirs'],
            'limits': {'max_depth': max_depth, 'max_results': max_results, 'max_dirs': max_dirs,
                       'time_budget': time_budget}}
