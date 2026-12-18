"""Searching below a folder for files to load (the file pickers' *Search
subfolders*), and the per-folder listing it shares with ``/api/browse``.

A search returns what the listing would show for each folder it walks
(files of the kind; 10x folders and trios for datasets) plus folders, when
the name holds every word of the query, case ignored.
"""
import os

import pytest
from fastapi.testclient import TestClient

from skopia import browse
from skopia.main import app


def _touch(path, size=10):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b'x' * size)


def _tree(root):
    _touch(root / 'a' / 'b' / 'Limb_E11.h5ad')
    _touch(root / 'limb_old.h5')
    _touch(root / 'c' / 'limb_notes.txt')
    _touch(root / '.hidden' / 'limb.h5ad')
    (root / 'Limbs').mkdir()
    _touch(root / 'other' / 'heart.h5ad')
    _touch(root / 'models' / 'limb.pkl')
    return root


def _found(out):
    return {(r['name'], r['folder'], r['type']) for r in out['results']}


def test_finds_matching_files_and_folders_below_the_root(tmp_path):
    out = browse.search(_tree(tmp_path), 'LIMB', 'data')
    assert _found(out) == {
        ('Limb_E11.h5ad', 'a/b', 'file'),
        ('limb_old.h5', '', 'file'),
        ('Limbs', '', 'directory'),
    }
    hit = next(r for r in out['results'] if r['name'] == 'Limb_E11.h5ad')
    assert hit['path'] == str(tmp_path / 'a' / 'b' / 'Limb_E11.h5ad') and hit['size'] == 10
    assert out['limits_hit'] == [] and out['root'] == str(tmp_path)


def test_every_word_of_the_query_must_be_in_the_name(tmp_path):
    _touch(tmp_path / 'x' / 'kelly_limb_E11.5.h5ad')
    _touch(tmp_path / 'x' / 'kelly_heart_E11.5.h5ad')
    out = browse.search(tmp_path, 'limb  e11', 'data')
    assert [r['name'] for r in out['results']] == ['kelly_limb_E11.5.h5ad']


def test_nearer_results_come_first(tmp_path):
    _touch(tmp_path / 'deep' / 'er' / 'limb_2.h5ad')
    _touch(tmp_path / 'limb_1.h5ad')
    _touch(tmp_path / 'deep' / 'limb_3.h5ad')
    names = [r['name'] for r in browse.search(tmp_path, 'limb', 'data')['results']]
    assert names == ['limb_1.h5ad', 'limb_3.h5ad', 'limb_2.h5ad']


def test_the_kind_decides_which_files_count(tmp_path):
    out = browse.search(_tree(tmp_path), 'limb', 'classifier')
    assert ('limb.pkl', 'models', 'file') in _found(out)
    assert not any(r['name'].endswith('.h5ad') for r in out['results'])


def test_10x_folders_and_trios_are_datasets_and_not_walked_into(tmp_path):
    mtx = tmp_path / 'runs' / 'limb_10x'
    for n in ('matrix.mtx.gz', 'barcodes.tsv.gz', 'features.tsv.gz'):
        _touch(mtx / n)
    _touch(mtx / 'nested_limb.h5ad')  # inside a dataset folder: not a separate hit
    for n in ('GSM1_limb_matrix.mtx.gz', 'GSM1_limb_barcodes.tsv.gz', 'GSM1_limb_genes.tsv.gz'):
        _touch(tmp_path / 'geo' / n)
    out = browse.search(tmp_path, 'limb', 'data')
    assert _found(out) == {('limb_10x', 'runs', '10x_mtx'), ('GSM1_limb', 'geo', '10x_mtx_trio')}


def test_depth_and_result_limits_say_they_stopped_the_walk(tmp_path):
    deep = tmp_path
    for i in range(5):
        deep = deep / f'd{i}'
    _touch(deep / 'limb.h5ad')
    out = browse.search(tmp_path, 'limb', 'data', max_depth=3)
    assert out['results'] == [] and out['limits_hit'] == ['depth']
    assert browse.search(tmp_path, 'limb', 'data', max_depth=8)['limits_hit'] == []
    for i in range(5):
        _touch(tmp_path / f'limb_{i}.h5ad')
    capped = browse.search(tmp_path, 'limb', 'data', max_results=3)
    assert len(capped['results']) == 3 and 'results' in capped['limits_hit']


def test_folder_and_time_limits(tmp_path):
    for i in range(6):
        _touch(tmp_path / f'f{i}' / 'limb.h5ad')
    out = browse.search(tmp_path, 'limb', 'data', max_dirs=3)
    assert 'folders' in out['limits_hit'] and len(out['results']) < 6
    timed = browse.search(tmp_path, 'limb', 'data', time_budget=0.0)
    assert 'time' in timed['limits_hit']


def test_symlinked_folders_are_not_followed(tmp_path):
    _touch(tmp_path / 'real' / 'limb.h5ad')
    os.symlink(tmp_path, tmp_path / 'real' / 'loop')
    out = browse.search(tmp_path, 'limb', 'data')
    assert [r['folder'] for r in out['results']] == ['real']


@pytest.mark.skipif(os.geteuid() == 0, reason='root reads every folder')
def test_an_unreadable_folder_is_skipped(tmp_path):
    _touch(tmp_path / 'locked' / 'limb_a.h5ad')
    _touch(tmp_path / 'open' / 'limb_b.h5ad')
    os.chmod(tmp_path / 'locked', 0)
    try:
        out = browse.search(tmp_path, 'limb', 'data')
    finally:
        os.chmod(tmp_path / 'locked', 0o755)
    assert [r['name'] for r in out['results']] == ['limb_b.h5ad']


def test_the_listing_is_the_same_rule(tmp_path):
    """A search hit is exactly what /api/browse would list in its folder."""
    _tree(tmp_path)
    client = TestClient(app)
    listed = client.get('/api/browse', params={'path': str(tmp_path / 'a' / 'b')}).json()['entries']
    assert listed == browse.list_directory(tmp_path / 'a' / 'b', 'data')
    hit = next(r for r in browse.search(tmp_path, 'limb_e11', 'data')['results'])
    assert {k: v for k, v in hit.items() if k != 'folder'} == listed[0]


def test_search_route(tmp_path):
    _tree(tmp_path)
    client = TestClient(app)
    resp = client.get('/api/browse/search', params={'path': str(tmp_path), 'q': 'limb'})
    assert resp.status_code == 200, resp.text
    body = resp.json()
    assert {r['name'] for r in body['results']} == {'Limb_E11.h5ad', 'limb_old.h5', 'Limbs'}
    assert body['limits_hit'] == []
    assert body['limits'] == {'max_depth': 8, 'max_results': 200, 'max_dirs': 5000, 'time_budget': 3.0}
    assert client.get('/api/browse/search', params={'path': str(tmp_path), 'q': '  '}).status_code == 400
    assert client.get('/api/browse/search', params={'path': str(tmp_path), 'q': 'x', 'kind': 'nope'}).status_code == 400
    assert client.get('/api/browse/search', params={'path': str(tmp_path / 'limb_old.h5'), 'q': 'x'}).status_code == 400


def test_library_is_not_walked_except_cloud_storage(tmp_path):
    # ~/Library holds app sandboxes whose listing blocks (Group Containers),
    # and no datasets; cloud drives live under Library/CloudStorage.
    _touch(tmp_path / 'Library' / 'Group Containers' / 'x' / 'limb_a.h5ad')
    _touch(tmp_path / 'Library' / 'Application Support' / 'limb_b.h5ad')
    _touch(tmp_path / 'Library' / 'CloudStorage' / 'GoogleDrive' / 'limb_c.h5ad')
    _touch(tmp_path / 'work' / 'limb_d.h5ad')
    out = browse.search(tmp_path, 'limb', 'data', home=tmp_path)
    assert {r['name'] for r in out['results']} == {'limb_c.h5ad', 'limb_d.h5ad'}
    # Searching from inside Library is a choice, but the sandboxes stay out.
    inside = browse.search(tmp_path / 'Library', 'limb', 'data', home=tmp_path)
    assert {r['name'] for r in inside['results']} == {'limb_b.h5ad', 'limb_c.h5ad'}


def test_a_folder_that_never_answers_does_not_hold_the_search(tmp_path, monkeypatch):
    import time
    _touch(tmp_path / 'a_ok' / 'limb_1.h5ad')
    _touch(tmp_path / 'b_stuck' / 'limb_2.h5ad')
    real = browse._classify

    def slow(directory, kind, skip=None):
        if directory.name == 'b_stuck':
            time.sleep(3)
        return real(directory, kind, skip)

    monkeypatch.setattr(browse, '_classify', slow)
    t = time.monotonic()
    out = browse.search(tmp_path, 'limb', 'data', time_budget=0.3)
    assert time.monotonic() - t < 2.0
    assert 'time' in out['limits_hit']
    assert [r['name'] for r in out['results']] == ['limb_1.h5ad']


def test_an_error_inside_the_walk_reaches_the_caller(tmp_path, monkeypatch):
    _touch(tmp_path / 'a' / 'limb_1.h5ad')

    def broken(directory, kind, skip=None):
        raise RuntimeError('boom')

    monkeypatch.setattr(browse, '_classify', broken)
    with pytest.raises(RuntimeError, match='boom'):
        browse.search(tmp_path, 'limb', 'data')
