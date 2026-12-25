"""Tests for source lookup outside an editable installation's import path."""

import importlib.machinery
import importlib.util
import linecache
import sys
import traceback

import pytest

from sage.cpython import _source


@pytest.fixture
def source_tree(tmp_path, monkeypatch):
    """Use a source directory which cannot be found through ``sys.path``."""
    root = tmp_path / 'sage'
    root.mkdir()
    monkeypatch.setattr(_source, '_sage_source_dir', str(root))
    linecache.clearcache()
    yield root
    linecache.clearcache()


def make_globals(source=None):
    """Provide a consistent loader and spec, independent of Sage's workaround."""
    class Loader:
        def get_source(self, fullname):
            return source

    loader = Loader()
    return {'__name__': 'sage.traceback_probe', '__loader__': loader,
            '__spec__': importlib.machinery.ModuleSpec('sage.traceback_probe', loader)}


@pytest.mark.parametrize('suffix', ['pyx', 'pxi', 'pxd'])
@pytest.mark.parametrize('lazy', [False, True])
def test_cython_source(source_tree, suffix, lazy):
    filename = f'sage/traceback_probe.{suffix}'
    (source_tree / f'traceback_probe.{suffix}').write_text('source line\n', encoding='utf-8')
    module_globals = make_globals()
    if lazy:
        assert linecache.lazycache(filename, module_globals)
        module_globals = None
    assert linecache.getlines(filename, module_globals) == ['source line\n']


def test_traceback(source_tree):
    filename = 'sage/traceback_probe.pyx'
    source = 'def fail():\n    raise ValueError("source found")\n'
    (source_tree / 'traceback_probe.pyx').write_text(source, encoding='utf-8')
    namespace = make_globals()
    exec(compile(source, filename, 'exec'), namespace)
    try:
        namespace['fail']()
    except ValueError as error:
        rendered = ''.join(traceback.format_exception(error))
    assert 'raise ValueError("source found")' in rendered


def test_cache_invalidation(source_tree):
    filename = 'sage/traceback_probe.pyx'
    path = source_tree / 'traceback_probe.pyx'
    path.write_text('first\n', encoding='utf-8')
    assert linecache.getlines(filename, make_globals()) == ['first\n']
    path.write_text('modified source\n', encoding='utf-8')
    linecache.checkcache(filename)
    assert linecache.getlines(filename, make_globals()) == ['modified source\n']
    path.unlink()
    linecache.checkcache(filename)
    assert linecache.getlines(filename, make_globals()) == []


@pytest.mark.parametrize('source', ['', 'loader source'])
def test_loader_precedence(source_tree, source):
    (source_tree / 'traceback_probe.pyx').write_text('disk source\n', encoding='utf-8')
    expected = [source + '\n'] if source else []
    assert linecache.getlines('sage/traceback_probe.pyx', make_globals(source)) == expected


def test_path_lookup_precedence(source_tree, tmp_path, monkeypatch):
    (source_tree / 'traceback_probe.pyx').write_text('editable source\n', encoding='utf-8')
    installed = tmp_path / 'installed'
    (installed / 'sage').mkdir(parents=True)
    (installed / 'sage' / 'traceback_probe.pyx').write_text('installed source\n', encoding='utf-8')
    monkeypatch.syspath_prepend(str(installed))
    assert linecache.getlines('sage/traceback_probe.pyx') == ['installed source\n']


@pytest.mark.parametrize('filename', [
    'other/traceback_probe.pyx', 'sage/../traceback_probe.pyx',
    'sage/./traceback_probe.pyx', 'sage//traceback_probe.pyx',
    'sage/traceback_probe.py', 'sage/c:traceback_probe.pyx',
])
def test_unrelated_filenames(source_tree, filename):
    (source_tree / 'traceback_probe.pyx').write_text('Sage source\n', encoding='utf-8')
    assert linecache.getlines(filename, make_globals()) == []


def test_absolute_filename(source_tree, tmp_path):
    (source_tree / 'traceback_probe.pyx').write_text('Sage source\n', encoding='utf-8')
    assert linecache.getlines(str(tmp_path / 'absent' / 'sage' / 'traceback_probe.pyx'), make_globals()) == []


def test_no_import_path_changes(source_tree):
    (source_tree / 'traceback_probe.pyx').write_text('Sage source\n', encoding='utf-8')
    (source_tree.parent / '_sage_uninstalled_source_probe.py').write_text('', encoding='utf-8')
    before = sys.path.copy()
    assert linecache.getlines('sage/traceback_probe.pyx', make_globals()) == ['Sage source\n']
    assert sys.path == before
    assert importlib.util.find_spec('_sage_uninstalled_source_probe') is None


def test_install_twice():
    original = linecache.getlines
    _source._patch_linecache()
    assert linecache.getlines is original
