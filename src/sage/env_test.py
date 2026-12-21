"""PARI data lookup works without importing the compiled cypari2 extension."""

import importlib.util
from types import SimpleNamespace

import pytest

from sage.env import get_pari_data_dir


@pytest.mark.parametrize('value', ['/explicit/pari data', ''])
def test_pari_data_explicit_directory(monkeypatch, value):
    monkeypatch.setenv('GP_DATA_DIR', value)
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name: pytest.fail('namespace lookup'))
    assert get_pari_data_dir() == value


def test_pari_data_without_wheels(monkeypatch):
    monkeypatch.delenv('GP_DATA_DIR', raising=False)
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name: None)
    assert get_pari_data_dir() is None


def test_pari_data_wheel_directory(monkeypatch, tmp_path):
    monkeypatch.delenv('GP_DATA_DIR', raising=False)
    root = tmp_path / 'cypari2_data'
    (root / 'pari' / 'galdata').mkdir(parents=True)
    (root / 'pari' / 'seadata').mkdir()
    spec = SimpleNamespace(submodule_search_locations=[str(root)])
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name: spec)
    assert get_pari_data_dir() == str(root / 'pari')


def test_pari_data_split_environment(monkeypatch, tmp_path):
    monkeypatch.delenv('GP_DATA_DIR', raising=False)
    roots = [tmp_path / 'first' / 'cypari2_data', tmp_path / 'second' / 'cypari2_data']
    for root in roots:
        (root / 'pari').mkdir(parents=True)
    spec = SimpleNamespace(submodule_search_locations=list(map(str, roots)))
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name: spec)
    with pytest.raises(RuntimeError, match='one Python environment'):
        get_pari_data_dir()
