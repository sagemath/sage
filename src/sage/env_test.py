"""PARI data lookup works without importing the compiled cypari2 extension."""

import builtins
import importlib.metadata
from types import SimpleNamespace

import pytest

from sage.env import get_pari_data_dir


@pytest.fixture(autouse=True)
def no_override(monkeypatch):
    monkeypatch.delenv('GP_DATA_DIR', raising=False)


def register(monkeypatch, *directories):
    providers = [SimpleNamespace(name=f'provider-{i}', load=lambda path=path: lambda: path)
                 for i, path in enumerate(directories)]

    def entry_points(*, group):
        assert group == 'cypari2.pari_data'
        return providers

    monkeypatch.setattr(importlib.metadata, 'entry_points', entry_points)


@pytest.mark.parametrize('value', ['/explicit/pari data', ''])
def test_pari_data_explicit_directory(monkeypatch, value):
    monkeypatch.setenv('GP_DATA_DIR', value)
    monkeypatch.setattr(importlib.metadata, 'entry_points', lambda **kwargs: pytest.fail('provider lookup'))
    assert get_pari_data_dir() == value


def test_pari_data_without_providers(monkeypatch):
    register(monkeypatch)
    assert get_pari_data_dir() is None


def test_pari_data_shared_directory(monkeypatch, tmp_path):
    root = tmp_path / 'cypari2_data' / 'pari'
    root.mkdir(parents=True)
    register(monkeypatch, root, str(root))
    assert get_pari_data_dir() == str(root)


def test_pari_data_equivalent_paths(monkeypatch, tmp_path):
    root = tmp_path / 'pari'
    root.mkdir()
    register(monkeypatch, root, root / '..' / 'pari')
    assert get_pari_data_dir() == str(root)


def test_pari_data_split_environment(monkeypatch, tmp_path):
    roots = [tmp_path / 'first', tmp_path / 'second']
    for root in roots:
        root.mkdir()
    register(monkeypatch, *roots)
    with pytest.raises(RuntimeError, match='different directories'):
        get_pari_data_dir()


@pytest.mark.parametrize('location', ['', 'relative/pari', None])
def test_pari_data_invalid_provider(monkeypatch, location):
    register(monkeypatch, location)
    with pytest.raises(RuntimeError, match="PARI data provider 'provider-0'"):
        get_pari_data_dir()


def test_pari_data_missing_directory(monkeypatch, tmp_path):
    register(monkeypatch, tmp_path / 'absent')
    with pytest.raises(RuntimeError, match='existing absolute directory'):
        get_pari_data_dir()


def test_pari_data_system_provider_without_cypari2_import(monkeypatch, tmp_path):
    system_data = tmp_path / 'share' / 'pari'
    system_data.mkdir(parents=True)
    register(monkeypatch, system_data)
    original_import = builtins.__import__

    def guarded_import(name, *args, **kwargs):
        if name == 'cypari2' or name.startswith('cypari2.'):
            pytest.fail('PARI data lookup must not initialize cypari2')
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, '__import__', guarded_import)
    assert get_pari_data_dir() == str(system_data)
