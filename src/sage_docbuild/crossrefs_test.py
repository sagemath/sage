"""Regression tests for generic overloads in documentation cross-references."""

import os
import subprocess
import sys
from importlib.util import find_spec
from pathlib import Path
from types import ModuleType

import pytest

if find_spec('sage_docbuild') is None or find_spec('sphinx') is None:
    pytest.skip(
        'sage_docbuild and Sphinx are optional build dependencies',
        allow_module_level=True,
    )

from sage_docbuild.ext.crossrefs import (
    _is_type_parameter,
    _type_parameter_names,
    _type_parameters_of_imported_module,
)


@pytest.mark.parametrize('descriptor', ['staticmethod', 'classmethod'])
@pytest.mark.parametrize('overload_outermost', [False, True])
def test_overloaded_descriptor_parameters(monkeypatch, descriptor, overload_outermost):
    """Both decorator orders retain the overload's local type parameter."""
    name = f'_sage_docbuild_{descriptor}_{overload_outermost}'
    module = ModuleType(name)
    monkeypatch.setitem(sys.modules, name, module)
    outer, inner = ('overload', descriptor) if overload_outermost else (descriptor, 'overload')
    receiver = 'cls, ' if descriptor == 'classmethod' else ''
    # MissingBound must remain unevaluated when collecting parameter names.
    exec(f'''
from typing import overload

property_reads = 0

class Example:
    @{outer}
    @{inner}
    def method[DescriptorT: MissingBound]({receiver}value: DescriptorT) -> DescriptorT: ...

    @{descriptor}
    def method({receiver}value):
        return value

    @property
    def unread(self):
        global property_reads
        property_reads += 1
        raise AssertionError("A documentation lookup evaluated a property")
''', vars(module))
    try:
        assert _type_parameter_names(name) == {'DescriptorT'}
        assert module.property_reads == 0
        node = {'py:module': name, 'py:class': 'Example'}
        assert _is_type_parameter(node, 'DescriptorT')
        assert _is_type_parameter(node, 'typing.DescriptorT')
        for target in ('UnknownType', 'unrelated.DescriptorT', 'typing.Any'):
            assert not _is_type_parameter(node, target)
    finally:
        _type_parameters_of_imported_module.cache_clear()


def build_generic_manual(tmp_path, modules, autodoc='sphinx.ext.autodoc'):
    """Render ordinary module pages without the unified docbuild extension."""
    source = tmp_path / 'source with spaces'
    source.mkdir()
    module_dir = tmp_path / 'modules'
    module_dir.mkdir()
    root = Path(__file__).resolve().parents[1]
    (source / 'conf.py').write_text(f'''
import sys
sys.path.insert(0, {str(module_dir)!r})
sys.path.append({str(root)!r})
extensions = [{autodoc!r}, 'sage_docbuild.ext.crossrefs']
project = 'Generic annotation test'
html_theme = 'basic'
''')
    index = 'Generic annotations\n===================\n\n.. toctree::\n\n'
    for name, text in modules.items():
        (module_dir / f'docbuild_fixture_{name}.py').write_text(text)
        (source / f'{name}.rst').write_text(
            f'{name}\n{"=" * len(name)}\n\n'
            f'.. automodule:: docbuild_fixture_{name}\n'
            '   :members:\n   :undoc-members:\n   :show-inheritance:\n')
        index += f'   {name}\n'
    (source / 'index.rst').write_text(index)
    output = tmp_path / 'html'
    result = subprocess.run(
        [sys.executable, '-m', 'sphinx', '-b', 'html', '-j', '2',
         '-W', '--keep-going', str(source), str(output)],
        text=True, capture_output=True, check=False,
        env={**os.environ, 'PYTHONNOUSERSITE': '1'},
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return output


def test_type_parameter_does_not_link_to_another_module(tmp_path):
    output = build_generic_manual(tmp_path, {
        'alpha': '''"""Generic function.

An ordinary link to :class:`docbuild_fixture_beta.F` still works.
"""

def identity[F](value: F) -> F:
    """Return the value."""
    return value
''',
        'beta': '''"""Unrelated class."""

class F:
    """An unrelated object with the same short name."""
''',
    })
    page = (output / 'alpha.html').read_text()
    assert page.count('beta.html#docbuild_fixture_beta.F') == 1


def test_inherited_generic_constructor_keeps_qualified_annotations(tmp_path):
    output = build_generic_manual(tmp_path, {
        'alpha': '''from __future__ import annotations

from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from docbuild_fixture_types import Ring

class Generic[T]:
    """A generic class with a deferred annotation."""
    def __init__(self, value: T, ring: Ring | None = None):
        """Initialize the object."""

class Child(Generic[int]):
    """A class inheriting its generic constructor."""
''',
        'beta': '''"""Unrelated names."""
class Ring:
    """An unrelated ring."""
''',
        'types': '''"""Deferred types."""
class Ring:
    """The intended ring."""
''',
    }, autodoc='sage_docbuild.ext.sage_autodoc')
    page = (output / 'alpha.html').read_text()
    assert page.count('types.html#docbuild_fixture_types.Ring') >= 2
    assert 'beta.html#docbuild_fixture_beta.Ring' not in page
