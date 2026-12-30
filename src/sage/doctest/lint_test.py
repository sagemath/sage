"""Tests for the doctest linter."""

import pytest

from sage.doctest.lint import main


def test_lint_python(tmp_path, capsys):
    """Check optional and multiline examples without loading the file."""
    pytest.importorskip('pycodestyle')
    path = tmp_path / 'example.py'
    path.write_text('"""Examples::\n\n'
                    '    sage: R.<x, y> = ZZ[]\n'
                    '    sage: p = x^2 + y^2\n'
                    '    sage: if True:\n'
                    '    ....:     a=1\n'
                    '    sage: b=2  # optional - magma\n'
                    '    sage: c=3  # not tested\n'
                    '"""\n'
                    'raise RuntimeError\n')
    assert main([str(path)]) == 1
    assert capsys.readouterr().out.splitlines() == [
        f'{path}:6:16: E225 missing whitespace around operator',
        f'{path}:7:12: E225 missing whitespace around operator',
    ]


def test_lint_directory(tmp_path, capsys):
    """Ignore expected output and distinguish Python prompts from Sage prompts."""
    pytest.importorskip('pycodestyle')
    path = tmp_path / 'example.rst'
    path.write_text('Example::\n\n    sage: b\n    1\n    sage: print("a=1")\n    a=1\n')
    assert main([str(tmp_path)]) == 0
    assert capsys.readouterr().out == ''
    path.write_text('Example::\n\n    >>> a=1\n')
    assert main([str(tmp_path)]) == 1
    assert capsys.readouterr().out == f'{path}:3:10: E225 missing whitespace around operator\n'


def test_lint_nested_docstring(tmp_path, capsys):
    """Keep the indentation of a Python docstring inside a literal block."""
    pytest.importorskip('pycodestyle')
    path = tmp_path / 'nested.rst'
    path.write_text('Example::\n\n'
                    '    def foo():\n'
                    '        """\n'
                    '        EXAMPLES::\n\n'
                    '            sage: a=2\n'
                    '        """\n'
                    '        return a\n')
    assert main([str(path)]) == 1
    assert capsys.readouterr().out == f'{path}:7:20: E225 missing whitespace around operator\n'
