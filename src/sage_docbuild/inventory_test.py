"""Regression tests for links between separately built manuals."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip('sphinx')
pytest.importorskip('sage_docbuild')


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding='utf-8')


def sphinx(source, output, jobs=2, builder='html', returncode=0):
    result = subprocess.run(
        [sys.executable, '-m', 'sphinx', '-b', builder, '-j', str(jobs),
         '-W', '--keep-going', str(source), str(output)],
        text=True, capture_output=True, check=False,
        env={**os.environ, 'PYTHONNOUSERSITE': '1'},
    )
    assert result.returncode == returncode, result.stdout + result.stderr
    return result.stdout + result.stderr


def test_split_reference_links_to_thematic_inventory(tmp_path):
    pytest.importorskip('sage.config')
    root = Path(__file__).resolve().parents[1]
    source = tmp_path / 'sources'
    output = tmp_path / 'output'
    tutorial = source / 'en/thematic_tutorials'
    write(tutorial / 'conf.py', "project = 'Thematic tutorials'\n")
    write(tutorial / 'index.rst', '''.. _tutorial-implementing-algebraic-structures:

Implementing Algebraic Structures
=================================
''')
    tutorial_html = output / 'html/en/thematic_tutorials'
    sphinx(tutorial, tutorial_html)
    inventory = output / 'inventory/en/thematic_tutorials'
    inventory.mkdir(parents=True)
    shutil.copy2(tutorial_html / 'objects.inv', inventory / 'objects.inv')
    (output / 'inventory/en/reference').mkdir()
    reference = source / 'en/reference/example'
    write(reference / 'conf.py', f'''import os
import sys
os.environ['SAGE_DOC_SRC'] = {str(source)!r}
os.environ['SAGE_DOC'] = {str(output)!r}
sys.path.append({str(root)!r})
import sage_docbuild.ext.crossrefs as crossrefs
crossrefs._intersphinx_targets = {{}}
extensions = ['sage_docbuild.ext.crossrefs']
project = 'Split reference'
def setup(app):
    app.add_config_value('multidoc_first_pass', 0, 'env')
''')
    write(reference / 'index.rst', '''Reference
=========

See :ref:`tutorial-implementing-algebraic-structures`.
''')
    reference_html = output / 'html/en/reference/example'
    sphinx(reference, reference_html)
    assert ('../../thematic_tutorials/index.html#tutorial-implementing-algebraic-structures'
            in (reference_html / 'index.html').read_text())
