"""Regression tests for independent documentation plots."""

import os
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


@pytest.mark.parametrize('jobs', [1, 2])
@pytest.mark.parametrize('independent_failure', [False, True], ids=['success', 'failure'])
def test_plot_assumptions_follow_the_plot_context(tmp_path, monkeypatch, jobs, independent_failure):
    pytest.importorskip('matplotlib.sphinxext.plot_directive')
    source = tmp_path / 'source'
    output = tmp_path / 'html'
    root = Path(__file__).resolve().parents[1]
    write(source / 'conf.py', f'''
import sys
sys.path.append({str(root)!r})
import sage.all
from sage_docbuild.conf import plot_pre_code
extensions = ['sage_docbuild.ext.plot']
project = 'Independent Sage plots'
html_theme = 'basic'
plot_formats = ['png']
''')
    write(source / 'index.rst', '''Independent plots
=================

Creating manifold coordinates leaves global symbolic assumptions.

.. plot::

   E = EuclideanSpace(2, symbols='leaked_x leaked_y')
   assert assumptions()
   sphinx_plot(plot(lambda t: t, (0, 1)))

A separate plot must get a fresh assumption state as well as a fresh namespace.

.. plot::

   assert not assumptions()
   T = TropicalSemiring(QQ)
   R = PolynomialRing(T, names=('a', 'b'))
   a, b = R.gens()
   p = R(3)*a*b + a + R(-1)*b
   sphinx_plot(p.tropical_variety().plot())

Explicitly shared contexts retain their assumptions.

.. plot::
   :context:

   from matplotlib import pyplot as plt
   c = var('context_variable')
   assume(c > 0)
   sphinx_plot(plot(lambda t: t*t, (0, 1)))

An independent plot must neither inherit nor overwrite the shared assumptions.

.. plot::

   assert not assumptions()
   independent = var('independent_variable')
   assume(independent < 0)
   sphinx_plot(plot(lambda t: 2*t, (0, 1)))

.. plot::
   :context:

   assert len(assumptions()) == 1 and bool(c > 0)
   plt.close('all')
   sphinx_plot(plot(lambda t: t*t*t, (0, 1)))

Resetting the context resets assumptions too.

.. plot::
   :context: reset

   assert not assumptions()
   sphinx_plot(plot(lambda t: 1-t, (0, 1)))
''')
    if independent_failure:
        page = source / 'index.rst'
        write(page, page.read_text().replace(
            '   sphinx_plot(plot(lambda t: 2*t, (0, 1)))',
            "   raise RuntimeError('deliberate independent plot failure')"))
    monkeypatch.chdir(source)
    log = sphinx(source, output, jobs=jobs, returncode=1 if independent_failure else 0)
    if independent_failure:
        assert log.count('WARNING:') == 1
        assert 'RuntimeError: deliberate independent plot failure' in log
        assert 'AssertionError' not in log
    assert len(list((output / '_images').glob('*.png'))) == (5 if independent_failure else 6)
