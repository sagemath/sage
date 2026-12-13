# nodoctest
"""Build the English documentation as one ordinary Sphinx project."""

import os
import sys
from pathlib import Path

# Set these before importing Sage's shared configuration.  In particular, a
# build-tree copy must use its own bibliography and static files.
os.environ['SAGE_DOC_SRC'] = str(Path(__file__).resolve().parent.parent)
# A source checkout carries sage_docbuild beside doc.  Keep an installed Sage
# library ahead of this path, as src/build-docs.py does.
sys.path.append(str(Path(__file__).resolve().parents[2]))

import sage.all  # noqa: F401, E402 -- initialize Sage before autodoc imports modules
from sage_docbuild.conf import *  # noqa: F403, E402
from sage_docbuild.conf import (  # noqa: E402
    exclude_patterns,
    extensions,
    html_common_static_path,
    html_sidebars,
    html_theme_options,
    mathjax_path,
)

extensions = [extension for extension in extensions if extension not in {
    'sage_docbuild.ext.inventory_builder', 'sage_docbuild.ext.multidocs',
}]
extensions += ['sage_docbuild.ext.sphinx_build']
sage_docbuild_unified = True
sage_bibtex_auto_bibliography = False
# The complete reference catalogue also includes entries displayed in a
# manual's bibliography.  These are intentional duplicates across documents;
# duplicate local entries and missing citations are still diagnosed.
suppress_warnings = ['bibtex.duplicate_citation']
exclude_patterns = exclude_patterns + ['website', '**/_sage', '**/options']
project = 'SageMath Documentation'
html_title = project
html_short_title = project
html_additional_pages = {'contents': 'sage-contents.html'}
html_sidebars = {
    pattern: ['sidebar/contents.html' if sidebar == 'sidebar/navigation.html' else sidebar
              for sidebar in sidebars]
    for pattern, sidebars in html_sidebars.items()
}
html_static_path = [path for path in html_common_static_path if Path(path).is_dir()]
# Copy an installed MathJax into the output so the HTML can be served anywhere.
# Python-only Sage installations need not have that separate asset package.
if '://' not in mathjax_path:
    mathjax = Path(mathjax_path)
    if mathjax.is_file():
        html_static_path.append(str(mathjax.parent))
        mathjax_path = mathjax.name
    else:
        mathjax_path = 'https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-chtml.js'
html_favicon = str(Path(os.environ['SAGE_DOC_SRC']) / 'common/static/favicon.ico')
html_theme_options = dict(html_theme_options)
html_theme_options.update({
    'source_directory': 'src/doc/en/',
})

latex_documents = [
    ('index', 'sagemath.tex', project, 'The Sage Development Team', 'manual'),
]
