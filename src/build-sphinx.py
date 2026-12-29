# nodoctest
"""Run ordinary Sphinx with installed Sage ahead of the source checkout."""

import sys

source_dir = sys.path.pop(0)
sys.path.append(source_dir)

from sphinx.cmd.build import main

if __name__ == '__main__':
    sys.exit(main())
