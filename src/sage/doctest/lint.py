"""
Check the coding style of Sage doctest inputs without executing them.
"""

import argparse
import re

from sage.doctest.control import DocTestController, DocTestDefaults
from sage.doctest.sources import sagestart
from sage.repl.preparse import strip_string_literals


def _lint_source(source):
    r"""
    Substitute Python operators of the same width for Sage syntax.

    The full preparser would introduce code such as calls to ``Integer``
    and move the columns reported by pycodestyle.

    EXAMPLES::

        sage: from sage.doctest.lint import _lint_source
        sage: _lint_source("R.<x, y> = ZZ[]")
        'R_(x, y) = ZZ[]'
        sage: _lint_source("x^2 + y^2  # x^2")
        'x*2 + y*2  # x^2'
        sage: _lint_source(r"A \ b, 'a^b'")
        "A / b, 'a^b'"
    """
    code, literals, _ = strip_string_literals(source)
    code = code.replace('^', '*')
    code = re.sub(r'\\(?!\n)', '/', code)
    code = re.sub(r'\.<([\w, ]+)>', r'_(\1)', code)
    return code % literals


def main(argv=None):
    """
    Run pycodestyle on each example and return a nonzero status on errors.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paths', nargs='+', help='files or directories to check')
    args = parser.parse_args(argv)
    try:
        import pycodestyle
    except ImportError:
        parser.error('install pycodestyle in the Sage environment to lint doctests')

    class Report(pycodestyle.StandardReport):
        def error(self, line_number, offset, text, check):
            return super().error(line_number, offset + self.prefix, text, check)

    # A single prompt is not a module, so import placement (E402) does not apply.
    ignore = (*pycodestyle.DEFAULT_IGNORE.split(','), 'E402')
    style = pycodestyle.StyleGuide(reporter=Report, max_line_length=160, ignore=ignore)
    options = DocTestDefaults(force_lib=True, optional=True, long=True)
    controller = DocTestController(options, args.paths)
    try:
        controller.expand_files_into_sources()
        for source in controller.sources:
            tests, _ = source.create_doctests({})
            # Nested docstrings in reStructuredText lose their outer indentation.
            prefixes = {i: match.end(1) for i, line in source if (match := sagestart.match(line))}
            for test in tests:
                for example in test.examples:
                    row = test.lineno + example.lineno
                    if row not in prefixes:  # skip virtual doctests
                        continue
                    code = _lint_source(example.sage_source) if hasattr(example, 'sage_source') else example.source
                    style.options.report.prefix = prefixes[row]
                    style.input_file(source.path, lines=code.splitlines(keepends=True), line_offset=row)
    except (OSError, SyntaxError, ValueError) as err:
        parser.error(str(err))
    return int(style.options.report.total_errors > 0)


if __name__ == '__main__':
    raise SystemExit(main())
