"""
Find Cython traceback sources in an editable Sage installation.

Meson editable installations import extensions through a meta path finder,
without putting the source tree on ``sys.path``.  Cython's relative filenames
therefore need an additional lookup beside this package.  Keep this lookup
restricted to Sage's Cython sources; adding the source tree to ``sys.path``
would also make uninstalled Python modules importable.

TESTS:

The source of a compiled Sage function appears in standard tracebacks::

    sage: import traceback
    sage: try:
    ....:     Integer(1) / Integer(0)
    ....: except ZeroDivisionError as error:
    ....:     rendered = ''.join(traceback.format_exception(error))
    sage: 'raise ZeroDivisionError("rational division by zero")' in rendered
    True
"""

import linecache
import os

_sage_source_dir = os.path.dirname(os.path.dirname(__file__))


def _patch_linecache():
    """
    Add Sage source lookup after the standard :mod:`linecache` lookup.

    Existing loader results, including empty source, retain precedence.  The
    fallback uses the original file-reading and cache-invalidation machinery.
    Calling this function more than once leaves the same wrapper installed.
    """
    original_getlines = linecache.getlines
    if getattr(original_getlines, '_sage_cython_sources', False):
        return

    def getlines(filename, module_globals=None):
        lines = original_getlines(filename, module_globals)
        if lines or not isinstance(filename, str):
            return lines

        # Accept Cython's package-relative filenames, including filenames of
        # included sources.  Never reinterpret absolute or parent paths.
        parts = filename.replace('\\', '/').split('/')
        if (parts[0] != 'sage'
                or not filename.endswith(('.pyx', '.pxi', '.pxd'))
                or any(part in ('', '.', '..') or ':' in part for part in parts)):
            return lines

        entry = linecache.cache.get(filename)
        if entry is not None and len(entry) != 1:
            # In particular, do not replace an authoritative empty source
            # supplied by a loader with a different file on disk.
            return lines

        fullname = os.path.join(_sage_source_dir, *parts[1:])
        # checkcache(filename) can invalidate the relative entry while its
        # absolute alias remains cached.  Validate that alias before reuse.
        linecache.checkcache(fullname)
        lines = original_getlines(fullname)
        entry = linecache.cache.get(fullname)
        if lines and entry is not None and len(entry) != 1:
            linecache.cache[filename] = entry
        return lines

    getlines._sage_cython_sources = True
    linecache.getlines = getlines
