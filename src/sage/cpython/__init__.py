# sage.cpython is an ordinary package, not a namespace package.

# This package is imported very early, which is why workarounds/monkey-patching
# are done in this file.

# Monkey-patch ExtensionFileLoader to allow IPython to find the sources
# of Cython files. See https://github.com/sagemath/sage/issues/24681
# Keep this compatibility workaround for Python releases without
# https://github.com/python/cpython/pull/164290, including Python 3.13.
from importlib.machinery import ExtensionFileLoader as _ExtensionFileLoader

if hasattr(_ExtensionFileLoader, 'get_source'):
    del _ExtensionFileLoader.get_source
del _ExtensionFileLoader

# Meson editable installations also need source lookup outside sys.path.
from ._source import _patch_linecache

_patch_linecache()
del _patch_linecache
