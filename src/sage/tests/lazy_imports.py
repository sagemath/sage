r"""
TESTS:

Check that all non deprecated lazy imports resolve correctly. We avoid libgiac
on purpose because it does print stuff, see :issue:`31655`.::

    sage: import warnings
    sage: from sage.features import FeatureNotPresentError
    sage: from sage.misc.lazy_import import LazyImport
    sage: G = globals()
    sage: for name, obj in sorted(G.items()):
    ....:     if name == 'libgiac':
    ....:          continue
    ....:     if type(obj) is LazyImport and obj._get_deprecation_issue() == 0:
    ....:         try:
    ....:             # Importing some modules warns, for example because the module is
    ....:             # deprecated or experimental; ignore this
    ....:             with warnings.catch_warnings():
    ....:                 warnings.simplefilter('ignore', DeprecationWarning)
    ....:                 warnings.simplefilter('ignore', FutureWarning)
    ....:                 _ = obj._get_object()
    ....:         except FeatureNotPresentError:
    ....:             pass  # belongs to an optional feature that is not available
    ....:         except Exception as e:
    ....:             print('{} does not resolve: {}'.format(name, e))

Check that all deprecated lazy imports resolve correctly::

    sage: for name, obj in sorted(G.items()):
    ....:     if type(obj) is LazyImport and obj._get_deprecation_issue() != 0:
    ....:         with warnings.catch_warnings(record=True) as w:
    ....:             _ = obj._get_object()
    ....:             assert w[0].category == DeprecationWarning
"""
