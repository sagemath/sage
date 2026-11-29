r"""
Streams

This module provides lazy implementations of basic operators on
streams. The classes implemented in this module can be used to build
up more complex streams for different kinds of series (Laurent,
Dirichlet, etc.).

EXAMPLES:

Streams can be used as data structure for lazy Laurent series::

    sage: L.<z> = LazyLaurentSeriesRing(ZZ)
    sage: f = L(lambda n: n, valuation=0)
    sage: f
    z + 2*z^2 + 3*z^3 + 4*z^4 + 5*z^5 + 6*z^6 + O(z^7)
    sage: type(f._coeff_stream)
    <class 'sage.data_structures.stream.Stream_function'>

There are basic unary and binary operators available for streams. For
example, we can add two streams::

    sage: from sage.data_structures.stream import *
    sage: f = Stream_function(lambda n: n, True, 0)
    sage: [f[i] for i in range(10)]
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
    sage: g = Stream_function(lambda n: 1, True, 0)
    sage: [g[i] for i in range(10)]
    [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
    sage: h = Stream_add(f, g, True)
    sage: [h[i] for i in range(10)]
    [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]

We can subtract one stream from another::

    sage: h = Stream_sub(f, g, True)
    sage: [h[i] for i in range(10)]
    [-1, 0, 1, 2, 3, 4, 5, 6, 7, 8]

There is a Cauchy product on streams::

    sage: h = Stream_cauchy_mul(f, g, True)
    sage: [h[i] for i in range(10)]
    [0, 1, 3, 6, 10, 15, 21, 28, 36, 45]

We can compute the inverse corresponding to the Cauchy product::

    sage: ginv = Stream_cauchy_invert(g)
    sage: h = Stream_cauchy_mul(f, ginv, True)
    sage: [h[i] for i in range(10)]
    [0, 1, 1, 1, 1, 1, 1, 1, 1, 1]

Two streams can be composed::

    sage: g = Stream_function(lambda n: n, True, 1)
    sage: h = Stream_cauchy_compose(f, g, True)
    sage: [h[i] for i in range(10)]
    [0, 1, 4, 14, 46, 145, 444, 1331, 3926, 11434]

There is a unary negation operator::

    sage: h = Stream_neg(f, True)
    sage: [h[i] for i in range(10)]
    [0, -1, -2, -3, -4, -5, -6, -7, -8, -9]

More generally, we can multiply by a scalar::

    sage: h = Stream_lmul(f, 2, True)
    sage: [h[i] for i in range(10)]
    [0, 2, 4, 6, 8, 10, 12, 14, 16, 18]

Finally, we can apply an arbitrary functions to the elements of a stream::

    sage: h = Stream_map_coefficients(f, lambda n: n^2, True)
    sage: [h[i] for i in range(10)]
    [0, 1, 4, 9, 16, 25, 36, 49, 64, 81]

AUTHORS:

- Kwankyu Lee (2019-02-24): initial version
- Tejasvi Chebrolu, Martin Rubey, Travis Scrimshaw (2021-08):
  refactored and expanded functionality
"""

# ****************************************************************************
#       Copyright (C) 2019 Kwankyu Lee <ekwankyu@gmail.com>
#                     2022 Martin Rubey <martin.rubey at tuwien.ac.at>
#                     2022 Travis Scrimshaw <tcscrims at gmail.com>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#                  https://www.gnu.org/licenses/
# ****************************************************************************

from itertools import islice
from collections import defaultdict
from sage.rings.integer_ring import ZZ
from sage.rings.infinity import infinity
from sage.arith.misc import divisors
from sage.functions.other import binomial
from sage.misc.misc_c import prod
from sage.misc.lazy_attribute import lazy_attribute
from sage.misc.lazy_import import lazy_import
from sage.combinat.integer_vector_weighted import iterator_fast as wt_int_vec_iter
from sage.categories.action import Action
from sage.categories.hopf_algebras_with_basis import HopfAlgebrasWithBasis
from sage.categories.tensor import tensor
from sage.rings.rational_field import QQ
from sage.categories.quotient_fields import QuotientFields
from sage.structure.unique_representation import UniqueRepresentation
from sage.rings.polynomial.infinite_polynomial_ring import InfinitePolynomialRing
from sage.rings.polynomial.infinite_polynomial_element import InfinitePolynomial
from sage.rings.fraction_field import FractionField_generic
from sage.rings.fraction_field_element import FractionFieldElement
from sage.modules.with_basis.indexed_element import IndexedFreeModuleElement
from sage.combinat.sf.sfa import SymmetricFunctionAlgebra_generic
from sage.combinat.free_module import CombinatorialFreeModule_Tensor
lazy_import('sage.combinat.sf.sfa', ['_variables_recursive', '_raise_variables'])


class Stream:
    """
    Abstract base class for all streams.

    INPUT:

    - ``true_order`` -- boolean; if the approximate order is the actual order

    .. NOTE::

        An implementation of a stream class depending on other stream
        classes must not access coefficients or the approximate order
        of these, in order not to interfere with lazy definitions for
        :class:`Stream_uninitialized`.

        If an approximate order or even the true order is known, it
        must be set after calling ``super().__init__``.

        Otherwise, a lazy attribute ``_approximate_order`` has to be
        defined.  Any initialization code depending on the
        approximate orders of input streams can be put into this
        definition.

        However, keep in mind that (trivially) this initialization
        code is not executed if ``_approximate_order`` is set to a
        value before it is accessed.
    """
    def __init__(self, true_order):
        """
        Initialize ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream
            sage: CS = Stream(1)
        """
        self._true_order = true_order

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: f = Stream_exact([0,3])
            sage: f._approximate_order
            1
        """
        raise NotImplementedError

    def order(self):
        r"""
        Return the order of ``self``, which is the minimum index ``n`` such
        that ``self[n]`` is non-zero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function
            sage: f = Stream_function(lambda n: n, True, 0)
            sage: f.order()
            1

        TESTS::

            sage: f = Stream_function(lambda n: n*(n+1), False, -1)
            sage: f.order()
            1
            sage: f._true_order
            True

            sage: f = Stream_function(lambda n: n*(n+1), True, -1)
            sage: f.order()
            1
            sage: f._true_order
            True
        """
        if self._true_order:
            return self._approximate_order
        n = self._approximate_order
        while not self[n]:
            n += 1
        return n

    def __ne__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be different.

        The default is to always return ``False`` as it usually
        cannot be decided whether they are equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream
            sage: CS = Stream(1)
            sage: CS != CS
            False
            sage: CS != Stream(-2)
            False
        """
        return False

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        The default implementation is ``False``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream
            sage: CS = Stream(1)
            sage: CS.is_nonzero()
            False
        """
        return False

    def is_uninitialized(self):
        r"""
        Return ``True`` if ``self`` is an uninitialized stream.

        The default implementation is ``False``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_zero
            sage: zero = Stream_zero()
            sage: zero.is_uninitialized()
            False
        """
        return False

    def input_streams(self):
        r"""
        Return the list of streams which are used to compute the
        coefficients of ``self``.

        This includes streams which are cached as an implementation
        detail, notably the powers of inner streams: the cached
        coefficients of all these streams can become stale when an
        uninitialized stream is defined.  The implicit definition
        machinery traverses this graph to find its dependencies.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_zero
            sage: z = Stream_zero()
            sage: z.input_streams()
            []
        """
        return []


class Stream_inexact(Stream):
    """
    An abstract base class for the stream when we do not know it is
    eventually constant.

    In particular, a cache is provided.

    INPUT:

    - ``is_sparse`` -- boolean; whether the implementation of the stream is sparse
    - ``true_order`` -- boolean; if the approximate order is the actual order

    If the cache is dense, it begins with the first nonzero term.
    """
    def __init__(self, is_sparse, true_order):
        """
        Initialize the stream class for a stream whose
        coefficients are not necessarily eventually constant.

        TESTS::

            sage: from sage.data_structures.stream import Stream_inexact
            sage: from sage.data_structures.stream import Stream_function
            sage: g = Stream_function(lambda n: n, False, 0)
            sage: isinstance(g, Stream_inexact)
            True
        """
        super().__init__(true_order)
        self._is_sparse = is_sparse
        if self._is_sparse:
            self._cache = dict()  # cache of known coefficients
        else:
            self._cache = []
            self._iter = self.iterate_coefficients()

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if the cache contains a nonzero element.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function
            sage: CS = Stream_function(lambda n: 1/n, False, 1)
            sage: CS.is_nonzero()
            False
            sage: CS[1]
            1
            sage: CS.is_nonzero()
            True
        """
        if self._is_sparse:
            return any(self._cache.values())
        return any(self._cache)

    def __getstate__(self):
        """
        Build the dictionary for pickling ``self``.

        We remove the cache from the pickle information when it is a dense
        implementation as iterators cannot be pickled.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: from sage.data_structures.stream import Stream_cauchy_mul
            sage: h = Stream_exact([1])
            sage: g = Stream_exact([1, -1, -1])
            sage: u = Stream_cauchy_mul(h, g, True)
            sage: [u[i] for i in range(10)]
            [1, -1, -1, 0, 0, 0, 0, 0, 0, 0]
            sage: u._cache
            {0: 1, 1: -1, 2: -1, 3: 0, 4: 0, 5: 0, 6: 0, 7: 0, 8: 0, 9: 0}
            sage: m = loads(dumps(u))
            sage: m._cache
            {0: 1, 1: -1, 2: -1, 3: 0, 4: 0, 5: 0, 6: 0, 7: 0, 8: 0, 9: 0}
            sage: [m[i] for i in range(10)]
            [1, -1, -1, 0, 0, 0, 0, 0, 0, 0]

            sage: h = Stream_exact([1])
            sage: g = Stream_exact([1, -1, -1])
            sage: u = Stream_cauchy_mul(h, g, False)
            sage: [u[i] for i in range(10)]
            [1, -1, -1, 0, 0, 0, 0, 0, 0, 0]
            sage: u._cache
            [1, -1, -1, 0, 0, 0, 0, 0, 0, 0]
            sage: m = loads(dumps(u))
            sage: m._cache
            []
            sage: [m[i] for i in range(10)]
            [1, -1, -1, 0, 0, 0, 0, 0, 0, 0]
        """
        d = dict(self.__dict__)
        if not self._is_sparse:
            # We cannot pickle a generator object, so we remove it
            # and the cache from the pickle information.
            del d["_iter"]
            del d["_cache"]
        return d

    def __setstate__(self, d):
        """
        Build an object from ``d``.

        INPUT:

        - ``d`` -- dictionary that needs to be unpickled

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: h = Stream_exact([-1])
            sage: g = Stream_exact([1, -1])
            sage: from sage.data_structures.stream import Stream_cauchy_mul
            sage: u = Stream_cauchy_mul(h, g, True)
            sage: [u[i] for i in range(10)]
            [-1, 1, 0, 0, 0, 0, 0, 0, 0, 0]
            sage: loads(dumps(u)) == u
            True
        """
        self.__dict__ = d
        if not self._is_sparse:
            self._cache = []
            self._iter = self.iterate_coefficients()

    def __getitem__(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the index

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function
            sage: f = Stream_function(lambda n: n^2, True, 0)
            sage: f[3]
            9
            sage: f._cache
            {3: 9}
            sage: [f[i] for i in range(10)]
            [0, 1, 4, 9, 16, 25, 36, 49, 64, 81]
            sage: f._cache
            {1: 1, 2: 4, 3: 9, 4: 16, 5: 25, 6: 36, 7: 49, 8: 64, 9: 81}

            sage: f = Stream_function(lambda n: n^2, False, 0)
            sage: f[3]
            9
            sage: f._cache
            [1, 4, 9]
            sage: [f[i] for i in range(10)]
            [0, 1, 4, 9, 16, 25, 36, 49, 64, 81]
            sage: f._cache
            [1, 4, 9, 16, 25, 36, 49, 64, 81]
        """
        if n < self._approximate_order:
            return ZZ.zero()

        if self._is_sparse:
            try:
                return self._cache[n]
            except KeyError:
                pass

            c = self.get_coefficient(n)
            if self._true_order or n > self._approximate_order:
                self._cache[n] = c
                return c

            if c:
                self._true_order = True
                self._cache[n] = c
                return c

            # self._approximate_order is not in self._cache if
            # self._true_order is False
            ao = self._approximate_order + 1
            while ao in self._cache:
                if self._cache[ao]:
                    self._true_order = True
                    break
                ao += 1
            self._approximate_order = ao
            return c

        # Dense implementation
        while not self._true_order and n >= self._approximate_order:
            c = next(self._iter)
            if c:
                self._true_order = True
                self._cache.append(c)
            else:
                self._approximate_order += 1

        if self._true_order:
            # It is important to extend by generator:
            # self._iter might recurse, and thereby extend the
            # cache itself, too.
            i = n - self._approximate_order
            self._cache.extend(next(self._iter)
                               for _ in range(i - len(self._cache) + 1))
            return self._cache[i]

        return ZZ.zero()

    def iterate_coefficients(self):
        """
        A generator for the coefficients of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_cauchy_compose
            sage: f = Stream_function(lambda n: 1, False, 1)
            sage: g = Stream_function(lambda n: n^3, False, 1)
            sage: h = Stream_cauchy_compose(f, g, True)
            sage: n = h.iterate_coefficients()
            sage: [next(n) for i in range(10)]
            [1, 9, 44, 207, 991, 4752, 22769, 109089, 522676, 2504295]
        """
        n = self._approximate_order
        while True:
            yield self.get_coefficient(n)
            n += 1

    def __ne__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be different.

        Only the elements in the caches are considered.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function
            sage: f = Stream_function(lambda n: n, True, 0)
            sage: g = Stream_function(lambda n: n^2, True, 0)
            sage: f != g
            False
            sage: f[1], g[1]
            (1, 1)
            sage: f != g
            False
            sage: f[3], g[4]
            (3, 16)
            sage: f != g
            False
            sage: f[2], g[2]
            (2, 4)
            sage: f != g
            True

        Checking the dense implementation::

            sage: f = Stream_function(lambda n: n if n > 0 else 0, False, -3)
            sage: g = Stream_function(lambda n: n^2, False, 0)
            sage: f != g
            False
            sage: g != f
            False
            sage: _ = f[1], g[1]
            sage: f != g
            False
            sage: g != f
            False
            sage: _ = f[2], g[2]
            sage: f != g
            True
            sage: g != f
            True

            sage: f = Stream_function(lambda n: n if n > 0 else 0, False, -3)
            sage: g = Stream_function(lambda n: n^2, False, 0)
            sage: _ = f[5], g[1]
            sage: f != g
            False
            sage: g != f
            False
            sage: _ = g[2]
            sage: f != g
            True
            sage: g != f
            True

            sage: f = Stream_function(lambda n: n if n > 0 else 0, False, -3)
            sage: g = Stream_function(lambda n: n^2, False, 0)
            sage: _ = g[5], f[1]
            sage: f != g
            False
            sage: g != f
            False
            sage: _ = f[2]
            sage: f != g
            True
            sage: g != f
            True
        """
        # TODO: more cases, in particular mixed implementations,
        # could be detected
        if not isinstance(other, Stream_inexact):
            return (other != self)

        if self.is_uninitialized() != other.is_uninitialized():
            return True

        if self._is_sparse and other._is_sparse:
            for i in self._cache:
                if i in other._cache and other._cache[i] != self._cache[i]:
                    return True

        elif not self._is_sparse and not other._is_sparse:
            if ((self._true_order
                 and other._approximate_order > self._approximate_order)
                or (other._true_order
                    and self._approximate_order > other._approximate_order)):
                return True

            if not self._true_order or not other._true_order:
                return False

            if any(i != j for i, j in zip(self._cache, other._cache)):
                return True

        return False


class Stream_exact(Stream):
    r"""
    A stream of eventually constant coefficients.

    INPUT:

    - ``initial_values`` -- list of initial values
    - ``is_sparse`` -- boolean; specifies whether the stream is sparse
    - ``order`` -- integer (default: 0); determining the degree
      of the first element of ``initial_values``
    - ``degree`` -- integer (optional); determining the degree
      of the first element which is known to be equal to ``constant``
    - ``constant`` -- integer (default: 0); the coefficient
      of every index larger than or equal to ``degree``

    .. WARNING::

        The convention for ``order`` is different to the one in
        :class:`sage.rings.lazy_series_ring.LazySeriesRing`, where
        the input is shifted to have the prescribed order.
    """
    def __init__(self, initial_coefficients, constant=None, degree=None, order=None):
        """
        Initialize a stream with eventually constant coefficients.

        TESTS::

            sage: from sage.data_structures.stream import Stream_exact
            sage: Stream_exact([])
            Traceback (most recent call last):
            ...
            AssertionError: Stream_exact should only be used for nonzero streams

            sage: s = Stream_exact([0, 0, 1, 0, 0])
            sage: s._initial_coefficients, s._approximate_order, s._degree, s._true_order
            ((1,), 2, 3, True)

            sage: s = Stream_exact([0, 0, 1, 0, 0], constant=0)
            sage: s._initial_coefficients, s._approximate_order, s._degree, s._true_order
            ((1,), 2, 3, True)

            sage: s = Stream_exact([0, 0, 1, 0, 0], constant=0, degree=10)
            sage: s._initial_coefficients, s._approximate_order, s._degree, s._true_order
            ((1,), 2, 3, True)

            sage: s = Stream_exact([0, 0, 1, 0, 0], constant=1)
            sage: s._initial_coefficients, s._approximate_order, s._degree, s._true_order
            ((1,), 2, 5, True)

            sage: s = Stream_exact([0, 0, 1, 0, 1], constant=1, degree=10)
            sage: s._initial_coefficients, s._approximate_order, s._degree, s._true_order
            ((1, 0, 1), 2, 10, True)

            sage: s = Stream_exact([0, 0, 1, 0, 1], constant=1, degree=5)
            sage: s._initial_coefficients, s._approximate_order, s._degree, s._true_order
            ((1,), 2, 4, True)

            sage: s = Stream_exact([0, 0, 1, 2, 0, 1], constant=1)
            sage: s._initial_coefficients, s._approximate_order, s._degree, s._true_order
            ((1, 2), 2, 5, True)

            sage: s = Stream_exact([0, 0, 1, 2, 1, 1], constant=1)
            sage: s._initial_coefficients, s._approximate_order, s._degree, s._true_order
            ((1, 2), 2, 4, True)

            sage: s = Stream_exact([0, 0, 1, 2, 1, 1], constant=1, order=-2)
            sage: s._initial_coefficients, s._approximate_order, s._degree, s._true_order
            ((1, 2), 0, 2, True)
        """
        if constant is None:
            self._constant = ZZ.zero()
        else:
            self._constant = constant

        if order is None:
            order = 0
        if (degree is None
            or (not self._constant
                and degree > order + len(initial_coefficients))):
            self._degree = order + len(initial_coefficients)
        else:
            self._degree = degree
        assert order + len(initial_coefficients) <= self._degree

        # we remove leading and trailing zeros from
        # initial_coefficients

        # if the degree is order + len(initial_coefficients), we also
        # insist that the last entry of initial_coefficients is
        # different from constant, because __eq__ below would become
        # complicated otherwise
        for i, v in enumerate(initial_coefficients):
            if v:
                # We have found the first nonzero coefficient
                order += i
                initial_coefficients = initial_coefficients[i:]
                if order + len(initial_coefficients) == self._degree:
                    # Strip off the constant values at the end
                    for w in reversed(initial_coefficients):
                        if not (w == self._constant):
                            break
                        initial_coefficients.pop()
                        self._degree -= 1
                # Strip off all remaining zeros at the end
                for w in reversed(initial_coefficients):
                    if w:
                        break
                    initial_coefficients.pop()
                self._initial_coefficients = tuple(initial_coefficients)
                break
        else:
            order = self._degree
            self._initial_coefficients = tuple()

        assert self._initial_coefficients or self._constant, "Stream_exact should only be used for nonzero streams"

        super().__init__(True)
        self._approximate_order = order

    def __getitem__(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the index

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: s = Stream_exact([1])
            sage: [s[i] for i in range(-2, 5)]
            [0, 0, 1, 0, 0, 0, 0]

            sage: s = Stream_exact([], constant=1)
            sage: [s[i] for i in range(-2, 5)]
            [0, 0, 1, 1, 1, 1, 1]

            sage: s = Stream_exact([2], constant=1)
            sage: [s[i] for i in range(-2, 5)]
            [0, 0, 2, 1, 1, 1, 1]

            sage: s = Stream_exact([2], order=-1, constant=1)
            sage: [s[i] for i in range(-2, 5)]
            [0, 2, 1, 1, 1, 1, 1]

            sage: s = Stream_exact([2], order=-1, degree=2, constant=1)
            sage: [s[i] for i in range(-2, 5)]
            [0, 2, 0, 0, 1, 1, 1]

            sage: t = Stream_exact([0, 2, 0], order=-2, degree=2, constant=1)
            sage: t == s
            True

            sage: s = Stream_exact([0,1,2,1,0,0,1,1], constant=1)
            sage: [s[i] for i in range(10)]
            [0, 1, 2, 1, 0, 0, 1, 1, 1, 1]

            sage: t = Stream_exact([0,1,2,1,0,0], constant=1)
            sage: s == t
            True
        """
        if n >= self._degree:
            return self._constant
        i = n - self._approximate_order
        if i < 0 or i >= len(self._initial_coefficients):
            return ZZ.zero()
        return self._initial_coefficients[i]

    def order(self):
        r"""
        Return the order of ``self``, which is the minimum index
        ``n`` such that ``self[n]`` is nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: s = Stream_exact([1])
            sage: s.order()
            0
        """
        return self._approximate_order

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: s = Stream_exact([1])
            sage: hash(s) == hash(s)
            True
        """
        return hash((self._initial_coefficients, self._degree, self._constant))

    def __eq__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be equal.

        If ``other`` is also exact, equality is computable.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: s = Stream_exact([2], order=-1, degree=2, constant=1)
            sage: t = Stream_exact([0, 2, 0], 1, 2, -2)
            sage: [s[i] for i in range(10)]
            [0, 0, 1, 1, 1, 1, 1, 1, 1, 1]
            sage: [t[i] for i in range(10)]
            [0, 0, 1, 1, 1, 1, 1, 1, 1, 1]
            sage: s == t
            True
            sage: s = Stream_exact([2], constant=1)
            sage: t = Stream_exact([2], order=-1, constant=1)
            sage: [s[i] for i in range(10)]
            [2, 1, 1, 1, 1, 1, 1, 1, 1, 1]
            sage: [t[i] for i in range(10)]
            [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
            sage: s == t
            False
            sage: t == t
            True

            sage: s = Stream_exact([2], order=0, degree=5, constant=1)
            sage: t = Stream_exact([2], order=-1, degree=5, constant=1)
            sage: s == t
            False
        """
        return (isinstance(other, type(self))
                and self._degree == other._degree
                and self._approximate_order == other._approximate_order
                and self._initial_coefficients == other._initial_coefficients
                and self._constant == other._constant)

    def __ne__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be different.

        The argument ``other`` may be exact or inexact, but is
        assumed to be nonzero.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: s = Stream_exact([2], order=-1, degree=2, constant=1)
            sage: t = Stream_exact([0, 2, 0], 1, 2, -2)
            sage: s != t
            False
            sage: s = Stream_exact([2], constant=1)
            sage: t = Stream_exact([2], order=-1, constant=1)
            sage: s != t
            True

        When it is not known, then both equality and inequality
        return ``False``::

            sage: from sage.data_structures.stream import Stream_function
            sage: f = Stream_function(lambda n: 2 if n == 0 else 1, False, 0)
            sage: s == f
            False
            sage: s != f
            False
            sage: [s[i] for i in range(-3, 5)]
            [0, 0, 0, 2, 1, 1, 1, 1]
            sage: [f[i] for i in range(-3, 5)]
            [0, 0, 0, 2, 1, 1, 1, 1]
        """
        if isinstance(other, type(self)):
            return (self._degree != other._degree
                    or self._approximate_order != other._approximate_order
                    or self._initial_coefficients != other._initial_coefficients
                    or self._constant != other._constant)
        if other.is_uninitialized():
            return True
        if isinstance(other, Stream_zero):
            # We are assumed to be nonzero
            return True
        # if other is not exact, we can at least compare with the
        # elements in its cache
        if other._is_sparse:
            for i in other._cache:
                if self[i] != other._cache[i]:
                    return True
        else:
            if other._true_order:
                return any(self[i] != c
                           for i, c in enumerate(other._cache,
                                                 other._approximate_order))
            if other._approximate_order > self._approximate_order:
                return True

        return False

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        An assumption of this class is that it is nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: s = Stream_exact([2], order=-1, degree=2, constant=1)
            sage: s.is_nonzero()
            True
        """
        return True

    def _initial_part(self, R):
        """
        Return the initial part of ``self`` as a Laurent polynomial in ``R``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: s = Stream_exact([2], order=-1, degree=2, constant=1)
            sage: L.<z> = LazyLaurentSeriesRing(ZZ)
            sage: s._initial_part(L._stream_exact_ring)
            2*z^-1
        """
        v = self._approximate_order
        return R(self._initial_coefficients).shift(v)


class Stream_iterator(Stream_inexact):
    r"""
    Class that creates a stream from an iterator.

    INPUT:

    - ``iter`` -- a function that generates the coefficients of the
      stream
    - ``approximate_order`` -- integer; a lower bound for the order
      of the stream

    Instances of this class are always dense.

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_iterator
        sage: f = Stream_iterator(iter(NonNegativeIntegers()), 0)
        sage: [f[i] for i in range(10)]
        [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]

        sage: f = Stream_iterator(iter(NonNegativeIntegers()), 1)
        sage: [f[i] for i in range(10)]
        [0, 0, 1, 2, 3, 4, 5, 6, 7, 8]
    """
    def __init__(self, iter, approximate_order, true_order=False):
        """
        Initialize.

        TESTS::

            sage: from sage.data_structures.stream import Stream_iterator
            sage: f = Stream_iterator(iter(NonNegativeIntegers()), 0)
            sage: TestSuite(f).run(skip='_test_pickling')
        """
        self.iterate_coefficients = lambda: iter
        super().__init__(False, true_order)
        self._approximate_order = approximate_order


class Stream_function(Stream_inexact):
    r"""
    Class that creates a stream from a function on the integers.

    INPUT:

    - ``function`` -- a function that generates the
      coefficients of the stream
    - ``is_sparse`` -- boolean; specifies whether the stream is sparse
    - ``approximate_order`` -- integer; a lower bound for the order
      of the stream

    .. NOTE::

        We assume for equality that ``function`` is a function in the
        mathematical sense.

    .. WARNING::

        To make
        :meth:`sage.rings.lazy_series_ring.LazySeriesRing.define_implicitly`
        work any streams used in ``function`` must appear in its
        ``__closure__`` as instances of :class:`Stream`, as opposed
        to, for example, as instances of
        :class:`~sage.rings.lazy_series.LazyPowerSeries`.

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_function
        sage: f = Stream_function(lambda n: n^2, False, 1)
        sage: f[3]
        9
        sage: [f[i] for i in range(10)]
        [0, 1, 4, 9, 16, 25, 36, 49, 64, 81]

        sage: f = Stream_function(lambda n: 1, False, 0)
        sage: n = f.iterate_coefficients()
        sage: [next(n) for _ in range(10)]
        [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]

        sage: f = Stream_function(lambda n: n, True, 0)
        sage: f[4]
        4
    """
    def __init__(self, function, is_sparse, approximate_order, true_order=False):
        """
        Initialize.

        TESTS::

            sage: from sage.data_structures.stream import Stream_function
            sage: f = Stream_function(lambda n: 1, False, 1)
            sage: TestSuite(f).run(skip='_test_pickling')
        """
        self.get_coefficient = function
        super().__init__(is_sparse, true_order)
        self._approximate_order = approximate_order

    def input_streams(self):
        r"""
        Return the list of streams which are used to compute the
        coefficients of ``self``, as provided.

        EXAMPLES:

        Only streams that appear in the closure are detected::

            sage: from sage.data_structures.stream import Stream_function, Stream_exact
            sage: f = Stream_exact([1,3,5], constant=7)
            sage: g = Stream_function(lambda n: f[n]^2, False, 0)
            sage: g.input_streams()
            []

            sage: def fun():
            ....:     f = Stream_exact([1,3,5], constant=7)
            ....:     g = Stream_function(lambda n: f[n]^2, False, 0)
            ....:     return g.input_streams()
            sage: fun()
            [<sage.data_structures.stream.Stream_exact object at 0x...>]

        Lazy series and lists thereof in the closure are followed::

            sage: def fun2():
            ....:     class FakeLazySeries:
            ....:         def __init__(self, stream):
            ....:             self._coeff_stream = stream
            ....:     f = Stream_exact([1,3,5], constant=7)
            ....:     g = Stream_function(lambda n: FakeLazySeries(f)[n], False, 0)
            ....:     return g.input_streams()
            sage: fun2()
            [<sage.data_structures.stream.Stream_exact object at 0x...>]
        """
        closure = self.get_coefficient.__closure__
        if closure is None:
            return []
        ret = []

        def append(c):
            if isinstance(c, Stream):
                ret.append(c)
            elif hasattr(c, "_coeff_stream"):
                # a lazy series in the closure: its stream is an input
                ret.append(c._coeff_stream)
            elif isinstance(c, (list, tuple)):
                for e in c:
                    append(e)

        for cell in closure:
            append(cell.cell_contents)
        return ret

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function
            sage: f = Stream_function(lambda n: n, True, 0)
            sage: g = Stream_function(lambda n: 1, False, 1)
            sage: hash(f) == hash(g)
            True
        """
        # We don't hash the function as it might not be hashable.
        return hash(type(self))

    def __eq__(self, other):
        r"""
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function
            sage: fun = lambda n: n
            sage: f = Stream_function(fun, True, 0)
            sage: g = Stream_function(fun, False, 0)
            sage: h = Stream_function(lambda n: n, False, 0)
            sage: f == g
            True
            sage: f == h
            False
        """
        return isinstance(other, type(self)) and self.get_coefficient == other.get_coefficient


class Stream_taylor(Stream_inexact):
    r"""
    Class that returns a stream for the Taylor series of a function.

    INPUT:

    - ``function`` -- a function that has a ``derivative`` method and takes
      a single input
    - ``is_sparse`` -- boolean; specifies whether the stream is sparse

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_taylor
        sage: g(x) = sin(x)
        sage: f = Stream_taylor(g, False)
        sage: f[3]
        -1/6
        sage: [f[i] for i in range(10)]
        [0, 1, 0, -1/6, 0, 1/120, 0, -1/5040, 0, 1/362880]

        sage: g(y) = cos(y)
        sage: f = Stream_taylor(g, False)
        sage: n = f.iterate_coefficients()
        sage: [next(n) for _ in range(10)]
        [1, 0, -1/2, 0, 1/24, 0, -1/720, 0, 1/40320, 0]

        sage: g(z) = 1 / (1 - 2*z)
        sage: f = Stream_taylor(g, True)
        sage: [f[i] for i in range(4)]
        [1, 2, 4, 8]
    """
    def __init__(self, function, is_sparse):
        """
        Initialize.

        TESTS::

            sage: from sage.data_structures.stream import Stream_taylor
            sage: f = Stream_taylor(polygen(QQ, 'x')^3, False)
            sage: TestSuite(f).run(skip='_test_pickling')
        """
        from sage.symbolic.ring import SR
        from sage.structure.element import parent
        if parent(function) is SR:
            self._is_symbolic = True
            if function.number_of_arguments() != 1:
                raise NotImplementedError("the function can only take a single input")
            self._arg = function.arguments()[0]
        else:
            self._is_symbolic = False
        self._func = function
        super().__init__(is_sparse, False)
        self._approximate_order = 0

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_taylor
            sage: x = polygen(QQ, 'x')
            sage: f = Stream_taylor(x^3 + x - 2, True)
            sage: g = Stream_taylor(x^3 + x - 2, False)
            sage: hash(f) == hash(g)
            True
        """
        # We don't hash the function as it might not be hashable.
        return hash(type(self))

    def __eq__(self, other):
        r"""
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_taylor
            sage: x = polygen(QQ, 'x')
            sage: fun = x^2
            sage: f = Stream_taylor(x^2, True)
            sage: g = Stream_taylor(x^2, False)
            sage: h = Stream_taylor((x^3 + x^2) / (x + 1), False)
            sage: f == g
            True
            sage: f == h
            True

            sage: F(y) = cos(y)^2 + sin(y)^2 + y
            sage: G(y) = y + 1
            sage: f = Stream_taylor(F, True)
            sage: g = Stream_taylor(G, False)
            sage: f == g
            True
        """
        # The bool call is needed when the functions are in SR
        return isinstance(other, type(self)) and bool(self._func == other._func)

    def get_coefficient(self, n):
        r"""
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_taylor
            sage: g(x) = exp(x)
            sage: f = Stream_taylor(g, True)
            sage: f.get_coefficient(5)
            1/120

            sage: from sage.data_structures.stream import Stream_taylor
            sage: y = SR.var('y')
            sage: f = Stream_taylor(sin(y), True)
            sage: f.get_coefficient(0)
            0
            sage: f.get_coefficient(5)
            1/120
        """
        if n == 0:
            if self._is_symbolic:
                return self._func.subs({self._arg: ZZ.zero()})
            return self._func(ZZ.zero())

        from sage.functions.other import factorial
        if self._is_symbolic:
            num = self._func.derivative(n).subs({self._arg: ZZ.zero()})
        else:
            num = self._func.derivative(n)(ZZ.zero())
        return num / factorial(n)

    def iterate_coefficients(self):
        r"""
        A generator for the coefficients of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_taylor
            sage: x = polygen(QQ, 'x')
            sage: f = Stream_taylor(x^3, False)
            sage: it = f.iterate_coefficients()
            sage: [next(it) for _ in range(10)]
            [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]

            sage: y = SR.var('y')
            sage: f = Stream_taylor(y^3, False)
            sage: it = f.iterate_coefficients()
            sage: [next(it) for _ in range(10)]
            [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]
        """
        cur = self._func
        n = 0
        denom = 1
        while True:
            if self._is_symbolic:
                yield cur({self._arg: ZZ.zero()}) / denom
            else:
                yield cur(ZZ.zero()) / denom
            cur = cur.derivative()
            n += 1
            denom *= n


class VariablePool(UniqueRepresentation):
    """
    A class to keep track of used and unused variables in an
    :class:`InfinitePolynomialRing <sage.rings.polynomial.infinite_polynomial_ring.InfinitePolynomialRingFactory>`.

    INPUT:

    - ``ring`` --
      :class:`InfinitePolynomialRing <sage.rings.polynomial.infinite_polynomial_ring.InfinitePolynomialRingFactory>`
    """
    def __init__(self, ring):
        """
        Initialize the pool.

        EXAMPLES::

            sage: from sage.data_structures.stream import VariablePool
            sage: R.<a> = InfinitePolynomialRing(QQ)
            sage: P = VariablePool(R)
            sage: TestSuite(P).run()
        """
        self._gen = ring.gen(0)  # alternatively, make :class:`InfinitePolynomialGen` inherit from `UniqueRepresentation`.
        self._pool = dict()   # dict of variables actually used to names

    def new_variable(self, data=None):
        """
        Return an unused variable.

        EXAMPLES::

            sage: from sage.data_structures.stream import VariablePool
            sage: R.<a> = InfinitePolynomialRing(QQ)
            sage: P = VariablePool(R)
            sage: P.new_variable()
            a_0

        TESTS:

        Check, that we get a new pool for each
        :class:`InfinitePolynomialRing <sage.rings.polynomial.infinite_polynomial_ring.InfinitePolynomialRingFactory>`::

            sage: R0.<b> = InfinitePolynomialRing(QQ)
            sage: P0 = VariablePool(R0)
            sage: P0.new_variable()
            b_0
        """
        for i in range(len(self._pool) + 1):
            v = self._gen[i]
            if v not in self._pool:
                self._pool[v] = data
                return v

    def del_variable(self, v):
        """
        Remove ``v`` from the pool.

        EXAMPLES::

            sage: from sage.data_structures.stream import VariablePool
            sage: R.<a> = InfinitePolynomialRing(QQ)
            sage: P = VariablePool(R)
            sage: v = P.new_variable(); v
            a_1

            sage: P.del_variable(v)
            sage: v = P.new_variable(); v
            a_1
        """
        del self._pool[v]

    def variables(self):
        """
        Return the dictionary mapping variables to data.

        EXAMPLES::

            sage: from sage.data_structures.stream import VariablePool
            sage: R.<a> = InfinitePolynomialRing(QQ)
            sage: P = VariablePool(R)
            sage: P.new_variable("my new variable")
            a_2
            sage: P.variables()
            {a_0: None, a_1: None, a_2: 'my new variable'}
        """
        return self._pool


class DominatingAction(Action):
    """
    The action defined by ``G`` acting on ``S`` by any operation such that
    the result is either in ``G`` if ``S`` is in the base ring of ``G`` or
    ``G`` is the coefficient ring of ``S`` otherwise.

    This is meant specifically for use by :class:`CoefficientRing` as part
    of the function solver. This is not a mathematically defined action of
    ``G`` on ``S`` since the result might not be in ``S``.
    """
    def _act_(self, g, x):
        """
        Return the action of ``g`` on ``x``.

        EXAMPLES::

            sage: from sage.data_structures.stream import CoefficientRing
            sage: PF = CoefficientRing(ZZ)
            sage: g = PF.gen(0)
            sage: x = g - 2; x
            FESDUMMY_0 - 2
            sage: x.parent()
            CoefficientRing over Integer Ring
            sage: x = 2 - g; x
            -FESDUMMY_0 + 2
            sage: x.parent()
            CoefficientRing over Integer Ring
            sage: R = QQ['a']
            sage: a = R.gen()
            sage: S = ZZ['t']['b']
            sage: b = S.gen()
            sage: x = a * g + b; x
            FESDUMMY_0*a + b
            sage: x.parent()
            Univariate Polynomial Ring in a over
             Fraction Field of Infinite polynomial ring in FESDUMMY over
             Univariate Polynomial Ring in b over Univariate Polynomial Ring in t over Integer Ring

        Elements of modules with basis are moved over to the larger coefficient ring so that undetermined
        coefficients can be operated with symmetric functions::

            sage: p = SymmetricFunctions(ZZ).p()
            sage: y = g * p[1]; y
            FESDUMMY_0*p[1]
            sage: y.parent()
            Symmetric Functions over CoefficientRing over Integer Ring in the powersum basis
            sage: y.parent().base_ring()
            CoefficientRing over Integer Ring

        This includes tensor products that appear in multisort plethysm ::

            sage: p2 = tensor([p, p])
            sage: y = g * tensor([p[1], p[2]])
            sage: y.parent().base_ring()
            CoefficientRing over Integer Ring
        """
        G = g.parent()
        if x in G.base_ring():
            if self.is_left():
                return self.operation()(g, G(x))
            return self.operation()(G(x), g)
        if x.base_ring() is not G:
            x = x.change_ring(G)
        g = x.parent()(g)
        if self.is_left():
            return self.operation()(g, x)
        return self.operation()(x, g)


class CoefficientRing(UniqueRepresentation, FractionField_generic):
    r"""
    The class of unknown coefficients in a stream.
    """
    def __init__(self, base_ring):
        """
        Initialize ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import CoefficientRing
            sage: PF = CoefficientRing(ZZ)
            sage: S.<q, t> = PF[]
            sage: c = PF.gen(0)
            sage: p = c * q
            sage: p
            FESDUMMY_0*q
            sage: p.parent()
            Multivariate Polynomial Ring in q, t over CoefficientRing over Integer Ring

            sage: p = c + q
            sage: p
            q + FESDUMMY_0
            sage: p.parent()
            Multivariate Polynomial Ring in q, t over CoefficientRing over Integer Ring

            sage: L.<a,b> = LazyPowerSeriesRing(ZZ)
            sage: p = a + c
            sage: p.parent()
            Multivariate Lazy Taylor Series Ring in a, b over CoefficientRing over Integer Ring

            sage: S.<q, t> = ZZ[]
            sage: PF = CoefficientRing(S)
            sage: L.<a, b> = LazyPowerSeriesRing(S)
            sage: c = PF.gen(0)
            sage: p = a + c
            sage: p.parent()
            Multivariate Lazy Taylor Series Ring in a, b over CoefficientRing over Multivariate Polynomial Ring in q, t over Integer Ring

            sage: PF = CoefficientRing(ZZ)
            sage: S.<q, t> = PF[]
            sage: L.<a, b> = LazyPowerSeriesRing(ZZ)
            sage: s = (q + PF.gen(0)*t)
            sage: g = (a, b-a)
            sage: s(g)
            ((-FESDUMMY_0+1)*a+FESDUMMY_0*b)
            sage: s(g).parent()
            Multivariate Lazy Taylor Series Ring in a, b over CoefficientRing over Integer Ring

            sage: S = SymmetricFunctions(QQ).h().fraction_field()
            sage: PF = CoefficientRing(S)
            sage: L.<a, b> = LazyPowerSeriesRing(S)
            sage: c = PF.gen(0)
            sage: p = a + c
            sage: p.parent()
            Multivariate Lazy Taylor Series Ring in a, b
             over CoefficientRing
             over Fraction Field of Symmetric Functions
             over Rational Field in the homogeneous basis
        """
        B = InfinitePolynomialRing(base_ring, names=["FESDUMMY"])
        FractionField_generic.__init__(self, B,
                                       element_class=FractionFieldElement,
                                       category=QuotientFields())

    def _repr_(self):
        r"""
        Return a string representation of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import CoefficientRing
            sage: CoefficientRing(ZZ["q"])
            CoefficientRing over Univariate Polynomial Ring in q over Integer Ring
        """
        return "CoefficientRing over %s" % self.base_ring()

    def gen(self, i):
        r"""
        Return the ``n``-th generator of ``self``.

        The name of the generator is not to be relied on.

        EXAMPLES::

            sage: from sage.data_structures.stream import CoefficientRing
            sage: PF = CoefficientRing(ZZ["q"])
            sage: PF.gen(0)
            FESDUMMY_0
        """
        return self._element_class(self, self._R.gen()[i])

    def _get_action_(self, S, op, self_on_left):
        """
        Return the left/right action of ``S`` on ``self`` given by ``op``.

        EXAMPLES::

            sage: from sage.data_structures.stream import CoefficientRing
            sage: R = ZZ['q']
            sage: S = QQ['t']['a','q']
            sage: PF = CoefficientRing(ZZ["q"])
            sage: PF._get_action_(PF, operator.mul, True) is None
            True
            sage: type(PF._get_action_(R, operator.add, False))
            <class 'sage.data_structures.stream.DominatingAction'>
            sage: type(PF._get_action_(S, operator.mul, True))
            <class 'sage.data_structures.stream.DominatingAction'>
        """
        if S is not self:
            return DominatingAction(self, S, op=op, is_left=self_on_left)
        return super()._get_action_(S, op, self_on_left)


_MAX_WEIGHT_BOUND = 32


class _WeightSupportTooSmall(Exception):
    """
    Internal exception signalling that the linear system of an
    implicit definition with weight variables is infeasible, so that
    the weight-degree support may be too small.

    Caught in :meth:`Stream_uninitialized.__getitem__`, which restarts
    the definition with a larger support.
    """


class Stream_uninitialized(Stream):
    r"""
    Coefficient stream for an uninitialized series.

    INPUT:

    - ``approximate_order`` -- integer; a lower bound for the order
      of the stream
    - ``true_order`` -- boolean; if the approximate order is the actual order
    - ``name`` -- string; a name that refers to the undefined
      stream in error messages

    Instances of this class are always dense.

    .. TODO::

        Should instances of this class share the cache with its
        ``_target``?

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_uninitialized
        sage: from sage.data_structures.stream import Stream_exact
        sage: one = Stream_exact([1])
        sage: C = Stream_uninitialized(0)
        sage: C._target
        sage: C.define(one)
        sage: C[4]
        0
    """
    def __init__(self, approximate_order, true_order=False, name=None):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import Stream_uninitialized
            sage: C = Stream_uninitialized(0)
            sage: TestSuite(C).run(skip='_test_pickling')
        """
        self._target = None
        self._eqs = None
        if approximate_order is None:
            raise ValueError("the valuation must be specified for undefined series")
        super().__init__(true_order)
        self._approximate_order = approximate_order
        self._initializing = False
        self._is_sparse = False
        self._name = name

    def __del__(self):
        """
        Remove the variables that are still contained in our cache
        from the pool on destruction.

        TESTS::

            sage: import gc
            sage: L.<x,y,t> = LazyPowerSeriesRing(ZZ)
            sage: A = L.undefined(name="A")
            sage: B = L.undefined(name="B")
            sage: eq0 = t*x*y*B(0, 0, t) + (t - x*y)*A(x, y, t) + x*y - t*A(0, y, t)
            sage: eq1 = (t*x-t)*B(0, y, t) + (t - x*y)*B(x, y, t)
            sage: L.define_implicitly([A, B], [eq0, eq1], max_lookahead=2)
            sage: A[1]
            0
            sage: pool = A._coeff_stream._pool
            sage: len(pool.variables())
            17
            sage: del A, B, eq0, eq1
            sage: _ = gc.collect()
            sage: len(pool.variables())
            0
        """
        try:
            if not hasattr(self, '_pool') or not hasattr(self, '_good_cache'):
                return
            # ``self._good_cache`` is a lower bound; a cached entry may
            # be a linear combination of several variables, so we have
            # to remove each of the variables it contains
            def cached_variables():
                for c in self._cache[self._good_cache:]:
                    if c.parent() is self._PF:
                        yield c.numerator()
                    else:
                        for c0 in c.coefficients():
                            if c0.parent() is self._PF:
                                yield c0.numerator()
            for num in cached_variables():
                for v in num.variables():
                    try:
                        self._pool.del_variable(v)
                    except KeyError:
                        # the same variable may occur in several entries
                        pass
        except Exception:                                         # noqa: BLE001
            # the stream was destroyed before it was fully defined
            pass

    def input_streams(self):
        r"""
        Return the list of streams which are used to compute the
        coefficients of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_function
            sage: h = Stream_function(lambda n: n, False, 1)
            sage: M = Stream_uninitialized(0)
            sage: M.input_streams()
            []
            sage: M._target = h
            sage: [h[i] for i in range(5)]
            [0, 1, 2, 3, 4]
            sage: M.input_streams()
            [<sage.data_structures.stream.Stream_function object at ...>]
        """
        if self._target is not None:
            return [self._target]
        if self._eqs is not None:
            return self._eqs
        return []

    def define(self, target):
        r"""
        Define ``self`` via ``self = target``.

        INPUT:

        - ``target`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_cauchy_mul, Stream_add
            sage: x = Stream_exact([1], order=1)
            sage: C = Stream_uninitialized(1)
            sage: C.define(Stream_add(x, Stream_cauchy_mul(C, C, True), True))
            sage: C[6]
            42
        """
        self._target = target
        self._n = self._approximate_order - 1  # the largest index of a coefficient we know
        # we only need this if target does not have a dense cache
        self._cache = []
        self._iter = self.iterate_coefficients()

    def define_implicitly(self, series, initial_values, equations,
                          base_ring, coefficient_ring, terms_of_degree,
                          max_lookahead=1, equation_factories=None,
                          weight_variables=()):
        r"""
        Define ``self`` via ``equations == 0``.

        INPUT:

        - ``series`` -- a list of series
        - ``equations`` -- a list of equations defining the series
        - ``initial_values`` -- a list specifying ``self[0], self[1], ...``
        - ``base_ring`` -- the base ring
        - ``coefficient_ring`` -- the ring containing the elements of
          the stream (after substitution)
        - ``terms_of_degree`` -- a function returning the list of
          terms of a given degree
        - ``max_lookahead`` -- a positive integer specifying how many
          elements beyond the approximate order of each equation to
          extract linear equations from
        - ``equation_factories`` -- (optional) a list of callables
          returning an equation, used to verify the residual of the
          solution on freshly built equations
        - ``weight_variables`` -- (default: ``()``) the degree one
          weight variables into which the undetermined coefficients
          have been refined by ``terms_of_degree``; the linear equations
          are then split by their weight monomials, so that the system
          is solved over the psi fixed base ring

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_cauchy_mul, Stream_add, Stream_sub
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: x = Stream_exact([1], order=1)
            sage: C = Stream_uninitialized(1)
            sage: D = Stream_add(x, Stream_cauchy_mul(C, C, True), True)
            sage: eq = Stream_sub(C, D, True)
            sage: C.define_implicitly([C], [], [eq], QQ, QQ, terms_of_degree)
            sage: C[6]
            42
        """
        assert self._target is None

        # data for restarting the definition with a larger
        # weight-degree support
        self._define_order = self._approximate_order
        self._define_true_order = self._true_order
        self._weight_bound = 0

        self._coefficient_ring = coefficient_ring
        self._base_ring = base_ring
        B = base_ring
        if B.characteristic() == 0 and not B.has_coerce_map_from(QQ):
            # Conversions to the powersum basis of symmetric functions
            # may require denominators, which may not exist in the base
            # ring (e.g. over the integers).  We therefore solve over
            # the base ring extended by the rational numbers and retract
            # the results to the base ring.
            try:
                from sage.categories.pushout import pushout
                B = pushout(B, QQ)
            except Exception:                                     # noqa: BLE001
                pass
        self._PF = CoefficientRing(B)
        self._P = self._PF.base()
        if self._coefficient_ring == self._base_ring:
            self._U = self._PF
        else:
            self._U = self._coefficient_ring.change_ring(self._PF)

        # the initial values are cached, coerced into the coefficient
        # ring, since cached coefficients are assumed to be ring
        # elements, e.g., by _is_determined
        self._initial_values = [self._coefficient_ring(v)
                                for v in initial_values]
        for i, val in enumerate(self._initial_values):
            if val:
                self._approximate_order += i
                self._true_order = True
                self._cache = self._initial_values[i:]
                break
        else:
            self._approximate_order += len(self._initial_values)
            self._cache = []
        self._pool = VariablePool(self._P)
        self._uncomputed = True
        self._eqs = equations
        self._series = series
        self._terms_of_degree = terms_of_degree
        self._nonlinear_coeffs = []
        self._good_cache = self._compute_good_cache([self])[0]
        # currently name is used only for error messages
        if self._name is None:
            # if used for something global (e.g. an expression tree)
            # need to make this unique
            self._name = "series"
            if len(self._series) > 1:
                self._name += str(self._series.index(self))
        self._max_lookahead = max_lookahead
        # the degree one weight variables into which undetermined
        # coefficients have been refined, if any
        self._weight_variables = tuple(weight_variables)
        # residual verification
        self._eq_factories = equation_factories
        self._residual_eqs = None
        self._verified = -1
        # degrees whose residual still contains undetermined
        # coefficients and must be rechecked
        self._pending = set()
        self._verifying = False
        self._failure = None
        # the kernel direction of the last undetermined linear system,
        # for the error message of ``_compute``
        self._kernel_info = None

    def _restart_with_larger_weight_support(self):
        r"""
        Restart the implicit definition of all series in
        ``self._series`` with a larger weight-degree support.

        Raise a :class:`ValueError` if the support cannot be enlarged,
        either because the maximum support has been reached or because
        the equations were not given as factories, which are needed
        to rebuild them.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized
            sage: L.<z> = LazyLaurentSeriesRing(QQ)
            sage: C = L.undefined(0)
            sage: C._coeff_stream._restart_with_larger_weight_support()
            Traceback (most recent call last):
            ...
            ValueError: stream is not yet defined
        """
        if self._eqs is None:
            raise ValueError("stream is not yet defined")
        if self._weight_bound >= _MAX_WEIGHT_BOUND:
            raise ValueError(
                "no solution within the searched weight-degree support"
                " (up to weight degree 2*(n+1) + %s); the system may"
                " have no solution at all, or the solution may involve"
                " higher weight degrees" % _MAX_WEIGHT_BOUND)
        if self._eq_factories is None:
            raise ValueError(
                "no solution within the searched weight-degree support;"
                " the system may have no solution at all, or the solution"
                " may involve higher weight degrees.  Provide the"
                " equations as factories to allow searching for a solution"
                " with higher weight degrees")
        bound = min(2 * self._weight_bound + 1, _MAX_WEIGHT_BOUND)
        for s in self._series:
            s._restart(bound)

    def _restart(self, weight_bound):
        r"""
        Reset ``self`` to its state right after creation and set the
        bound on the weight degree of the refinement to
        ``weight_bound``.

        The equations are rebuilt from the factories, so that no
        cache computed with the previous, smaller refinement is
        reused.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized
            sage: L.<z> = LazyLaurentSeriesRing(QQ)
            sage: C = L.undefined(0)
            sage: C._coeff_stream._restart(0)
            Traceback (most recent call last):
            ...
            ValueError: stream is not yet defined
        """
        if self._eqs is None:
            raise ValueError("stream is not yet defined")
        self._weight_bound = weight_bound
        self._failure = None
        self._verified = -1
        self._pending = set()
        self._verifying = False
        self._residual_eqs = None
        self._kernel_info = None
        # rebuild the equations from the factories, so that no cache
        # holding variables of the previous refinement is reused
        eqs = []
        for factory in self._eq_factories:
            built = factory()
            if isinstance(built, (list, tuple)):
                eqs.extend(e._coeff_stream for e in built)
            else:
                eqs.append(built._coeff_stream)
        self._eqs = eqs
        # reset the caches of the undetermined coefficients
        self._cache = []
        self._approximate_order = self._define_order
        self._true_order = self._define_true_order
        for i, val in enumerate(self._initial_values):
            if val:
                self._approximate_order += i
                self._true_order = True
                self._cache = self._initial_values[i:]
                break
        else:
            self._approximate_order += len(self._initial_values)
            self._cache = []
        # the good cache restarts at the beginning
        self._good_cache = 0

    def _input_streams(self):
        r"""
        Return the cached streams on which an implicitly defined
        ``self`` depends, computed by a fresh traversal.

        ``self`` is the first stream in this list.  The traversal follows
        :meth:`input_streams` and is identity based, so cycles are safe.
        Streams created since an earlier traversal, notably the powers of
        an inner stream, are included.

        EXAMPLES:

        A cache-less shifted stream does not hide the cached stream on which it depends::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_cauchy_mul, Stream_add, Stream_sub, Stream_map_coefficients, Stream_shift
            sage: C = Stream_uninitialized(0)
            sage: M = Stream_map_coefficients(C, lambda c: c, True)
            sage: S = Stream_shift(M, -1)
            sage: C.define(S)
            sage: C._input_streams() == [C, M]
            True

            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: x = Stream_exact([1], order=1)
            sage: C = Stream_uninitialized(1)
            sage: D = Stream_add(x, Stream_cauchy_mul(C, C, True), True)
            sage: eq = Stream_sub(C, D, True)
            sage: C.define_implicitly([C], [], [eq], QQ, QQ, terms_of_degree)
            sage: len(C._input_streams())
            4
        """
        known = [self]
        visited = [self]
        todo = [self]
        while todo:
            x = todo.pop()
            for y in x.input_streams():
                if any(y is z for z in visited):
                    continue
                visited.append(y)
                todo.append(y)
                if hasattr(y, "_cache"):
                    known.append(y)
        return known

    def _compute_good_cache(self, streams):
        r"""
        Return the number of leading coefficients of each stream in
        ``streams`` that are free of undetermined coefficients.

        This is used in :meth:`_subs_in_caches` to only substitute
        items that may contain undetermined coefficients.  Only the
        number for ``self`` itself, :attr:`_good_cache`, is retained
        between substitutions.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_cauchy_mul, Stream_add, Stream_sub
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: x = Stream_exact([1], order=1)
            sage: C = Stream_uninitialized(1)
            sage: D = Stream_add(x, Stream_cauchy_mul(C, C, True), True)
            sage: eq = Stream_sub(C, D, True)
            sage: C.define_implicitly([C], [], [eq], QQ, QQ, terms_of_degree)
            sage: C._compute_good_cache(C._input_streams())
            [0, 0, 0, 0]
            sage: C[1]
            1
            sage: C._compute_good_cache(C._input_streams())
            [1, 0, 1, 0]
            sage: C._good_cache
            1
        """
        g = []
        for c in streams:
            if c._is_sparse:
                vals = c._cache.values()
            else:
                vals = c._cache
            # The number of determined coefficients is stored on the
            # stream.  Substitutions never introduce variables, so the
            # stored prefix stays determined and the walk resumes at
            # it, instead of restarting at the first coefficient.
            i = min(getattr(c, '_good_cache', 0), len(vals))
            for val in islice(vals, i, None):
                if not self._is_determined(val):
                    break
                i += 1
            c._good_cache = i
            g.append(i)
        return g

    def _is_determined(self, val):
        r"""
        Return whether ``val`` is free of undetermined coefficients.

        A value in an indexed free module may be constructed directly
        from its coefficients, which can then be undetermined without
        being coerced into the parent of the value; membership in the
        coefficient ring is not sufficient for such values, and the
        inspection recurses into their coefficients.

        Values in ``self._P`` and ``self._PF`` are rejected without
        testing membership in the coefficient ring: the failed
        coercion underlying the membership test is expensive, and a
        constant value in these rings is retracted to the base ring
        by the next substitution, see :meth:`_subs_in_caches`.
        """
        if isinstance(val, IndexedFreeModuleElement):
            return not any(self._coefficient_may_be_undetermined(e)
                           for e in val.monomial_coefficients().values())
        if val.parent() is self._P or val.parent() is self._PF:
            return False
        return val in self._coefficient_ring

    def _coefficient_may_be_undetermined(self, e):
        r"""
        Return whether ``e``, a coefficient of a cached value, may
        contain an undetermined coefficient, inspecting elements of
        indexed free modules recursively.

        TESTS::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_sub
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: C = Stream_uninitialized(0)
            sage: eq = Stream_sub(C, Stream_exact([1], order=0), True)
            sage: C.define_implicitly([C], [], [eq], QQ, QQ, terms_of_degree)
            sage: C._coefficient_may_be_undetermined(QQ(1))
            False
            sage: v = C._pool.new_variable('vnd')
            sage: C._coefficient_may_be_undetermined(v)
            True
        """
        if isinstance(e, IndexedFreeModuleElement):
            return any(self._coefficient_may_be_undetermined(c0)
                       for c0 in e.monomial_coefficients().values())
        return e.parent() is self._P or e.parent() is self._PF

    def __getitem__(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the index

        This method handles uninitialized streams no matter whether
        they are defined using :meth:`define` or
        :meth:`define_implicitly`.

        In the first case, we rely on coefficients being computed
        lazily.  More precisely, the value of the requested
        coefficient must only depend on the preceding coefficients.

        In the second case, we use a variable to represent the
        undetermined coefficient.  Let us consider the simplest case
        where each term of the stream corresponds to an element of
        the series, i.e., ``self._coefficient_ring ==
        self._base_ring``, and suppose that we are requesting the
        first coefficient which has not yet been determined.

        The logic of this method is such that, when called while
        ``self._uncomputed == True``, it only returns (without error)
        once the value of the variable representing the coefficient
        has been successfully determined.  In this case the variable
        is replaced by its value in all caches of the
        :meth:`input_streams`.

        When retrieving the next non-vanishing terms of the given
        equations (in :meth:`_compute`), this method
        (:meth:`__getitem__`) will be called again (possibly also for
        other coefficients), however with the flag ``self._uncomputed
        == False``.  This entails that a variable is created for the
        requested coefficients.

        Note that, only when ``self._uncomputed == False``, elements
        from the cache which contain undetermined coefficients (i.e.,
        variables) are returned.  This is achieved by storing the
        number of valid coefficients in the cache in
        :meth:`_good_cache`.

        From these equations we select the linear ones (in
        :meth:`_compute`).  We then solve this system of linear
        equations, and substitute back any uniquely determined
        coefficients in the caches of all input streams (in
        :meth:`_subs_in_caches`).  We repeat, until the requested
        coefficient has been determined.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_cauchy_mul, Stream_add, Stream_cauchy_compose
            sage: x = Stream_exact([1], order=1)
            sage: A = Stream_uninitialized(1)
            sage: A.define(Stream_add(x, Stream_cauchy_mul(x, Stream_cauchy_compose(A, A, True), True), True))
            sage: [A[n] for n in range(10)]
            [0, 1, 1, 2, 6, 23, 104, 531, 2982, 18109]
        """
        if n < self._approximate_order:
            return ZZ.zero()

        # define
        if self._target is not None:
            while not self._true_order and n >= self._approximate_order:
                c = next(self._iter)
                if c:
                    self._true_order = True
                    self._cache.append(c)
                else:
                    self._approximate_order += 1

            if self._true_order:
                # It is important to extend by generator:
                # self._iter might recurse, and thereby extend the
                # cache itself, too.
                i = n - self._approximate_order
                self._cache.extend(next(self._iter)
                                   for _ in range(i - len(self._cache) + 1))
                return self._cache[i]

            return ZZ.zero()

        # define_implicitly
        if self._eqs is None:
            raise ValueError("stream is not yet defined")
        if self._good_cache > n - self._approximate_order:
            return self._cache[n - self._approximate_order]

        if self._failure is not None:
            # the attempt to determine the coefficients of this series
            # has failed; do not try again, but fail consistently
            raise self._failure

        if self._uncomputed:
            for f in self._series:
                f._uncomputed = False
            try:
                while True:
                    try:
                        while self._good_cache < n - self._approximate_order + 1:
                            self._compute()
                        break
                    except _WeightSupportTooSmall:
                        # the weight-degree support of the refinement
                        # may be too small: restart the definition with
                        # a larger support; raises a ValueError if the
                        # support cannot be enlarged
                        self._restart_with_larger_weight_support()
            except Exception as e:
                self._failure = e
                for f in self._series:
                    f._uncomputed = True
                raise
            for f in self._series:
                f._uncomputed = True
            try:
                self._verify_residuals(n)
            except _WeightSupportTooSmall:
                # A concrete violated residual can indicate that the
                # current weight-degree box is too small, not that the
                # unrestricted equations are inconsistent.  Rebuild with
                # a larger support and compute the requested coefficient
                # afresh, using the same protocol as above for
                # infeasibility of the collected linear system.
                self._restart_with_larger_weight_support()
                return self[n]

        if n < self._approximate_order:
            return ZZ.zero()
        if len(self._cache) > n - self._approximate_order:
            return self._cache[n - self._approximate_order]

        # it may happen, that a variable for a coefficient of higher
        # degree is requested, so we have to fill in all the degrees
        for n0 in range(len(self._cache) + self._approximate_order, n+1):
            if self._weight_variables:
                # the bound on the weight degree of the refinement is
                # grown when the linear system turns out to be
                # infeasible
                terms = self._terms_of_degree(n0, self._P, self._weight_bound)
            else:
                terms = self._terms_of_degree(n0, self._P)
            # WARNING: coercing the new variable to self._PF slows
            # down the multiplication enormously
            if self._coefficient_ring == self._base_ring:
                x = (self._pool.new_variable(self._name + "[%s]" % n0)
                     * terms[0])
            else:
                x = sum(self._pool.new_variable(self._name + "[%s]" % m) * m
                        for m in terms)
            x = self._U(x)
            self._cache.append(x)

        return x

    def _verify_residuals(self, n):
        r"""
        Check that the defining equations are satisfied in the
        degrees up to ``n``.

        If equation factories were provided, the equations are rebuilt
        from the series with the currently determined coefficients, so
        that the check is independent of the caches used during
        solving.  Otherwise, the equations given to
        :meth:`define_implicitly` are used.

        Raise a :class:`ValueError` if an equation is not satisfied.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_cauchy_mul, Stream_add, Stream_sub
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: x = Stream_exact([1], order=1)
            sage: C = Stream_uninitialized(1)
            sage: D = Stream_add(x, Stream_cauchy_mul(C, C, True), True)
            sage: eq = Stream_sub(C, D, True)
            sage: C.define_implicitly([C], [], [eq], QQ, QQ, terms_of_degree)
            sage: C[4]  # indirect doctest
            5
            sage: C._verify_residuals(4) is None
            True
        """
        if self._verifying:
            # the verification itself requires coefficients that are
            # not yet determined; they are computed by the nested call
            return
        if not self._base_ring.is_exact():
            # verification is meaningless for inexact coefficient rings
            return
        if self._eq_factories is not None:
            if self._residual_eqs is None:
                residual_eqs = []
                for f in self._eq_factories:
                    built = f()
                    if isinstance(built, (list, tuple)):
                        residual_eqs.extend(built)
                    else:
                        residual_eqs.append(built)
                self._residual_eqs = residual_eqs
            eqs = [eq._coeff_stream for eq in self._residual_eqs]
        else:
            eqs = self._eqs

        def determined(res):
            r"""
            Return whether the residual cannot contain an undetermined
            coefficient; only then is a nonzero residual an error.
            """
            if not hasattr(res, "parent"):
                return True
            Pc = res.parent()
            if Pc == self._PF:
                return False
            return not (hasattr(Pc, "base_ring")
                        and Pc.base_ring() == self._PF)

        self._verifying = True
        try:
            # residuals that could not be checked in an earlier round,
            # because they still contained undetermined coefficients,
            # are rechecked: the coefficients may have been determined
            # in the meantime
            pending = set()
            for d in sorted(set(self._pending)
                            | set(range(self._verified + 1, n + 1))):
                for stream in eqs:
                    res = stream[d]
                    if res:
                        if determined(res):
                            if (self._weight_variables
                                    and self._weight_bound < _MAX_WEIGHT_BOUND
                                    and self._eq_factories is not None):
                                # The unknowns can only have coefficients in
                                # the current weight-degree support.  If an
                                # equation needs a coefficient outside it,
                                # the residual becomes concrete after the
                                # too-small box has determined other
                                # coefficients.  Rebuild with a larger
                                # support instead of declaring the equation
                                # inconsistent.
                                raise _WeightSupportTooSmall()
                            raise ValueError(
                                "the implicit definition is not satisfied:"
                                " the equation has residual %s in degree %s"
                                % (res, d))
                        # still undetermined: check again later
                        pending.add(d)
            self._pending = pending
            self._verified = n
        finally:
            self._verifying = False

    def _subs_in_caches(self, var, val):
        r"""
        Substitute ``val`` for ``var`` in the caches of the input
        streams and update ``self._good_cache``.

        INPUT:

        - ``var`` -- a variable in ``self._P``
        - ``val`` -- the value that should replace the variable

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_cauchy_mul, Stream_add, Stream_sub
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: x = Stream_exact([1], order=1)
            sage: C = Stream_uninitialized(1)
            sage: D = Stream_add(x, Stream_cauchy_mul(C, C, True), True)
            sage: eq = Stream_sub(C, D, True)
            sage: C.define_implicitly([C], [], [eq], QQ, QQ, terms_of_degree)
            sage: C[3]  # indirect doctest
            2
        """
        P = self._P.polynomial_ring()
        try:
            # substituting the variable by its position in the flat
            # polynomial ring avoids scanning all the generators for
            # every substituted coefficient
            position = P.gens().index(P(var._p))
            # the variable in the current flat ring, for cheap degree
            # queries
            var_gen = P.gens()[position]
        except ValueError:
            position = None
            var_gen = P(var._p)

        def subs(c, var, val):
            if c.parent() != self._PF:
                # e.g. a scalar; it cannot contain the variable
                return c
            num = c.numerator()._p
            den = c.denominator()._p
            if num.parent() is not P:
                # a coefficient polynomial from an older flat ring: the
                # ring may have grown at the front, so exponent vectors
                # are shifted and a position would not address the
                # variable
                num = P(num).subs({var_gen: val})
                den = P(den).subs({var_gen: val})
            elif num.degree(var_gen) < 1 and den.degree(var_gen) < 1:
                # the fraction does not contain the variable
                return c
            else:
                num = num.subs({position: val})
                den = den.subs({position: val})
            # Construct the fraction directly, but reduce it.  Passing
            # ``reduce=False`` would preserve unreduced fractions in the
            # coefficient caches; downstream operations on them are not
            # robust and can even corrupt the heap (observed as
            # ``malloc``/``solve_right`` failures in the lazy series
            # doctests).  ``coerce=False`` only avoids re-coercion of the
            # numerator and denominator.
            return FractionFieldElement(self._PF,
                                         InfinitePolynomial(self._P, num),
                                         InfinitePolynomial(self._P, den),
                                         coerce=False)

        def retract(c):
            num = c.numerator()
            den = c.denominator()
            if num.is_constant() and den.is_constant():
                return num.constant_coefficient() / den.constant_coefficient()
            return c

        def substitute(e):
            r"""
            Substitute in a coefficient in ``P`` or ``PF``, retract
            constants, and recurse into elements of other free modules
            whose coefficients may be undetermined although their
            parent does not reflect the coefficient ring.
            """
            if e.parent() is self._P:
                e = self._PF(e)
            if e.parent() is self._PF:
                return retract(subs(e, var, val))
            if (isinstance(e, IndexedFreeModuleElement)
                    and may_contain_variable(e)):
                # e.g. a powersum realization or a polynomial species
                # whose coefficients may live in the coefficient ring
                mc = {mon: e0 for mon, c0 in e.monomial_coefficients().items()
                      if (e0 := substitute(c0))}
                return e.parent().element_class(e.parent(), mc)
            return e

        def may_contain_variable(e):
            r"""
            Return whether the element ``e`` may contain an
            undetermined coefficient of the present system: this is
            the case exactly if ``e`` is an element of the pool ring
            or of a free module some of whose coefficients may
            contain one.
            """
            if e.parent() is self._P or e.parent() is self._PF:
                return True
            if isinstance(e, IndexedFreeModuleElement):
                return any(may_contain_variable(c0)
                           for c0 in e.monomial_coefficients().values())
            return False

        def fix_cache(good_cache, j, s, ao):
            if s._cache[ao]:
                if self._is_determined(s._cache[ao]):
                    s._true_order = True
                return False
            del s._cache[ao]
            # the count is only decremented if the deleted entry was
            # part of the determined prefix; the entry may also lie in
            # the tail, having become zero by the substitution
            if good_cache[j]:
                good_cache[j] -= 1
            return True

        # Collect all cached streams on which ``self`` depends,
        # following ``input_streams``; streams created since an earlier
        # substitution, e.g. the powers of an inner series, are
        # included.  For each of them, determine how many leading
        # cached coefficients are already free of undetermined
        # coefficients: only the remaining ones can contain ``var``.
        streams = self._input_streams()
        good_cache = self._compute_good_cache(streams)
        try:
            self._good_cache = good_cache[0]

            for j, s in enumerate(streams):
                m = len(s._cache) - good_cache[j]
                if s._is_sparse:
                    # only the last m elements added can contain
                    # variables; we traverse them beginning with the
                    # last one added
                    indices = islice(reversed(s._cache), m)
                else:
                    indices = range(-1, -m-1, -1)
                # substitute variable and determine last good element
                good = m
                for i0, i in enumerate(indices):
                    c = s._cache[i]
                    if c.parent() == self._PF:
                        c = retract(subs(c, var, val))
                        if c.parent() is not self._base_ring:
                            good = m - i0 - 1
                    elif c.parent() == self._U:
                        c = c.map_coefficients(lambda e: subs(e, var, val))
                        try:
                            c = c.map_coefficients(lambda e: retract(e), self._base_ring)
                        except TypeError:
                            good = m - i0 - 1
                    elif isinstance(c, IndexedFreeModuleElement):
                        # Values in other free modules, notably powersum
                        # realizations and polynomial species, may be
                        # constructed directly from their coefficients,
                        # which may be undetermined without being
                        # coerced into their parent.
                        mc = {mon: e for mon, c0 in c.monomial_coefficients().items()
                              if (e := substitute(c0))}
                        c = c.parent().element_class(c.parent(), mc)
                        if any(may_contain_variable(e) for e in mc.values()):
                            good = m - i0 - 1
                    s._cache[i] = c
                good_cache[j] += good
                # fix approximate_order and true_order
                ao = s._approximate_order
                if s._is_sparse:
                    while ao in s._cache and fix_cache(good_cache, j, s, ao):
                        ao += 1
                else:
                    while s._cache and fix_cache(good_cache, j, s, 0):
                        ao += 1
                s._approximate_order = ao
                s._good_cache = good_cache[j]
        finally:
            self._good_cache = good_cache[0]

        # Check that no undetermined cached element still contains the
        # variable; otherwise an invisible stale cache entry would
        # later cause a hard to debug error.  Only the entries beyond
        # the determined prefix can contain it.
        def contains_variable(c):
            if isinstance(c, IndexedFreeModuleElement):
                return any(contains_variable(e)
                           for e in c.monomial_coefficients().values())
            if c.parent() is self._PF:
                num = c.numerator()._p
                den = c.denominator()._p
                if position is not None and num.parent() == P:
                    return (any(position < len(monom) and monom[position]
                                for monom in num.monomial_coefficients())
                            or any(position < len(monom) and monom[position]
                                   for monom in den.monomial_coefficients()))
                return (var in c.numerator().variables()
                        or var in c.denominator().variables())
            if c.parent() is self._P:
                return var in c.variables()
            return False

        for j, s in enumerate(streams):
            m = len(s._cache) - good_cache[j]
            if s._is_sparse:
                indices = islice(reversed(s._cache), m)
            else:
                indices = range(-1, -m-1, -1)
            for i in indices:
                if contains_variable(s._cache[i]):
                    raise RuntimeError(
                        "internal error: the variable %s is still contained"
                        " in entry %s of the cache of input stream %s"
                        % (var, i, j))

        self._pool.del_variable(var)

    def _collect_equations(self, offset):
        """
        Return the equations obtained by setting the elements
        ``eq._approximate_order + offset`` equal to zero, for each
        ``eq`` in ``self._eqs``.

        The search is unbounded: if no equation determines a variable
        at any degree, this loops forever, computing ever higher
        coefficients.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_cauchy_mul, Stream_sub
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: C = Stream_uninitialized(0)
            sage: eq = Stream_sub(C, Stream_cauchy_mul(C, C, True), True)
            sage: C.define_implicitly([C], [], [eq], QQ, QQ, terms_of_degree)
            sage: C._uncomputed = False
            sage: C._collect_equations(0)
            ([], [[(0, -FESDUMMY_...^2 + FESDUMMY_...)]])
        """
        lin_coeffs = []
        all_coeffs = []  # only for the error message
        nonlinear_coeffs = list(self._nonlinear_coeffs)
        for i, eq in enumerate(self._eqs):
            while True:
                deg = eq._approximate_order + offset
                elt = eq[deg]
                if elt:
                    break
                # it may or may not be the case that the
                # _approximate_order is advanced by __getitem__
                # still, the following might be unnecessary
                for d in range(eq._approximate_order, deg+1):
                    if not eq[d]:
                        eq._approximate_order += 1

            if self._base_ring == self._coefficient_ring:
                elt_coeffs = [(deg, elt)]
            else:
                # TODO: it is a coincidence that `coefficients`
                # currently exists in all examples;
                # the monomials are only needed for the error messages
                elt_coeffs = [(self._coefficient_ring.monomial(idx), coeff)
                              for idx, coeff in elt.monomial_coefficients().items()]

            all_coeffs.append(elt_coeffs)
            for idx, coeff in elt_coeffs:
                coeff_num = self._PF(coeff).numerator()
                V = coeff_num.variables()
                if not V:
                    if len(self._eqs) == 1:
                        if self._base_ring == self._coefficient_ring:
                            raise ValueError(f"no solution as the coefficient in degree {idx} of the equation is {elt} != 0")
                        raise ValueError(f"no solution as the coefficient of {idx} of the equation is {elt} != 0")
                    raise ValueError(f"no solution as the coefficient of {idx} in equation {i} is {elt} != 0")
                if coeff_num.degree() <= 1:
                    lin_coeffs.append(coeff_num)
                elif (coeff_num.is_monomial()
                      and self._base_ring.is_integral_domain()
                      and sum(1 for d in coeff_num.degrees() if d)):
                    # In a domain, a*x^d = 0 with a != 0 implies x = 0.
                    # This is deliberately not inferred over rings
                    # with zero divisors (e.g. Zmod(4)): besides a, x
                    # can itself be a nilpotent zerodivisor.  The test
                    # above also covers the pre-existing behaviour for
                    # monomials in several variables, which is retained
                    # for compatibility with existing doctests.
                    c1 = coeff_num.coefficients()[0]
                    v = self._P(coeff_num.variables()[0])
                    lin_coeffs.append(c1 * v)
                elif self._weight_variables:
                    # split the coefficient by the weight monomials
                    # and retry: the parts are equivalent equations,
                    # and a part may be linear or a single variable
                    # monomial although the coefficient is not (the
                    # square of a refined coefficient has the single
                    # variable monomial x^2 as its constant weight
                    # part, which determines x to be zero).  In
                    # contrast to the single variable monomial above,
                    # a monomial in *several* variables does not
                    # determine any of them: picking one would
                    # exclude the solutions in which the others vanish
                    for part in self._split_equations_by_weight([coeff_num]):
                        if part.degree() <= 1:
                            lin_coeffs.append(part)
                        elif (part.is_monomial()
                              and self._base_ring.is_integral_domain()
                              and sum(1 for d in part.degrees() if d) == 1):
                            c1 = part.coefficients()[0]
                            v = self._P(part.variables()[0])
                            lin_coeffs.append(c1 * v)
                        else:
                            nonlinear_coeffs.append(part)
                else:
                    nonlinear_coeffs.append(coeff_num)
        self._nonlinear_coeffs = nonlinear_coeffs
        return lin_coeffs, all_coeffs

    def _linear_consequences_by_monomial_multiples(self, nonlinear_rows,
                                                   budget=16):
        r"""
        Return affine-linear consequences obtained from a budgeted
        one-step Macaulay calculation.

        The columns of a row are its monomials.  Multiplying a row by
        a monomial is always a consequence of that row, but need not
        remain linear.  We add a few pairs of monomial multiples
        whose leading monomials cancel, and perform ordinary Gaussian
        elimination on all the resulting rows.  Rows whose nonlinear
        columns vanish are returned.  No Groebner basis is computed.

        INPUT:

        - ``nonlinear_rows`` -- a list of pool-ring elements, regarded
          as equations set to zero
        - ``budget`` -- maximum number of added multiples

        All returned rows are necessary consequences.  No existence
        claim is made.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_sub
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: C = Stream_uninitialized(0)
            sage: eq = Stream_sub(C, Stream_exact([1], order=0), True)
            sage: C.define_implicitly([C], [], [eq], GF(2), GF(2), terms_of_degree)
            sage: x = C._pool.new_variable('x')
            sage: y = C._pool.new_variable('y')
            sage: C._linear_consequences_by_monomial_multiples([x*x-x, x*y-1])
            [FESDUMMY_... + 1]
        """
        if not nonlinear_rows:
            return []
        from sage.rings.polynomial.multi_polynomial_sequence import PolynomialSequence
        from sage.rings.polynomial.infinite_polynomial_element import InfinitePolynomial

        # normalize into the current flat polynomial ring; its
        # monomials are exponent tuples, so we can form the least
        # common multiple of two monomials directly
        P = self._P.polynomial_ring()
        rows = [(P(r._p), r) for r in nonlinear_rows]
        multiples = []

        def lead(row):
            # choose a monomial of maximal degree, so that a small
            # common multiple has the best chance to cancel the
            # nonlinear part.  monomial_coefficients() also accepts
            # the flat exponent tuple for lookup, whereas monomials()
            # returns polynomial monomials on some implementations.
            monomials = list(row.monomial_coefficients())
            return max(monomials, key=lambda m: (sum(m), tuple(m)))

        for i, (f, _) in enumerate(rows):
            if not f:
                continue
            try:
                mf = lead(f)
            except ValueError:
                continue
            for g, _ in rows[i + 1:]:
                if len(multiples) >= budget:
                    break
                if not g:
                    continue
                try:
                    mg = lead(g)
                except ValueError:
                    continue
                lcm = [max(a, b) for a, b in zip(mf, mg)]
                # keep only local moves: a large lowest common
                # multiple usually produces rows with too many new
                # monomial columns to be useful in this budgeted pass
                if (sum(lcm) > max(sum(mf), sum(mg)) + 1
                        or len(mf) != len(mg)):
                    continue
                ef = list(lcm)
                eg = list(lcm)
                for j, (a, b) in enumerate(zip(mf, mg)):
                    ef[j] -= a
                    eg[j] -= b
                cf = f.monomial_coefficients()[mf]
                cg = g.monomial_coefficients()[mg]
                if ef == [0] * len(ef) and eg == [0] * len(eg):
                    # the two leading monomials coincide; ordinary
                    # row reduction already deals with this pair
                    h = cg * f - cf * g
                else:
                    h = (cg * f * P({tuple(ef): 1})
                         - cf * g * P({tuple(eg): 1}))
                if h:
                    multiples.append(h)
            if len(multiples) >= budget:
                break
        if not multiples:
            return []

        extra = [InfinitePolynomial(self._P, h) for h in multiples]
        # only rows coming from the nonlinear equations and their
        # multiples are needed here; the ordinary linear rows have
        # already been dealt with by the linear solver on every other
        # path through _compute
        eqs = [r for _, r in rows] + extra
        try:
            m1, v1 = PolynomialSequence(eqs).coefficients_monomials()
            base = m1.base_ring()
            if not base.is_field():
                m1 = m1.change_ring(base.fraction_field())
            reduced = m1.echelon_form()
        except (TypeError, ValueError, ArithmeticError):
            # a scalar ring for which cheap echelon reduction is not
            # available; not having this strengthening is sound
            return []
        result = []
        for i, row in enumerate(reduced.rows()):
            if not row:
                continue
            if any(r.degree() > 1 for j, r in enumerate(v1) if row[j]):
                continue
            new = self._P.sum(row[j] * v1[j]
                               for j in range(len(v1)) if row[j])
            if new:
                result.append(new)
        return result

    def _split_equations_by_weight(self, equations):
        r"""
        Return the equations obtained by splitting each element of
        ``equations``, a list of elements of the pool ring, by the
        weight monomials occurring in the coefficients.

        The base ring contains degree one (weight) variables: split
        the equations by the weight monomials, so that the system is
        solved over the psi fixed base ring.  Without the split, the
        system over the base ring may have nonunique solutions
        although the solution is unique as a system over the base ring
        (e.g. x0 + q^2*x1 = q^2).

        The parts are indexed by joint monomials in all weight
        variables, independently of the presentation of the base ring
        as a polynomial tower: over ``QQ[q]['t']``, the coefficient
        ``q^2 t`` of a pool monomial contributes to the part ``q^2 t``
        just as it would over ``QQ['q,t']``.

        Setting all the parts of an equation to zero is equivalent to
        setting the equation to zero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized
            sage: L.<z> = LazyLaurentSeriesRing(QQ)
            sage: C = L.undefined(0)
            sage: C._coeff_stream._split_equations_by_weight([])
            []

        Fractions are cleared before splitting, so that the weight of a
        part is not confused with the weight of the numerator of its
        denominator::

            sage: from sage.data_structures.stream import Stream_exact, Stream_sub
            sage: R = PolynomialRing(QQ, 'q'); q = R.gen(); K = R.fraction_field()
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: C = Stream_uninitialized(0)
            sage: eq = Stream_sub(C, Stream_exact([1], order=0), True)
            sage: C.define_implicitly([C], [], [eq], K, K, terms_of_degree,
            ....:     weight_variables=(q,))
            sage: x = C._pool.new_variable('x')
            sage: C._split_equations_by_weight([(q+1)/q*x - 1/q])
            [FESDUMMY_..., FESDUMMY_... - 1]
        """
        def weight_decomposition(c):
            r"""
            Yield the pairs (weight monomial, scalar coefficient) of
            the base ring element ``c``, recursing through the
            coefficients of the monomials.
            """
            if not hasattr(c, "monomials"):
                # a scalar that cannot be split further
                yield (None, c)
                return
            for mon in c.monomials():
                v = c.monomial_coefficient(mon)
                for mon2, v2 in weight_decomposition(v):
                    yield (mon if mon2 is None else mon * mon2, v2)

        split = []
        for L in equations:
            if not hasattr(L, "monomials"):
                # a fraction; take the numerator
                L = L.numerator()
            # Clear a common denominator of the coefficients before
            # splitting.  Splitting numerators while retaining a
            # weight-dependent denominator would associate a part with
            # the numerator weight, not with the weight of its value.
            # For example, this must not turn (q+1)/q*x + 1/q*y into
            # independent equations x+y and x.
            common_denominator = None
            for monomial in L.monomials():
                coefficient = L.monomial_coefficient(monomial)
                if hasattr(coefficient, "denominator"):
                    denominator = coefficient.denominator()
                    if common_denominator is None:
                        common_denominator = denominator
                    else:
                        common_denominator *= denominator
            if common_denominator is not None:
                L = L * common_denominator
            parts = defaultdict(lambda: self._P.zero())
            for monomial in L.monomials():
                coefficient = L.monomial_coefficient(monomial)
                # split the coefficient, an element of the base ring,
                # by its monomials in the weight variables; coefficients
                # that cannot be split (constants, or elements of a lazy
                # series ring) form the constant weight part
                numerator = (coefficient.numerator()
                             if hasattr(coefficient, "numerator")
                             else coefficient)
                for weight, value in weight_decomposition(numerator):
                    if weight is None:
                        parts[None] += coefficient * monomial
                    else:
                        parts[weight] += value * monomial
            split.extend(e for e in parts.values() if e)
        return split

    def _solve_linear_equations_and_subs(self, lin_coeffs):
        """
        Return whether any of the variables is determined uniquely when
        setting ``lin_coeffs`` equal to zero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_cauchy_mul, Stream_add, Stream_sub
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: x = Stream_exact([1], order=1)
            sage: C = Stream_uninitialized(1)
            sage: D = Stream_add(x, Stream_cauchy_mul(C, C, True), True)
            sage: eq = Stream_sub(C, D, True)
            sage: C.define_implicitly([C], [], [eq], QQ, QQ, terms_of_degree)
            sage: C._uncomputed = False
            sage: lin_coeffs, all_coeffs = C._collect_equations(0)
            sage: C._cache
            [FESDUMMY_...]
            sage: lin_coeffs
            [FESDUMMY_... - 1]
            sage: C._solve_linear_equations_and_subs(lin_coeffs)
            True
            sage: C._cache
            [1]

            If nothing is determined although the system is feasible, its
            kernel is nontrivial; the kernel direction is remembered for
            the error message::

            sage: D = Stream_uninitialized(0)
            sage: E = Stream_uninitialized(0)
            sage: eq = Stream_sub(D, E, True)
            sage: D.define_implicitly([D, E], [], [eq], QQ, QQ, terms_of_degree)
            sage: E.define_implicitly([D, E], [], [eq], QQ, QQ, terms_of_degree)
            sage: D[0]
            Traceback (most recent call last):
            ...
            ValueError: could not determine any coefficients, since the linear system has a nontrivial kernel; kernel direction: series0[0] += -1, series1[0] += -1:
                coefficient [0]: -series1[0] + series0[0] == 0
        """
        from sage.rings.polynomial.multi_polynomial_sequence import PolynomialSequence
        if self._weight_variables:
            lin_coeffs = self._split_equations_by_weight(lin_coeffs)
        eqs = PolynomialSequence(lin_coeffs)
        m1, v1 = eqs.coefficients_monomials()
        if self._weight_variables:
            # after the split, the entries are scalars of the psi fixed
            # base ring: descend the tower of weight variables and solve
            # over it.  Solving over the base ring itself is not only
            # slower, but may be unsupported (e.g. a polynomial tower
            # whose implementation requires principal ideals)
            R = self._base_ring
            while True:
                gens = R.gens() if hasattr(R, "gens") else ()
                if not gens or any(g not in self._weight_variables
                                   for g in gens):
                    break
                B = R.base_ring()
                if B is R:
                    break
                R = B
            try:
                m1 = m1.change_ring(R)
            except (TypeError, ValueError):
                # e.g. a coefficient of a lazy series ring: solve over
                # the base ring, as before
                pass
        # there should be at most one entry in v1 of degree 0
        for j, c in enumerate(v1):
            if c.degree() == 0:
                b = -m1.column(j)
                m = m1.matrix_from_columns(i for i in range(len(v1)) if i != j)
                v = [c for i, c in enumerate(v1) if i != j]
                break
        else:
            from sage.modules.free_module_element import zero_vector
            b = zero_vector(m1.nrows())
            m = m1
            v = list(v1)
        try:
            x = m.solve_right(b)
        except ValueError:
            if self._weight_variables:
                # the system is infeasible in the searched
                # weight-degree support; the support may be too
                # small -- restart the definition with a larger one
                # if possible
                raise _WeightSupportTooSmall()
            raise
        k = m.right_kernel_matrix(basis="computed").transpose()
        good = False
        for sol, row, var in zip(x, k, v):
            if row.is_zero():
                val = self._base_ring(sol)
                self._subs_in_caches(var, val)
                good = True
        # If nothing is determined although the system is feasible, its
        # kernel is nontrivial: the collected equations do not have a
        # unique solution.  Remember the kernel direction for the error
        # message of ``_compute``.
        self._kernel_info = ((v, k) if not good and k.nrows() and k.ncols()
                             else None)
        return good

    def _compute(self):
        r"""
        Determine the next equations by comparing coefficients, and solve
        those which are linear.

        For each of the equations in the given list of equations
        ``self._eqs``, we determine the first coefficient which is
        non-zero.  Among these, we only keep the coefficients which
        are linear, i.e., whose total degree is one, and those which
        are a single variable raised to a positive power, implying
        that the variable itself must be zero.  We then solve the
        resulting linear system.  If the system does not determine
        any variable, we raise an error.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_exact, Stream_cauchy_mul, Stream_add, Stream_sub
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: x = Stream_exact([1], order=1)
            sage: C = Stream_uninitialized(1)
            sage: D = Stream_add(x, Stream_cauchy_mul(C, C, True), True)
            sage: eq = Stream_sub(C, D, True)
            sage: C.define_implicitly([C], [], [eq], QQ, QQ, terms_of_degree)
            sage: C[3]  # indirect doctest
            2
        """
        # determine the next linear equations
        lin_coeffs = []
        all_coeffs = []  # only for the error message
        self._nonlinear_coeffs = []
        for offset in range(self._max_lookahead):
            new_lin_coeffs, new_all_coeffs = self._collect_equations(offset)
            lin_coeffs.extend(new_lin_coeffs)
            all_coeffs.extend(new_all_coeffs)
            if self._nonlinear_coeffs:
                # also recover affine-linear consequences of nonlinear
                # rows after multiplying by a few cheap monomials; these
                # can determine coefficients which are invisible to the
                # span of the collected linear rows alone
                lin_coeffs.extend(self._linear_consequences_by_monomial_multiples(
                    self._nonlinear_coeffs))
            if lin_coeffs and self._solve_linear_equations_and_subs(lin_coeffs):
                return

        lead = "could not determine any coefficients"
        if self._kernel_info is not None:
            # the collected linear system is feasible with a nontrivial
            # kernel: report the kernel direction, so that an
            # underdetermined system is recognized as such.  The solution
            # itself need not be non-unique: equations beyond the
            # collected ones (deeper lookahead, nonlinear parts) may
            # still remove the direction.
            v, k = self._kernel_info
            p = {repr(var): name
                 for var, name in self._pool.variables().items()}
            entries = sorted(
                ((p.get(repr(var)) or repr(var), entry)
                 for var, entry in zip(v, k.column(0))),
                key=lambda e: e[0])
            direction = ", ".join("%s += %s" % e for e in entries if e[1])
            lead += (", since the linear system has a nontrivial kernel;"
                     " kernel direction: %s" % direction)

        if len(self._eqs) == 1:
            eq_str = "\n    ".join(self._eq_str(idx, eq)
                                   for idx, eq in all_coeffs[0])
            if lin_coeffs:
                raise ValueError(lead + ":\n    " + eq_str)
            raise ValueError("there are no linear equations:\n    "
                             + eq_str)

        eqs_str = "\n".join(f"equation {i}:\n    "
                            + "\n    ".join(self._eq_str(idx, eq)
                                            for idx, eq in eqs)
                            for i, eqs in enumerate(all_coeffs))
        if lin_coeffs:
            raise ValueError(lead + ":\n" + eqs_str)
        raise ValueError("there are no linear equations:\n"
                         + eqs_str)

    def _eq_str(self, idx, eq):
        """
        Return a string describing the equation ``eq`` obtained by setting
        the coefficient ``idx`` to zero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_cauchy_mul, Stream_sub
            sage: terms_of_degree = lambda n, R: [R.one()]
            sage: C = Stream_uninitialized(0)
            sage: eq = Stream_sub(C, Stream_cauchy_mul(C, C, True), True)
            sage: C.define_implicitly([C], [], [eq], QQ, QQ, terms_of_degree)
            sage: C[3]  # indirect doctest
            Traceback (most recent call last):
            ...
            ValueError: there are no linear equations:
                coefficient [0]: -series[0]^2 + series[0] == 0
        """
        s = repr(eq)
        p = self._pool.variables()
        # we have to replace variables with longer names first
        for v in sorted(p, key=lambda v: -len(str(v))):
            s = s.replace(repr(v), p[v])
        return "coefficient " + repr([idx]) + ": " + s + " == 0"

    def iterate_coefficients(self):
        """
        A generator for the coefficients of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized
            sage: from sage.data_structures.stream import Stream_exact
            sage: z = Stream_exact([1], order=1)
            sage: C = Stream_uninitialized(0)
            sage: C._target
            sage: C._target = z
            sage: n = C.iterate_coefficients()
            sage: [next(n) for _ in range(10)]
            [0, 1, 0, 0, 0, 0, 0, 0, 0, 0]
        """
        n = self._approximate_order
        while True:
            yield self._target[n]
            n += 1

    def is_uninitialized(self):
        """
        Return ``True`` if ``self`` is an uninitialized stream.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized
            sage: C = Stream_uninitialized(0)
            sage: C.is_uninitialized()
            True

        A more subtle uninitialized series::

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: T = L.undefined(1)
            sage: D = L.undefined(0)
            sage: T.define(z * exp(T) * D)
            sage: T._coeff_stream.is_uninitialized()
            True
        """
        if self._target is None and self._eqs is None:
            return True
        if self._initializing:
            return False
        # We implement semaphore-like behavior for coupled (undefined) series
        self._initializing = True
        if self._target is None:
            result = False
        else:
            result = self._target.is_uninitialized()
        self._initializing = False
        return result


def _uninitialized_references(equations):
    r"""
    Return the uninitialized streams which the given equation streams
    reference.

    The defining equations of an implicitly defined stream are not
    followed: they belong to another system.  In contrast, a stream
    defined by :meth:`Stream_uninitialized.define` is followed, since
    the inputs of its target are references of ``equations`` as well.

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_uninitialized,
        ....:     Stream_exact, Stream_sub, Stream_cauchy_compose, _uninitialized_references)
        sage: x = Stream_exact([1], order=1)
        sage: A = Stream_uninitialized(0)
        sage: B = Stream_uninitialized(0)
        sage: eq = Stream_sub(A, Stream_cauchy_compose(B, x, True), True)
        sage: len(_uninitialized_references([eq]))
        2

    An implicitly defined stream is a reference, but its defining
    equations are not followed::

        sage: terms_of_degree = lambda n, R: [R.one()]
        sage: C = Stream_uninitialized(0)
        sage: eqC = Stream_sub(C, x, True)
        sage: C.define_implicitly([C], [], [eqC], QQ, QQ, terms_of_degree)
        sage: eqA = Stream_sub(A, C, True)
        sage: _uninitialized_references([eqA])
        [<sage.data_structures.stream.Stream_uninitialized object at ...>,
         <sage.data_structures.stream.Stream_uninitialized object at ...>]
    """
    visited = []
    result = []
    todo = list(equations)
    while todo:
        x = todo.pop()
        for y in x.input_streams():
            if any(y is z for z in visited):
                continue
            visited.append(y)
            if isinstance(y, Stream_uninitialized) and y._target is None:
                # the defining equations of an implicitly defined
                # stream belong to another system
                result.append(y)
            else:
                todo.append(y)
    return result


def _mutually_dependent_systems(series, equations):
    r"""
    Return the series lists of the implicitly defined systems that
    are mutually dependent with the system given by ``series`` and
    ``equations``, all of whose streams must have been defined
    implicitly already.

    A system is mutually dependent with the given one if the
    equations of each reference an undefined series of the other,
    possibly through the equations of further systems.

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_uninitialized,
        ....:     Stream_exact, Stream_sub, _mutually_dependent_systems)
        sage: terms_of_degree = lambda n, R: [R.one()]
        sage: x = Stream_exact([1], order=1)
        sage: A = Stream_uninitialized(0); B = Stream_uninitialized(0)
        sage: eqA = Stream_sub(A, x, True)
        sage: A.define_implicitly([A], [], [eqA], QQ, QQ, terms_of_degree)
        sage: eqB = Stream_sub(B, A, True)
        sage: B.define_implicitly([B], [], [eqB], QQ, QQ, terms_of_degree)

        The system of ``B`` references ``A``, but the system of
        ``A`` does not reference ``B``::

        sage: _mutually_dependent_systems(B._series, B._eqs)
        []

        Once the system of ``A`` references ``B``, the systems are
        mutually dependent::

        sage: eqA2 = Stream_sub(A, B, True)
        sage: A.define_implicitly([A], [], [eqA2], QQ, QQ, terms_of_degree)
        sage: _mutually_dependent_systems(B._series, B._eqs)
        [[<sage.data_structures.stream.Stream_uninitialized object at ...>]]

        A system which is only referenced, without referencing back,
        is not mutually dependent::

        sage: C = Stream_uninitialized(0)
        sage: eqC = Stream_sub(C, B, True)
        sage: C.define_implicitly([C], [], [eqC], QQ, QQ, terms_of_degree)
        sage: _mutually_dependent_systems(C._series, C._eqs)
        []
    """
    # the systems which the equations of the new system reference,
    # directly or through the equations of further systems
    reachable = []
    todo = [equations]
    visited = []
    while todo:
        eqs = todo.pop()
        if any(eqs is e for e in visited):
            continue
        visited.append(eqs)
        for u in _uninitialized_references(eqs):
            if u._eqs is None or u._series is series:
                # an undefined stream, or a series of the new system
                continue
            if not any(u._series is sysl for sysl in reachable):
                reachable.append(u._series)
                todo.append(u._eqs)

    # a referenced system is mutually dependent with the new one if
    # its equations reference a series of the new one, possibly
    # through the equations of further systems
    def references_series(eqs):
        todo = [eqs]
        visited = []
        while todo:
            eqs0 = todo.pop()
            if any(eqs0 is e for e in visited):
                continue
            visited.append(eqs0)
            for u in _uninitialized_references(eqs0):
                if any(u is t for t in series):
                    return True
                if u._eqs is not None:
                    todo.append(u._eqs)
        return False

    return [sysl for sysl in reachable
            if references_series(sysl[0]._eqs)]


def _merge_implicit_systems(first, systems):
    r"""
    Merge the implicitly defined ``systems``, given by their series
    lists, into the implicit system of the stream ``first``.

    The equations of each of the systems reference undefined series of
    the others; they are therefore solved as a single system.  All
    streams of the merged system share the equations, the list of
    their series and the largest of their lookaheads.  The failure and
    the verification state of the merged systems is discarded, since
    it was computed without the equations of the others.

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_uninitialized,
        ....:     Stream_exact, Stream_sub, Stream_add, Stream_cauchy_mul,
        ....:     _merge_implicit_systems)
        sage: terms_of_degree = lambda n, R: [R.one()]
        sage: x = Stream_exact([1], order=1)
        sage: one = Stream_exact([1], order=0)
        sage: A = Stream_uninitialized(0); B = Stream_uninitialized(0)
        sage: eqA = Stream_sub(A, Stream_add(one,
        ....:     Stream_cauchy_mul(x, B, True), True), True)
        sage: eqB = Stream_sub(B, A, True)
        sage: A.define_implicitly([A], [], [eqA], QQ, QQ, terms_of_degree)
        sage: B.define_implicitly([B], [], [eqB], QQ, QQ, terms_of_degree)
        sage: _merge_implicit_systems(B, [[A]])
        sage: A._series is B._series and B._eqs[0] is eqB and B._eqs[1] is eqA
        True
        sage: B[0], A[0]
        (1, 1)

    TESTS:

    Mutually dependent systems defined over incompatible rings are
    rejected::

        sage: C = Stream_uninitialized(0)
        sage: eqC = Stream_sub(C, x, True)
        sage: C.define_implicitly([C], [], [eqC], QQ, QQ, terms_of_degree)
        sage: D = Stream_uninitialized(0)
        sage: eqD = Stream_sub(D, C, True)
        sage: D.define_implicitly([D], [], [eqD], RR, RR, terms_of_degree)
        sage: _merge_implicit_systems(D, [[C]])
        Traceback (most recent call last):
        ...
        ValueError: cannot solve the mutually dependent systems together: they are defined over incompatible rings (Real Field with 53 bits of precision and Rational Field)
    """
    series = list(first._series)
    equations = list(first._eqs)
    if first._eq_factories is None:
        # the merged system can only be rebuilt from factories if each
        # of its parts can
        factories = None
    else:
        factories = list(first._eq_factories)
    max_lookahead = first._max_lookahead
    weight_bound = first._weight_bound

    for sysl in systems:
        t0 = sysl[0]
        for t in sysl:
            if (t._PF is not first._PF
                    or t._base_ring != first._base_ring
                    or t._coefficient_ring != first._coefficient_ring
                    or t._weight_variables != first._weight_variables):
                raise ValueError(
                    "cannot solve the mutually dependent systems"
                    " together: they are defined over incompatible rings"
                    " (%s and %s)" % (first._base_ring, t._base_ring))
            if not any(t is s for s in series):
                series.append(t)
        for eq in t0._eqs:
            if not any(eq is e for e in equations):
                equations.append(eq)
        if t0._eq_factories is not None and factories is not None:
            for factory in t0._eq_factories:
                if not any(factory is f for f in factories):
                    factories.append(factory)
        else:
            factories = None
        if t0._max_lookahead > max_lookahead:
            max_lookahead = t0._max_lookahead
        if t0._weight_bound > weight_bound:
            weight_bound = t0._weight_bound

    for i, t in enumerate(series):
        t._series = series
        t._eqs = equations
        t._eq_factories = factories
        t._max_lookahead = max_lookahead
        # the failure and the verification state of the merged systems
        # was computed without the equations of the others
        t._failure = None
        t._verified = -1
        t._pending = set()
        t._residual_eqs = None
        t._kernel_info = None
        # name automatically named series by their position in the
        # merged system, so that their variables are unambiguous
        if t._name.startswith("series"):
            t._name = "series" + (str(i) if len(series) > 1 else "")

    if any(t._weight_bound != weight_bound for t in series):
        # The systems were solved with different weight-degree
        # refinements; restart the merged system with the largest of
        # them, so that all of its series are refined uniformly.
        if factories is None:
            raise ValueError(
                "cannot solve the mutually dependent systems together:"
                " they were solved with different weight-degree"
                " refinements and cannot be rebuilt")
        for t in series:
            t._restart(weight_bound)


class Stream_unary(Stream_inexact):
    r"""
    Base class for unary operators on coefficient streams.

    INPUT:

    - ``series`` -- :class:`Stream` the operator acts on
    - ``is_sparse`` -- boolean
    - ``true_order`` -- boolean (default: ``False``); if the approximate order
      is the actual order

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_function, Stream_cauchy_invert, Stream_lmul)
        sage: f = Stream_function(lambda n: 2*n, False, 1)
        sage: g = Stream_cauchy_invert(f)
        sage: [g[i] for i in range(10)]
        [-1, 1/2, 0, 0, 0, 0, 0, 0, 0, 0]
        sage: g = Stream_lmul(f, 2, True)
        sage: [g[i] for i in range(10)]
        [0, 4, 8, 12, 16, 20, 24, 28, 32, 36]
    """
    def __init__(self, series, is_sparse, true_order=False):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import Stream_unary
            sage: from sage.data_structures.stream import (Stream_cauchy_invert, Stream_exact)
            sage: f = Stream_exact([1, -1])
            sage: g = Stream_cauchy_invert(f)
            sage: isinstance(g, Stream_unary)
            True
            sage: TestSuite(g).run()
        """
        self._series = series
        super().__init__(is_sparse, true_order)

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_unary
            sage: from sage.data_structures.stream import Stream_function
            sage: M = Stream_unary(Stream_function(lambda n: 1, False, 1), True)
            sage: hash(M) == hash(M)
            True
        """
        return hash((type(self), self._series))

    def __eq__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_function, Stream_rmul)
            sage: f = Stream_function(lambda n: 2*n, False, 1)
            sage: g = Stream_function(lambda n: n, False, 1)
            sage: h = Stream_rmul(f, 2, True)
            sage: n = Stream_rmul(g, 2, True)
            sage: h == n
            False
            sage: n == n
            True
            sage: h == h
            True
        """
        return isinstance(other, type(self)) and self._series == other._series

    def is_uninitialized(self):
        """
        Return ``True`` if ``self`` is an uninitialized stream.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_unary
            sage: C = Stream_uninitialized(0)
            sage: M = Stream_unary(C, True)
            sage: M.is_uninitialized()
            True
        """
        return self._series.is_uninitialized()

    def input_streams(self):
        r"""
        Return the list of streams which are used to compute the
        coefficients of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_neg
            sage: h = Stream_function(lambda n: n, False, 1)
            sage: M = Stream_neg(h, False)
            sage: M.input_streams()
            [<sage.data_structures.stream.Stream_function object at ...>]
        """
        return [self._series]


class Stream_binary(Stream_inexact):
    """
    Base class for binary operators on coefficient streams.

    INPUT:

    - ``left`` -- :class:`Stream` for the left side of the operator
    - ``right`` -- :class:`Stream` for the right side of the operator

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_function, Stream_add, Stream_sub)
        sage: f = Stream_function(lambda n: 2*n, True, 0)
        sage: g = Stream_function(lambda n: n, True, 1)
        sage: h = Stream_add(f, g, True)
        sage: [h[i] for i in range(10)]
        [0, 3, 6, 9, 12, 15, 18, 21, 24, 27]
        sage: h = Stream_sub(f, g, True)
        sage: [h[i] for i in range(10)]
        [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
    """
    def __init__(self, left, right, is_sparse):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import Stream_binary
            sage: from sage.data_structures.stream import (Stream_add, Stream_cauchy_invert, Stream_exact)
            sage: f1 = Stream_exact([1, -1])
            sage: g1 = Stream_cauchy_invert(f1)
            sage: f2 = Stream_exact([1, 1])
            sage: g2 = Stream_cauchy_invert(f2)
            sage: O = Stream_add(g1, g2, True)
            sage: isinstance(O, Stream_binary)
            True
            sage: TestSuite(O).run()
        """
        self._left = left
        self._right = right
        super().__init__(is_sparse, False)

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_binary
            sage: from sage.data_structures.stream import Stream_function
            sage: M = Stream_function(lambda n: n, True, 0)
            sage: N = Stream_function(lambda n: -2*n, True, 0)
            sage: O = Stream_binary(M, N, True)
            sage: hash(O) == hash(O)
            True
        """
        return hash((type(self), self._left, self._right))

    def __eq__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_function, Stream_cauchy_mul)
            sage: f = Stream_function(lambda n: 2*n, False, 1)
            sage: g = Stream_function(lambda n: n, False, 1)
            sage: h = Stream_function(lambda n: 1, False, 1)
            sage: t = Stream_cauchy_mul(f, g, True)
            sage: u = Stream_cauchy_mul(g, h, True)
            sage: v = Stream_cauchy_mul(h, f, True)
            sage: t == u
            False
            sage: t == t
            True
            sage: u == v
            False
        """
        if not isinstance(other, type(self)):
            return False
        return self._left == other._left and self._right == other._right

    def is_uninitialized(self):
        """
        Return ``True`` if ``self`` is an uninitialized stream.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_sub, Stream_function
            sage: C = Stream_uninitialized(0)
            sage: F = Stream_function(lambda n: n, True, 0)
            sage: B = Stream_sub(F, C, True)
            sage: B.is_uninitialized()
            True
            sage: Bp = Stream_sub(F, F, True)
            sage: Bp.is_uninitialized()
            False
        """
        return self._left.is_uninitialized() or self._right.is_uninitialized()

    def input_streams(self):
        r"""
        Return the list of streams which are used to compute the
        coefficients of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_add
            sage: l = Stream_function(lambda n: n, False, 1)
            sage: r = Stream_function(lambda n: n^2, False, 1)
            sage: M = Stream_add(l, r, False)
            sage: M.input_streams()
            [<sage.data_structures.stream.Stream_function object at ...>,
             <sage.data_structures.stream.Stream_function object at ...>]
        """
        return [self._left, self._right]


class Stream_binaryCommutative(Stream_binary):
    r"""
    Base class for commutative binary operators on coefficient streams.

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_function, Stream_add)
        sage: f = Stream_function(lambda n: 2*n, True, 0)
        sage: g = Stream_function(lambda n: n, True, 1)
        sage: h = Stream_add(f, g, True)
        sage: [h[i] for i in range(10)]
        [0, 3, 6, 9, 12, 15, 18, 21, 24, 27]
        sage: u = Stream_add(g, f, True)
        sage: [u[i] for i in range(10)]
        [0, 3, 6, 9, 12, 15, 18, 21, 24, 27]
        sage: h == u
        True
    """
    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_function, Stream_add)
            sage: f = Stream_function(lambda n: 2*n, True, 0)
            sage: g = Stream_function(lambda n: n, True, 1)
            sage: h = Stream_add(f, g, True)
            sage: u = Stream_add(g, f, True)
            sage: hash(h) == hash(u)
            True
        """
        return hash((type(self), frozenset([self._left, self._right])))

    def __eq__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_function, Stream_add)
            sage: f = Stream_function(lambda n: 2*n, True, 0)
            sage: g = Stream_function(lambda n: n, True, 1)
            sage: h = Stream_add(f, g, True)
            sage: [h[i] for i in range(10)]
            [0, 3, 6, 9, 12, 15, 18, 21, 24, 27]
            sage: u = Stream_add(g, f, True)
            sage: [u[i] for i in range(10)]
            [0, 3, 6, 9, 12, 15, 18, 21, 24, 27]
            sage: h == u
            True
        """
        if not isinstance(other, type(self)):
            return False
        if self._left == other._left and self._right == other._right:
            return True
        return self._left == other._right and self._right == other._left


class Stream_zero(Stream):
    """
    A coefficient stream that is exactly equal to zero.

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_zero
        sage: s = Stream_zero()
        sage: s[5]
        0
    """
    def __init__(self):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import Stream_zero
            sage: s = Stream_zero()
            sage: TestSuite(s).run()
        """
        super().__init__(True)
        self._approximate_order = infinity

    def __getitem__(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the index

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_zero
            sage: s = Stream_zero()
            sage: s[1]
            0
            sage: sum([s[i] for i in range(10)])
            0
        """
        return ZZ.zero()

    def order(self):
        r"""
        Return the order of ``self``, which is ``infinity``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_zero
            sage: s = Stream_zero()
            sage: s.order()
            +Infinity
        """
        return self._approximate_order  # == infinity

    def __eq__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_zero
            sage: Stream_zero() == Stream_zero()
            True
        """
        return self is other or isinstance(other, Stream_zero)

    def __ne__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be different.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_zero, Stream_function
            sage: Stream_zero() != Stream_zero()
            False
            sage: f = Stream_function(lambda n: 2*n, True, 0)
            sage: Stream_zero() != f
            False
            sage: f[0]
            0
            sage: Stream_zero() != f
            False
            sage: f[1]
            2
            sage: Stream_zero() != f
            True
        """
        return self is not other and not isinstance(other, Stream_zero) and other.is_nonzero()

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_zero
            sage: s = Stream_zero()
            sage: hash(s)
            0
        """
        return 0


#####################################################################
# Binary operations

class Stream_add(Stream_binaryCommutative):
    """
    Operator for addition of two coefficient streams.

    INPUT:

    - ``left`` -- :class:`Stream` of coefficients on the left side of the operator
    - ``right`` -- :class:`Stream` of coefficients on the right side of the operator
    - ``is_sparse`` -- boolean; whether the implementation of the stream is sparse

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_add, Stream_function)
        sage: f = Stream_function(lambda n: n, True, 0)
        sage: g = Stream_function(lambda n: 1, True, 0)
        sage: h = Stream_add(f, g, True)
        sage: [h[i] for i in range(10)]
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
        sage: u = Stream_add(g, f, True)
        sage: [u[i] for i in range(10)]
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    """
    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact
            sage: h = Stream_exact([0,3])
            sage: h._approximate_order
            1
        """
        # this is not the true order, because we may have cancellation
        return min(self._left._approximate_order, self._right._approximate_order)

    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_function, Stream_add)
            sage: f = Stream_function(lambda n: n, True, 0)
            sage: g = Stream_function(lambda n: n^2, True, 0)
            sage: h = Stream_add(f, g, True)
            sage: h.get_coefficient(5)
            30
            sage: [h.get_coefficient(i) for i in range(10)]
            [0, 2, 6, 12, 20, 30, 42, 56, 72, 90]
        """
        return self._left[n] + self._right[n]


class Stream_sub(Stream_binary):
    """
    Operator for subtraction of two coefficient streams.

    INPUT:

    - ``left`` -- :class:`Stream` of coefficients on the left side of the operator
    - ``right`` -- :class:`Stream` of coefficients on the right side of the operator
    - ``is_sparse`` -- boolean; whether the implementation of the stream is sparse

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_sub, Stream_function)
        sage: f = Stream_function(lambda n: n, True, 0)
        sage: g = Stream_function(lambda n: 1, True, 0)
        sage: h = Stream_sub(f, g, True)
        sage: [h[i] for i in range(10)]
        [-1, 0, 1, 2, 3, 4, 5, 6, 7, 8]
        sage: u = Stream_sub(g, f, True)
        sage: [u[i] for i in range(10)]
        [1, 0, -1, -2, -3, -4, -5, -6, -7, -8]
    """
    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact, Stream_function, Stream_sub
            sage: f = Stream_exact([0,3])
            sage: g = Stream_function(lambda n: -3*n, True, 1)
            sage: h = Stream_sub(f, g, True)
            sage: h._approximate_order
            1
            sage: [h[i] for i in range(5)]
            [0, 6, 6, 9, 12]
        """
        # this is not the true order, because we may have cancellation
        return min(self._left._approximate_order, self._right._approximate_order)

    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_function, Stream_sub)
            sage: f = Stream_function(lambda n: n, True, 0)
            sage: g = Stream_function(lambda n: n^2, True, 0)
            sage: h = Stream_sub(f, g, True)
            sage: h.get_coefficient(5)
            -20
            sage: [h.get_coefficient(i) for i in range(10)]
            [0, 0, -2, -6, -12, -20, -30, -42, -56, -72]
        """
        return self._left[n] - self._right[n]


class Stream_hadamard_mul(Stream_binary):
    """
    Operator for Hadamard product of two coefficient streams.

    INPUT:

    - ``left`` -- :class:`Stream` of coefficients on the left side of the operator
    - ``right`` -- :class:`Stream` of coefficients on the right side of the operator
    - ``is_sparse`` -- boolean; whether the implementation of the stream is sparse

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_hadamard_mul, Stream_function)
        sage: f = Stream_function(lambda n: n, True, 0)
        sage: g = Stream_function(lambda n: n+1, True, 0)
        sage: h = Stream_hadamard_mul(f, g, True)
        sage: [h[i] for i in range(10)]
        [0, 2, 6, 12, 20, 30, 42, 56, 72, 90]
    """
    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact, Stream_function, Stream_hadamard_mul
            sage: f = Stream_exact([0,3])
            sage: g = Stream_function(lambda n: -3*n, True, 1)
            sage: h = Stream_hadamard_mul(f, g, True)
            sage: h._approximate_order
            1
            sage: [h[i] for i in range(5)]
            [0, -9, 0, 0, 0]
        """
        # this is not the true order, unless we have an integral domain
        return max(self._left._approximate_order, self._right._approximate_order)

    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_function, Stream_hadamard_mul)
            sage: f = Stream_function(lambda n: n, True, 0)
            sage: g = Stream_function(lambda n: n^2, True, 0)
            sage: h = Stream_hadamard_mul(f, g, True)
            sage: h.get_coefficient(5)
            125
            sage: [h.get_coefficient(i) for i in range(10)]
            [0, 1, 8, 27, 64, 125, 216, 343, 512, 729]
        """
        return self._left[n] * self._right[n]


class Stream_cauchy_mul(Stream_binary):
    """
    Operator for multiplication of two coefficient streams using the
    Cauchy product.

    We are *not* assuming commutativity of the coefficient ring here,
    only that the coefficient ring commutes with the (implicit) variable.

    INPUT:

    - ``left`` -- :class:`Stream` of coefficients on the left side of the operator
    - ``right`` -- :class:`Stream` of coefficients on the right side of the operator
    - ``is_sparse`` -- boolean; whether the implementation of the stream is sparse

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_cauchy_mul, Stream_function)
        sage: f = Stream_function(lambda n: n, True, 0)
        sage: g = Stream_function(lambda n: 1, True, 0)
        sage: h = Stream_cauchy_mul(f, g, True)
        sage: [h[i] for i in range(10)]
        [0, 1, 3, 6, 10, 15, 21, 28, 36, 45]
        sage: u = Stream_cauchy_mul(g, f, True)
        sage: [u[i] for i in range(10)]
        [0, 1, 3, 6, 10, 15, 21, 28, 36, 45]
    """
    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact, Stream_function, Stream_cauchy_mul
            sage: f = Stream_exact([0, Zmod(6)(2)])
            sage: g = Stream_function(lambda n: Zmod(6)(3*n), True, 1)
            sage: h = Stream_cauchy_mul(f, g, True)
            sage: h._approximate_order
            2
            sage: [h[i] for i in range(5)]
            [0, 0, 0, 0, 0]
        """
        # this is not the true order, unless we have an integral domain
        return self._left._approximate_order + self._right._approximate_order

    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_function, Stream_cauchy_mul)
            sage: f = Stream_function(lambda n: n, True, 0)
            sage: g = Stream_function(lambda n: n^2, True, 0)
            sage: h = Stream_cauchy_mul(f, g, True)
            sage: h.get_coefficient(5)
            50
            sage: [h.get_coefficient(i) for i in range(10)]
            [0, 0, 1, 6, 20, 50, 105, 196, 336, 540]
        """
        return ZZ.sum(l * self._right[n - k]
                      for k in range(self._left._approximate_order,
                                     n - self._right._approximate_order + 1)
                      if (l := self._left[k]))

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_function,
            ....:     Stream_cauchy_mul, Stream_cauchy_invert)
            sage: f = Stream_function(lambda n: n, True, 1)
            sage: g = Stream_cauchy_mul(f, f, True)
            sage: g.is_nonzero()
            False
            sage: fi = Stream_cauchy_invert(f)
            sage: h = Stream_cauchy_mul(fi, fi, True)
            sage: h.is_nonzero()
            True
        """
        return self._left.is_nonzero() and self._right.is_nonzero()


class Stream_cauchy_mul_commutative(Stream_cauchy_mul, Stream_binaryCommutative):
    """
    Operator for multiplication of two coefficient streams using the
    Cauchy product for commutative multiplication of coefficients.
    """
    pass


class Stream_dirichlet_convolve(Stream_binary):
    r"""
    Operator for the Dirichlet convolution of two streams.

    INPUT:

    - ``left`` -- :class:`Stream` of coefficients on the left side of the operator
    - ``right`` -- :class:`Stream` of coefficients on the right side of the operator

    The coefficient of `n^{-s}` in the convolution of `l` and `r`
    equals `\sum_{k | n} l_k r_{n/k}`.

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_dirichlet_convolve, Stream_function, Stream_exact)
        sage: f = Stream_function(lambda n: n, True, 1)
        sage: g = Stream_exact([0], constant=1)
        sage: h = Stream_dirichlet_convolve(f, g, True)
        sage: [h[i] for i in range(1, 10)]
        [1, 3, 4, 7, 6, 12, 8, 15, 13]
        sage: [sigma(n) for n in range(1, 10)]
        [1, 3, 4, 7, 6, 12, 8, 15, 13]

        sage: u = Stream_dirichlet_convolve(g, f, True)
        sage: [u[i] for i in range(1, 10)]
        [1, 3, 4, 7, 6, 12, 8, 15, 13]
    """
    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact, Stream_function, Stream_dirichlet_convolve
            sage: f = Stream_exact([0, 2])
            sage: g = Stream_function(lambda n: 3*n, True, 1)
            sage: h = Stream_dirichlet_convolve(f, g, True)
            sage: h._approximate_order
            1
            sage: [h[i] for i in range(5)]
            [0, 6, 12, 18, 24]
        """
        # this is not the true order, unless we have an integral domain
        if (self._left._approximate_order <= 0
            or self._right._approximate_order <= 0):
            raise ValueError("Dirichlet convolution is only defined for "
                             "coefficient streams with minimal index of "
                             "nonzero coefficient at least 1")
        return self._left._approximate_order * self._right._approximate_order

    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_dirichlet_convolve, Stream_function, Stream_exact)
            sage: f = Stream_function(lambda n: n, True, 1)
            sage: g = Stream_exact([0], constant=1)
            sage: h = Stream_dirichlet_convolve(f, g, True)
            sage: h.get_coefficient(7)
            8
            sage: [h[i] for i in range(1, 10)]
            [1, 3, 4, 7, 6, 12, 8, 15, 13]
        """
        return ZZ.sum(l * self._right[n//k] for k in divisors(n)
                      if (k >= self._left._approximate_order
                          and n // k >= self._right._approximate_order
                          and (l := self._left[k])))


class Stream_pseudo_diff_mul(Stream_binary):
    r"""
    Operator for multiplication of two coefficient streams treated as
    pseudo-differential operators.

    This uses the convention that the value of the stream at `i` corresponds
    to the coefficient of `\partial^{-i}`.

    INPUT:

    - ``left`` -- :class:`Stream` of coefficients on the left side of the operator
    - ``right`` -- :class:`Stream` of coefficients on the right side of the operator
    - ``is_sparse`` -- boolean; whether the implementation of the stream is sparse

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_pseudo_diff_mul, Stream_function
        sage: t = LaurentPolynomialRing(QQ, 't').gen()
        sage: f = Stream_function(lambda n: n*t^-n, True, -2)
        sage: g = Stream_function(lambda n: t^-abs(2*n-1), True, -1)
        sage: h = Stream_pseudo_diff_mul(f, g, t, True)
        sage: [h[i] for i in range(7)]
        [t^-4 - 5*t^-1 + 3,
         5*t^-5 - 2*t^-3 + 12*t^-2 - 3*t^-1,
         27*t^-6 - 2*t^-5 + 19*t^-4 - 18*t^-3 + t^-2,
         161*t^-7 + 27*t^-6 - 55*t^-5 + 10*t^-4 + 3*t^-3,
         -2*t^-9 + 1144*t^-8 - 105*t^-7 + t^-6 + 36*t^-5 + 9*t^-4,
         -2*t^-11 + 43*t^-10 + 8310*t^-9 + t^-8 + 7*t^-7 + 156*t^-6 + 31*t^-5,
         -2*t^-13 + 51*t^-12 - 253*t^-11 + 72416*t^-10 + 9*t^-9 + 53*t^-8 + 814*t^-7 + 129*t^-6]
        sage: u = Stream_pseudo_diff_mul(g, f, t, True)
        sage: [u[i] for i in range(7)]
        [t^-4 - 2*t^-1 + 3,
         t^-5 - 2*t^-3 + 8*t^-2 - 3*t^-1,
         -t^-6 - 2*t^-5 + 11*t^-4 - 8*t^-3 + t^-2,
         -7*t^-7 + 15*t^-6 - 21*t^-5 + 4*t^-4 + 3*t^-3,
         -2*t^-9 + 8*t^-8 - 36*t^-7 + t^-6 + 8*t^-5 + 9*t^-4,
         -2*t^-11 + 23*t^-10 - 74*t^-9 + t^-8 + 5*t^-7 + 22*t^-6 + 31*t^-5,
         -2*t^-13 + 27*t^-12 - 78*t^-11 - 28*t^-10 + 6*t^-9 + 27*t^-8 + 88*t^-7 + 129*t^-6]
    """
    def __init__(self, left, right, variable, is_sparse):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import Stream_pseudo_diff_mul, Stream_function
            sage: f = Stream_function(lambda n: n, True, -2)
            sage: g = Stream_function(lambda n: 1, True, -1)
            sage: X = polygen(QQ, 'X')
            sage: h = Stream_pseudo_diff_mul(f, g, X, False)
            sage: TestSuite(h).run(skip='_test_pickling')
        """
        self._variable = variable
        self._ring = self._variable.parent()
        self._right_der_cache = {}
        super().__init__(left, right, is_sparse)

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact, Stream_function, Stream_pseudo_diff_mul
            sage: t = PolynomialRing(Zmod(6), 't').gen()
            sage: f = Stream_exact([0, 0, 2*t^3, 2*t^2 + 4*t^4, 2, t^10])
            sage: g = Stream_function(lambda n: 3*t^abs(3*n+2), True, -1)
            sage: h = Stream_pseudo_diff_mul(f, g, t, True)
            sage: h._approximate_order
            1
            sage: [h[i] for i in range(5)]
            [0, 0, 0, 0, 3*t^11]
        """
        # this is not the true order, unless we have an integral domain
        return self._left._approximate_order + self._right._approximate_order

    def right_der(self, j, k):
        """
        Return the ``j``-th coefficient of the right series with ``k``
        derivatives.

        This computes the derivatives inductively and caches the result.

        EXAMPLES::

            sage: R.<a,b> = PolynomialRing(QQ)
            sage: P = PseudoDifferentialOperatorRing(a)
            sage: D = P.gen()
            sage: X = P.undefined(valuation=2)
            sage: P.define_implicitly([X], [(D^2 + a^10)*X - 1])
            sage: X  # indirect doctest
            Da^-2 - a^10*Da^-4 + 20*a^9*Da^-5 + (a^20 - 270*a^8)*Da^-6
             + (-60*a^19 + 2880*a^7)*Da^-7 + (-a^30 + 2170*a^18 - 25200*a^6)*Da^-8
             + O(Da^-9)
        """
        if (j, k) in self._right_der_cache:
            return self._right_der_cache[j, k]

        if k == 0:
            elt = self._right[j]
            if (not isinstance(elt.parent(), CoefficientRing)
                or (elt.numerator().is_constant() and elt.denominator().is_constant())):
                self._right_der_cache[j, k] = elt
            return elt

        base = self.right_der(j, k-1)
        x = self._variable
        R = self._ring
        if not isinstance(base.parent(), CoefficientRing):
            if not base:
                elt = base
            else:
                elt = R(base).derivative(x)
            self._right_der_cache[j, k] = elt
        else:
            PF = base.parent()
            # Special case for the equation solver
            if not base:
                elt = base
            else:
                num = base.numerator()
                den = base.denominator()
                if (len(set(num.variables()).union(den.variables())) > 1
                    or num.degree() > 1 or den.degree() > 1):
                    raise NotImplementedError("taking derivatives of unknowns not yet implemented")
                numder = num.map_coefficients(lambda c: R(c).derivative(x))
                dender = den.map_coefficients(lambda c: R(c).derivative(x))
                elt = PF(numder * den - num * dender, den**2)
            assert elt.parent() is PF
            # Check to see if there are any undefined coefficients; if not, cache it
            if ((j, k-1) in self._right_der_cache and elt.numerator().is_constant()
                and elt.denominator().is_constant()):
                self._right_der_cache[j, k] = elt
        return elt

    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_pseudo_diff_mul
            sage: a, b = PolynomialRing(QQ, 'a,b').gens()
            sage: f = Stream_function(lambda n: n*a^n*b^n, True, 0)
            sage: g = Stream_function(lambda n: n^2*b^n, True, 0)
            sage: h = Stream_pseudo_diff_mul(f, g, a, True)
            sage: h.get_coefficient(5)
            4*a^4*b^5 + 12*a^3*b^5 + 18*a^2*b^5 + 16*a*b^5
            sage: [h.get_coefficient(i) for i in range(5)]
            [0, 0, a*b^2, 2*a^2*b^3 + 4*a*b^3, 3*a^3*b^4 + 8*a^2*b^4 + 9*a*b^4]
            sage: h = Stream_pseudo_diff_mul(f, g, b, False)
            sage: h.get_coefficient(5)
            4*a^4*b^5 + 12*a^3*b^5 + 18*a^2*b^5 - 9*a^3*b^3 + 16*a*b^5 - 32*a^2*b^3 - 27*a*b^3 + 8*a*b
            sage: [h.get_coefficient(i) for i in range(5)]
            [0, 0, a*b^2, 2*a^2*b^3 + 4*a*b^3 - a*b,
             3*a^3*b^4 + 8*a^2*b^4 + 9*a*b^4 - 4*a^2*b^2 - 8*a*b^2]
        """
        R = self._ring
        # We want to compute the coefficient of -n = i + j - k.
        # self._right[-j] is the coefficient of \partial^j.
        # The upper bound on k is suboptimal when i > 0 and mj + n > 0
        #   as the binomial will be zero for all k in range(i+1, i+mj+n+1).
        mj = -self._right._approximate_order  # max j value
        return R.sum(binomial(i, k) * l * self.right_der(i-k+n, k)
                     for i in range(-n-mj, -self._left._approximate_order+1)
                     if (l := self._left[-i])
                     for k in range(max(i, i+mj+n) + 1))

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_pseudo_diff_mul
            sage: f = Stream_function(lambda n: n, True, 1)
            sage: g = Stream_pseudo_diff_mul(f, f, polygen(QQ, 't'), True)
            sage: g.is_nonzero()
            False
        """
        return self._left.is_nonzero() and self._right.is_nonzero()


def _to_powersum(f, scalar_basis, is_sparse, is_tensor=False):
    r"""
    Return the stream of the coefficients of ``f`` in the powersum
    realization of their algebra, factorwise for tensor valued
    coefficients (``is_tensor``).

    The conversion reflects the base ring of the coefficients of ``f``
    and not only the base ring of a previously chosen basis; it extends
    the coefficient ring by denominators when the conversion to the
    powersum basis requires it.

    A coefficient which is a scalar is lifted into ``scalar_basis``, a
    tensor of powersum bases for tensor valued coefficients, first: in
    practice the scalar is the constant term, the one of the ring.  For
    single sort coefficients a scalar is whatever is not a symmetric
    function, for tensor valued coefficients whatever does not live in
    a tensor product of algebras with basis.

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_exact, _to_powersum
        sage: h = SymmetricFunctions(ZZ).h()
        sage: p = SymmetricFunctions(QQ).p()
        sage: f = Stream_exact([h[2]], order=2)
        sage: g = _to_powersum(f, p, True)
        sage: [g[i] for i in range(3)]
        [0, 0, 1/2*p[1, 1] + 1/2*p[2]]

        The constant term, the one of the ring, is a scalar and lifted
        into ``scalar_basis``::

        sage: from sage.rings.lazy_series_ring import LazySymmetricFunctions
        sage: L = LazySymmetricFunctions(p)
        sage: g = _to_powersum((-L.one() + L(p[1]))._coeff_stream, p, True)
        sage: [g[i] for i in range(2)]
        [-p[], p[1]]

        Coefficients determined implicitly are converted when they are
        read, so that no undetermined coefficient survives in a cache::

        sage: hq = SymmetricFunctions(QQ).h()
        sage: L = LazySymmetricFunctions(hq)
        sage: X = L(hq[1])
        sage: q = L(p[2])
        sage: U = L.undefined(1)
        sage: L.define_implicitly([U], [U-X])
        sage: g = -L.one() + U
        sage: [q(g)[i] for i in range(2)]
        [-h[], 0]

        Tensor valued coefficients are converted factorwise, each factor
        in the powersum realization of its algebra::

        sage: s = SymmetricFunctions(QQ).s()
        sage: pt = tensor([p, p])
        sage: L = LazySymmetricFunctions(pt)
        sage: g = -L.one() + L(tensor([s[2], s[1]]))
        sage: h = _to_powersum(g._coeff_stream, pt, True, is_tensor=True)
        sage: [h[i] for i in range(4)]
        [-p[] # p[], 0, 0, 1/2*p[1, 1] # p[1] + 1/2*p[2] # p[1]]
    """

    if is_tensor:
        def is_scalar(x):
            # whatever does not live in a tensor product of algebras
            return not isinstance(x.parent(), CombinatorialFreeModule_Tensor)

        def powersum(P):
            # the powersum realization of each factor of P
            return tensor([B.realization_of().p() for B in P.tensor_factors()])
    else:
        def is_scalar(x):
            # whatever is not a symmetric function
            return not isinstance(x, SymmetricFunctionAlgebra_generic.Element)

        def powersum(P):
            return P.realization_of().p()

    def convert(x):
        if is_scalar(x):
            # a scalar coefficient, in practice the constant term, the
            # one of the ring, is lifted into the algebra
            x = scalar_basis(x)
        P = x.parent()
        p = powersum(P)
        try:
            return p(x)
        except TypeError:
            # The conversion to the powersum basis may require
            # denominators absent from the coefficient ring, for
            # example from the Schur to the powersum basis over ZZ.
            from sage.categories.pushout import pushout
            Qx = P.change_ring(pushout(P.base_ring(), QQ))
            return powersum(Qx)(Qx(x))

    return Stream_map_coefficients(f, convert, is_sparse)


def _assume_positive_valuation(gs, degree_f, K0=1, message=None):
    r"""
    Check that the streams ``gs`` are admissible inner series and
    sharpen their approximate orders.

    An inner series with a nonzero coefficient below ``K0``, the
    degree of the identity of its parent, is only admissible when the
    outer series has finite support ``degree_f``.  When all
    coefficients of an inner series below ``K0`` vanish, its
    approximate order is raised to ``K0``.

    An uninitialized inner series is not checked, since reading its
    coefficients could trigger a premature computation; its constant
    term is read when the coefficients of the composition are read.

    INPUT:

    - ``message`` -- the error message to raise when an inner series
      with a nonzero coefficient below ``K0`` is inadmissible

    Return whether a nonzero coefficient below ``K0`` was found, so
    that the caller can bound the degrees of the outer series by
    ``degree_f``.
    """
    if message is None:
        message = ("can only compose with a series of positive valuation, "
                   "or of valuation zero if the outer series has finite "
                   "support")
    nonzero = False
    for g in gs:
        if not g.is_uninitialized() and g._approximate_order < K0:
            if any(g[i] for i in range(g._approximate_order, K0)):
                if degree_f is None:
                    raise ValueError(message)
                nonzero = True
            else:
                g._approximate_order = K0
    return nonzero


class Stream_compose(Stream_inexact):
    r"""
    Return ``f`` composed by ``g``.

    This is the composition `(f \circ g)(z) = f(g(z))`.

    INPUT:

    - ``f`` -- a :class:`Stream`
    - ``g`` -- a lazy module element with multiplication ``*`` defined

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_compose, Stream_function
        sage: f = Stream_function(lambda n: n, True, 1)
        sage: a, b = PolynomialRing(QQ, 'a,b').gens()
        sage: P = PseudoDifferentialOperatorRing(a)
        sage: Phi = P([a, b, a, b], constant=a*b, valuation=1)
        sage: Phi
        a*Da^-1 + b*Da^-2 + a*Da^-3 + b*Da^-4 + a*b*Da^-5 + a*b*Da^-6 + a*b*Da^-7 + O(Da^-8)
        sage: c = Stream_compose(f, Phi, False)
        sage: [c[i] for i in range(5)]
        [0, a, 2*a^2 + b, 3*a^3 + 4*a*b - a, 4*a^4 + 9*a^2*b - 5*a^2 + 2*b^2 - 3*b]
    """
    def __init__(self, f, g, is_sparse):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import Stream_compose, Stream_exact
            sage: f = Stream_exact([2, 5, 7, 11], 1)
            sage: a, b = PolynomialRing(GF(3)['t'], 'a,b').gens()
            sage: P = PseudoDifferentialOperatorRing(a)
            sage: Phi = P([a*b^2, a^2], constant=a*b, valuation=1)
            sage: c = Stream_compose(f, Phi, True)
            sage: TestSuite(c).run()

        For an outer function of finite support, an inner series of
        valuation zero is allowed.  As for plethysm, all degrees of the
        outer function must then contribute whenever the constant term
        is nonzero::

            sage: from sage.rings.lazy_series_ring import LazyPowerSeriesRing
            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: f = L([1,1])
            sage: g = 1 + L.gen()
            sage: h = Stream_compose(f._coeff_stream, g, True)
            sage: [h[n] for n in range(4)]
            [2, 1, 0, 0]
        """
        gs = g._coeff_stream
        self._degree_f = (f._degree
                          if isinstance(f, Stream_exact) and not f._constant
                          else None)
        # the constant term of the inner series sits at the degree of
        # the identity of its parent, which is 1 for Dirichlet series
        # and 0 otherwise
        K0 = g.parent().one()._coeff_stream._approximate_order + 1
        _assume_positive_valuation([gs], self._degree_f, K0)
        self._stream = f  # a Stream object
        self._input = g  # a LazyModuleElement
        # the 0-th power is the multiplicative identity and the 1-st the
        # inner element itself; higher powers are created on demand
        self._pos_powers = [g.parent().one(), g]
        # the (-k)-th power is at index k; only created once the order
        # of the outer stream is known to be negative
        self._neg_powers = []
        super().__init__(is_sparse, False)

    def input_streams(self):
        r"""
        Return the list of streams which are used to compute the
        coefficients of ``self``, as provided.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_compose, Stream_exact
            sage: f = Stream_exact([2, 5, 7, 11], 1)
            sage: P = PseudoDifferentialOperatorRing(polygen(GF(8), 'a'))
            sage: Phi = P([1, 2, 3, 4], constant=2, valuation=3)
            sage: Psi = Phi^2 - Phi
            sage: c = Stream_compose(f, Psi, True)
            sage: c.input_streams() == [f, Psi._coeff_stream]
            True

        Cached powers are also returned, once created.  Each returned
        stream can contain coefficients which become stale::

            sage: from sage.rings.lazy_series_ring import LazyPowerSeriesRing
            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: z = L.gen()
            sage: c = Stream_compose(f, z, True)
            sage: c[2]
            7
            sage: len(c.input_streams()) > 2
            True
        """
        return ([self._stream]
                + [h._coeff_stream for h in self._pos_powers[1:]]
                + [h._coeff_stream for h in self._neg_powers[1:]])

    def __hash__(self):
        r"""
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_compose, Stream_exact
            sage: f = Stream_exact([2, 5, 7, 11], 1)
            sage: P = PseudoDifferentialOperatorRing(polygen(GF(8), 'a'))
            sage: Phi = P([1, 2, 3, 4], constant=2, valuation=3)
            sage: Psi = Phi^2 - Phi
            sage: c = Stream_compose(f, Psi, True)
            sage: d = Stream_compose(f, Psi, False)
            sage: hash(c) == hash(d)
            True
        """
        return hash((type(self), self._stream, self._input))

    def __eq__(self, other):
        r"""
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_compose, Stream_exact
            sage: f = Stream_exact([2, 0, 7, 11], -1)
            sage: P = PseudoDifferentialOperatorRing(polygen(GF(8)['t'], 'a'))
            sage: Phi = P([1, 2, 3, 4], constant=2, valuation=3)
            sage: Psi = Phi^2 - Phi
            sage: c = Stream_compose(f, Psi, True)
            sage: d = Stream_compose(f, Psi, False)
            sage: c == d
            True
        """
        return (isinstance(other, type(self))
                and self._stream == other._stream
                and self._input == other._input)

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_compose, Stream_exact, Stream_function
            sage: f = Stream_exact([Zmod(6)(2), 0, Zmod(6)(3)], order=1)
            sage: P = PseudoDifferentialOperatorRing(polygen(Zmod(6), 'a'))
            sage: Phi = P([3, 0, 2], constant=3, valuation=3)
            sage: Psi = Phi^2 - Phi
            sage: c = Stream_compose(f, Psi, True)
            sage: c._approximate_order
            3
            sage: [c[i] for i in range(2, 10)]
            [0, 0, 0, 2, 0, 0, 0, 3]

            sage: L = LazyDirichletSeriesRing(QQ, 't')
            sage: f = Stream_function(lambda n: n+3, True, 0)
            sage: g = L(lambda n: n, valuation=4)
            sage: c = Stream_compose(f, g, False)
            sage: c._approximate_order
            1
            sage: [c[i] for i in range(5)]
            [0, 3, 0, 0, 16]
        """
        # this is very likely not the true order
        if self._stream._approximate_order == 0:
            # Special case for inputs whose 1 element has a positive approximate
            #   order (mainly Dirichlet series).
            return self._input.parent().one()._coeff_stream._approximate_order

        return self._stream._approximate_order * self._input._coeff_stream._approximate_order

    def get_coefficient(self, n):
        r"""
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_compose, Stream_function
            sage: s = SymmetricFunctions(QQ).s()
            sage: a = polygen(s, 'a')
            sage: f = Stream_function(lambda n: n, True, 2)
            sage: P = PseudoDifferentialOperatorRing(a)
            sage: Phi = P([a, a^2, s[2]*a + s[1,1]*a^2 + s[2,1]*a^3], constant=a, valuation=1)
            sage: Psi = Phi^2 + a*Phi
            sage: c = Stream_compose(f, Psi, True)
            sage: [c[i] for i in range(0, 5)]  # indirect doctest
            [0,
             0,
             2*s[]*a^4,
             3*s[]*a^6 + 4*s[]*a^5 + 4*s[]*a^4 - 4*s[]*a^3,
             4*s[]*a^8 + 9*s[]*a^7 + (11*s[] + 4*s[2, 1])*a^6
              + (-6*s[] + 4*s[1, 1])*a^5 + (-12*s[] + 4*s[2])*a^4 - 16*s[]*a^3 + 4*s[]*a^2]

        An inner series of valuation zero, whose constant term
        therefore does not vanish, is not admissible when the outer
        series has infinite support.  For Dirichlet series the
        constant term sits at degree 1, the degree of the identity::

            sage: L = LazyDirichletSeriesRing(QQ, 't')
            sage: f = Stream_function(lambda n: n, True, 0)
            sage: g = L(lambda n: n)
            sage: Stream_compose(f, g, False)
            Traceback (most recent call last):
            ...
            ValueError: can only compose with a series of positive valuation, or of valuation zero if the outer series has finite support

        An outer series of negative order uses inverse powers of the
        inner series::

            sage: a = polygen(QQ, 'a')
            sage: P = PseudoDifferentialOperatorRing(a)
            sage: Phi = P([1, a^2, a + a^2], constant=a, valuation=1)
            sage: Psi = Phi^2 + Phi
            sage: f = Stream_function(lambda n: n+3, True, -2)
            sage: c = Stream_compose(f, Psi, True)
            sage: [c[i] for i in range(2)]
            [3*a^4 - 2*a^2 - 8*a + 4, -4*a^6 + 6*a^4 + 18*a^3 - 8*a - 3]

        An inner stream whose order is only bounded below uses its
        positive powers also for negative degrees::

            sage: from sage.data_structures.stream import Stream_exact
            sage: Lz = LazyLaurentSeriesRing(QQ, 'z')
            sage: g = Lz(lambda n: 1 if n in (-2, 0) else 0, valuation=-2)
            sage: f = Stream_exact([1, 1], order=1)
            sage: c = Stream_compose(f, g, True)
            sage: c.get_coefficient(-1)
            0
        """
        fv = self._stream._approximate_order
        gv = self._input._coeff_stream._approximate_order
        # the degree of the constant term of the inner series, see
        # ``__init__``
        K0 = self._pos_powers[0]._coeff_stream._approximate_order + 1
        if _assume_positive_valuation([self._input._coeff_stream],
                                      self._degree_f, K0):
            K = self._degree_f
        else:
            K = n // max(gv, 1) + 1
        while len(self._pos_powers) < K:
            self._pos_powers.append(self._pos_powers[-1] * self._input)
        if fv < 0:
            # the negative outer degrees use inverse powers of the
            # inner element; None is a pad, so that the (-k)-th power
            # is at index k, and the 0-th entry is never used
            if not self._neg_powers:
                self._neg_powers = [None, ~self._input]
            while len(self._neg_powers) < 1 - fv:
                self._neg_powers.append(self._neg_powers[-1] * self._neg_powers[1])
        # Negative outer degrees use inverse powers of the inner
        # element, nonnegative degrees use its positive powers.
        ret = sum(l * self._neg_powers[-k][n] for k in range(fv, 0)
                  if (l := self._stream[k]))

        return ret + sum(l * self._pos_powers[k][n] for k in range(K)
                         if (l := self._stream[k]))


class Stream_cauchy_compose(Stream_binary):
    r"""
    Return ``f`` composed by ``g``.

    This is the composition `(f \circ g)(z) = f(g(z))`, where the product
    of elements in `g` is given by the Cauchy product.

    INPUT:

    - ``f`` -- a :class:`Stream`
    - ``g`` -- a :class:`Stream` with positive order

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_cauchy_compose, Stream_function
        sage: f = Stream_function(lambda n: n, True, 1)
        sage: g = Stream_function(lambda n: 1, True, 1)
        sage: h = Stream_cauchy_compose(f, g, True)
        sage: [h[i] for i in range(10)]
        [0, 1, 3, 8, 20, 48, 112, 256, 576, 1280]
        sage: u = Stream_cauchy_compose(g, f, True)
        sage: [u[i] for i in range(10)]
        [0, 1, 3, 8, 21, 55, 144, 377, 987, 2584]
    """
    def __init__(self, f, g, is_sparse):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import Stream_function, Stream_cauchy_compose
            sage: f = Stream_function(lambda n: 1, True, 1)
            sage: g = Stream_function(lambda n: n^2, True, 1)
            sage: h = Stream_cauchy_compose(f, g, True)

        Outer functions of finite support allow inner arguments of
        valuation zero, using the same bound as ordinary plethysm::

            sage: from sage.rings.lazy_series_ring import LazyPowerSeriesRing
            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: f = L([1,1])
            sage: g = 1 + L.gen()
            sage: h = Stream_cauchy_compose(f._coeff_stream, g._coeff_stream, True)
            sage: [h[n] for n in range(4)]
            [2, 1, 0, 0]
        """
        self._degree_f = (f._degree
                          if isinstance(f, Stream_exact) and not f._constant
                          else None)
        _assume_positive_valuation([g], self._degree_f)
        # the k-th power of the inner stream is at index k; None is a
        # pad, since the 0-th power is the multiplicative identity;
        # higher powers are created on demand
        self._pos_powers = [None, g]
        # the (-k)-th power is at index k; only created once the order
        # of the outer stream is known to be negative
        self._neg_powers = []
        super().__init__(f, g, is_sparse)

    def input_streams(self):
        r"""
        Return the left and right streams, together with the power
        streams created for composition.

        These are all the streams whose cached coefficients can become
        stale, not only the original input streams.  In particular, new
        streams appear after evaluating a coefficient using a power::

            sage: from sage.data_structures.stream import Stream_cauchy_compose, Stream_exact
            sage: f = Stream_exact([0, 1], order=1)
            sage: g = Stream_exact([1], order=1)
            sage: len(Stream_cauchy_compose(f, g, True).input_streams())
            2
            sage: h = Stream_cauchy_compose(f, g, True)
            sage: h[2]
            1
            sage: len(h.input_streams()) > 2
            True
        """
        return [self._left] + self._pos_powers[1:] + self._neg_powers[1:]

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_cauchy_compose
            sage: f = Stream_function(lambda n: n, True, 1)
            sage: g = Stream_function(lambda n: n^2, True, 1)
            sage: h = Stream_cauchy_compose(f, g, True)
            sage: h._approximate_order
            1
            sage: [h[i] for i in range(5)]
            [0, 1, 6, 28, 124]

        .. TODO::

            check similarities with :class:`Stream_plethysm`
        """
        # this is very likely not the true order
        return self._left._approximate_order * self._right._approximate_order

    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_cauchy_compose
            sage: f = Stream_function(lambda n: n, True, 1)
            sage: g = Stream_function(lambda n: n^2, True, 1)
            sage: h = Stream_cauchy_compose(f, g, True)
            sage: h[5]  # indirect doctest
            527
            sage: [h[i] for i in range(10)]  # indirect doctest
            [0, 1, 6, 28, 124, 527, 2172, 8755, 34704, 135772]

        A finite-support Laurent outer also uses positive as well as
        inverse powers of the inner series, when the latter has a
        nonzero constant term::

            sage: from sage.rings.lazy_series_ring import LazyLaurentSeriesRing
            sage: z = LazyLaurentSeriesRing(QQ, 'z').gen()
            sage: h = Stream_cauchy_compose((z**-1+z)._coeff_stream,
            ....:                             (1+z)._coeff_stream, True)
            sage: [h[n] for n in (-1,0,1,2,3,4)]
            [0, 2, 0, 1, -1, 1]

        Requesting a negative degree directly also extends the positive
        powers first::

            sage: h = Stream_cauchy_compose((z+z**2+z**3)._coeff_stream,
            ....:                             (1+z)._coeff_stream, True)
            sage: [h.get_coefficient(n) for n in (-1,0,1,2)]
            [0, 3, 6, 4]
        """
        fv = self._left._approximate_order
        gv = self._right._approximate_order
        if _assume_positive_valuation([self._right], self._degree_f):
            K = self._degree_f
        else:
            K = n // max(gv, 1) + 1
        while len(self._pos_powers) < K:
            self._pos_powers.append(Stream_cauchy_mul(self._pos_powers[-1],
                                                      self._right,
                                                      self._is_sparse))
        if fv < 0:
            # the negative outer degrees use inverse powers of the
            # inner stream; None is a pad, so that the (-k)-th power
            # is at index k, and the 0-th entry is never used
            if not self._neg_powers:
                self._neg_powers = [None, Stream_cauchy_invert(self._right)]
            while len(self._neg_powers) < 1 - fv:
                self._neg_powers.append(Stream_cauchy_mul(self._neg_powers[-1],
                                                           self._neg_powers[1],
                                                           self._is_sparse))
        # Negative outer degrees use inverse powers of the inner
        # series, nonnegative degrees use its positive powers.  The
        # constant outer term, the 0-th power of the inner series, is
        # the multiplicative identity.
        ret = ZZ.sum(l * self._neg_powers[-k][n] for k in range(fv, 0)
                     if (l := self._left[k]))
        if not n and (l := self._left[0]):
            ret += l

        return ret + ZZ.sum(l * self._pos_powers[k][n] for k in range(1, K)
                            if (l := self._left[k]))


class Stream_compose_multi(Stream_inexact):
    r"""
    Return ``f`` composed by the tuple ``g`` of inner series.

    This is the multivariate composition `f(g_1, \dots, g_k)`.  The
    coefficients of the outer stream ``f`` are homogeneous polynomials,
    which are evaluated at the inner series by splitting them into
    their monomials and reading the corresponding products of powers
    of the inner series.

    INPUT:

    - ``f`` -- a :class:`Stream` whose coefficients are homogeneous
      polynomials

    - ``g`` -- a tuple of :class:`LazyModuleElement`, the inner series

    - ``is_sparse`` -- boolean

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_compose_multi
        sage: L.<a, b> = LazyPowerSeriesRing(QQ)
        sage: f = 1/(1-a-b)
        sage: h = Stream_compose_multi(f._coeff_stream, (a, b), True)
        sage: [h[n] for n in range(4)]
        [1, a + b, a^2 + 2*a*b + b^2, a^3 + 3*a^2*b + 3*a*b^2 + b^3]

        sage: h = Stream_compose_multi(f._coeff_stream, (a^2, b), True)
        sage: [h[n] for n in range(5)]
        [1, b, a^2 + b^2, 2*a^2*b + b^3, a^4 + 3*a^2*b^2 + b^4]

        An inner series of valuation 0 is only admissible when the
        outer series has finite support::

        sage: g = 1 + b
        sage: h = Stream_compose_multi(f._coeff_stream, (a, g), True)
        Traceback (most recent call last):
        ...
        ValueError: can only compose with a series of positive valuation, or of valuation zero if the outer series has finite support

        sage: f2 = L([1, a])
        sage: h = Stream_compose_multi(f2._coeff_stream, (a, g), True)
        sage: [h[n] for n in range(4)]
        [1, a, 0, 0]

        An uninitialized inner series is admissible; its constant term
        is read when a coefficient of the composition is computed::

        sage: A = L.undefined()
        sage: h = Stream_compose_multi(f._coeff_stream, (a, A), True)
        sage: A.define(1 + b)
        sage: h[0]
        Traceback (most recent call last):
        ...
        ValueError: can only compose with a series of positive valuation, or of valuation zero if the outer series has finite support

        sage: A = L.undefined()
        sage: h = Stream_compose_multi(f._coeff_stream, (a, A), True)
        sage: A.define(b)
        sage: [h[n] for n in range(3)]
        [1, a + b, a^2 + 2*a*b + b^2]
    """
    def __init__(self, f, g, is_sparse):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import Stream_compose_multi
            sage: L.<a, b> = LazyPowerSeriesRing(QQ)
            sage: f = 1/(1-a-b)
            sage: h = Stream_compose_multi(f._coeff_stream, (a, b), True)
            sage: TestSuite(h).run()
        """
        gs = tuple(g)
        self._degree_f = (f._degree
                          if isinstance(f, Stream_exact) and not f._constant
                          else None)
        _assume_positive_valuation([h._coeff_stream for h in gs],
                                  self._degree_f)
        self._stream = f  # a Stream object
        self._input = gs  # a tuple of LazyModuleElement
        self._coefficient_ring = gs[0].parent()._stream_coefficient_ring
        # the powers of the inner series, keyed by their exponent
        # tuple; the zero exponent is the multiplicative identity and
        # the exponents with a single 1 are the inner series
        # themselves, higher powers are created on demand
        zero = (0,) * len(gs)
        self._powers = {zero: gs[0].parent().one()}
        for i, h in enumerate(gs):
            self._powers[zero[:i] + (1,) + zero[i+1:]] = h
        super().__init__(is_sparse, False)

    def is_uninitialized(self):
        r"""
        Return whether an input stream is uninitialized.
        """
        return (self._stream.is_uninitialized()
                or any(h._coeff_stream.is_uninitialized()
                       for h in self._input))

    def __eq__(self, other):
        r"""
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_compose_multi
            sage: L.<a, b> = LazyPowerSeriesRing(QQ)
            sage: f = 1/(1-a-b)
            sage: h = Stream_compose_multi(f._coeff_stream, (a, b), True)
            sage: g = Stream_compose_multi(f._coeff_stream, (a, b), False)
            sage: h == g
            True
        """
        return (isinstance(other, type(self))
                and self._stream == other._stream
                and self._input == other._input)

    @lazy_attribute
    def _approximate_order(self):
        r"""
        Return a lower bound for the order of ``self``.

        TESTS::

            sage: from sage.data_structures.stream import Stream_compose_multi
            sage: L.<a, b> = LazyPowerSeriesRing(QQ)
            sage: f = (a+b)/(1-a-b)
            sage: h = Stream_compose_multi(f._coeff_stream, (a^2, b^2), True)
            sage: h._approximate_order
            2
        """
        return (self._stream._approximate_order
                * min(h._coeff_stream._approximate_order
                      for h in self._input))

    def _power(self, m):
        r"""
        Return the product of the powers of the inner series given by
        the exponent tuple ``m``, creating it if necessary.

        TESTS::

            sage: from sage.data_structures.stream import Stream_compose_multi
            sage: L.<a, b> = LazyPowerSeriesRing(QQ)
            sage: f = 1/(1-a-b)
            sage: h = Stream_compose_multi(f._coeff_stream, (a, b), True)
            sage: h._power((2, 1))[3]
            a^2*b
        """
        m = tuple(m)
        try:
            return self._powers[m]
        except KeyError:
            pass
        i = next(i for i, e in enumerate(m) if e)
        m0 = m[:i] + (m[i] - 1,) + m[i+1:]
        value = self._power(m0) * self._input[i]
        self._powers[m] = value
        return value

    def get_coefficient(self, n):
        r"""
        Return the ``n``-th coefficient of ``self``.
        """
        if _assume_positive_valuation([h._coeff_stream for h in self._input],
                                      self._degree_f):
            K = self._degree_f
        else:
            K = n // max(min(h._coeff_stream._approximate_order
                             for h in self._input), 1) + 1
        r = self._coefficient_ring.zero()
        zero_exp = (0,) * len(self._input)
        for k in range(K):
            c = self._stream[k]
            if not c:
                continue
            try:
                monomials = c.monomial_coefficients().items()
            except AttributeError:
                # a scalar coefficient is the constant monomial
                monomials = [(zero_exp, c)]
            for m, coeff in monomials:
                # the scalar multiplication is done in the parent of the
                # powers, so that the coefficients of the result are
                # homogeneous polynomials
                r += (coeff * self._power(m))[n]
        return r

    def input_streams(self):
        r"""
        Return the outer stream together with the power streams of the
        inner series.

        These are all the streams whose cached coefficients can become
        stale when an uninitialized stream is defined.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_compose_multi
            sage: from sage.rings.lazy_series_ring import LazyPowerSeriesRing
            sage: L = LazyPowerSeriesRing(QQ, ('a', 'b'))
            sage: a, b = L.gens()
            sage: f = 1/(1-a-b)
            sage: h = Stream_compose_multi(f._coeff_stream, (a, b), True)
            sage: h.input_streams() == ([f._coeff_stream]
            ....:                     + [p._coeff_stream for p in (L.one(), a, b)])
            True

        Cached powers are also returned, once created::

            sage: h[3]
            a^3 + 3*a^2*b + 3*a*b^2 + b^3
            sage: len(h.input_streams()) > 4
            True
        """
        return [self._stream] + [p._coeff_stream for p in self._powers.values()]


class Stream_plethysm(Stream_binary):
    r"""
    Return the plethysm of ``f`` composed by ``g``.

    This is the plethysm `f \circ g = f(g)` when `g` is an element of
    a ring of symmetric functions.

    INPUT:

    - ``f`` -- a :class:`Stream`
    - ``g`` -- a :class:`Stream` with positive order, unless ``f`` is
      of :class:`Stream_exact`
    - ``p`` -- the ring of powersum symmetric functions containing ``g``
    - ``ring`` -- the ring the result should be in
    - ``include`` -- list of variables to be treated as degree one
      elements instead of the default degree one elements
    - ``exclude`` -- list of variables to be excluded from the
      default degree one elements

    EXAMPLES::


        sage: from sage.data_structures.stream import Stream_function, Stream_plethysm
        sage: s = SymmetricFunctions(QQ).s()
        sage: p = SymmetricFunctions(QQ).p()
        sage: f = Stream_function(lambda n: s[n], True, 1)
        sage: g = Stream_function(lambda n: s[[1]*n], True, 1)
        sage: h = Stream_plethysm(f, g, True, p, s)
        sage: [h[i] for i in range(5)]
        [0,
         s[1],
         s[1, 1] + s[2],
         2*s[1, 1, 1] + s[2, 1] + s[3],
         3*s[1, 1, 1, 1] + 2*s[2, 1, 1] + s[2, 2] + s[3, 1] + s[4]]
        sage: u = Stream_plethysm(g, f, True, p, s)
        sage: [u[i] for i in range(5)]
        [0,
         s[1],
         s[1, 1] + s[2],
         s[1, 1, 1] + s[2, 1] + 2*s[3],
         s[1, 1, 1, 1] + s[2, 1, 1] + 3*s[3, 1] + 2*s[4]]

    This class also handles the plethysm of an exact stream with a
    stream of order `0`::


        sage: from sage.data_structures.stream import Stream_exact
        sage: f = Stream_exact([s[1]], order=1)
        sage: g = Stream_function(lambda n: s[n], True, 0)
        sage: r = Stream_plethysm(f, g, True, p, s)
        sage: [r[n] for n in range(3)]
        [s[], s[1], s[2]]

    TESTS:

    Check corner cases::


        sage: f0 = Stream_exact([p([])])
        sage: f1 = Stream_exact([p[1]], order=1)
        sage: f2 = Stream_exact([p[2]], order=2 )
        sage: f11 = Stream_exact([p[1,1]], order=2 )
        sage: r = Stream_plethysm(f0, f1, True, p, p); [r[n] for n in range(3)]
        [p[], 0, 0]
        sage: r = Stream_plethysm(f0, f2, True, p, p); [r[n] for n in range(3)]
        [p[], 0, 0]
        sage: r = Stream_plethysm(f0, f11, True, p, p); [r[n] for n in range(3)]
        [p[], 0, 0]

    Check that degree one elements are treated in the correct way::


        sage: R.<a1,a2,a11,b1,b21,b111> = QQ[]; p = SymmetricFunctions(R).p()
        sage: f_s = a1*p[1] + a2*p[2] + a11*p[1,1]
        sage: g_s = b1*p[1] + b21*p[2,1] + b111*p[1,1,1]
        sage: r_s = f_s(g_s)
        sage: f = Stream_exact([f_s.restrict_degree(k)
        ....:                   for k in range(f_s.degree()+1)])
        sage: g = Stream_exact([g_s.restrict_degree(k)
        ....:                   for k in range(g_s.degree()+1)])
        sage: r = Stream_plethysm(f, g, True, p, p)
        sage: r_s == sum(r[n] for n in range(2*(r_s.degree()+1)))
        True

        sage: r_s - f_s(g_s, include=[])
        (a2*b1^2-a2*b1)*p[2] + (a2*b111^2-a2*b111)*p[2, 2, 2] + (a2*b21^2-a2*b21)*p[4, 2]

        sage: r2 = Stream_plethysm(f, g, True, p, p, include=[])
        sage: r_s - sum(r2[n] for n in range(2*(r_s.degree()+1)))
        (a2*b1^2-a2*b1)*p[2] + (a2*b111^2-a2*b111)*p[2, 2, 2] + (a2*b21^2-a2*b21)*p[4, 2]
    """
    def __init__(self, f, g, is_sparse, p, ring, include=None, exclude=None):
        r"""
        Initialize ``self``.

        TESTS::


            sage: from sage.data_structures.stream import Stream_exact, Stream_function, Stream_plethysm
            sage: s = SymmetricFunctions(QQ).s()
            sage: p = SymmetricFunctions(QQ).p()
            sage: f = Stream_function(lambda n: s[n], True, 1)
            sage: g = Stream_function(lambda n: s[n-1,1], True, 2)
            sage: h = Stream_plethysm(f, g, True, p, p)

        Outer coefficients whose powersum expansion requires denominators
        are converted through the fraction field::

            sage: sz = SymmetricFunctions(ZZ).s()
            sage: pz = SymmetricFunctions(ZZ).p()
            sage: f = Stream_exact([sz[2]], order=2)
            sage: g = Stream_exact([pz[1]], order=1)
            sage: h = Stream_plethysm(f, g, True, pz, pz)
            sage: h[2]
            1/2*p[1, 1] + 1/2*p[2]
        """
        # the outer of a plethysm is a lazy symmetric function or
        # species, a graded series whose constant tail is zero, so
        # every exact stream has finite support
        self._degree_f = f._degree if isinstance(f, Stream_exact) else None
        _assume_positive_valuation([g], self._degree_f)

        self._basis = ring
        self._p = p
        R = self._basis.base_ring()
        self._degree_one = _variables_recursive(R, include=include, exclude=exclude)

        if HopfAlgebrasWithBasis(R).TensorProducts() in p.categories():
            # a tensor basis p reaching this single sort class either
            # composes a single sort outer, as the classical plethysm
            # does with a tensor valued inner, or comes from
            # Stream_plethysm_multi, whose factor plethysms have the
            # unit of the first tensor factor as their outer stream
            self._is_tensor = True
            # the outer stream is single sort, the inner tensor valued
            f = _to_powersum(f, p.tensor_factors()[0], is_sparse)
            g = _to_powersum(g, self._basis, is_sparse, is_tensor=True)
        else:
            self._is_tensor = False
            f = _to_powersum(f, p, is_sparse)
            g = _to_powersum(g, self._basis, is_sparse)
        self._powers = [g]  # a cache for the powers of g in the powersum basis
        self._stretched_streams = {}
        super().__init__(f, g, is_sparse)

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::


            sage: from sage.data_structures.stream import Stream_function, Stream_plethysm
            sage: p = SymmetricFunctions(QQ).p()
            sage: f = Stream_function(lambda n: p[n], True, 1)
            sage: h = Stream_plethysm(f, f, True, p, p)
            sage: h._approximate_order
            1
            sage: [h[i] for i in range(5)]
            [0, p[1], 2*p[2], 2*p[3], 3*p[4]]
        """
        # this is very likely not the true order
        return self._left._approximate_order * self._right._approximate_order

    def get_coefficient(self, n):
        r"""
        Return the coefficient of total degree ``n``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::


            sage: from sage.data_structures.stream import Stream_function, Stream_plethysm
            sage: s = SymmetricFunctions(QQ).s()
            sage: p = SymmetricFunctions(QQ).p()
            sage: f = Stream_function(lambda n: s[n], True, 1)
            sage: g = Stream_function(lambda n: s[[1]*n], True, 1)
            sage: h = Stream_plethysm(f, g, True, p, p)
            sage: s(h.get_coefficient(5))
            4*s[1, 1, 1, 1, 1] + 4*s[2, 1, 1, 1] + 2*s[2, 2, 1] + 2*s[3, 1, 1] + s[3, 2] + s[4, 1] + s[5]
            sage: [s(h.get_coefficient(i)) for i in range(6)]
            [0,
             s[1],
             s[1, 1] + s[2],
             2*s[1, 1, 1] + s[2, 1] + s[3],
             3*s[1, 1, 1, 1] + 2*s[2, 1, 1] + s[2, 2] + s[3, 1] + s[4],
             4*s[1, 1, 1, 1, 1] + 4*s[2, 1, 1, 1] + 2*s[2, 2, 1] + 2*s[3, 1, 1] + s[3, 2] + s[4, 1] + s[5]]

        An inner series of valuation 0 is only admissible when the
        outer series has finite support; then every outer degree
        contributes at every output degree::

            sage: from sage.data_structures.stream import Stream_exact, Stream_function, Stream_plethysm
            sage: p = SymmetricFunctions(QQ).p()
            sage: f = Stream_exact([p([1,1,1,1,1])], order=5)
            sage: g = Stream_function(lambda n: p([]) if n == 0 else p([n]), True, 0)
            sage: h = Stream_plethysm(f, g, True, p, p)
            sage: [h[n] for n in range(3)]
            [p[], 5*p[1], 10*p[1, 1] + 5*p[2]]

        A nonzero constant term of the inner series does not allow the
        bound to be truncated to the queried degree::

            sage: from sage.rings.lazy_series_ring import LazySymmetricFunctions
            sage: L = LazySymmetricFunctions(SymmetricFunctions(QQ).s())
            sage: f = L(SymmetricFunctions(QQ).s()([2,1]))
            sage: g = L(lambda n: SymmetricFunctions(QQ).s()([n])
            ....:       if n else SymmetricFunctions(QQ).s()([]), valuation=0)
            sage: C = f(g)
            sage: bounded = sum(SymmetricFunctions(QQ).s()([k]) for k in range(4))
            sage: all(C[n] == f.symmetric_function()(bounded).homogeneous_component(n)
            ....:     for n in range(4))
            True

        The same holds for an inner series defined implicitly: when
        its solution has a nonzero constant term, the plethysm is not
        defined, which only shows when a coefficient is computed::

            sage: L = LazySymmetricFunctions(SymmetricFunctions(QQ).p())
            sage: p = SymmetricFunctions(QQ).p()
            sage: F = L(lambda n: p[n])
            sage: A = L.undefined()
            sage: c = F(A)
            sage: L.define_implicitly([A], [A - p.one() - p[1]])
            sage: c[p.one()]
            Traceback (most recent call last):
            ...
            ValueError: can only compose with a series of positive valuation, or of valuation zero if the outer series has finite support
        """
        if _assume_positive_valuation([self._right], self._degree_f):
            K = self._degree_f
        else:
            K = n // max(self._right._approximate_order, 1) + 1

        return self._basis.sum(c * self._compute_product(n, la)
                               for k in range(self._left._approximate_order, K)
                               if (fk := self._left[k])  # fk might be int(0)
                               for la, c in fk)

    def _compute_product(self, n, la):
        r"""
        Compute the product ``p[la](self._right)`` in degree ``n``.

        EXAMPLES::


            sage: from sage.data_structures.stream import Stream_plethysm, Stream_exact, Stream_function, Stream_zero
            sage: s = SymmetricFunctions(QQ).s()
            sage: p = SymmetricFunctions(QQ).p()
            sage: f = Stream_exact([1]) # irrelevant for this test
            sage: g = Stream_exact([s[2], s[3]], 0, 4, 2)
            sage: h = Stream_plethysm(f, g, True, p, p)
            sage: A = h._compute_product(7, Partition([2, 1])); A
            1/12*p[2, 2, 1, 1, 1] + 1/4*p[2, 2, 2, 1] + 1/6*p[3, 2, 2]
             + 1/12*p[4, 1, 1, 1] + 1/4*p[4, 2, 1] + 1/6*p[4, 3]
            sage: A == p[2, 1](s[2] + s[3]).homogeneous_component(7)
            True


            sage: p2 = tensor([p, p])
            sage: f = Stream_exact([1]) # irrelevant for this test
            sage: g = Stream_function(lambda n: sum(tensor([p[k], p[n-k]])
            ....:                                   for k in range(n+1)), True, 1)
            sage: h = Stream_plethysm(f, g, True, p2, p2)
            sage: A = h._compute_product(7, Partition([2, 1]))
            sage: B = p[2, 1](sum(g[n] for n in range(7)))
            sage: B = p2.element_class(p2, {m: c for m, c in B
            ....:                           if sum(mu.size() for mu in m) == 7})
            sage: A == B
            True


            sage: f = Stream_exact([1]) # irrelevant for this test
            sage: g = Stream_function(lambda n: s[n], True, 0)
            sage: h = Stream_plethysm(f, g, True, p, p)
            sage: B = p[2, 2, 1](sum(p(s[i]) for i in range(7)))
            sage: all(h._compute_product(k, Partition([2, 2, 1]))
            ....:      == B.restrict_degree(k) for k in range(7))
            True
        """
        # This is the approximate order of the result
        rao = self._right._approximate_order
        ret_approx_order = rao * sum(la)
        ret = self._basis.zero()
        if n < ret_approx_order:
            return ret

        la_exp = la.to_exp()
        wgt = [i for i, m in enumerate(la_exp, 1) if m]
        exp = [m for m in la_exp if m]
        # the docstring of wt_int_vec_iter, i.e., iterator_fast,
        # states that the weights should be weakly decreasing
        wgt.reverse()
        exp.reverse()
        for k in wt_int_vec_iter(n - ret_approx_order, wgt):
            # prod does not short-cut zero, therefore
            # ret += prod(self._stretched(i, m)[rao * m + d]
            #             for i, m, d in zip(wgt, exp, k))
            # is expensive
            lf = []
            for i, m, d in zip(wgt, exp, k):
                f = self._stretched(i, m)[rao * m + d]
                if not f:
                    break
                lf.append(f)
            else:
                ret += prod(lf)

        return ret

    def _stretched(self, i, m):
        r"""
        Return the stream of the stretched powers ``p([i]*m)(g)``.

        Its ``d``-th coefficient is the degree ``i*d`` part of
        ``p([i]*m)(self._right)``, in terms of ``self._basis``.

        INPUT:

        - ``i``, ``m`` -- positive integers

        EXAMPLES::


            sage: from sage.data_structures.stream import Stream_plethysm, Stream_exact, Stream_function, Stream_zero
            sage: s = SymmetricFunctions(QQ).s()
            sage: p = SymmetricFunctions(QQ).p()
            sage: f = Stream_exact([1]) # irrelevant for this test
            sage: g = Stream_exact([s[2], s[3]], 0, 4, 2)
            sage: h = Stream_plethysm(f, g, True, p, p)
            sage: A = h._stretched(2, 3)[6]
            sage: A == p[2,2,2](s[2] + s[3]).homogeneous_component(12)
            True


            sage: p2 = tensor([p, p])
            sage: f = Stream_exact([1]) # irrelevant for this test
            sage: g = Stream_function(lambda n: sum(tensor([p[k], p[n-k]])
            ....:                                   for k in range(n+1)), True, 1)
            sage: h = Stream_plethysm(f, g, True, p2, p2)
            sage: A = h._stretched(2, 3)[6]
            sage: B = p[2,2,2](sum(g[n] for n in range(7)))     # long time
            sage: B = p2.element_class(p2, {m: c for m, c in B  # long time
            ....:                           if sum(mu.size() for mu in m) == 12})
            sage: A == B                        # long time
            True
        """
        # TODO: we should do lazy binary powering here
        while len(self._powers) < m:
            self._powers.append(Stream_cauchy_mul(self._powers[-1],
                                                  self._powers[0],
                                                  self._is_sparse))
        if (i, m) not in self._stretched_streams:
            def stretched(power_d, i=i):
                # power_d might be an integer and not a symmetric
                # function
                if power_d:
                    # _raise_variables(c, i, self._degree_one) cannot
                    # vanish because i is positive and c is nonzero
                    if self._is_tensor:
                        terms = {tuple(mu.stretch(i) for mu in mon):
                                 _raise_variables(c, i, self._degree_one)
                                 for mon, c in power_d}
                    else:
                        terms = {mon.stretch(i):
                                 _raise_variables(c, i, self._degree_one)
                                 for mon, c in power_d}
                    return self._basis(self._p.element_class(self._p, terms))
                return self._basis.zero()
            self._stretched_streams[(i, m)] = Stream_map_coefficients(
                self._powers[m-1], stretched, self._is_sparse)
        return self._stretched_streams[(i, m)]

    def input_streams(self):
        r"""
        Return the list of streams which are used to compute the
        coefficients of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_plethysm
            sage: s = SymmetricFunctions(QQ).s()
            sage: p = SymmetricFunctions(QQ).p()
            sage: f = Stream_function(lambda n: s[n], True, 1)
            sage: g = Stream_function(lambda n: s[n-1,1], True, 2)
            sage: h = Stream_plethysm(f, g, True, p, p)
            sage: len(h.input_streams())
            2
            sage: [h[i] for i in range(1, 5)]
            [0,
             1/2*p[1, 1] - 1/2*p[2],
             1/3*p[1, 1, 1] - 1/3*p[3],
             1/4*p[1, 1, 1, 1] + 1/4*p[2, 2] - 1/2*p[4]]
            sage: len(h.input_streams()) > 3
            True
        """
        return [self._left] + self._powers + list(self._stretched_streams.values())


class Stream_plethysm_multi(Stream_inexact):
    r"""
    Return the multisort plethysm of a tensor-valued outer stream.

    For a powersum monomial ``p[mu_0] # ... # p[mu_{r-1}]``, each
    tensor factor is composed with its corresponding argument.  These
    factors are then multiplied, with the degrees shared between the
    arguments by a Cauchy product.  Thus all powersum conversion,
    stretching, degree restriction, and dependency handling is delegated
    to :class:`Stream_plethysm`; no separate Adams convention is
    introduced here.

    INPUT:

    - ``f`` -- a stream whose coefficients belong to a tensor product of
      symmetric function algebras
    - ``gs`` -- tuple of streams, one for each tensor factor
    - ``is_sparse`` -- boolean
    - ``p`` -- the powersum basis of the result algebra
    - ``ring`` -- the basis in which the result is returned
    - ``p_outer`` -- the tensor powersum basis of the outer coefficients
    - ``include``, ``exclude`` -- lists of weight variables, forwarded
      to each factor plethysm

    EXAMPLES::

        sage: from sage.data_structures.stream import Stream_exact, Stream_plethysm_multi
        sage: p = SymmetricFunctions(QQ).p()
        sage: X = tensor([p[1], p[[]]])
        sage: Y = tensor([p[[]], p[1]])
        sage: f = Stream_exact([X+Y], order=1)
        sage: g = Stream_exact([p[1]], order=1)
        sage: h = Stream_plethysm_multi(f, (g, g), True, p, p,
        ....:                           p_outer=tensor([p, p]))
        sage: [h[n] for n in range(3)]
        [0, 2*p[1], 0]
        sage: X = tensor([p[1], p[[]]])
        sage: Y = tensor([p[[]], p[1]])
        sage: gx = Stream_exact([X], order=1)
        sage: gy = Stream_exact([Y], order=1)
        sage: H = Stream_plethysm_multi(f, (gx, gy), True,
        ....:                           tensor([p, p]), tensor([p, p]),
        ....:                           p_outer=tensor([p, p]))
        sage: H[1]
        p[] # p[1] + p[1] # p[]
    """
    def __init__(self, f, gs, is_sparse, p, ring, p_outer,
                 include=None, exclude=None):
        r"""
        Initialize the multisort plethysm.

        TESTS::

            sage: from sage.data_structures.stream import Stream_exact, Stream_function, Stream_plethysm_multi
            sage: p = SymmetricFunctions(QQ).p()
            sage: f = Stream_function(lambda n: tensor([p[n], p[[]]]), True, 0)
            sage: g0 = Stream_exact([p[[]]])
            sage: g = Stream_exact([p[1]], order=1)
            sage: Stream_plethysm_multi(f, (g0, g), True, p, p,
            ....:                     p_outer=tensor([p, p]))
            Traceback (most recent call last):
            ...
            ValueError: can only compose with a series of positive valuation, or of valuation zero if the outer series has finite support
        """
        from sage.categories.tensor import tensor
        gs = tuple(gs)
        if len(gs) != len(p_outer.tensor_factors()):
            raise ValueError("the number of arguments must match the outer tensor power")

        self._degree_f = f._degree if isinstance(f, Stream_exact) else None
        _assume_positive_valuation(list(gs), self._degree_f)

        self._basis = ring
        self._p = p
        self._arguments = gs

        self._left = _to_powersum(f, p_outer, is_sparse, is_tensor=True)
        if HopfAlgebrasWithBasis(p.base_ring()).TensorProducts() in p.categories():
            factor_basis = p.tensor_factors()[0]
        else:
            factor_basis = p
        unit = Stream_exact([factor_basis.one()])
        self._plethysms = tuple(
            Stream_plethysm(unit, g, is_sparse, p, ring,
                            include=include, exclude=exclude)
            for g in gs)
        super().__init__(is_sparse, False)

    def is_uninitialized(self):
        r"""
        Return whether an input stream is uninitialized.
        """
        return (self._left.is_uninitialized()
                or any(h.is_uninitialized() for h in self._plethysms))

    @lazy_attribute
    def _approximate_order(self):
        r"""
        Return a lower bound for the order.
        """
        return self._left._approximate_order * min(
            g._approximate_order for g in self._arguments)

    def get_coefficient(self, n):
        r"""
        Return the coefficient of total degree ``n``.
        """
        if _assume_positive_valuation(list(self._arguments),
                                      self._degree_f):
            K = self._degree_f
        else:
            K = n // max(min(g._approximate_order for g in self._arguments), 1) + 1
        return self._basis.sum(c * self._compute_product(n, tuple(la), 0, {})
                               for k in range(self._left._approximate_order, K)
                               if (fk := self._left[k])  # fk might be int(0)
                               for la, c in fk)

    def _compute_product(self, n, la, i, cache):
        r"""
        Return the product of the factors ``la[i:]`` in degree ``n``.
        """
        key = (n, i)
        try:
            return cache[key]
        except KeyError:
            pass
        if i == len(la):
            value = self._basis.zero() if n else self._basis.one()
        elif not la[i]:
            value = self._compute_product(n, la, i + 1, cache)
        else:
            orders = [self._plethysms[j]._right._approximate_order * sum(la[j])
                      for j in range(i, len(la)) if la[j]]
            if n < sum(orders):
                value = self._basis.zero()
            else:
                terms = []
                for k in range(orders[0], n - sum(orders[1:]) + 1):
                    left = self._plethysms[i]._compute_product(k, la[i])
                    if not left:
                        continue
                    right = self._compute_product(n - k, la, i + 1, cache)
                    if right:
                        terms.append(left * right)
                value = self._basis.sum(terms)
        cache[key] = value
        return value

    def input_streams(self):
        r"""
        Return the outer stream and each factor plethysm.

        The factor plethysms own the power and stretched power streams
        of their arguments, which are reachable through their own
        ``input_streams``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact, Stream_plethysm_multi
            sage: p = SymmetricFunctions(QQ).p()
            sage: X = tensor([p[1], p[[]]])
            sage: Y = tensor([p[[]], p[1]])
            sage: f = Stream_exact([X+Y], order=1)
            sage: g = Stream_exact([p[1]], order=1)
            sage: h = Stream_plethysm_multi(f, (g,g), True, p, p,
            ....:                           p_outer=tensor([p, p]))
            sage: len(h.input_streams())
            3
        """
        return [self._left] + list(self._plethysms)


#####################################################################
# Unary operations

class Stream_scalar(Stream_unary):
    """
    Base class for operators multiplying a coefficient stream by a
    scalar.

    INPUT:

    - ``series`` -- a :class:`Stream`
    - ``scalar`` -- a nonzero, non-one scalar
    - ``is_sparse`` -- boolean
    """
    def __init__(self, series, scalar, is_sparse):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import (Stream_rmul, Stream_function)
            sage: f = Stream_function(lambda n: -1, True, 0)
            sage: g = Stream_rmul(f, 3, True)
        """
        self._scalar = scalar
        assert scalar, "the scalar must not be equal to 0"
        assert scalar != 1, "the scalar must not be equal to 1"
        super().__init__(series, is_sparse, series._true_order)

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_rmul
            sage: f = Stream_function(lambda n: Zmod(6)(n), True, 2)
            sage: h = Stream_rmul(f, 3, True)  # indirect doctest
            sage: h._approximate_order
            2
            sage: [h[i] for i in range(5)]
            [0, 0, 0, 3, 0]
        """
        # this is not the true order, unless we have an integral domain
        return self._series._approximate_order

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function
            sage: from sage.data_structures.stream import Stream_rmul
            sage: a = Stream_function(lambda n: 2*n, False, 1)
            sage: f = Stream_rmul(a, 2, True)
            sage: hash(f) == hash(f)
            True
        """
        return hash((type(self), self._series, self._scalar))

    def __eq__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function
            sage: from sage.data_structures.stream import Stream_rmul, Stream_lmul
            sage: a = Stream_function(lambda n: 2*n, False, 1)
            sage: b = Stream_function(lambda n: n, False, 1)
            sage: f = Stream_rmul(a, 2, True)
            sage: f == Stream_rmul(b, 2, True)
            False
            sage: f == Stream_rmul(a, 2, False)
            True
            sage: f == Stream_rmul(a, 3, True)
            False
            sage: f == Stream_lmul(a, 3, True)
            False
        """
        return (isinstance(other, type(self)) and self._series == other._series
                and self._scalar == other._scalar)

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_rmul, Stream_function)
            sage: f = Stream_function(lambda n: n, True, 1)
            sage: g = Stream_rmul(f, 2, True)
            sage: g.is_nonzero()
            False

            sage: from sage.data_structures.stream import Stream_cauchy_invert
            sage: fi = Stream_cauchy_invert(f)
            sage: g = Stream_rmul(fi, 2, True)
            sage: g.is_nonzero()
            True
        """
        return self._series.is_nonzero()


class Stream_rmul(Stream_scalar):
    """
    Operator for multiplying a coefficient stream with a scalar
    as ``scalar * self``.

    INPUT:

    - ``series`` -- a :class:`Stream`
    - ``scalar`` -- a nonzero, non-one scalar

    EXAMPLES::


        sage: from sage.data_structures.stream import (Stream_rmul, Stream_function)
        sage: W = algebras.DifferentialWeyl(QQ, names=('x',))
        sage: x, dx = W.gens()
        sage: f = Stream_function(lambda n: x^n, True, 1)
        sage: g = Stream_rmul(f, dx, True)
        sage: [g[i] for i in range(5)]
        [0, x*dx + 1, x^2*dx + 2*x, x^3*dx + 3*x^2, x^4*dx + 4*x^3]
    """
    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_rmul, Stream_function)
            sage: f = Stream_function(lambda n: n, True, 1)
            sage: g = Stream_rmul(f, 3, True)
            sage: g.get_coefficient(5)
            15
            sage: [g.get_coefficient(i) for i in range(10)]
            [0, 3, 6, 9, 12, 15, 18, 21, 24, 27]
        """
        return self._scalar * self._series[n]


class Stream_lmul(Stream_scalar):
    """
    Operator for multiplying a coefficient stream with a scalar
    as ``self * scalar``.

    INPUT:

    - ``series`` -- a :class:`Stream`
    - ``scalar`` -- a nonzero, non-one scalar

    EXAMPLES::


        sage: from sage.data_structures.stream import (Stream_lmul, Stream_function)
        sage: W = algebras.DifferentialWeyl(QQ, names=('x',))
        sage: x, dx = W.gens()
        sage: f = Stream_function(lambda n: x^n, True, 1)
        sage: g = Stream_lmul(f, dx, True)
        sage: [g[i] for i in range(5)]
        [0, x*dx, x^2*dx, x^3*dx, x^4*dx]
    """
    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_lmul, Stream_function)
            sage: f = Stream_function(lambda n: n, True, 1)
            sage: g = Stream_lmul(f, 3, True)
            sage: g.get_coefficient(5)
            15
            sage: [g.get_coefficient(i) for i in range(10)]
            [0, 3, 6, 9, 12, 15, 18, 21, 24, 27]
        """
        return self._series[n] * self._scalar


class Stream_neg(Stream_unary):
    """
    Operator for negative of the stream.

    INPUT:

    - ``series`` -- a :class:`Stream`

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_neg, Stream_function)
        sage: f = Stream_function(lambda n: 1, True, 1)
        sage: g = Stream_neg(f, True)
        sage: [g[i] for i in range(10)]
        [0, -1, -1, -1, -1, -1, -1, -1, -1, -1]
    """
    # TODO: maybe we should just inherit from `Stream` instead of
    # inheriting from `Stream_unary` and do not create a copy of the
    # cache
    def __init__(self, series, is_sparse):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import (Stream_neg, Stream_function)
            sage: f = Stream_function(lambda n: -1, True, 0)
            sage: g = Stream_neg(f, True)
        """
        super().__init__(series, is_sparse)
        self._true_order = self._series._true_order

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_neg
            sage: f = Stream_function(lambda n: Zmod(6)(n), True, 2)
            sage: h = Stream_neg(f, True)
            sage: h._approximate_order
            2
            sage: [h[i] for i in range(5)]
            [0, 0, 4, 3, 2]
        """
        # this is the true order, if self._series._true_order
        return self._series._approximate_order

    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_neg, Stream_function)
            sage: f = Stream_function(lambda n: n, True, 1)
            sage: g = Stream_neg(f, True)
            sage: g.get_coefficient(5)
            -5
            sage: [g.get_coefficient(i) for i in range(10)]
            [0, -1, -2, -3, -4, -5, -6, -7, -8, -9]
        """
        return -self._series[n]

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_neg, Stream_function)
            sage: f = Stream_function(lambda n: n, True, 1)
            sage: g = Stream_neg(f, True)
            sage: g.is_nonzero()
            False

            sage: from sage.data_structures.stream import Stream_cauchy_invert
            sage: fi = Stream_cauchy_invert(f)
            sage: g = Stream_neg(fi, True)
            sage: g.is_nonzero()
            True
        """
        return self._series.is_nonzero()


class Stream_cauchy_invert(Stream_unary):
    """
    Operator for multiplicative inverse of the stream.

    INPUT:

    - ``series`` -- a :class:`Stream`
    - ``approximate_order`` -- ``None``, or a lower bound on the
      order of the resulting stream

    Instances of this class are always dense, because of mathematical
    necessities.

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_cauchy_invert, Stream_function)
        sage: f = Stream_function(lambda n: 1, True, 1)
        sage: g = Stream_cauchy_invert(f)
        sage: [g[i] for i in range(10)]
        [-1, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    """
    def __init__(self, series, approximate_order=None):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import (Stream_cauchy_invert, Stream_exact)
            sage: f = Stream_exact([1, -1])
            sage: g = Stream_cauchy_invert(f)
        """
        super().__init__(series, False)
        if approximate_order is not None:
            self._approximate_order = approximate_order
        self._zero = ZZ.zero()

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_cauchy_invert
            sage: f = Stream_function(lambda n: GF(7)(n), True, 0)
            sage: [f[i] for i in range(5)]
            [0, 1, 2, 3, 4]
            sage: h = Stream_cauchy_invert(f)
            sage: h._approximate_order
            -1
            sage: [h[i] for i in range(-2, 5)]
            [0, 1, 5, 1, 0, 0, 0]

        An undefined stream is not reported as a nonexistent inverse::

            sage: from sage.rings.lazy_series_ring import LazyPowerSeriesRing
            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: A = L.undefined()
            sage: h = Stream_cauchy_invert(A._coeff_stream)
            sage: h._approximate_order
            Traceback (most recent call last):
            ...
            ValueError: stream is not yet defined
        """
        try:
            return -self._series.order()
        except ValueError:
            if self._series.is_uninitialized():
                # the order of the inverse of a series whose stream is
                # not yet defined cannot be computed; do not mask this
                # error as a nonexistent inverse
                raise
            raise ValueError("inverse does not exist")
        except RecursionError:
            raise ValueError("inverse does not exist")

    @lazy_attribute
    def _ainv(self):
        r"""
        The inverse of the leading coefficient.

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_cauchy_invert, Stream_exact)
            sage: f = Stream_exact([2, -3])
            sage: g = Stream_cauchy_invert(f)
            sage: g._ainv
            1/2

            sage: f = Stream_exact([Zmod(6)(5)], constant=2)
            sage: g = Stream_cauchy_invert(f)
            sage: g._ainv
            5
        """
        v = self._series.order()
        try:
            return self._series[v].inverse_of_unit()
        except ArithmeticError:
            return ~self._series[v]

    def iterate_coefficients(self):
        """
        A generator for the coefficients of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_cauchy_invert, Stream_function)
            sage: f = Stream_function(lambda n: n^2, False, 1)
            sage: g = Stream_cauchy_invert(f)
            sage: n = g.iterate_coefficients()
            sage: [next(n) for i in range(10)]
            [1, -4, 7, -8, 8, -8, 8, -8, 8, -8]
        """
        yield self._ainv
        # This is the true order, which is computed in self._ainv
        v = self._approximate_order
        n = 0  # Counts the number of places from v.
        # Note that the first entry of the cache will correspond to
        # z^v, when the stream corresponds to a Laurent series.

        while True:
            n += 1
            c = self._zero
            m = min(len(self._cache), n)
            for k in range(m):
                l = self._cache[k]
                if l:
                    c += l * self._series[n - v - k]
            for k in range(v+m, v+n):
                l = self[k]
                if l:
                    c += l * self._series[n - k]
            yield -c * self._ainv

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        An assumption of this class is that it is nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_cauchy_invert, Stream_function)
            sage: f = Stream_function(lambda n: n^2, False, 1)
            sage: g = Stream_cauchy_invert(f)
            sage: g.is_nonzero()
            True
        """
        return True


class Stream_dirichlet_invert(Stream_unary):
    r"""
    Operator for inverse with respect to Dirichlet convolution of the stream.

    INPUT:

    - ``series`` -- a :class:`Stream`

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_dirichlet_invert, Stream_function)
        sage: f = Stream_function(lambda n: 1, True, 1)
        sage: g = Stream_dirichlet_invert(f, True)
        sage: [g[i] for i in range(10)]
        [0, 1, -1, -1, 0, -1, 1, -1, 0, 0]
        sage: [moebius(i) for i in range(10)]                                           # needs sage.libs.pari
        [0, 1, -1, -1, 0, -1, 1, -1, 0, 0]
    """
    def __init__(self, series, is_sparse):
        """
        Initialize.

        TESTS::

            sage: from sage.data_structures.stream import (Stream_exact, Stream_dirichlet_invert)
            sage: f = Stream_exact([0, 0], constant=1)
            sage: g = Stream_dirichlet_invert(f, True)
            sage: g[1]
            Traceback (most recent call last):
            ...
            ZeroDivisionError: the Dirichlet inverse only exists if the coefficient with index 1 is nonzero
        """
        super().__init__(series, is_sparse)
        self._zero = ZZ.zero()

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_dirichlet_invert
            sage: f = Stream_function(lambda n: QQ(n), True, 1)
            sage: h = Stream_dirichlet_invert(f, True)
            sage: h._approximate_order
            1
            sage: [h[i] for i in range(5)]
            [0, 1, -2, -3, 0]
        """
        # this is the true order, but we want to check first
        if self._series._approximate_order > 1:
            raise ZeroDivisionError("the Dirichlet inverse only exists if the "
                                    "coefficient with index 1 is nonzero")
        self._true_order = True
        return 1

    @lazy_attribute
    def _ainv(self):
        """
        The inverse of the leading coefficient.

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_exact, Stream_dirichlet_invert)
            sage: f = Stream_exact([0, 3], constant=2)
            sage: g = Stream_dirichlet_invert(f, True)
            sage: g._ainv
            1/3

            sage: f = Stream_exact([Zmod(6)(5)], constant=2, order=1)
            sage: g = Stream_dirichlet_invert(f, True)
            sage: g._ainv
            5
        """
        try:
            return self._series[1].inverse_of_unit()
        except ArithmeticError:
            return ~self._series[1]

    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_exact, Stream_dirichlet_invert)
            sage: f = Stream_exact([0, 3], constant=2)
            sage: g = Stream_dirichlet_invert(f, True)
            sage: g.get_coefficient(6)
            2/27
            sage: [g[i] for i in range(8)]
            [0, 1/3, -2/9, -2/9, -2/27, -2/9, 2/27, -2/9]
        """
        if n == 1:
            return self._ainv
        # TODO: isn't self[k] * l and l * self[k] the same here?
        c = ZZ.sum(self[k] * l for k in divisors(n)
                   if (k < n
                       and (l := self._series[n // k])))
        return -c * self._ainv


class Stream_map_coefficients(Stream_unary):
    r"""
    The stream with ``function`` applied to each nonzero coefficient
    of ``series``.

    INPUT:

    - ``series`` -- a :class:`Stream`
    - ``function`` -- a function that modifies the elements of the stream

    .. NOTE::

        We assume for equality that ``function`` is a function in the
        mathematical sense.

    EXAMPLES::

        sage: from sage.data_structures.stream import (Stream_map_coefficients, Stream_function)
        sage: f = Stream_function(lambda n: 1, True, 1)
        sage: g = Stream_map_coefficients(f, lambda n: -n, True)
        sage: [g[i] for i in range(10)]
        [0, -1, -1, -1, -1, -1, -1, -1, -1, -1]
    """
    def __init__(self, series, function, is_sparse, approximate_order=None, true_order=False):
        """
        Initialize ``self``.

        TESTS::

            sage: from sage.data_structures.stream import (Stream_map_coefficients, Stream_function)
            sage: f = Stream_function(lambda n: -1, True, 0)
            sage: g = Stream_map_coefficients(f, lambda n: n + 1, True)
            sage: TestSuite(g).run(skip='_test_pickling')
        """
        self._function = function
        super().__init__(series, is_sparse, true_order)
        if approximate_order is not None:
            self._approximate_order = approximate_order

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_map_coefficients
            sage: f = Stream_function(lambda n: Zmod(6)(n), True, 2)
            sage: h = Stream_map_coefficients(f, lambda c: 3*c, True)
            sage: h._approximate_order
            2
            sage: [h[i] for i in range(5)]
            [0, 0, 0, 3, 0]
        """
        # this is not the true order
        return self._series._approximate_order

    def get_coefficient(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        INPUT:

        - ``n`` -- integer; the degree for the coefficient

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_map_coefficients, Stream_function)
            sage: f = Stream_function(lambda n: n, True, -1)
            sage: g = Stream_map_coefficients(f, lambda n: n^2 + 1, True)
            sage: g.get_coefficient(5)
            26
            sage: [g.get_coefficient(i) for i in range(-1, 10)]
            [2, 0, 2, 5, 10, 17, 26, 37, 50, 65, 82]

            sage: R.<x,y> = ZZ[]
            sage: f = Stream_function(lambda n: n, True, -1)
            sage: g = Stream_map_coefficients(f, lambda n: R(n).degree() + 1, True)
            sage: [g.get_coefficient(i) for i in range(-1, 3)]
            [1, 0, 1, 1]
        """
        c = self._series[n]
        if c:
            return self._function(c)
        return c

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_map_coefficients, Stream_function)
            sage: f = Stream_function(lambda n: -1, True, 0)
            sage: g = Stream_map_coefficients(f, lambda n: n + 1, True)
            sage: hash(g) == hash(g)
            True
        """
        # We don't hash the function as it might not be hashable.
        return hash((type(self), self._series))

    def __eq__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_map_coefficients, Stream_function)
            sage: f = Stream_function(lambda n: -1, True, 0)
            sage: def plus_one(n): return n + 1
            sage: g = Stream_map_coefficients(f, plus_one, True)
            sage: g == f
            False
            sage: g == Stream_map_coefficients(f, lambda n: n + 1, True)
            False
        """
        return (isinstance(other, type(self)) and self._series == other._series
                and self._function == other._function)


class Stream_shift(Stream):
    """
    Operator for shifting a nonzero, non-exact stream.

    Instances of this class share the cache with its input stream.

    INPUT:

    - ``series`` -- a :class:`Stream`
    - ``shift`` -- integer
    """
    def __init__(self, series, shift):
        """
        Initialize ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_shift
            sage: from sage.data_structures.stream import Stream_function
            sage: h = Stream_function(lambda n: n, True, -5)
            sage: M = Stream_shift(h, 2)
            sage: TestSuite(M).run(skip='_test_pickling')
        """
        self._series = series
        self._shift = shift
        super().__init__(series._true_order)

    def input_streams(self):
        r"""
        Return the input stream of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_shift
            sage: f = Stream_function(lambda n: n, True, 0)
            sage: s = Stream_shift(f, -1)
            sage: s.input_streams()[0] is f
            True
        """
        return [self._series]

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_shift
            sage: f = Stream_function(lambda n: Zmod(6)(n), True, 2)
            sage: h = Stream_shift(f, -2)
            sage: h._approximate_order
            0
            sage: [h[i] for i in range(5)]
            [2, 3, 4, 5, 0]
        """
        # this is the true order, if self._series._true_order
        return self._series._approximate_order + self._shift

    def order(self):
        r"""
        Return the order of ``self``, which is the minimum index
        ``n`` such that ``self[n]`` is nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_shift
            sage: s = Stream_shift(Stream_function(lambda n: n, True, 0), 2)
            sage: s.order()
            3
        """
        return self._series.order() + self._shift

    def __getitem__(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_shift
            sage: from sage.data_structures.stream import Stream_function
            sage: F = Stream_function(lambda n: n, False, 1)
            sage: M = Stream_shift(F, 2)
            sage: [F[i] for i in range(6)]
            [0, 1, 2, 3, 4, 5]
            sage: [M[i] for i in range(6)]
            [0, 0, 0, 1, 2, 3]
        """
        return self._series[n - self._shift]

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_shift
            sage: from sage.data_structures.stream import Stream_function
            sage: F = Stream_function(lambda n: n, False, 1)
            sage: M = Stream_shift(F, 2)
            sage: hash(M) == hash(M)
            True
        """
        return hash((type(self), self._series))

    def __eq__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_shift
            sage: from sage.data_structures.stream import Stream_function
            sage: F = Stream_function(lambda n: 1, False, 1)
            sage: M2 = Stream_shift(F, 2)
            sage: M3 = Stream_shift(F, 3)
            sage: M2 == M3
            False
            sage: M2 == Stream_shift(F, 2)
            True
        """
        return (isinstance(other, type(self))
                and self._shift == other._shift
                and self._series == other._series)

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        An assumption of this class is that it is nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import (Stream_cauchy_invert, Stream_function)
            sage: f = Stream_function(lambda n: n^2, False, 1)
            sage: g = Stream_cauchy_invert(f)
            sage: g.is_nonzero()
            True
        """
        return self._series.is_nonzero()

    def is_uninitialized(self):
        """
        Return ``True`` if ``self`` is an uninitialized stream.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_uninitialized, Stream_shift
            sage: C = Stream_uninitialized(0)
            sage: S = Stream_shift(C, 5)
            sage: S.is_uninitialized()
            True
        """
        return self._series.is_uninitialized()


class Stream_truncated(Stream_unary):
    """
    Operator for shifting a nonzero, non-exact stream that has
    been shifted below its minimal valuation.

    Instances of this class share the cache with its input stream.

    INPUT:

    - ``series`` -- a :class:`Stream_inexact`
    - ``shift`` -- integer
    - ``minimal_valuation`` -- integer; this is also the approximate order
    """
    def __init__(self, series, shift, minimal_valuation):
        """
        Initialize ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_truncated
            sage: def fun(n): return 1 if ZZ(n).is_power_of(2) else 0
            sage: s = Stream_truncated(Stream_function(fun, True, 0), -5, 0)
            sage: TestSuite(s).run(skip='_test_pickling')
            sage: s = Stream_truncated(Stream_function(fun, False, 0), -5, 0)
            sage: TestSuite(s).run(skip='_test_pickling')

        Verify that we have used the cache to see if we can get the
        true order at initialization::

            sage: f = Stream_function(fun, True, 0)
            sage: [f[i] for i in range(10)]
            [0, 1, 1, 0, 1, 0, 0, 0, 1, 0]
            sage: f._cache
            {1: 1, 2: 1, 3: 0, 4: 1, 5: 0, 6: 0, 7: 0, 8: 1, 9: 0}
            sage: s = Stream_truncated(f, -5, 0)
            sage: s._true_order
            True
            sage: s._approximate_order
            3
            sage: f = Stream_function(fun, False, 0)
            sage: [f[i] for i in range(10)]
            [0, 1, 1, 0, 1, 0, 0, 0, 1, 0]
            sage: f._cache
            [1, 1, 0, 1, 0, 0, 0, 1, 0]
            sage: s = Stream_truncated(f, -5, 0)
            sage: s._true_order
            True
            sage: s._approximate_order
            3
        """
        super().__init__(series, series._is_sparse, False)
        assert isinstance(series, (Stream_inexact, Stream_uninitialized))
        # We share self._series._cache but not self._series._approximate order
        # self._approximate_order cannot be updated by self._series.__getitem__
        self._cache = series._cache
        self._shift = shift
        ao = minimal_valuation
        # Try to find the true order based on the values already computed
        if self._is_sparse:
            ao -= shift
            while ao in self._cache:
                if self._cache[ao]:
                    self._true_order = True
                    break
                ao += 1
            ao += shift
        else:
            start = ao - (series._approximate_order + shift)
            for val in self._cache[start:]:
                if val:
                    self._true_order = True
                    break
                ao += 1
        self._approximate_order = ao

    def __getitem__(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_truncated
            sage: def fun(n): return 1 if ZZ(n).is_power_of(2) else 0
            sage: s = Stream_truncated(Stream_function(fun, True, 0), -5, 0)
            sage: [s[i] for i in range(10)]
            [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]
            sage: s._approximate_order
            3
            sage: s._true_order
            True
            sage: s = Stream_truncated(Stream_function(fun, False, 0), -5, 0)
            sage: s[10]
            0
            sage: s._approximate_order
            3
            sage: s._true_order
            True
        """
        if n < self._approximate_order:
            return ZZ.zero()
        ret = self._series[n-self._shift]
        if not self._true_order:
            if self._is_sparse:
                ao = self._approximate_order - self._shift
                while ao in self._cache:
                    if self._cache[ao]:
                        self._true_order = True
                        break
                    ao += 1
                self._approximate_order = ao + self._shift
            else:  # dense case
                offset = self._series._approximate_order + self._shift
                start = self._approximate_order - offset
                for val in self._cache[start:]:
                    if val:
                        self._true_order = True
                        break
                    self._approximate_order += 1
        return ret

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_truncated
            sage: def fun(n): return 1 if ZZ(n).is_power_of(2) else 0
            sage: s = Stream_truncated(Stream_function(fun, True, 0), -5, 0)
            sage: hash(s) == hash(s)
            True
        """
        return hash((type(self), self._series))

    def __eq__(self, other):
        """
        Test equality.

        INPUT:

        - ``other`` -- a stream of coefficients

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_truncated
            sage: def fun(n): return 1 if ZZ(n).is_power_of(2) else 0
            sage: f = Stream_function(fun, True, 0)
            sage: sm5 = Stream_truncated(f, -5, 0)
            sage: sm2 = Stream_truncated(f, -2, 0)
            sage: sm2 == sm5
            False
            sage: sm5 == Stream_truncated(f, -5, 0)
            True
        """
        # We assume that comparisons of this class are done only by elements in
        #    a common ring; in particular, the minimum order will be the same.
        return (isinstance(other, type(self)) and self._shift == other._shift
                and self._series == other._series)

    def order(self):
        """
        Return the order of ``self``, which is the minimum index ``n`` such
        that ``self[n]`` is nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_truncated
            sage: def fun(n): return 1 if ZZ(n).is_power_of(2) else 0
            sage: s = Stream_truncated(Stream_function(fun, True, 0), -5, 0)
            sage: s.order()
            3
            sage: s = Stream_truncated(Stream_function(fun, False, 0), -5, 0)
            sage: s.order()
            3

        Check that it also worked properly with the cache partially filled::

            sage: f = Stream_function(fun, True, 0)
            sage: dummy = [f[i] for i in range(10)]
            sage: s = Stream_truncated(f, -5, 0)
            sage: s.order()
            3
            sage: f = Stream_function(fun, False, 0)
            sage: dummy = [f[i] for i in range(10)]
            sage: s = Stream_truncated(f, -5, 0)
            sage: s.order()
            3
        """
        if self._true_order:
            return self._approximate_order
        if self._is_sparse:
            n = self._approximate_order
            cache = self._series._cache
            while True:
                if n - self._shift in cache:
                    if cache[n-self._shift]:
                        self._approximate_order = n
                        self._true_order = True
                        return n
                elif self[n]:
                    return n
                n += 1
        # dense case
        return super().order()

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_truncated
            sage: def fun(n): return 1 if ZZ(n).is_power_of(2) else 0
            sage: f = Stream_function(fun, False, 0)
            sage: [f[i] for i in range(4)]
            [0, 1, 1, 0]
            sage: f._cache
            [1, 1, 0]
            sage: s = Stream_truncated(f, -5, 0)
            sage: s.is_nonzero()
            False
            sage: [f[i] for i in range(7,10)]  # updates the cache of s
            [0, 1, 0]
            sage: s.is_nonzero()
            True

            sage: f = Stream_function(fun, True, 0)
            sage: [f[i] for i in range(4)]
            [0, 1, 1, 0]
            sage: f._cache
            {1: 1, 2: 1, 3: 0}
            sage: s = Stream_truncated(f, -5, 0)
            sage: s.is_nonzero()
            False
            sage: [f[i] for i in range(7,10)]  # updates the cache of s
            [0, 1, 0]
            sage: s.is_nonzero()
            True
        """
        if self._is_sparse:
            return any(c for n, c in self._series._cache.items()
                       if n + self._shift >= self._approximate_order)
        offset = self._series._approximate_order + self._shift
        start = self._approximate_order - offset
        return any(self._cache[start:])


class Stream_derivative(Stream_unary):
    """
    Operator for taking derivatives of a non-exact stream.

    Instances of this class share the cache with its input stream.

    INPUT:

    - ``series`` -- a :class:`Stream`
    - ``shift`` -- positive integer
    - ``is_sparse`` -- boolean
    """
    def __init__(self, series, shift, is_sparse):
        """
        Initialize ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact, Stream_derivative
            sage: f = Stream_exact([1,2,3])
            sage: f2 = Stream_derivative(f, 2, True)
            sage: TestSuite(f2).run()
        """
        self._shift = shift
        super().__init__(series, is_sparse, False)

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_derivative
            sage: f = Stream_function(lambda n: Zmod(6)(n), True, 2)
            sage: h = Stream_derivative(f, 3, True)
            sage: h._approximate_order
            0
            sage: [h[i] for i in range(5)]
            [0, 0, 0, 0, 0]
        """
        # this is not the true order, unless multiplying by an
        # integer cannot give 0
        if 0 <= self._series._approximate_order <= self._shift:
            return 0
        return self._series._approximate_order - self._shift

    def __getitem__(self, n):
        """
        Return the ``n``-th coefficient of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_derivative
            sage: f = Stream_function(lambda n: 1/n if n else 0, True, -2)
            sage: [f[i] for i in range(-5, 3)]
            [0, 0, 0, -1/2, -1, 0, 1, 1/2]
            sage: f2 = Stream_derivative(f, 2, True)
            sage: [f2[i] for i in range(-5, 3)]
            [0, -3, -2, 0, 0, 1, 2, 3]

            sage: f = Stream_function(lambda n: 1/n, True, 2)
            sage: [f[i] for i in range(-1, 4)]
            [0, 0, 0, 1/2, 1/3]
            sage: f2 = Stream_derivative(f, 3, True)
            sage: [f2[i] for i in range(-1, 4)]
            [0, 2, 6, 12, 20]
        """
        return (ZZ.prod(range(n + 1, n + self._shift + 1))
                * self._series[n + self._shift])

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function
            sage: from sage.data_structures.stream import Stream_derivative
            sage: a = Stream_function(lambda n: 2*n, False, 1)
            sage: f = Stream_derivative(a, 1, True)
            sage: g = Stream_derivative(a, 2, True)
            sage: hash(f) == hash(f)
            True
            sage: hash(f) == hash(g)
            False
        """
        return hash((type(self), self._series, self._shift))

    def __eq__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function
            sage: from sage.data_structures.stream import Stream_derivative
            sage: a = Stream_function(lambda n: 2*n, False, 1)
            sage: f = Stream_derivative(a, 1, True)
            sage: g = Stream_derivative(a, 2, True)
            sage: f == g
            False
            sage: f == Stream_derivative(a, 1, True)
            True
        """
        return (isinstance(other, type(self))
                and self._shift == other._shift
                and self._series == other._series)

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact, Stream_derivative
            sage: f = Stream_exact([1,2])
            sage: Stream_derivative(f, 1, True).is_nonzero()
            True
            sage: Stream_derivative(f, 2, True).is_nonzero() # it might be nice if this gave False
            True
        """
        return self._series.is_nonzero()


class Stream_integral(Stream_unary):
    """
    Operator for taking integrals of a non-exact stream.

    INPUT:

    - ``series`` -- a :class:`Stream`
    - ``integration_constants`` -- list of integration constants
    - ``is_sparse`` -- boolean
    """
    def __init__(self, series, integration_constants, is_sparse):
        """
        Initialize ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_exact, Stream_integral
            sage: f = Stream_exact([1, 2, 3])
            sage: f2 = Stream_integral(f, [-2], True)
            sage: TestSuite(f2).run()
        """
        self._shift = len(integration_constants)
        self._integration_constants = tuple(integration_constants)
        super().__init__(series, is_sparse, False)

    @lazy_attribute
    def _approximate_order(self):
        """
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_integral
            sage: f = Stream_function(lambda n: (n+1)*(n+2), True, 2)
            sage: h = Stream_integral(f, [0, 0], True)
            sage: h._approximate_order
            0
            sage: [h[i] for i in range(10)]
            [0, 0, 0, 0, 1, 1, 1, 1, 1, 1]
            sage: h._approximate_order
            4
        """
        # this is generally not the true order
        return min(self._series._approximate_order + self._shift, 0)

    def get_coefficient(self, n):
        r"""
        Return the ``n``-th coefficient of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_integral
            sage: f = Stream_function(lambda n: n + 1, True, -3)
            sage: [f[i] for i in range(-3, 4)]
            [-2, -1, 0, 1, 2, 3, 4]
            sage: f2 = Stream_integral(f, [0], True)
            sage: [f2.get_coefficient(i) for i in range(-3, 5)]
            [0, 1, 1, 0, 1, 1, 1, 1]

            sage: f = Stream_function(lambda n: (n + 1)*(n+2), True, 2)
            sage: [f[i] for i in range(-1, 4)]
            [0, 0, 0, 12, 20]
            sage: f2 = Stream_integral(f, [-1, -1, -1], True)
            sage: [f2.get_coefficient(i) for i in range(-1, 7)]
            [0, -1, -1, -1/2, 0, 0, 1/5, 1/6]
        """
        if 0 <= n < self._shift:
            return (self._integration_constants[n] / ZZ.prod(range(2, n + 1)))
        return (self._series[n - self._shift] /
                ZZ.prod(range(n - self._shift + 1, n + 1)))

    def __hash__(self):
        """
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_integral
            sage: a = Stream_function(lambda n: 2*n, False, 1)
            sage: f = Stream_integral(a, [0, 1], True)
            sage: g = Stream_integral(a, [0, 2], True)
            sage: hash(f) == hash(f)
            True
            sage: hash(f) == hash(g)
            False
        """
        return hash((type(self), self._series, self._integration_constants))

    def __eq__(self, other):
        """
        Return whether ``self`` and ``other`` are known to be equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_integral
            sage: a = Stream_function(lambda n: 2*n, False, 1)
            sage: f = Stream_integral(a, [1], True)
            sage: g = Stream_integral(a, [2], True)
            sage: f == g
            False
            sage: f == Stream_integral(a, [1], True)
            True
        """
        return (isinstance(other, type(self))
                and self._integration_constants == other._integration_constants)

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_function, Stream_integral
            sage: f = Stream_function(lambda n: 2*n, True, 1)
            sage: f[1]
            2
            sage: f.is_nonzero()
            True
            sage: Stream_integral(f, [0], True).is_nonzero()
            True
            sage: f = Stream_function(lambda n: 0, False, 1)
            sage: Stream_integral(f, [0, 0, 0], False).is_nonzero()
            False
            sage: Stream_integral(f, [0, 2], False).is_nonzero()
            True
        """
        return self._series.is_nonzero() or any(self._integration_constants)


class Stream_infinite_operator(Stream):
    r"""
    Stream defined by applying an operator an infinite number of times.

    The ``iterator`` returns elements `s_i` to compute an infinite operator.
    The valuation of `s_i` is weakly increasing as we iterate over `I` and
    there are only finitely many terms with any fixed valuation.
    In particular, this *assumes* the result is nonzero.

    .. WARNING::

        This does not check that the input is valid.

    INPUT:

    - ``iterator`` -- the iterator for the factors
    """
    def __init__(self, iterator):
        r"""
        Initialize ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_sum
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (t^n / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_sum(it)
        """
        self._op_iter = iterator
        self._cur = None
        self._cur_order = -infinity
        self._is_sparse = False
        super().__init__(False)

    @lazy_attribute
    def _approximate_order(self):
        r"""
        Compute and return the approximate order of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_sum, Stream_infinite_product
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (t^n / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_sum(it)
            sage: f._approximate_order
            1
            sage: it = (t^n for n in PositiveIntegers())
            sage: f = Stream_infinite_product(it)
            sage: f._approximate_order
            0
            sage: it = (t^(n-10) for n in PositiveIntegers())
            sage: f = Stream_infinite_product(it)
            sage: f._approximate_order
            -45
        """
        if self._cur is None:
            self._advance()
        while self._cur_order <= 0:
            self._advance()
        return self._cur._coeff_stream._approximate_order

    def _advance(self):
        r"""
        Advance the iterator so that the approximate order increases
        by at least one.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_sum
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (n * t^n for n in range(10))
            sage: f = Stream_infinite_sum(it)
            sage: f._cur is None
            True
            sage: f._advance()
            sage: f._cur
            t + 2*t^2
            sage: f._cur_order
            2
            sage: for _ in range(20):
            ....:     f._advance()
            sage: f._cur
            t + 2*t^2 + 3*t^3 + 4*t^4 + 5*t^5 + 6*t^6 + 7*t^7 + 8*t^8 + 9*t^9
            sage: f._cur_order
            +Infinity

            sage: it = (t^(n//3) / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_sum(it)
            sage: f._advance()
            sage: f._cur
            2 + 3*t + 3*t^2 + 3*t^3 + O(t^4)
            sage: f._advance()
            sage: f._cur
            2 + 5*t + 6*t^2 + 6*t^3 + 6*t^4 + O(t^5)
        """
        if self._cur is None:
            temp = next(self._op_iter)
            if isinstance(temp._coeff_stream, Stream_zero):
                self._advance()
                return
            self.initial(temp)
            self._cur_order = temp._coeff_stream._approximate_order

        order = self._cur_order
        while order == self._cur_order:
            try:
                next_factor = next(self._op_iter)
            except StopIteration:
                self._cur_order = infinity
                return
            if isinstance(next_factor._coeff_stream, Stream_zero):
                continue
            coeff_stream = next_factor._coeff_stream
            while coeff_stream._approximate_order < order:
                # This check also updates the next_factor._approximate_order
                if coeff_stream[coeff_stream._approximate_order]:
                    order = coeff_stream._approximate_order
                    raise ValueError(f"invalid product computation with invalid order {order} < {self._cur_order}")
            self.apply_operator(next_factor)
            order = coeff_stream._approximate_order
            # We check to see if we need to increment the order
            if order == self._cur_order and not coeff_stream[order]:
                order += 1
        self._cur_order = order

    def __getitem__(self, n):
        r"""
        Return the ``n``-th coefficient of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_sum
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (t^n / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_sum(it)
            sage: f[2]
            2
            sage: f[5]
            5
        """
        while n >= self._cur_order:
            self._advance()
        return self._cur[n]

    def order(self):
        r"""
        Return the order of ``self``, which is the minimum index ``n`` such
        that ``self[n]`` is nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_sum
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (t^(5+n) / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_sum(it)
            sage: f.order()
            6
        """
        return self._approximate_order

    def __hash__(self):
        r"""
        Return the hash of ``self``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_sum
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (t^n / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_sum(it)
            sage: hash(f) == hash((type(f), f._op_iter))
            True
        """
        return hash((type(self), self._op_iter))

    def __ne__(self, other):
        r"""
        Return whether ``self`` and ``other`` are known to be not equal.

        INPUT:

        - ``other`` -- a stream

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_sum
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: itf = (t^n / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_sum(itf)
            sage: itg = (t^(2*n-1) / (1 - t) for n in PositiveIntegers())
            sage: g = Stream_infinite_sum(itg)
            sage: f != g
            False
            sage: f[10]
            10
            sage: g[10]
            5
            sage: f != g
            True

            sage: from sage.data_structures.stream import Stream_exact
            sage: g = Stream_exact([i for i in range(1, 11)], 0, order=1)
            sage: f != g
            False
            sage: f[11]
            11
            sage: f != g
            True

            sage: from sage.data_structures.stream import Stream_function
            sage: g = Stream_function(lambda n: n if n < 15 else 1, True, 1)
            sage: (g[1], g[4], g[10], g[15])
            (1, 4, 10, 1)
            sage: f != g
            False
            sage: f[15]
            15
            sage: f != g
            True

        TESTS:

        Indirect check that this method does not give false positives::

            sage: R.<a,b> = PolynomialRing(QQ)
            sage: S.<x> = LazyPowerSeriesRing(R)
            sage: S.options.halting_precision = 10  # check up to degree 10
            sage: u = exp(a*x)
            sage: v = exp(b*x)
            sage: P = PseudoDifferentialOperatorRing(x)
            sage: D = P.gen()
            sage: elt = u * D^-1 + v * D^-2
            sage: elt2 = -D^-1 * u + D^-2 * v
            sage: eltp = P.sum(lambda k: (-D)^-k * elt2[k], 1, oo)
            sage: elt == eltp
            True
            sage: eltp == elt  # indirect test
            True
            sage: elt - eltp == 0
            True
            sage: S.options._reset()
        """
        if isinstance(other, Stream_exact):
            deg = infinity
        elif isinstance(other, Stream_inexact):
            if other._is_sparse:
                return any(self[i] != other[i] for i in other._cache
                           if self._approximate_order <= i < self._cur_order)
            deg = other._approximate_order + len(other._cache)
        elif isinstance(other, Stream_infinite_operator):
            deg = other._cur_order
        else:
            return False
        ao = min(self._approximate_order, other._approximate_order)
        cur_order = min(self._cur_order, deg)
        if cur_order == -infinity:  # no coefficients computed for one of the series
            return False
        return any(self[i] != other[i] for i in range(ao, cur_order))

    def is_nonzero(self):
        r"""
        Return ``True`` if and only if this stream is known
        to be nonzero.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_sum
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (t^n / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_sum(it)
            sage: f.is_nonzero()
            True
        """
        return True


class Stream_infinite_sum(Stream_infinite_operator):
    r"""
    Stream defined by an infinite sum.

    The ``iterator`` returns elements `s_i` to compute the product
    `\sum_{i \in I} s_i`. See :class:`Stream_infinite_operator`
    for restrictions on the `s_i`.

    INPUT:

    - ``iterator`` -- the iterator for the factors
    """
    def initial(self, obj):
        r"""
        Set the initial data.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_sum
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (t^n / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_sum(it)
            sage: f._cur is None
            True
            sage: f._advance()  # indirect doctest
            sage: f._cur
            t + 2*t^2 + 2*t^3 + 2*t^4 + O(t^5)
        """
        self._cur = obj

    def apply_operator(self, next_obj):
        r"""
        Apply the operator to ``next_obj``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_sum
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (t^(n//2) / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_sum(it)
            sage: f._advance()
            sage: f._advance()  # indirect doctest
            sage: f._cur
            1 + 3*t + 4*t^2 + 4*t^3 + 4*t^4 + O(t^5)
        """
        self._cur += next_obj


class Stream_infinite_product(Stream_infinite_operator):
    r"""
    Stream defined by an infinite product.

    The ``iterator`` returns elements `p_i` to compute the product
    `\prod_{i \in I} (1 + p_i)`. See :class:`Stream_infinite_operator`
    for restrictions on the `p_i`.

    INPUT:

    - ``iterator`` -- the iterator for the factors
    """
    def initial(self, obj):
        r"""
        Set the initial data.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_product
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (t^n / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_product(it)
            sage: f._cur is None
            True
            sage: f._advance()  # indirect doctest
            sage: f._cur
            1 + t + 2*t^2 + 3*t^3 + 4*t^4 + 5*t^5 + 6*t^6 + O(t^7)
        """
        self._cur = obj + 1

    def apply_operator(self, next_obj):
        r"""
        Apply the operator to ``next_obj``.

        EXAMPLES::

            sage: from sage.data_structures.stream import Stream_infinite_product
            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: it = (t^n / (1 - t) for n in PositiveIntegers())
            sage: f = Stream_infinite_product(it)
            sage: f._advance()
            sage: f._advance()  # indirect doctest
            sage: f._cur
            1 + t + 2*t^2 + 4*t^3 + 6*t^4 + 9*t^5 + 13*t^6 + O(t^7)
        """
        self._cur = self._cur + self._cur * next_obj
