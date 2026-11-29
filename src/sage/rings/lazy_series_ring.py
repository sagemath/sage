r"""
Lazy Series Rings

We provide lazy implementations for various `\NN`-graded rings.

.. csv-table::
    :class: contentstable
    :widths: 30, 70
    :delim: |

    :class:`LazyLaurentSeriesRing` | The ring of lazy Laurent series.
    :class:`LazyPowerSeriesRing` | The ring of (possibly multivariate) lazy Taylor series.
    :class:`LazyCompletionGradedAlgebra` | The completion of a graded algebra consisting of formal series.
    :class:`LazySymmetricFunctions` | The ring of (possibly multivariate) lazy symmetric functions.
    :class:`LazyDirichletSeriesRing` | The ring of lazy Dirichlet series.
    :class:`LazyPseudoDifferentialOperatorRing` | The ring of lazy (formal) pseudo-differential operators.

.. SEEALSO::

    :class:`sage.rings.padics.generic_nodes.pAdicRelaxedGeneric`,
    :func:`sage.rings.padics.factory.ZpER`

.. WARNING::

    When the halting precision is infinite, the default for ``bool(f)``
    is ``True`` for any lazy series ``f`` that is not known to be zero.
    This could end up resulting in infinite loops::

        sage: L.<x> = LazyPowerSeriesRing(ZZ)
        sage: f = L(lambda n: 0, valuation=0)
        sage: 1 / f  # not tested - infinite loop

.. SEEALSO::

    The examples of :class:`LazyLaurentSeriesRing` contain a discussion
    about the different methods of comparisons the lazy series can use.

AUTHORS:

- Kwankyu Lee (2019-02-24): initial version
- Tejasvi Chebrolu, Martin Rubey, Travis Scrimshaw (2021-08):
  refactored and expanded functionality
- Travis Scrimshaw (2025-02): added pseudo-differential operators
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

from sage.structure.unique_representation import UniqueRepresentation
from sage.structure.parent import Parent
from sage.structure.element import parent

from sage.categories.algebras import Algebras
from sage.categories.graded_algebras_with_basis import GradedAlgebrasWithBasis
from sage.categories.rings import Rings
from sage.categories.unique_factorization_domains import UniqueFactorizationDomains
from sage.categories.integral_domains import IntegralDomains
from sage.categories.fields import Fields
from sage.categories.complete_discrete_valuation import (CompleteDiscreteValuationFields,
                                                         CompleteDiscreteValuationRings)

from sage.misc.cachefunc import cached_method
from sage.misc.lazy_attribute import lazy_attribute

from sage.rings.integer_ring import ZZ
from sage.rings.integer import Integer
from sage.rings.infinity import infinity
from sage.rings.polynomial.laurent_polynomial_ring import LaurentPolynomialRing
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.rings.lazy_series import (LazyModuleElement,
                                    LazyLaurentSeries,
                                    LazyPowerSeries,
                                    LazyPowerSeries_gcd_mixin,
                                    LazyCompletionGradedAlgebraElement,
                                    LazySymmetricFunction,
                                    LazyDirichletSeries,
                                    LazyPseudoDifferentialOperator)
from sage.structure.global_options import GlobalOptions

from sage.data_structures.stream import (
    Stream_zero,
    Stream_function,
    Stream_inexact,
    Stream_iterator,
    Stream_exact,
    Stream_uninitialized,
    Stream_taylor,
    _merge_implicit_systems,
    _mutually_dependent_systems
)

from types import GeneratorType


class LazySeriesRing(UniqueRepresentation, Parent):
    """
    Abstract base class for lazy series.
    """
    _twisted_base_ring_multiplication = False

    # This will never be called directly (as it is an ABC), but we copy it
    #   for use in other subclasses.
    @staticmethod
    def __classcall_private__(cls, base_ring, names, sparse=True, *args, **kwds):
        """
        Normalize input to ensure a unique representation.

        EXAMPLES::

            sage: L.<z> = LazyLaurentSeriesRing(QQ)
            sage: Lp = LazyLaurentSeriesRing(QQ, 'z')
            sage: L is Lp
            True
        """
        from sage.structure.category_object import normalize_names
        names = normalize_names(-1, names)
        return super().__classcall__(cls, base_ring, names, sparse, *args, **kwds)

    def _element_constructor_(self, x=None, valuation=None, degree=None, constant=None, coefficients=None, check=None):
        r"""
        Construct a lazy series from ``x``.

        INPUT:

        - ``x`` -- data used to the define a series
        - ``valuation`` -- integer (optional); a lower bound for the valuation
          of the series
        - ``degree`` -- (optional) the degree when the series is ``constant``
        - ``constant`` -- (optional) the eventual constant of the series
        - ``coefficients`` -- (optional) a callable that defines the
          coefficients of the series; must be ``None`` if ``x`` is provided;
          see note below
        - ``check`` -- (optional) whether coefficients computed lazily
          from a function or an iterator are validated by
          ``_check_coefficient``

        If ``valuation`` is specified and ``x`` is convertible into
        an element of the ``_flat_data_ring`` or ``x``
        is a lazy series of the same parent, then the data is shifted
        so that the result has the specified valuation.

        .. WARNING::

            If ``valuation`` is specified and ``x`` is a lazy series, then
            the valuation will be computed. If the series ``x`` is not
            known to be zero, then this will run forever.

        .. NOTE::

            When working over a base ring that takes callables as valid
            input, then passing a function as ``x`` might be converted to
            the base ring. If instead the input is to be treated as the
            function giving the coefficients of the lazy series being
            constructed, then use the ``coefficients`` argument in this
            case and do not provide ``x``.

        .. WARNING::

            Polynomials, but also :class:`LazyLaurentSeries` and
            :class:`LazyDirichletSeries` are callable.  Therefore, an
            argument ``x`` which is not convertible into an element
            of the ``_flat_data_ring`` is interpreted as
            a function providing the
            coefficients when evaluated at integers.  Examples are
            provided below.

        .. WARNING::

            If ``x`` is provided as a list, any trailing zeros are
            ignored, because ``x`` is immediately converted into a
            polynomial.

        EXAMPLES:

        If ``x`` can be converted into an element of the underlying
        Laurent polynomial ring, we do this::

            sage: L = LazyLaurentSeriesRing(GF(2), 'z')
            sage: L(2)
            0
            sage: L(3)
            1

        In particular, ``x`` can be a Laurent polynomial::

            sage: P.<x> = LaurentPolynomialRing(QQ)
            sage: p = x^-2 + 3*x^3
            sage: L.<x> = LazyLaurentSeriesRing(ZZ)
            sage: L(p)
            x^-2 + 3*x^3

            sage: L(p, valuation=0)
            1 + 3*x^5

            sage: L(p, valuation=1)
            x + 3*x^6

        If ``x`` is callable, its evaluation at the integers,
        beginning at ``valuation``, defines the coefficients of the series::

            sage: L.<z> = LazyLaurentSeriesRing(ZZ)
            sage: L(lambda i: i, valuation=5, constant=1, degree=10)
            5*z^5 + 6*z^6 + 7*z^7 + 8*z^8 + 9*z^9 + z^10 + z^11 + z^12 + O(z^13)
            sage: L(lambda i: i, valuation=5, constant=(1, 10))
            5*z^5 + 6*z^6 + 7*z^7 + 8*z^8 + 9*z^9 + z^10 + z^11 + z^12 + O(z^13)

            sage: def g(i):
            ....:     if i < 0:
            ....:         return 1
            ....:     return 1 + sum(range(i + 1))
            sage: e = L(g, valuation=-5); e
            z^-5 + z^-4 + z^-3 + z^-2 + z^-1 + 1 + 2*z + O(z^2)
            sage: f = e^-1; f
            z^5 - z^6 - z^11 + O(z^12)
            sage: f.coefficient(10)
            0
            sage: f[20]
            9
            sage: f[30]
            -219

        We can omit ``x``, when defining a series with constant coefficients::

            sage: X = L(constant=5, degree=2); X
            5*z^2 + 5*z^3 + 5*z^4 + O(z^5)
            sage: X.valuation()
            2

            sage: L(valuation=2, constant=1)
            z^2 + z^3 + z^4 + O(z^5)
            sage: L(constant=1)
            Traceback (most recent call last):
            ...
            ValueError: you must specify the degree for the polynomial 0

        Alternatively, ``x`` can be a list of elements of the base ring.
        Then these elements are read as coefficients of the terms of
        degrees starting from the ``valuation``. In this case, ``constant``
        may be just an element of the base ring instead of a tuple or can be
        simply omitted if it is zero::

            sage: f = L([1,2,3,4], valuation=-5)
            sage: f
            z^-5 + 2*z^-4 + 3*z^-3 + 4*z^-2
            sage: g = L([1,3,5,7,9], valuation=5, constant=-1)
            sage: g
            z^5 + 3*z^6 + 5*z^7 + 7*z^8 + 9*z^9 - z^10 - z^11 - z^12 + O(z^13)

        If ``x`` is explicitly passed as ``None``, the resulting
        series is undefined.  This can be used to define it
        implicitly, see
        :meth:`sage.rings.lazy_series.LazyModuleElement.define`::

            sage: f = L(None, valuation=-1)
            sage: f.define(z^-1 + z^2*f^2)
            sage: f
            z^-1 + 1 + 2*z + 5*z^2 + 14*z^3 + 42*z^4 + 132*z^5 + O(z^6)

        We construct a lazy Laurent series over another lazy Laurent series::

            sage: R.<s> = LazyLaurentSeriesRing(QQ)
            sage: L.<z> = LazyLaurentSeriesRing(R)
            sage: e = L(lambda n: 1/factorial(n), 0); e
            1 + z + 1/2*z^2 + 1/6*z^3 + 1/24*z^4 + 1/120*z^5 + 1/720*z^6 + O(z^7)
            sage: L(lambda n: 1/(1 + s^n), 0)
            1/2 + (1 - s + s^2 - s^3 + s^4 - s^5 + s^6 + O(s^7))*z
             + (1 - s^2 + s^4 - s^6 + O(s^7))*z^2
             + (1 - s^3 + s^6 + O(s^7))*z^3 + (1 - s^4 + O(s^7))*z^4
             + (1 - s^5 + O(s^7))*z^5 + (1 - s^6 + O(s^7))*z^6 + O(z^7)

        We note that ``e`` builds correctly because ``R`` additionally
        requires the valuation to be specified.

        In the next example the argument is interpreted as a constant
        polynomial, which happens to be a Dirichlet series::

            sage: D = LazyDirichletSeriesRing(QQ, "s")
            sage: L.<z> = LazyLaurentSeriesRing(D)
            sage: L(lambda n: 1/factorial(n), valuation=0)
            (1 + 1/2/2^s + 1/6/3^s + 1/24/4^s + 1/120/5^s + 1/720/6^s + 1/5040/7^s + O(1/(8^s)))

        We can also specify that the given function should be
        interpreted as the coefficients of the Laurent series::

            sage: L(coefficients=lambda n: 1/factorial(n), valuation=0)
            1 + z + 1/2*z^2 + 1/6*z^3 + 1/24*z^4 + 1/120*z^5 + 1/720*z^6 + O(z^7)

        When the argument ``x`` is callable and not convertible into
        an element of the underlying ring of series of finite
        support, it is evaluated at integers to compute the
        coefficients::

            sage: R.<q> = QQ[]
            sage: D = LazyDirichletSeriesRing(ZZ, 't')
            sage: D(1+2*q)
            3 + 5/2^t + 7/3^t + 9/4^t + 11/5^t + 13/6^t + 15/7^t + O(1/(8^t))

        In this example, the Dirichlet series ``m`` is considered as an
        element in the base ring::

            sage: m = D(moebius)
            sage: s = L(m, valuation=0)
            sage: s[0]
            1 - 1/(2^s) - 1/(3^s) - 1/(5^s) + 1/(6^s) - 1/(7^s) + O(1/(8^s))
            sage: s[1]
            0

        Converting various series from a univariate power series::

            sage: L = LazyLaurentSeriesRing(GF(2), 'z')
            sage: R = LazyPowerSeriesRing(ZZ, 'z')
            sage: L.has_coerce_map_from(R)
            True
            sage: L(R(lambda n: n))
            z + z^3 + z^5 + z^7 + O(z^8)
            sage: L(R([2,4,6])) == L.zero()
            True
            sage: L(R([2,4,6], valuation=2, constant=4)) == L.zero()
            True
            sage: L(R([2,4,6], valuation=2, constant=5))
            z^5 + z^6 + z^7 + O(z^8)
            sage: L(R([2,3,4], valuation=2, constant=4))
            z^3
            sage: L(R([2,3,4], valuation=2, constant=5))
            z^3 + z^5 + z^6 + z^7 + O(z^8)

        Can only convert from known to be constant multivariate power series::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: R.<x,y> = LazyPowerSeriesRing(QQ)
            sage: L(R(2))
            2
            sage: L(R.zero())
            0
            sage: L(x)
            Traceback (most recent call last):
            ...
            ValueError: unable to convert ...
            sage: L(1 / (1 - x - y))
            Traceback (most recent call last):
            ...
            ValueError: unable to convert ...
            sage: P.<x,y> = QQ[]
            sage: f = R(lambda n: (x+y)^n if n == 0 else P.zero()); f
            1 + O(x,y)^7
            sage: L(f)
            Traceback (most recent call last):
            ...
            ValueError: unable to convert ...

        Converting from the corresponding rational functions::

            sage: L = LazyLaurentSeriesRing(QQ, 't')
            sage: tt = L.gen()
            sage: R.<t> = LaurentPolynomialRing(QQ)
            sage: f = (1 + t) / (1 + t + t^2); f
            (t + 1)/(t^2 + t + 1)
            sage: f.parent()
            Fraction Field of Univariate Polynomial Ring in t over Rational Field
            sage: L(f)
            1 - t^2 + t^3 - t^5 + t^6 + O(t^7)
            sage: L(f) == (1 + tt) / (1 + tt + tt^2)
            True
            sage: f = (3 + t) / (t^3 - t^5); f
            (-t - 3)/(t^5 - t^3)
            sage: f.parent()
            Fraction Field of Univariate Polynomial Ring in t over Rational Field
            sage: L(f)
            3*t^-3 + t^-2 + 3*t^-1 + 1 + 3*t + t^2 + 3*t^3 + O(t^4)
            sage: L(f) - (3 + tt) / (tt^3 - tt^5)
            O(t^4)

        TESTS:

        Checking the valuation is consistent::

            sage: L.<z> = LazyLaurentSeriesRing(ZZ)
            sage: L([0,0,2,3], valuation=-4)
            2*z^-4 + 3*z^-3
            sage: L(range(5), valuation=-4)
            z^-4 + 2*z^-3 + 3*z^-2 + 4*z^-1
            sage: P.<x> = ZZ[]
            sage: L(x^2 + x^5, valuation=-4)
            z^-4 + z^-1
            sage: L(1, valuation=-4)
            z^-4
            sage: L(L(1), valuation=-4)
            z^-4
            sage: L(1/(1-z), valuation=-4)
            z^-4 + z^-3 + z^-2 + O(z^-1)
            sage: L(z^-3/(1-z), valuation=-4)
            z^-4 + z^-3 + z^-2 + O(z^-1)
            sage: L(z^3/(1-z), valuation=-4)
            z^-4 + z^-3 + z^-2 + O(z^-1)

            sage: L(z^3/(1-z), valuation=0)
            1 + z + z^2 + O(z^3)

            sage: L(lambda n: 1/(n+1), degree=3)
            Traceback (most recent call last):
            ...
            ValueError: the valuation must be specified

            sage: L(5, valuation=3.1)
            Traceback (most recent call last):
            ...
            ValueError: the valuation must be an integer

            sage: L(5, valuation=6/2)
            5*z^3

        Checking that series are not interpreted as coefficients when
        they can be interpreted as series::

            sage: P.<s> = ZZ[]
            sage: L.<z> = LazyLaurentSeriesRing(ZZ)
            sage: M.<w> = LazyLaurentSeriesRing(QQ)
            sage: L(M(s^2 + s^5), valuation=-4)
            z^-4 + z^-1

            sage: D = LazyDirichletSeriesRing(ZZ, "s")
            sage: E = LazyDirichletSeriesRing(QQ, "t")
            sage: D(E([1,2,3]))
            1 + 2/2^s + 3/3^s

        This gives zero::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: L(lambda n: 0, degree=3, valuation=0)
            0
            sage: L(L.zero(), degree=3)
            0
            sage: L(L.zero(), degree=3, valuation=2)
            0
            sage: L(L.zero(), degree=3, constant=0)
            0
            sage: L(L.zero(), degree=3, valuation=2, constant=0)
            0

        This does not::

            sage: L(lambda n: 0, degree=3, constant=1, valuation=0)
            z^3 + z^4 + z^5 + O(z^6)
            sage: L(L.zero(), degree=-3, constant=1)
            z^-3 + z^-2 + z^-1 + O(1)
            sage: L(L.zero(), valuation=2, constant=1)
            z^2 + z^3 + z^4 + O(z^5)

        This raises an error::

            sage: L(lambda n: 0, valuation=3, constant=1)
            Traceback (most recent call last):
            ...
            ValueError: constant may only be specified if the degree is specified

        We support the old input format for ``constant``::

            sage: f = L(lambda i: i, valuation=-3, constant=-1, degree=3)
            sage: g = L(lambda i: i, valuation=-3, constant=(-1,3))
            sage: f == g
            True
            sage: g = L(lambda i: i, -3, (-1,3))
            sage: f == g
            True

        We support passing a generator::

            sage: L(filter(is_odd, NN), -3)
            z^-3 + 3*z^-2 + 5*z^-1 + 7 + 9*z + 11*z^2 + 13*z^3 + O(z^4)

        The input ``x`` is interpreted by the first matching route,
        tried in this order:

        1. ``None``: an uninitialized series (``_undefined``),
        2. the ``coefficients`` keyword: coefficient data
           (``_series_from_coefficient_function``),
        3. data convertible into an element of the ``_flat_data_ring``
           (``_convert_to_flat_data`` and ``_series_from_flat_data``),
        4. a lazy element of a supported source parent
           (``_series_from_lazy_element``),
        5. a rational function (``_convert_to_fraction_field``; only
           rings with the capability ``_accepts_fraction_field``),
        6. coefficient data: a function, a list of coefficients, or an
           iterator (``_series_from_coefficient_function``), and
        7. otherwise the input is rejected (``_unable_to_convert``).

        Before the routes, ``_check_valuation`` validates a given
        ``valuation``; the module function ``_unpack_degree_constant``
        unpacks the tuple forms of ``degree`` and ``constant`` as
        declared by the flags ``_unpacks_constant_tuple`` and
        ``_unpacks_degree_tuple``, and ``_convert_constant`` converts
        ``constant`` into the coefficient ring.  The list cases of
        ``_series_from_coefficient_function`` share the
        ``_series_from_coefficient_list`` tail, which validates each
        coefficient with ``_check_coefficient``; the power series and
        completion families route their finite cases through it as
        well.

        .. WARNING::

            The order of the routes matters because several input kinds
            match more than one route: lazy series are callable, lists
            and tuples are convertible into polynomials, and rational
            functions and symbolic expressions are callable.  All
            conversion routes therefore precede the route interpreting
            the input as coefficient data.  A list or tuple denotes the
            coefficients of the terms starting from the ``valuation``;
            the graded completions therefore do not convert it into a
            basis element as flat data.  For the other families, a list
            convertible into the ``_flat_data_ring`` is flat data
            instead (leading zeros are then dropped, as in
            ``L([0, 0, 2, 3], valuation=-4)``).
        """
        # Check the ``valuation`` argument (type and range per
        # ring), if given.  This runs after the ring-specific entry
        # preprocessing (defaults, Dirichlet preprocessing), i.e. at the
        # historical position of each ring's check.
        if valuation is not None:
            self._check_valuation(valuation)

        # An uninitialized series.
        # WARNING: if x is not explicitly specified as None, it is
        # set to 0 by Parent.__call__
        if x is None:
            # Transitional route; ``undefined()`` is the intended API
            # and the single place constructing an uninitialized stream
            # (the hooks delegate to it).  The validation of the
            # arguments that do not apply to an undefined series lives
            # here in the shim.
            if degree is not None:
                raise ValueError("the degree must not be given for an undefined series")
            if constant is not None:
                raise ValueError("the constant must not be given for an undefined series")
            if coefficients is not None:
                raise ValueError("the coefficients must not be given for an undefined series")
            return self._undefined(valuation)

        # The ``coefficients`` escape hatch.  A zero ``x`` (a
        # Python ``int`` or a Sage ``Integer``) is treated as if it had
        # not been supplied, since ``Parent.__call__`` substitutes 0 for
        # an omitted ``x``.
        if (coefficients is not None and x is not None
                and (not isinstance(x, (int, Integer)) or x)):
            raise ValueError("coefficients must be None if x is provided")

        # Normalize the (transitional) tuple forms of ``constant`` and
        # ``degree`` (syntactic work) and convert ``constant`` into the
        # coefficient ring (ring-specific work).
        if degree is not None or constant is not None:
            degree, constant = _unpack_degree_constant(degree, constant,
                                                       self._unpacks_constant_tuple,
                                                       self._unpacks_degree_tuple)
            constant = self._convert_constant(constant)

        if coefficients is not None:
            if not _is_coefficient_data(coefficients):
                return self._unable_to_convert(coefficients)
            return self._series_from_coefficient_function(coefficients,
                                                          valuation, degree,
                                                          constant, check)

        # Flat data: an element of the flat data ring
        # ``_flat_data_ring``.
        poly = self._convert_to_flat_data(x)
        if poly is not None:
            return self._series_from_flat_data(poly, valuation,
                                               degree, constant)

        # A lazy element of a supported source parent.
        elt = self._series_from_lazy_element(x, valuation, degree, constant)
        if elt is not None:
            return elt

        # A rational function (optional ring capability).
        if self._accepts_fraction_field:
            frac = self._convert_to_fraction_field(x)
            if frac is not None:
                return self(frac.numerator()) / self(frac.denominator())

        # A coefficient function, a list of coefficients, or an
        # iterator of coefficients.
        if _is_coefficient_data(x):
            return self._series_from_coefficient_function(x, valuation,
                                                          degree, constant,
                                                          check)

        # Nothing worked.
        self._unable_to_convert(x)

    # Support for the (transitional) tuple forms ``constant = (c, d)``
    # and ``degree = (c, d)`` of the constructor, declared per family:
    # the families differ in which of these forms they accept.
    _unpacks_constant_tuple = True
    _unpacks_degree_tuple = True

    # The family profile: every concrete subclass declares these class
    # attributes (the constructor data ``_arity`` and ``_sparse`` are
    # assigned per instance in ``__init__``).
    #
    # - ``_minimal_valuation`` -- the least valuation a series may have
    #   (``None`` if there is no such bound); it is the default
    #   valuation of :meth:`undefined` and bounds ``valuation`` in
    #   :meth:`_check_valuation`, which raises ``_valuation_error_message``
    #   below it.  The two attributes are set together: the message is
    #   required whenever the bound is.
    _minimal_valuation = None
    _valuation_error_message = None

    def _check_valuation(self, valuation):
        r"""
        Check the ``valuation`` constructor argument, which is not
        ``None``: ``_element_constructor_`` and :meth:`undefined` call
        this hook when a valuation is given (the default of
        ``undefined()`` equals ``_minimal_valuation`` and passes by
        construction).

        The valuation must be an integer; a ring with a minimal
        valuation also validates the range.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L(L.gen(), valuation=3/2)
            Traceback (most recent call last):
            ...
            ValueError: the valuation must be an integer

        The valuation of a Taylor series is nonnegative, and that of a
        Dirichlet series positive::

            sage: P = LazyPowerSeriesRing(QQ, 'z')
            sage: P(1, valuation=-1)
            Traceback (most recent call last):
            ...
            ValueError: the valuation of a Taylor series must be nonnegative
            sage: D = LazyDirichletSeriesRing(QQ, 's')
            sage: D(1, valuation=0)
            Traceback (most recent call last):
            ...
            ValueError: the valuation must be a positive integer
        """
        if valuation not in ZZ:
            raise ValueError("the valuation must be an integer")
        if (self._minimal_valuation is not None
                and valuation < self._minimal_valuation):
            raise ValueError(self._valuation_error_message)

    # The element-constructor capabilities and hooks implementing the
    # common control flow in ``_element_constructor_`` below.
    # Rings without a capability (e.g. the rational-function fallback of
    # :class:`LazyCompletionGradedAlgebra`) switch it off explicitly.
    _accepts_fraction_field = True

    # Three internal rings describe the coefficient stream of a lazy
    # series.  The first two are set by every concrete subclass in its
    # ``__init__``; the third is derived from them (see below).
    #
    # - ``_stream_coefficient_ring`` -- the ring the entries of the
    #   stream live in, one entry per degree.
    #   LazyPowerSeriesRing(QQ, 't'): QQ
    #   LazyPowerSeriesRing(QQ, 'x, y'): QQ[x, y] (values only being
    #                              degree n homogeneous polynomials)
    #
    # - ``_flat_data_ring`` -- the ring of the finite expressions of the
    #   series family: the element constructor reads its elements as
    #   streams, and it is consulted for the rational-function fallback,
    #   for the coercion between lazy series rings and for the variable
    #   names.
    #   LazyPowerSeriesRing(QQ, 't'): QQ[t]
    #   LazyDirichletSeriesRing(QQ, 's'): QQ[z] (sage has no ring of
    #                              finite Dirichlet polynomials; it merely
    #                              stores list inputs, the coefficient of
    #                              z^n being the coefficient at n)
    #
    # - ``_stream_exact_ring`` -- the univariate (Laurent) polynomial
    #   ring over ``_stream_coefficient_ring`` in which a stream with
    #   finitely many entries is written as a polynomial, the entry of
    #   degree n being the coefficient of the n-th power, so that
    #   polynomial arithmetic computes the arithmetic of such streams;
    #   also used to render the displayed prefix of a series.
    #   LazyLaurentSeriesRing(QQ, 'z'): QQ[z, z^-1]
    #   LazyPowerSeriesRing(QQ, 'x, y'): QQ[x, y][u] (u a dummy
    #                              variable)
    #   LazyDirichletSeriesRing(QQ, 's'): unset (the product is not
    #                              the Cauchy product)
    #
    # It is derived from the other two rings: if the stream entries are
    # the graded pieces themselves (``_stream_coefficient_ring is
    # _flat_data_ring``), an exact stream is a polynomial over the
    # pieces in a dummy variable; otherwise the flat data ring itself
    # holds exact streams.
    _stream_coefficient_ring = None
    _flat_data_ring = None

    @lazy_attribute
    def _stream_exact_ring(self):
        r"""
        Return the ring in which a stream with finitely many entries
        is written as a polynomial: the flat data ring, unless the
        stream coefficients are themselves the flat data, in which
        case a polynomial ring in a dummy variable over it.

        The derivation reads ``_stream_coefficient_ring``,
        ``_flat_data_ring`` and ``_sparse``, so a concrete subclass
        must assign these attributes before the first read -- in
        particular before ``Parent.__init__``, whose category hooks
        may construct elements -- and never mutate them afterwards.
        A family without an exact-stream ring (the Dirichlet series)
        shadows this attribute with ``None``.
        """
        if self._stream_coefficient_ring is self._flat_data_ring:
            return PolynomialRing(self._flat_data_ring, "DUMMY_VARIABLE",
                                  sparse=self._sparse)
        return self._flat_data_ring

    # Whether a stream entry represents a graded piece (rather than a
    # coefficient in the base ring).
    #
    # If True, the entries contain the coefficients of the series, and
    # ``coefficients()`` extracts them from the entries, while
    # ``map_coefficients`` applies its function to them. The entries must
    # therefore support both operations themselves.
    #
    # This is True for multivariate power series (whose entries are
    # homogeneous polynomials), and for completions of graded algebras,
    # such as lazy symmetric functions and combinatorial species (whose
    # entries are homogeneous elements).
    #
    # Multivariate power series set this attribute per instance
    # (``self._arity != 1``).
    _structured_coefficients = False

    def _convert_constant(self, constant):
        r"""
        Convert ``constant`` into the coefficient ring.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L._convert_constant(2)
            2
        """
        if constant is not None:
            constant = self._stream_coefficient_ring(constant)
        return constant

    def _undefined(self, valuation):
        r"""
        Return an uninitialized series (``x is None`` input).

        This is the transitional route; :meth:`undefined` is the
        intended API and the single place that constructs the
        uninitialized stream (this hook delegates to it).  There is no
        minimal valuation to default to, so an omitted ``valuation``
        raises here (while :meth:`undefined` raises only at stream
        construction time, with the stream's own
        "must be specified for undefined series" message).

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L(None, valuation=-1)
            Uninitialized Lazy Series
            sage: L(None)
            Traceback (most recent call last):
            ...
            ValueError: the valuation must be specified

        A ``define()`` round-trip through this route::

            sage: z = L.gen()
            sage: e = L(None, valuation=-1)
            sage: e.define(L.zero())
            sage: e
            0
            sage: e = L(None, valuation=-1)
            sage: e.define(z^-1 + z^2*e^2)
            sage: e
            z^-1 + 1 + 2*z + 5*z^2 + 14*z^3 + 42*z^4 + 132*z^5 + O(z^6)

        The same route for Dirichlet series (whose :meth:`undefined`
        defaults to valuation 1)::

            sage: D = LazyDirichletSeriesRing(QQ, 's')
            sage: e = D(None, valuation=1)
            sage: e.define(D.zero())
            sage: e
            0
            sage: g = D(constant=1, valuation=2)
            sage: e = D(None, valuation=1)
            sage: e.define(D.one() + g*e)
            sage: e
            1 + 1/(2^s) + 1/(3^s) + 2/4^s + 1/(5^s) + 3/6^s + 1/(7^s) + O(1/(8^s))
        """
        if valuation is None:
            raise ValueError("the valuation must be specified")
        return self.undefined(valuation)

    def _convert_to_flat_data(self, x):
        r"""
        Return ``x`` viewed as an element of the flat data ring
        ``_flat_data_ring`` of this ring, or ``None`` if ``x`` cannot be
        so viewed.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L._convert_to_flat_data(2)
            2
            sage: P = LazyPowerSeriesRing(QQ, 'z')
            sage: P._convert_to_flat_data(2)
            2
            sage: m = SymmetricFunctions(ZZ).m()
            sage: LazySymmetricFunctions(m)._convert_to_flat_data(m[2])
            m[2]
            sage: L._convert_to_flat_data(lambda i: i) is None
            True

        A lazy element is flat data only through the coercion of its
        parent into the flat data ring (embedding it as a constant);
        without such a coercion it converts lazily, coefficient-wise, in
        ``_series_from_lazy_element``::

            sage: h = SymmetricFunctions(QQ).h()
            sage: p = SymmetricFunctions(QQ).p()
            sage: Lh = LazySymmetricFunctions(h)
            sage: Lp = LazySymmetricFunctions(p)
            sage: Lp._convert_to_flat_data(Lh(lambda n: h[n], valuation=1)) is None
            True
        """
        R = self._flat_data_ring
        if isinstance(x, LazyModuleElement) and not R.has_coerce_map_from(parent(x)):
            # doomed to fail for such ``x`` (see above)
            return None
        if parent(x) is R:
            # a no-argument same-parent conversion is the identity
            return x
        try:
            return R(x)
        except (TypeError, ValueError, AttributeError, NotImplementedError):
            return None

    def _series_from_flat_data(self, x, valuation, degree, constant):
        r"""
        Return the series defined by the polynomial ``x`` (an element
        of the ``_flat_data_ring``).

        If ``valuation`` is given, it is the valuation of the result: the
        polynomial is shifted accordingly.

        For the zero polynomial with a truthy ``constant``, the stream
        starts at ``degree``; a given ``valuation`` greater than
        ``degree`` is then silently ignored here (the Taylor series
        ring instead raises an error in that corner).

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L(L._flat_data_ring.gen()^3)
            z^3
        """
        if not x and not constant:
            return self.zero()
        if x and valuation is not None:
            x = x.shift(valuation - x.valuation())
        if degree is None and not x:
            if valuation is None:
                raise ValueError("you must specify the degree for the polynomial 0")
            degree = valuation
        if not x:
            coeff_stream = Stream_exact([], order=degree, constant=constant)
            return self.element_class(self, coeff_stream)
        initial_coefficients = [x[i] for i in range(x.valuation(), x.degree() + 1)]
        if degree is not None and degree <= x.degree():
            raise ValueError("the degree must be greater than the degree of the data")
        coeff_stream = Stream_exact(initial_coefficients,
                                    order=x.valuation(), degree=degree, constant=constant)
        return self.element_class(self, coeff_stream)

    def _convert_stream_lazily(self, stream, source_base_ring):
        r"""
        Return ``stream`` with its coefficients lazily converted into
        the stream coefficient ring.

        An inexact stream that is reused from a lazy element of a source
        ring over a different base ring is wrapped so that its
        coefficients are converted into the stream coefficient ring at
        access time; this mirrors the eager coefficient conversion
        performed when the source is exact.  Exact streams and streams
        whose source base ring coincides with the stream coefficient
        ring are returned unchanged.

        EXAMPLES::

            sage: Lq = LazyLaurentSeriesRing(QQ, 'z')
            sage: Lz = LazyLaurentSeriesRing(ZZ, 'z')
            sage: g = Lq(lambda n: QQ(n), valuation=1)
            sage: stream = Lz._convert_stream_lazily(g._coeff_stream, QQ)
            sage: stream[1].parent()
            Integer Ring
            sage: stream = Lz._convert_stream_lazily(g._coeff_stream, ZZ)
            sage: stream[1].parent()
            Rational Field
        """
        CR = self._stream_coefficient_ring
        if (isinstance(stream, Stream_inexact)
                and source_base_ring is not CR):
            return Stream_function(lambda i: CR(stream[i]),
                                   stream._is_sparse, stream.order())
        return stream

    def _series_from_lazy_power_stream(self, stream, valuation,
                                       source_base_ring):
        r"""
        Return a series in ``self`` built from the coefficient stream
        ``stream`` of a lazy power series.

        Shared by the base ring and :class:`LazyPowerSeriesRing` for the
        conversion of a lazy power series source; ``Stream_zero`` sources
        and the arity special cases remain in the callers.

        If ``valuation`` is given, it is the valuation of the result: the
        series is shifted accordingly.

        EXAMPLES::

            sage: P = LazyPowerSeriesRing(QQ, 'z')
            sage: g = P([1, 2, 3], valuation=2)
            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L._series_from_lazy_power_stream(g._coeff_stream, None, QQ)
            z^2 + 2*z^3 + 3*z^4
        """
        CR = self._stream_coefficient_ring
        if isinstance(stream, Stream_exact):
            coeffs = [CR(val) for val in stream._initial_coefficients]
            x_val = stream._approximate_order
            for i, c in enumerate(coeffs):
                if c:
                    x_val += i
                    coeffs = coeffs[i:]
                    break
            else:
                x_val += len(coeffs)
                coeffs = []
            ret = self(coeffs,
                       degree=stream._degree,
                       constant=CR(stream._constant),
                       valuation=x_val)
            if valuation is None:
                return ret
            return ret.shift(valuation - x_val)
        # inexact source
        stream_converted = self._convert_stream_lazily(stream, source_base_ring)
        ret = self.element_class(self, stream_converted)
        if valuation is None:
            return ret
        return ret.shift(valuation - stream.order())

    def _series_from_lazy_element(self, x, valuation, degree, constant):
        r"""
        Return the series obtained from the lazy element ``x`` of a
        supported source parent, or ``None`` if ``x`` does not belong to
        a supported source parent.

        The supported source parents for this ring are its own element
        class and (univariate) lazy power series rings.  Both branches
        convert the source stream lazily into ``self._stream_coefficient_ring``,
        the home of the stream entries.

        If ``valuation`` is given, it is the valuation of the result: the
        source series is shifted accordingly.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L(L.gen()^2, valuation=4)
            z^4
        """
        # Handle when it is a lazy series of the same element class
        if isinstance(x, self.Element):
            # If x is known to be 0
            if isinstance(x._coeff_stream, Stream_zero):
                if not constant:
                    if self is parent(x):
                        return x
                    return self.element_class(self, x._coeff_stream)
                if degree is None:
                    if valuation is None:
                        raise ValueError("you must specify the degree for the polynomial 0")
                    degree = valuation
                coeff_stream = Stream_exact([], order=degree, constant=constant)
                return self.element_class(self, coeff_stream)

            # Make the result exact
            if degree is not None:
                # truncate the series and then possibly make constant
                x_val = x._coeff_stream.order()
                if valuation is None:
                    valuation = x_val
                initial_coefficients = [x[x_val+i] for i in range(degree-valuation)]
                if not any(initial_coefficients):
                    if not constant:
                        return self.zero()
                    # We learned some stuff about x; pass it along
                    x._coeff_stream._approximate_order += len(initial_coefficients)
                    initial_coefficients = []
                coeff_stream = Stream_exact(initial_coefficients,
                                            order=valuation, degree=degree, constant=constant)
                return self.element_class(self, coeff_stream)

            # We are just possibly shifting the result
            stream = self._convert_stream_lazily(x._coeff_stream,
                                                 parent(x)._stream_coefficient_ring)
            ret = self.element_class(self, stream)
            if valuation is None:
                return ret
            return ret.shift(valuation - x._coeff_stream.order())

        # Handle when it is a power series
        if isinstance(x, LazyPowerSeries):
            stream = x._coeff_stream
            if isinstance(stream, Stream_zero):
                return self.zero()
            if x.parent()._arity != 1:
                # Special case for constant series
                if isinstance(stream, Stream_exact) and stream._degree == 1:
                    return self(self._stream_coefficient_ring(stream[0]),
                                valuation=valuation)
                return self._unable_to_convert(x)
            return self._series_from_lazy_power_stream(stream, valuation,
                                                       x.parent().base_ring())

        return None

    def _convert_to_fraction_field(self, x):
        r"""
        Return ``x`` viewed as an element of the fraction field of the
        polynomial ring, or ``None`` if ``x`` cannot be so viewed.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: P = PolynomialRing(QQ, 'z')
            sage: L._convert_to_fraction_field((1 + P.gen()) / (1 + P.gen()^2))
            (z + 1)/(z^2 + 1)
        """
        try:
            FF = self._flat_data_ring.fraction_field()
            return FF(x)
        except (TypeError, ValueError, AttributeError, NotImplementedError):
            return None

    def _series_from_coefficient_list(self, f, valuation, degree, constant):
        r"""
        Return the series whose finitely many coefficients are given
        by the list or tuple ``f``, starting at ``valuation``.

        The coefficients form the finite initial segment of an exact
        stream.  Trailing zeros are absorbed into the constant tail:
        an omitted ``degree`` defaults to one past the last nonzero
        coefficient, and the constant tail (``constant``, zero by
        default) starts at ``degree`` at the latest; entries equal to
        the constant are absorbed as well.  Each coefficient is
        validated eagerly by :meth:`_check_coefficient`, the
        data being materialized.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L._series_from_coefficient_list([0, 1, 2], 0, None, None)
            z + 2*z^2

            sage: L._series_from_coefficient_list([1, 2, 3, 0, 0], 0, None, 2)
            1 + 2*z + 3*z^2 + 2*z^3 + 2*z^4 + 2*z^5 + O(z^6)
        """
        CR = self._stream_coefficient_ring
        if constant is None:
            constant = CR.zero()
        p = [CR(e) for e in f]
        # trailing zeros carry no information; dropping them matches the
        # flat-data route, where the constant tail starts
        # right after the last nonzero coefficient
        while p and not p[-1]:
            p.pop()
        for i, e in enumerate(p, valuation):
            self._check_coefficient(e, i)
        # NOTE: the zero guard relies on truthiness; a coefficient ring
        # whose zero is truthy defeats it and the zero series is then
        # represented exactly instead
        if not any(p) and not constant:
            return self.zero()
        if degree is not None and degree < valuation + len(p):
            raise ValueError("the degree must be greater than the degree of the data")
        coeff_stream = Stream_exact(p, order=valuation, constant=constant,
                                    degree=degree)
        return self.element_class(self, coeff_stream)

    def _check_coefficient(self, e, i):
        r"""
        Check the stream coefficient ``e`` of degree ``i``.

        The coefficient may be materialized (a coefficient list, whose
        finite initial segment forms an exact stream) or lazily
        computed (a coefficient function or iterator).  The base
        implementation imposes no constraint; the multivariate rings and
        the graded completions override this to check homogeneity.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L._check_coefficient(1, 5)
        """

    def _series_from_coefficient_function(self, f, valuation, degree,
                                          constant, check=None):
        r"""
        Return the series whose coefficients are given by the function or
        iterator ``f``.

        Unlike the power series and completion families, an explicit
        ``valuation`` is required: Laurent series have no minimal
        valuation to default to.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L(lambda i: i^2, valuation=-2)
            4*z^-2 + z^-1 + z + 4*z^2 + 9*z^3 + 16*z^4 + O(z^5)
        """
        # ``check`` is ignored: there is no homogeneity notion here
        CR = self._stream_coefficient_ring
        if valuation is None:
            raise ValueError("the valuation must be specified")
        if isinstance(f, (tuple, list)):
            # a list supplies its own degree (``valuation + len(f)``),
            # so ``constant`` may be given without ``degree`` (cf. the
            # ``constant=`` examples in the class docstring)
            return self._series_from_coefficient_list(f, valuation, degree,
                                                      constant)
        if degree is None:
            if constant is not None:
                raise ValueError("constant may only be specified if the degree is specified")
            if callable(f):
                coeff_stream = Stream_function(lambda i: CR(f(i)), self._sparse, valuation)
            else:
                coeff_stream = Stream_iterator(map(CR, _skip_leading_zeros(f)), valuation)
            return self.element_class(self, coeff_stream)

        # degree is not None
        if constant is None:
            constant = CR.zero()
        if callable(f):
            p = [CR(f(i)) for i in range(valuation, degree)]
        else:
            p = [CR(c) for c, _ in zip(_skip_leading_zeros(f), range(valuation, degree))]
        if not any(p) and not constant:
            # NOTE: the guard relies on truthiness; a coefficient ring
            # whose zero is truthy defeats it and the zero series is
            # then represented exactly instead
            return self.zero()
        coeff_stream = Stream_exact(p, order=valuation, constant=constant, degree=degree)
        return self.element_class(self, coeff_stream)

    # The target of the ``unable to convert`` error message; ``None``
    # means the ring itself.
    _conversion_error_target = None

    def _unable_to_convert(self, x):
        r"""
        Raise the error for input that cannot be converted.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L('q')
            Traceback (most recent call last):
            ...
            ValueError: unable to convert q into Lazy Laurent Series Ring in z over Rational Field

        The rings with a ``_conversion_error_target`` name it instead of
        the ring::

            sage: P = LazyPowerSeriesRing(QQ, 'x, y')
            sage: P('q')
            Traceback (most recent call last):
            ...
            ValueError: unable to convert q into a lazy Taylor series
            sage: m = SymmetricFunctions(ZZ).m()
            sage: LazySymmetricFunctions(m)(QQ(1)/2)
            Traceback (most recent call last):
            ...
            ValueError: unable to convert 1/2 into a lazy completion element
        """
        raise ValueError(f"unable to convert {x} into"
                         f" {self._conversion_error_target or self}")

    def undefined(self, valuation=None, name=None):
        r"""
        Return an uninitialized series.

        This is the single place that constructs the uninitialized
        coefficient stream.  The transitional constructor route
        ``L(None, valuation=...)`` delegates here, but keeps its own
        historically grown omitted-valuation behavior (for example,
        ``LazyPowerSeriesRing(QQ, 'z')(None)`` raises while
        ``undefined()`` defaults to valuation 0).

        INPUT:

        - ``valuation`` -- integer; a lower bound for the valuation
          of the series
        - ``name`` -- string; a name that refers to the undefined
          stream in error messages

        Power series can be defined recursively (see
        :meth:`sage.rings.lazy_series.LazyModuleElement.define` for
        more examples).

        .. SEEALSO::

            :meth:`sage.rings.padics.generic_nodes.pAdicRelaxedGeneric.unknown`

        EXAMPLES::

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: s = L.undefined(1)
            sage: s.define(z + (s^2+s(z^2))/2)
            sage: s
            z + z^2 + z^3 + 2*z^4 + 3*z^5 + 6*z^6 + 11*z^7 + O(z^8)

        Alternatively::

            sage: L.<z> = LazyLaurentSeriesRing(QQ)
            sage: f = L(None, valuation=-1)
            sage: f.define(z^-1 + z^2*f^2)
            sage: f
            z^-1 + 1 + 2*z + 5*z^2 + 14*z^3 + 42*z^4 + 132*z^5 + O(z^6)

        An omitted valuation defaults to the minimal valuation of the
        ring::

            sage: D = LazyDirichletSeriesRing(QQ, 's')
            sage: d = D.undefined()
            sage: g = D(constant=1, valuation=2)
            sage: d.define(D.one() + g*d)
            sage: d
            1 + 1/(2^s) + 1/(3^s) + 2/4^s + 1/(5^s) + 3/6^s + 1/(7^s) + O(1/(8^s))

        The valuation is validated as in the constructor::

            sage: P = LazyPowerSeriesRing(QQ, 'x')
            sage: P.undefined(-1)
            Traceback (most recent call last):
            ...
            ValueError: the valuation of a Taylor series must be nonnegative
            sage: m = SymmetricFunctions(ZZ).m()
            sage: LazySymmetricFunctions(m).undefined(-1)
            Traceback (most recent call last):
            ...
            ValueError: the valuation of a lazy completion element must be nonnegative
            sage: D.undefined(0)
            Traceback (most recent call last):
            ...
            ValueError: the valuation must be a positive integer
        """
        if valuation is None:
            # the default equals ``_minimal_valuation`` and therefore
            # passes the check by construction; ``None`` means that
            # the valuation of the uninitialized series is only
            # determined by ``define()`` (Laurent series and
            # pseudo-differential operators)
            valuation = self._minimal_valuation
        else:
            self._check_valuation(valuation)
        coeff_stream = Stream_uninitialized(valuation, name=name)
        return self.element_class(self, coeff_stream)

    unknown = undefined

    def _terms_of_degree(self, n, R):
        r"""
        Return the list of terms occurring in a coefficient of degree
        ``n`` such that coefficients are in the ring ``R``.

        For example, if ``self`` is a univariate Laurent, power, or
        Dirichlet series, this is the list containing the one of the
        base ring.  If ``self`` is a multivariate power series, this
        is the list of monomials of total degree ``n``.  If ``self``
        is a lazy symmetric function, this is the list of basis
        elements of total degree ``n``.

        EXAMPLES::

            sage: s = SymmetricFunctions(ZZ).s()
            sage: L = LazySymmetricFunctions(s)
            sage: m = L._terms_of_degree(3, ZZ); m
            [s[3], s[2, 1], s[1, 1, 1]]
        """
        raise NotImplementedError

    def _weight_variables(self):
        r"""
        Return the list of degree one weight variables of the base ring
        into which undetermined coefficients are refined.

        By default, undetermined coefficients are not refined: the
        default is relevant for rings without a plethysm (composition)
        operation, where the base ring variables are not raised by
        Adams operations.  Subclasses with a plethysm override this.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ['q'], 'z')
            sage: L._weight_variables()
            []
        """
        return []

    def define_implicitly(self, series, equations, max_lookahead=1):
        r"""
        Define series by solving functional equations.

        INPUT:

        - ``series`` -- list of undefined series or pairs each
          consisting of a series and its initial values
        - ``equations`` -- list of equations defining the series
        - ``max_lookahead``-- (default: ``1``); a positive integer
          specifying how many elements beyond the currently known
          (i.e., approximate) order of each equation to extract
          linear equations from

        .. NOTE::

            A returned coefficient is determined by the retained
            (linear or specially collected) equations, subject to the
            currently searched weight-degree support.  Residuals that
            still contain undetermined coefficients are pending and
            are checked again later; they are not a certificate that
            the returned coefficient extends to a full solution, nor
            that it is unique.  In particular, nonlinear systems can
            have several solutions and no computable uniqueness cap is
            available in general.

            Errors are therefore unsatisfiability certificates only
            in elementary cases (e.g. a nonzero constant equation).
            "Could not determine any coefficients" means that the
            collected equations did not determine a sufficient
            coefficient; "no solution within the searched weight-degree
            support" means that the support bound was exhausted.  Both
            are different from a proof that the original system has no
            solution.

        EXAMPLES::

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: f = L.undefined(0)
            sage: F = diff(f, 2)
            sage: L.define_implicitly([(f, [1, 0])], [F + f])
            sage: f
            1 - 1/2*z^2 + 1/24*z^4 - 1/720*z^6 + O(z^7)
            sage: cos(z)
            1 - 1/2*z^2 + 1/24*z^4 - 1/720*z^6 + O(z^7)
            sage: F
            -1 + 1/2*z^2 - 1/24*z^4 + 1/720*z^6 + O(z^7)

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: f = L.undefined(0)
            sage: L.define_implicitly([f], [2*z*f(z^3) + z*f^3 - 3*f + 3])
            sage: f
            1 + z + z^2 + 2*z^3 + 5*z^4 + 11*z^5 + 28*z^6 + O(z^7)

        From Exercise 6.63b in [EnumComb2]_::

            sage: g = L.undefined()
            sage: z1 = z*diff(g, z)
            sage: z2 = z1 + z^2 * diff(g, z, 2)
            sage: z3 = z1 + 3 * z^2 * diff(g, z, 2) + z^3 * diff(g, z, 3)
            sage: e1 = g^2 * z3 - 15*g*z1*z2 + 30*z1^3
            sage: e2 = g * z2 - 3 * z1^2
            sage: e3 = g * z2 - 3 * z1^2
            sage: e = e1^2 + 32 * e2^3 - g^10 * e3^2
            sage: L.define_implicitly([(g, [1, 2])], [e])

            sage: sol = L(lambda n: 1 if not n else (2 if is_square(n) else 0)); sol
            1 + 2*z + 2*z^4 + O(z^7)
            sage: all(g[i] == sol[i] for i in range(50))
            True

        Some more examples over different rings::

            sage: L.<z> = LazyPowerSeriesRing(SR)
            sage: G = L.undefined(0)
            sage: L.define_implicitly([(G, [ln(2)])], [diff(G) - exp(-G(-z))])
            sage: G
            log(2) + z + 1/2*z^2 + (-1/12*z^4) + 1/45*z^6 + O(z^7)

            sage: L.<z> = LazyPowerSeriesRing(RR)
            sage: G = L.undefined(0)
            sage: L.define_implicitly([(G, [log(2)])], [diff(G) - exp(-G(-z))])
            sage: G
            0.693147180559945 + 1.00000000000000*z + 0.500000000000000*z^2
             - 0.0833333333333333*z^4 + 0.0222222222222222*z^6 + O(1.00000000000000*z^7)

        We solve the recurrence relation in (3.12) of Prellberg and Brak
        :doi:`10.1007/BF02183685`::

            sage: q, y = QQ['q,y'].fraction_field().gens()
            sage: L.<x> = LazyPowerSeriesRing(q.parent())
            sage: R = L.undefined()
            sage: L.define_implicitly([(R, [0])], [(1-q*x)*R - (y*q*x+y)*R(q*x) - q*x*R*R(q*x) - x*y*q])
            sage: R[0]
            0
            sage: R[1]
            (-q*y)/(q*y - 1)
            sage: R[2]
            (q^3*y^2 + q^2*y)/(q^3*y^2 - q^2*y - q*y + 1)
            sage: R[3].factor()
            (-1) * y * q^3 * (q*y - 1)^-2 * (q^2*y - 1)^-1 * (q^3*y - 1)^-1
             * (q^4*y^3 + q^3*y^2 + q^2*y^2 - q^2*y - q*y - 1)

            sage: Rp = L.undefined(1)
            sage: L.define_implicitly([Rp], [(y*q*x+y)*Rp(q*x) + q*x*Rp*Rp(q*x) + x*y*q - (1-q*x)*Rp])
            sage: all(R[n] == Rp[n] for n in range(7))
            True

        Another example::

            sage: L.<z> = LazyPowerSeriesRing(QQ["x,y,f1,f2"].fraction_field())
            sage: L.base_ring().inject_variables()
            Defining x, y, f1, f2
            sage: F = L.undefined()
            sage: L.define_implicitly([(F, [0, f1, f2])], [F(2*z) - (1+exp(x*z)+exp(y*z))*F - exp((x+y)*z)*F(-z)])
            sage: F
            f1*z + f2*z^2 + ((-1/6*x*y*f1+1/3*x*f2+1/3*y*f2)*z^3)
             + ((-1/24*x^2*y*f1-1/24*x*y^2*f1+1/12*x^2*f2+1/12*x*y*f2+1/12*y^2*f2)*z^4)
             + ... + O(z^8)
            sage: sol = 1/(x-y)*((2*f2-y*f1)*(exp(x*z)-1)/x - (2*f2-x*f1)*(exp(y*z)-1)/y)
            sage: F - sol
            O(z^7)

        We need to specify the initial values for the degree 1 and 2
        components to get a unique solution in the previous example::

            sage: L.<z> = LazyPowerSeriesRing(QQ['x','y','f1'].fraction_field())
            sage: L.base_ring().inject_variables()
            Defining x, y, f1
            sage: F = L.undefined()
            sage: L.define_implicitly([F], [F(2*z) - (1+exp(x*z)+exp(y*z))*F - exp((x+y)*z)*F(-z)])
            sage: F
            <repr(...) failed: ValueError: could not determine any coefficients, since the linear system has a nontrivial kernel; kernel direction: series[2] += 1, series[3] += 1/3*x + 1/3*y:
                coefficient [3]: 6*series[3] + (-2*x - 2*y)*series[2] + (x*y)*series[1] == 0>

        Let us now try to only specify the degree 0 and degree 1
        components.  We will see that this is still not enough to
        remove the ambiguity, so an error is raised.  However, we
        will see that the dependence on ``series[1]`` disappears.
        The equation which has no unique solution is now
        ``6*series[3] + (-2*x - 2*y)*series[2] + (x*y*f1) == 0``.::

            sage: F = L.undefined()
            sage: L.define_implicitly([(F, [0, f1])], [F(2*z) - (1+exp(x*z)+exp(y*z))*F - exp((x+y)*z)*F(-z)])
            sage: F
            <repr(...) failed: ValueError: could not determine any coefficients, since the linear system has a nontrivial kernel; kernel direction: series[2] += 1, series[3] += 1/3*x + 1/3*y:
                coefficient [3]: ... == 0>

        (Note that the order of summands of the equation in the error
        message is not deterministic.)

        Laurent series examples::

            sage: L.<z> = LazyLaurentSeriesRing(QQ)
            sage: f = L.undefined(-1)
            sage: L.define_implicitly([(f, [5])], [2+z*f(z^2) - f])
            sage: f
            5*z^-1 + 2 + 2*z + 2*z^3 + O(z^6)
            sage: 2 + z*f(z^2) - f
            O(z^6)

            sage: g = L.undefined(-2)
            sage: L.define_implicitly([(g, [5])], [2+z*g(z^2) - g])
            sage: g
            <repr(...) failed: ValueError: no solution as the coefficient in degree -3 of the equation is 5 != 0>

        A bivariate example::

            sage: L.<x, y> = LazyPowerSeriesRing(QQ)
            sage: B = L.undefined()
            sage: eq = y*B^2 + 1 - B(x, x-y)
            sage: L.define_implicitly([B], [eq])
            sage: B
            1 + (x-y) + (2*x*y-2*y^2) + (4*x^2*y-7*x*y^2+3*y^3)
             + (2*x^3*y+6*x^2*y^2-18*x*y^3+10*y^4)
             + (30*x^3*y^2-78*x^2*y^3+66*x*y^4-18*y^5)
             + (28*x^4*y^2-12*x^3*y^3-128*x^2*y^4+180*x*y^5-68*y^6) + O(x,y)^7

        Knödel walks::

             sage: L.<z, x> = LazyPowerSeriesRing(QQ)
             sage: F = L.undefined()
             sage: eq = F(z, x)*(x^2*z-x+z) - (z - x*z^2 - x^2*z^2)*F(z, 0) + x
             sage: L.define_implicitly([F], [eq])
             sage: F
             1 + (2*z^2+z*x) + (z^3+z^2*x) + (5*z^4+3*z^3*x+z^2*x^2)
              + (5*z^5+4*z^4*x+z^3*x^2) + (15*z^6+10*z^5*x+4*z^4*x^2+z^3*x^3)
              + O(z,x)^7

        Bicolored rooted trees with black and white roots::

            sage: L.<x, y> = LazyPowerSeriesRing(QQ)
            sage: A = L.undefined()
            sage: B = L.undefined()
            sage: L.define_implicitly([A, B], [A - x*exp(B), B - y*exp(A)])
            sage: A
            x + x*y + (x^2*y+1/2*x*y^2) + (1/2*x^3*y+2*x^2*y^2+1/6*x*y^3)
            + (1/6*x^4*y+3*x^3*y^2+2*x^2*y^3+1/24*x*y^4)
            + (1/24*x^5*y+8/3*x^4*y^2+27/4*x^3*y^3+4/3*x^2*y^4+1/120*x*y^5)
            + O(x,y)^7

            sage: h = SymmetricFunctions(QQ).h()
            sage: S = LazySymmetricFunctions(h)
            sage: E = S(lambda n: h[n])
            sage: T = LazySymmetricFunctions(tensor([h, h]))
            sage: X = tensor([h[1],h[[]]])
            sage: Y = tensor([h[[]],h[1]])
            sage: A = T.undefined()
            sage: B = T.undefined()
            sage: T.define_implicitly([A, B], [A - X*E(B), B - Y*E(A)])
            sage: A[:3]
            [h[1] # h[], h[1] # h[1]]

        Permutations with two kinds of labels such that each cycle
        contains at least one element of each kind (defined
        implicitly to have a test)::

            sage: p = SymmetricFunctions(QQ).p()
            sage: S = LazySymmetricFunctions(p)
            sage: P = S(lambda n: sum(p[la] for la in Partitions(n)))
            sage: T = LazySymmetricFunctions(tensor([p, p]))
            sage: X = tensor([p[1],p[[]]])
            sage: Y = tensor([p[[]],p[1]])
            sage: A = T.undefined()
            sage: T.define_implicitly([A], [P(X)*P(Y)*A - P(X+Y)])
            sage: A[:4]
            [p[] # p[], 0, p[1] # p[1], p[1] # p[1, 1] + p[1, 1] # p[1]]

        The Frobenius character of labelled Dyck words::

            sage: h = SymmetricFunctions(QQ).h()
            sage: L.<t, u> = LazyPowerSeriesRing(h.fraction_field())
            sage: D = L.undefined()
            sage: s1 = L.sum(lambda n: h[n]*t^(n+1)*u^(n-1), 1)
            sage: L.define_implicitly([D], [u*D - u - u*s1*D - t*(D - D(t, 0))])
            sage: D
            h[] + h[1]*t^2 + ((h[1,1]+h[2])*t^4+h[2]*t^3*u)
             + ((h[1,1,1]+3*h[2,1]+h[3])*t^6+(2*h[2,1]+h[3])*t^5*u+h[3]*t^4*u^2)
             + O(t,u)^7

        Equations may be given as factories, callables returning an
        equation or a list of equations, typically closing over the
        series.  The solver then checks the residual of the solution
        on freshly built equations, so that a wrong solution is caught
        instead of returned silently.  Over a fraction field, the
        undetermined coefficients are not refined by weight variables,
        so that the solver treats them as fixed under the Adams
        operation and commits to a wrong solution, which the residual
        check turns into a loud failure (the solution is `C = q`)::

            sage: R = PolynomialRing(QQ, 'q'); K = R.fraction_field(); q = K.gen()
            sage: p = SymmetricFunctions(K).p()
            sage: L = LazySymmetricFunctions(p)
            sage: P2 = L(p[2])
            sage: C = L.undefined(0)
            sage: L.define_implicitly([C], [lambda: C*P2 + P2(C*L(p[1])) - (q+q**2)*P2])
            sage: C[2]
            Traceback (most recent call last):
            ...
            ValueError: the implicit definition is not satisfied: the equation has residual (1/2*q^4-1/2*q)*p[2] in degree 2

        A single factory may be given for all the equations of a
        system::

            sage: h = SymmetricFunctions(QQ).h()
            sage: L = LazySymmetricFunctions(h)
            sage: X = L(h[1]); E2 = L(h[2])
            sage: A = L.undefined(1)
            sage: L.define_implicitly([A], lambda: A - X - E2(A))
            sage: [A[i] for i in range(4)]
            [0, h[1], h[2], h[2, 1]]

        The weight degree of the solution of an implicit definition
        may exceed the weight-degree support in which the undetermined
        coefficients are initially searched.  If the equations are
        given as factories, the search is then restarted with a larger
        support::

            sage: h = SymmetricFunctions(QQ['q']).h()
            sage: q = h.base_ring().gen(0)
            sage: L = LazySymmetricFunctions(h)
            sage: p_2 = L(h[2])
            sage: D = L.undefined(1)
            sage: L.define_implicitly([D], [lambda: p_2(D) - q^10*p_2])
            sage: D[1]
            q^5*h[1]

        TESTS::

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: f = L.undefined(1)
            sage: L.define_implicitly([f], [log(1+f) - ~(1 + f) + 1])
            sage: f
            O(z^8)

            sage: f = L.undefined(0)
            sage: fp = f.derivative()
            sage: g = L(lambda n: 0 if n < 10 else 1, 0)
            sage: L.define_implicitly([f], [f.derivative() * g + f])
            sage: f[0]
            0
            sage: fp[0]
            0
            sage: fp[1]
            0
            sage: fp[2]
            0
            sage: f[1]
            0

        Some systems of coupled functional equations::

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: A = L.undefined()
            sage: B = L.undefined()
            sage: L.define_implicitly([A, B], [A - B, A + B + 2])
            sage: A
            -1 + O(z^7)
            sage: B
            -1 + O(z^7)

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: A = L.undefined()
            sage: B = L.undefined()
            sage: FA = A^2 + B - 2 - z*B
            sage: FB = B^2 - A
            sage: L.define_implicitly([(A, [1]), (B, [1])], [FA, FB])
            sage: A^2 + B - 2 - z*B
            O(z^7)
            sage: B^2 - A
            O(z^7)

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: A = L.undefined()
            sage: B = L.undefined()
            sage: FA = A^2 + B^2 - 2 - z*B
            sage: FB = B^3 + 2*A^3 - 3 - z*(A + B)
            sage: L.define_implicitly([(A, [1]), (B, [1])], [FA, FB])
            sage: A^2 + B^2 - 2 - z*B
            O(z^7)
            sage: B^3 + 2*A^3 - 3 - z*(A + B)
            O(z^7)

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: A = L.undefined(valuation=3)
            sage: B = L.undefined(valuation=2)
            sage: C = L.undefined(valuation=2)
            sage: FA = (A^2 + B^2)*z^2
            sage: FB = A*B*z
            sage: FC = (A + B + C)*z^2
            sage: L.define_implicitly([A, B, C], [FA, FB, FC])
            sage: A
            O(z^10)
            sage: B
            O(z^16)
            sage: C
            O(z^23)

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: A = L.undefined()
            sage: B = L.undefined()
            sage: C = L.undefined()
            sage: L.define_implicitly([A, B, C], [B - C - 1, B*z + 2*C + 1, A + 2*C + 1])
            sage: A + 2*C + 1
            O(z^7)

        The following system does not determine `B`, but the solver
        will inductively discover that each coefficient of `A` must
        be zero.  Therefore, asking for a coefficient of `B` will
        loop forever::

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: A = L.undefined()
            sage: B = L.undefined()
            sage: C = L.undefined()
            sage: D = L.undefined()
            sage: L.define_implicitly([(A, [0,0,0]), (B, [0,0]), (C, [0,0]), (D, [0,0])], [C^2 + D^2, A + B + C + D, A*D])
            sage: B[2]  # not tested

        A bivariate example involving composition of series::

            sage: R.<z,q> = LazyPowerSeriesRing(QQ)
            sage: g = R.undefined()
            sage: R.define_implicitly([g], [g - (z*q + z*g*~(1-g))])
            sage: g
            z*q + z^2*q + z^3*q + (z^4*q+z^3*q^2) + (z^5*q+3*z^4*q^2) + O(z,q)^7

        Composing with an undefined series is allowed: the valuation of
        the inner series is only checked when a coefficient of the
        composition is computed, so that the following system, whose
        solution has valuation zero, can be solved::

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: f = 1/(1-z)
            sage: A = L.undefined()
            sage: c = f(A)
            sage: L.define_implicitly([A], [A - z - z^2*c])
            sage: A
            z + z^2 + z^3 + 2*z^4 + 4*z^5 + 9*z^6 + O(z^7)

        If the composition is not defined because the solution has a
        nonzero constant term, this only shows when the composition
        is computed::

            sage: A = L.undefined()
            sage: c = f(A)
            sage: L.define_implicitly([A], [A - 1 - z])
            sage: c[0]
            Traceback (most recent call last):
            ...
            ValueError: can only compose with a series of positive valuation, or of valuation zero if the outer series has finite support

        The following does not work, because the equations
        determining the coefficients come in bad order::

            sage: L.<x,y,t> = LazyPowerSeriesRing(QQ)
            sage: A = L.undefined(name="A")
            sage: B = L.undefined(name="B")
            sage: eq0 = t*x*y*B(0, 0, t) + (t - x*y)*A(x, y, t) + x*y - t*A(0, y, t)
            sage: eq1 = (t*x-t)*B(0, y, t) + (t - x*y)*B(x, y, t)
            sage: L.define_implicitly([A, B], [eq0, eq1])
            sage: A[1]
            Traceback (most recent call last):
            ...
            ValueError: could not determine any coefficients, since the linear system has a nontrivial kernel; kernel direction: B[t] += -1, B[x*t] += 1, B[x*y] += -1:
            equation 0:
                coefficient [x*y*t]: A[x*y] - A[t] == 0
            equation 1:
                coefficient [x*t^2]: B[x*t] + B[t] == 0
                coefficient [x*y*t]: B[x*y] - B[t] == 0

        Check the error message in the case of symmetric functions::

            sage: p = SymmetricFunctions(QQ).p()
            sage: T = LazySymmetricFunctions(tensor([p, p]))
            sage: X = tensor([p[1],p[[]]])
            sage: Y = tensor([p[[]],p[1]])
            sage: A = T.undefined(name="A")
            sage: B = T.undefined(name="B")
            sage: T.define_implicitly([A, B], [X*A - Y*B])
            sage: A
            <repr(...) failed: ValueError: could not determine any coefficients, since the linear system has a nontrivial kernel; kernel direction: A[p[] # p[1]] += -1, B[p[1] # p[]] += -1:
                coefficient [p[1] # p[1]]: -B[p[1] # p[]] + A[p[] # p[1]] == 0>

        A kernel direction can also indicate a genuinely non-unique
        solution: with a weight variable `q`, the equation below only
        forces the sum of the two degree-zero coefficients, since
        `psi_2(q - 1) = q^2 - 1 = (1 + q)(q - 1)`::

            sage: R = PolynomialRing(QQ, 'q'); q = R.gen()
            sage: h = SymmetricFunctions(R).h()
            sage: p = SymmetricFunctions(R).p()
            sage: L = LazySymmetricFunctions(h)
            sage: A = L.undefined()
            sage: L.define_implicitly([A], [p([2])(A) - (1 + q)*A + q])
            sage: A[0]
            Traceback (most recent call last):
            ...
            ValueError: could not determine any coefficients, since the linear system has a nontrivial kernel; kernel direction: series[h[]] += -1, series[q*h[]] += 1:
                coefficient [h[]]: (-q)*series[q*h[]] + (-q)*series[h[]] + q == 0

        An equation that is not a lazy series of this ring, e.g. one
        mentioning a weight that is not in the base ring, is rejected
        with a hint::

            sage: m = SymmetricFunctions(QQ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: R.<q> = QQ[]
            sage: A = L.undefined()
            sage: L.define_implicitly([A], [q*L(m[1]) - L(m[2])])
            Traceback (most recent call last):
            ...
            ValueError: the equation ... is not an element of Lazy completion of Symmetric Functions over Rational Field in the monomial basis: the equations must be lazy series of this ring, built from the undefined series

        Mutually dependent systems defined in separate calls, possibly
        over different rings, are solved together::

            sage: Lx.<x> = LazyPowerSeriesRing(QQ)
            sage: Ly.<y> = LazyPowerSeriesRing(QQ)
            sage: A = Lx.undefined(); B = Ly.undefined()
            sage: Lx.define_implicitly([A], [A - 1, B(x) - 2])
            sage: Ly.define_implicitly([B], [B - 1 - A(y)])
            sage: A[:4], B[:4]
            ([1, 0, 0, 0], [2, 0, 0, 0])

        A failed attempt to read a coefficient before the other
        system is defined does not prevent the joint solution::

            sage: A = Lx.undefined(); B = Ly.undefined()
            sage: Lx.define_implicitly([A], [A - 1 - x*B(x)])
            sage: A[0]
            1
            sage: A[1]
            Traceback (most recent call last):
            ...
            ValueError: stream is not yet defined
            sage: Ly.define_implicitly([B], [B - 1 - A(y)])
            sage: A[:5], B[:5]
            ([1, 2, 2, 2, 2], [2, 2, 2, 2, 2])

        A system which is only referenced, without referencing back,
        is solved by its own equations::

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: C = L.undefined(); D = L.undefined()
            sage: L.define_implicitly([C], [C - 1 - z*C^2])
            sage: L.define_implicitly([D], [D - C - z*D])
            sage: D[:5]
            [1, 2, 4, 9, 23]

        A merged system is solved with the largest of the lookaheads
        of its parts; the system of ``A`` below is underdetermined at
        ``max_lookahead=1``::

            sage: A = L.undefined(); B = L.undefined()
            sage: L.define_implicitly([A], [A - B], max_lookahead=1)
            sage: L.define_implicitly([B], [z*(A - B), z*(A - B) + z^2*(A - 1)],
            ....:                  max_lookahead=2)
            sage: A[:4]
            [1, 0, 0, 0]

        An example we cannot solve because we only look at the next
        non-vanishing equations::

            sage: L.<x> = LazyPowerSeriesRing(QQ)
            sage: A = L.undefined()
            sage: eq1 = diff(A, x) + diff(A, x, 2)
            sage: eq2 = A + diff(A, x) + diff(A, x, 2)
            sage: L.define_implicitly([A], [eq1, eq2])
            sage: A[1]
            Traceback (most recent call last):
            ...
            ValueError: could not determine any coefficients, since the linear system has a nontrivial kernel; kernel direction: series[1] += -2, series[2] += 1:
            equation 0:
                coefficient [0]: 2*series[2] + series[1] == 0
            equation 1:
                coefficient [0]: 2*series[2] + series[1] == 0

            sage: A = L.undefined()
            sage: eq1 = diff(A, x) + diff(A, x, 2)
            sage: eq2 = A + diff(A, x) + diff(A, x, 2)
            sage: L.define_implicitly([A], [eq1, eq2], max_lookahead=2)
            sage: A
            O(x^7)
        """
        s = [a[0]._coeff_stream if isinstance(a, (tuple, list))
             else a._coeff_stream
             for a in series]
        ics = [a[1] if isinstance(a, (tuple, list))
               else []
               for a in series]
        # an equation may be given as a factory, a callable receiving
        # the list of series and returning the equation; factories
        # allow the solver to verify the residual of the solution on
        # freshly built equations after solving
        from sage.structure.element import Element

        def equation_stream(eq):
            if eq.parent() is not self:
                try:
                    eq = self(eq)
                except (ArithmeticError, TypeError, ValueError):
                    raise ValueError(
                        "the equation %s is not an element of %s: the"
                        " equations must be lazy series of this ring,"
                        " built from the undefined series" % (eq, self)) from None
            return eq._coeff_stream

        factories = []
        eqs = []
        if not isinstance(equations, (list, tuple)):
            # a single factory for all equations
            factories.append(equations)
            built = equations()
            equations = (built if isinstance(built, (list, tuple))
                         else [built])
        for eq in equations:
            if isinstance(eq, Element):
                eqs.append(equation_stream(eq))
            else:
                # an equation factory: a callable returning an
                # equation or a list of equations, typically closing
                # over the series; it allows the solver to verify the
                # residual of the solution on freshly built equations
                factories.append(eq)
                built = eq()
                if isinstance(built, (list, tuple)):
                    eqs.extend(equation_stream(e) for e in built)
                else:
                    eqs.append(equation_stream(built))
        if not factories:
            factories = None
        for f, ic in zip(s, ics):
            f.define_implicitly(s, ic, eqs,
                                self.base_ring(),
                                self._stream_coefficient_ring,
                                self._terms_of_degree,
                                max_lookahead=max_lookahead,
                                equation_factories=factories,
                                weight_variables=self._weight_variables())

        # systems whose equations are mutually dependent with the
        # equations of the new system, possibly through further
        # systems, are solved together with it: merge them into a
        # single system
        if s:
            merged = _mutually_dependent_systems(s, eqs)
            if merged:
                _merge_implicit_systems(s[0], merged)

    class options(GlobalOptions):
        r"""
        Set and display the options for lazy series.

        If no parameters are set, then the function returns a copy of
        the options dictionary.

        The ``options`` to lazy series can be accessed as using
        :class:`LazySeriesRing.options`.

        @OPTIONS@

        EXAMPLES::

            sage: LLS.<z> = LazyLaurentSeriesRing(QQ)
            sage: LLS.options
            Current options for lazy series rings
              - constant_length:   3
              - display_length:    7
              - halting_precision: None
              - secure:            False

            sage: LLS.options.display_length
            7
            sage: f = 1 / (1 + z)
            sage: f
            1 - z + z^2 - z^3 + z^4 - z^5 + z^6 + O(z^7)
            sage: LLS.options.display_length = 10
            sage: f
            1 - z + z^2 - z^3 + z^4 - z^5 + z^6 - z^7 + z^8 - z^9 + O(z^10)
            sage: g = LLS(lambda n: n^2, valuation=-2, degree=5, constant=42)
            sage: g
            4*z^-2 + z^-1 + z + 4*z^2 + 9*z^3 + 16*z^4 + 42*z^5 + 42*z^6 + 42*z^7 + O(z^8)
            sage: h = 1 / (1 - z)  # This is exact
            sage: h
            1 + z + z^2 + O(z^3)
            sage: LLS.options.constant_length = 1
            sage: g
            4*z^-2 + z^-1 + z + 4*z^2 + 9*z^3 + 16*z^4 + 42*z^5 + O(z^6)
            sage: h
            1 + O(z)
            sage: LazyLaurentSeriesRing.options._reset()
            sage: LazyLaurentSeriesRing.options.display_length
            7
        """
        NAME = 'lazy series rings'
        module = 'sage.rings.lazy_series_ring'
        display_length = dict(default=7,
                              description='the number of coefficients to display from the valuation',
                              checker=lambda x: x in ZZ and x > 0)
        constant_length = dict(default=3,
                               description='the number of coefficients to display for nonzero constant series',
                               checker=lambda x: x in ZZ and x > 0)
        halting_precision = dict(default=None,
                                 description='the number of coefficients, beginning with the approximate valuation, to check in equality tests',
                                 checker=lambda x: x is None or x in ZZ and x > 0)
        secure = dict(default=False,
                      description='whether to raise an error when a comparison is unknown',
                      checker=lambda x: x is True or x is False)

    @cached_method
    def one(self):
        r"""
        Return the constant series `1`.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: L.one()
            1

            sage: L = LazyPowerSeriesRing(ZZ, 'z')
            sage: L.one()
            1

            sage: m = SymmetricFunctions(ZZ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L.one()
            m[]
        """
        BR = self.base_ring()
        coeff_stream = Stream_exact([BR.one()], constant=BR.zero(), order=0)
        return self.element_class(self, coeff_stream)

    @cached_method
    def zero(self):
        r"""
        Return the zero series.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: L.zero()
            0

            sage: s = SymmetricFunctions(ZZ).s()
            sage: L = LazySymmetricFunctions(s)
            sage: L.zero()
            0

            sage: L = LazyDirichletSeriesRing(ZZ, 'z')
            sage: L.zero()
            0

            sage: L = LazyPowerSeriesRing(ZZ, 'z')
            sage: L.zero()
            0
        """
        return self.element_class(self, Stream_zero())

    def characteristic(self):
        """
        Return the characteristic of this lazy power series ring, which
        is the same as the characteristic of its base ring.

        EXAMPLES::

            sage: L.<t> = LazyLaurentSeriesRing(ZZ)
            sage: L.characteristic()
            0

            sage: R.<w> = LazyLaurentSeriesRing(GF(11)); R
            Lazy Laurent Series Ring in w over Finite Field of size 11
            sage: R.characteristic()
            11

            sage: R.<x, y> = LazyPowerSeriesRing(GF(7)); R
            Multivariate Lazy Taylor Series Ring in x, y over Finite Field of size 7
            sage: R.characteristic()
            7

            sage: L = LazyDirichletSeriesRing(ZZ, "s")
            sage: L.characteristic()
            0
        """
        return self.base_ring().characteristic()

    def _coerce_map_from_(self, S):
        """
        Return ``True`` if a coercion from ``S`` exists.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(GF(2), 'z')
            sage: L.has_coerce_map_from(ZZ)
            True
            sage: L.has_coerce_map_from(GF(2))
            True
            sage: R = LazyPowerSeriesRing(ZZ, 'z')
            sage: L.has_coerce_map_from(R)
            True

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: R = LazyPowerSeriesRing(QQ, 'z')
            sage: L.has_coerce_map_from(R)
            True
            sage: R = LazyPowerSeriesRing(ZZ, 'z')
            sage: L.has_coerce_map_from(R)
            True
            sage: R = LazyPowerSeriesRing(ZZ['t'], 'z')
            sage: L.has_coerce_map_from(R)
            False

            sage: L = LazyPowerSeriesRing(GF(2), 'z')
            sage: L.has_coerce_map_from(ZZ)
            True
            sage: L.has_coerce_map_from(GF(2))
            True

            sage: s = SymmetricFunctions(GF(2)).s()
            sage: L = LazySymmetricFunctions(s)
            sage: L.has_coerce_map_from(ZZ)
            True
            sage: L.has_coerce_map_from(GF(2))
            True
        """
        if self.base_ring().has_coerce_map_from(S):
            return True

        R = self._flat_data_ring
        if R.has_coerce_map_from(S):
            return True

        if (isinstance(S, LazySeriesRing)
            and self._flat_data_ring.has_coerce_map_from(S._flat_data_ring)):
            return True

        return None

    def _coerce_map_from_base_ring(self):
        """
        Return a coercion map from the base ring of ``self``.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: phi = L._coerce_map_from_base_ring()
            sage: phi(2)
            2
            sage: phi(2, valuation=-2)
            2*z^-2
            sage: phi(2, valuation=-2, constant=3, degree=1)
            2*z^-2 + 3*z + 3*z^2 + 3*z^3 + O(z^4)

            sage: L = LazyDirichletSeriesRing(QQ, 'z')
            sage: phi = L._coerce_map_from_base_ring()
            sage: m = phi(2)
            sage: m
            2
            sage: m = phi(2, valuation=2)
            sage: m
            2/2^z
            sage: m = phi(2, valuation=2, constant=4)
            sage: m
            2/2^z + 4/3^z + 4/4^z + 4/5^z + O(1/(6^z))
        """
        # Return a DefaultConvertMap_unique; this can pass additional
        # arguments to _element_constructor_, unlike the map returned
        # by UnitalAlgebras.ParentMethods._coerce_map_from_base_ring.
        return self._generic_coerce_map(self.base_ring())

    def is_sparse(self):
        """
        Return whether ``self`` is sparse or not.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z', sparse=False)
            sage: L.is_sparse()
            False

            sage: L = LazyLaurentSeriesRing(ZZ, 'z', sparse=True)
            sage: L.is_sparse()
            True
        """
        return self._sparse

    def is_exact(self):
        """
        Return if ``self`` is exact or not.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: L.is_exact()
            True
            sage: L = LazyLaurentSeriesRing(RR, 'z')
            sage: L.is_exact()
            False
        """
        return self.base_ring().is_exact()

    def prod(self, f, a=None, b=infinity, add_one=False):
        r"""
        The product of elements of ``self``.

        INPUT:

        - ``f`` -- list (or iterable) of elements of ``self``
        - ``a``, ``b`` -- optional arguments
        - ``add_one`` -- (default: ``False``) if ``True``, then converts a
          lazy series `p_i` from ``args`` into `1 + p_i` for the product

        If ``a`` and ``b`` are both integers, then this returns the product
        `\prod_{i=a}^b f(i)`, where `f(i) = p_i` if ``add_one=False`` or
        `f(i) = 1 + p_i` otherwise. If ``b`` is not specified, then we consider
        `b = \infty`. Note this corresponds to the Python ``range(a, b+1)``.

        If `a` is any other iterable, then this returns the product
        `\prod_{i \in a} f(i)`, where `f(i) = p_i` if ``add_one=False`` or
        `f(i) = 1 + p_i`.

        .. NOTE::

            For infinite products, it is faster to use ``add_one=True`` since
            the implementation is based on `p_i` in `\prod_i (1 + p_i)`.

        .. WARNING::

            When ``f`` is an infinite generator, then the first argument
            ``a`` must be ``True``. Otherwise this will loop forever.

        .. WARNING::

            For an *infinite* product of the form `\prod_i (1 + p_i)`,
            if `p_i = 0`, then this will loop forever.

        EXAMPLES::

            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: euler = L.prod(lambda n: 1 - t^n, PositiveIntegers())
            sage: euler
            1 - t - t^2 + t^5 + O(t^7)
            sage: 1 / euler
            1 + t + 2*t^2 + 3*t^3 + 5*t^4 + 7*t^5 + 11*t^6 + O(t^7)
            sage: euler - L.euler()
            O(t^7)
            sage: L.prod(lambda n: -t^n, 1, add_one=True)
            1 - t - t^2 + t^5 + O(t^7)

            sage: L.prod((1 - t^n for n in PositiveIntegers()), True)
            1 - t - t^2 + t^5 + O(t^7)
            sage: L.prod((-t^n for n in PositiveIntegers()), True, add_one=True)
            1 - t - t^2 + t^5 + O(t^7)

            sage: L.prod((1 + t^(n-3) for n in PositiveIntegers()), True)
            2*t^-3 + 4*t^-2 + 4*t^-1 + 4 + 6*t + 10*t^2 + 16*t^3 + O(t^4)

            sage: L.prod(lambda n: 2 + t^n, -3, 5)
            96*t^-6 + 240*t^-5 + 336*t^-4 + 840*t^-3 + 984*t^-2 + 1248*t^-1
             + 1980 + 1668*t + 1824*t^2 + 1872*t^3 + 1782*t^4 + 1710*t^5
             + 1314*t^6 + 1122*t^7 + 858*t^8 + 711*t^9 + 438*t^10 + 282*t^11
             + 210*t^12 + 84*t^13 + 60*t^14 + 24*t^15
            sage: L.prod(lambda n: t^n / (1 + abs(n)), -2, 2, add_one=True)
            1/3*t^-3 + 5/6*t^-2 + 13/9*t^-1 + 25/9 + 13/9*t + 5/6*t^2 + 1/3*t^3
            sage: L.prod(lambda n: t^-2 + t^n / n, -4, -2)
            1/24*t^-9 - 1/8*t^-8 - 1/6*t^-7 + 1/2*t^-6

            sage: D = LazyDirichletSeriesRing(QQ, "s")
            sage: D.prod(lambda p: (1+D(1, valuation=p)).inverse(), Primes())
            1 - 1/(2^s) - 1/(3^s) + 1/(4^s) - 1/(5^s) + 1/(6^s) - 1/(7^s) + O(1/(8^s))

            sage: D.prod(lambda p: D(1, valuation=p), Primes(), add_one=True)
            1 + 1/(2^s) + 1/(3^s) + 1/(5^s) + 1/(6^s) + 1/(7^s) + O(1/(8^s))
        """
        if a is None:
            if add_one:
                return super().prod(self.one() + g for g in f)
            return super().prod(f)

        if a is True:
            it = f
        elif a in ZZ:
            if b != infinity:
                if add_one:
                    return super().prod(self.one() + f(i) for i in range(a, b+1))
                return super().prod(f(i) for i in range(a, b+1))
            from sage.sets.non_negative_integers import NonNegativeIntegers
            it = (f(i+a) for i in NonNegativeIntegers())
        else:
            it = (f(i) for i in a)

        # NOTE: We must have a new variable name for each new iterator
        if not add_one:
            data = (g - self.one() for g in it)
        else:
            data = it

        from sage.data_structures.stream import Stream_infinite_product
        coeff_stream = Stream_infinite_product(data)
        return self.element_class(self, coeff_stream)

    def sum(self, f, a=None, b=infinity):
        r"""
        The sum of elements of ``self``.

        INPUT:

        - ``f`` -- list (or iterable or function) of elements of ``self``
        - ``a``, ``b`` -- optional arguments

        If ``a`` and ``b`` are both integers, then this returns the sum
        `\sum_{i=a}^b f(i)`. If ``b`` is not specified, then we consider
        `b = \infty`. Note this corresponds to the Python ``range(a, b+1)``.

        If `a` is any other iterable, then this returns the sum
        `\sum{i \in a} f(i)`.

        .. WARNING::

            When ``f`` is an infinite generator, then the first argument
            ``a`` must be ``True``. Otherwise this will loop forever.

        .. WARNING::

            For an *infinite* sum of the form `\sum_i s_i`,
            if `s_i = 0`, then this will loop forever.

        EXAMPLES::

            sage: L.<t> = LazyLaurentSeriesRing(QQ)
            sage: L.sum(lambda n: t^n / (n+1), PositiveIntegers())
            1/2*t + 1/3*t^2 + 1/4*t^3 + 1/5*t^4 + 1/6*t^5 + 1/7*t^6 + 1/8*t^7 + O(t^8)

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: T = L.undefined(1)
            sage: D = L.undefined(0)
            sage: H = L.sum(lambda k: T(z^k)/k, 2)
            sage: T.define(z*exp(T)*D)
            sage: D.define(exp(H))
            sage: T
            z + z^2 + 2*z^3 + 4*z^4 + 9*z^5 + 20*z^6 + 48*z^7 + O(z^8)
            sage: D
            1 + 1/2*z^2 + 1/3*z^3 + 7/8*z^4 + 11/30*z^5 + 281/144*z^6 + O(z^7)

        We verify the Rogers-Ramanujan identities up to degree 100::

            sage: L.<q> = LazyPowerSeriesRing(QQ)
            sage: Gpi = L.prod(lambda k: -q^(1+5*k), 0, oo, add_one=True)
            sage: Gpi *= L.prod(lambda k: -q^(4+5*k), 0, oo, add_one=True)
            sage: Gp = 1 / Gpi
            sage: G = L.sum(lambda n: q^(n^2) / prod(1 - q^(k+1) for k in range(n)), 0, oo)
            sage: G - Gp
            O(q^7)
            sage: all(G[k] == Gp[k] for k in range(100))
            True

            sage: Hpi = L.prod(lambda k: -q^(2+5*k), 0, oo, add_one=True)
            sage: Hpi *= L.prod(lambda k: -q^(3+5*k), 0, oo, add_one=True)
            sage: Hp = 1 / Hpi
            sage: H = L.sum(lambda n: q^(n^2+n) / prod(1 - q^(k+1) for k in range(n)), 0, oo)
            sage: H - Hp
            O(q^7)
            sage: all(H[k] == Hp[k] for k in range(100))
            True

        ::

            sage: D = LazyDirichletSeriesRing(QQ, "s")
            sage: D.sum(lambda p: D(1, valuation=p), Primes())
            1/(2^s) + 1/(3^s) + 1/(5^s) + 1/(7^s) + O(1/(9^s))
        """
        if a is None:
            return super().sum(f)

        if a is True:
            it = f
        elif a in ZZ:
            if b != infinity:
                return super().sum(f(i) for i in range(a, b+1))
            from sage.sets.non_negative_integers import NonNegativeIntegers
            it = (f(i+a) for i in NonNegativeIntegers())
        else:
            it = (f(i) for i in a)

        from sage.data_structures.stream import Stream_infinite_sum
        coeff_stream = Stream_infinite_sum(it)
        return self.element_class(self, coeff_stream)

    def _test_invert(self, **options):
        """
        Test multiplicative inversion of elements of ``self``.

        INPUT:

        - ``options`` -- any keyword arguments accepted by :meth:`_tester`

        EXAMPLES::

            sage: LazyLaurentSeriesRing.options.halting_precision(5)
            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L._test_invert()
            sage: LazyLaurentSeriesRing.options._reset()  # reset the options

        .. SEEALSO::

            :class:`TestSuite`
        """
        tester = self._tester(**options)

        elements = tester.some_elements()
        for x in elements:
            # because of laziness, creating the inverse of x should
            # always succeed except if the series is 'exact'
            if not x.is_unit():
                continue
            y = ~x
            e = y * x
            tester.assertFalse(x.is_zero(), "zero should not be invertible")
            tester.assertTrue(e.is_one(), "an element (%s) times its inverse should be 1" % x)
            tester.assertEqual(y.valuation(), -x.valuation(), "the valuation of the inverse should be the negative of the valuation of the element (%s)" % x)

    def _test_div(self, **options):
        r"""
        Test division of elements of this ring.

        INPUT:

        - ``options`` -- any keyword arguments accepted by :meth:`_tester`

        EXAMPLES::

            sage: LazyLaurentSeriesRing.options.halting_precision(5)
            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L._test_div()
            sage: LazyLaurentSeriesRing.options._reset()  # reset the options

        .. SEEALSO::

            :class:`TestSuite`
        """
        from sage.misc.misc import some_tuples
        tester = self._tester(**options)

        elements = list(tester.some_elements())
        for x, y in some_tuples(elements, 2, tester._max_runs):
            # because of laziness, creating the inverse of x should
            # always succeed except if the series is 'exact'
            if not y.is_unit():
                continue
            z = x / y
            xx = z * y
            try:
                v_z = z.valuation()
            except Exception as error:
                raise ValueError("could not compute the valuation of the quotient (%s)/(%s): %s" % (x, y, error))
            else:
                v_x = x.valuation()
                v_y = y.valuation()
                tester.assertEqual(v_z, v_x - v_y, "the valuation of the quotient should be the difference of the valuations of the elements (%s and %s)" % (x, y))
                tester.assertEqual(xx, x, "the element (%s) should be the quotient times the divisor (%s)" % (x, y))

    def _test_revert(self, **options):
        """
        Test compositional inverse of elements of this ring.

        INPUT:

        - ``options`` -- any keyword arguments accepted by :meth:`_tester`

        EXAMPLES::

            sage: LazyLaurentSeriesRing.options.halting_precision(5)
            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L._test_revert()
            sage: LazyLaurentSeriesRing.options._reset()

        .. SEEALSO::

            :class:`TestSuite`
        """
        if not hasattr(self.element_class, "revert") or self._arity != 1:
            return
        tester = self._tester(**options)

        elements = tester.some_elements()
        count = 0
        for x in elements:
            # because of laziness, creating the compositional inverse
            # of x should always succeed, except if the series is
            # 'exact' or if it has negative valuation
            vx = x.valuation()
            if (vx != 1
                and not (isinstance(x._coeff_stream, Stream_exact)
                         and ((vx == 0
                               and x._coeff_stream._degree == 2
                               and not x._coeff_stream._constant)
                              or (vx == -1
                                  and x._coeff_stream._degree == 0
                                  and not x._coeff_stream._constant)))):
                continue
            try:
                y = x.revert()
            except Exception as error:
                raise AssertionError("compositional inverse of %s should exist: %s" % (x, error))
            try:
                vy = y.valuation()
                _ = y[vy]
            except NotImplementedError:
                pass
            except (ValueError, TypeError):
                tester.assertFalse(vx == 1 and x[vx].is_unit(),
                                   ("the series %s should be reversible "
                                    "- its valuation is one and its leading coefficient is a unit") % x)
            else:
                count += 1
                e1 = y(x)
                e2 = x(y)
                tester.assertEqual(e1, e2, "y(x) and x(y) differ for x = %s and y = %s" % (x, y))
                # tester.assertEqual(e1, self.gen())
        # we want to test at least 2 elements
        tester.assertGreater(count, 1, msg="only %s elements in %s.some_elements() have a compositional inverse" % (count, self))


class LazyLaurentSeriesRing(LazySeriesRing):
    r"""
    The ring of lazy Laurent series.

    The ring of Laurent series over a ring with the usual arithmetic
    where the coefficients are computed lazily.

    INPUT:

    - ``base_ring`` -- base ring
    - ``names`` -- name of the generator
    - ``sparse`` -- boolean (default: ``True``); whether the implementation of
      the series is sparse or not

    EXAMPLES::

        sage: L.<z> = LazyLaurentSeriesRing(QQ)
        sage: 1 / (1 - z)
        1 + z + z^2 + O(z^3)
        sage: 1 / (1 - z) == 1 / (1 - z)
        True
        sage: L in Fields
        True

    Lazy Laurent series ring over a finite field::

        sage: L.<z> = LazyLaurentSeriesRing(GF(3)); L
        Lazy Laurent Series Ring in z over Finite Field of size 3
        sage: e = 1 / (1 + z)
        sage: e.coefficient(100)
        1
        sage: e.coefficient(100).parent()
        Finite Field of size 3

    Series can be defined by specifying a coefficient function
    and a valuation::

        sage: R.<x,y> = QQ[]
        sage: L.<z> = LazyLaurentSeriesRing(R)
        sage: def coeff(n):
        ....:     if n < 0:
        ....:         return -2 + n
        ....:     if n == 0:
        ....:         return 6
        ....:     return x + y^n
        sage: f = L(coeff, valuation=-5)
        sage: f
        -7*z^-5 - 6*z^-4 - 5*z^-3 - 4*z^-2 - 3*z^-1 + 6 + (x + y)*z + O(z^2)
        sage: 1 / (1 - f)
        1/7*z^5 - 6/49*z^6 + 1/343*z^7 + 8/2401*z^8 + 64/16807*z^9
         + 17319/117649*z^10 + (1/49*x + 1/49*y - 180781/823543)*z^11 + O(z^12)
        sage: L(coeff, valuation=-3, degree=3, constant=x)
        -5*z^-3 - 4*z^-2 - 3*z^-1 + 6 + (x + y)*z + (y^2 + x)*z^2
         + x*z^3 + x*z^4 + x*z^5 + O(z^6)

    We can also specify a polynomial or the initial coefficients.
    Additionally, we may specify that all coefficients are equal to a
    given constant, beginning at a given degree::

        sage: L([1, x, y, 0, x+y])
        1 + x*z + y*z^2 + (x + y)*z^4
        sage: L([1, x, y, 0, x+y], constant=2)
        1 + x*z + y*z^2 + (x + y)*z^4 + 2*z^5 + 2*z^6 + 2*z^7 + O(z^8)
        sage: L([1, x, y, 0, x+y], degree=7, constant=2)
        1 + x*z + y*z^2 + (x + y)*z^4 + 2*z^7 + 2*z^8 + 2*z^9 + O(z^10)
        sage: L([1, x, y, 0, x+y], valuation=-2)
        z^-2 + x*z^-1 + y + (x + y)*z^2
        sage: L([1, x, y, 0, x+y], valuation=-2, constant=3)
        z^-2 + x*z^-1 + y + (x + y)*z^2 + 3*z^3 + 3*z^4 + 3*z^5 + O(z^6)
        sage: L([1, x, y, 0, x+y], valuation=-2, degree=4, constant=3)
        z^-2 + x*z^-1 + y + (x + y)*z^2 + 3*z^4 + 3*z^5 + 3*z^6 + O(z^7)

    Some additional examples over the integer ring::

        sage: L.<z> = LazyLaurentSeriesRing(ZZ)
        sage: L in Fields
        False
        sage: 1 / (1 - 2*z)^3
        1 + 6*z + 24*z^2 + 80*z^3 + 240*z^4 + 672*z^5 + 1792*z^6 + O(z^7)

        sage: R.<x> = LaurentPolynomialRing(ZZ)
        sage: L(x^-2 + 3 + x)
        z^-2 + 3 + z
        sage: L(x^-2 + 3 + x, valuation=-5, constant=2)
        z^-5 + 3*z^-3 + z^-2 + 2*z^-1 + 2 + 2*z + O(z^2)
        sage: L(x^-2 + 3 + x, valuation=-5, degree=0, constant=2)
        z^-5 + 3*z^-3 + z^-2 + 2 + 2*z + 2*z^2 + O(z^3)

    We can truncate a series, shift its coefficients, or replace all
    coefficients beginning with a given degree by a constant::

        sage: f = 1 / (z + z^2)
        sage: f
        z^-1 - 1 + z - z^2 + z^3 - z^4 + z^5 + O(z^6)
        sage: L(f, valuation=2)
        z^2 - z^3 + z^4 - z^5 + z^6 - z^7 + z^8 + O(z^9)
        sage: L(f, degree=3)
        z^-1 - 1 + z - z^2
        sage: L(f, degree=3, constant=2)
        z^-1 - 1 + z - z^2 + 2*z^3 + 2*z^4 + 2*z^5 + O(z^6)
        sage: L(f, valuation=1, degree=4)
        z - z^2 + z^3
        sage: L(f, valuation=1, degree=4, constant=5)
        z - z^2 + z^3 + 5*z^4 + 5*z^5 + 5*z^6 + O(z^7)

    Power series can be defined recursively (see
    :meth:`sage.rings.lazy_series.LazyModuleElement.define` for
    more examples)::

        sage: L.<z> = LazyLaurentSeriesRing(ZZ)
        sage: s = L.undefined(valuation=0)
        sage: s.define(1 + z*s^2)
        sage: s
        1 + z + 2*z^2 + 5*z^3 + 14*z^4 + 42*z^5 + 132*z^6 + O(z^7)

    By default, any two series ``f`` and ``g`` that are not known to
    be equal are considered to be different::

        sage: f = L(lambda n: 0, valuation=0)
        sage: f == 0
        False

        sage: f = L(constant=1, valuation=0).derivative(); f
        1 + 2*z + 3*z^2 + 4*z^3 + 5*z^4 + 6*z^5 + 7*z^6 + O(z^7)
        sage: g = L(lambda n: (n+1), valuation=0); g
        1 + 2*z + 3*z^2 + 4*z^3 + 5*z^4 + 6*z^5 + 7*z^6 + O(z^7)
        sage: f == g
        False

    .. WARNING::

        We have imposed that ``(f == g) == not (f != g)``, and so
        ``f != g`` returning ``True`` might not mean that the two
        series are actually different::

            sage: f = L(lambda n: 0, valuation=0)
            sage: g = L.zero()
            sage: f != g
            True

        This can be verified by
        :meth:`is_nonzero() <sage.rings.lazy_series.LazyModuleElement.is_nonzero>`,
        which only returns ``True`` if the series is known to be nonzero::

            sage: (f - g).is_nonzero()
            False

    The implementation of the ring can be either be a sparse or a dense one.
    The default is a sparse implementation::

        sage: L.<z> = LazyLaurentSeriesRing(ZZ)
        sage: L.is_sparse()
        True
        sage: L.<z> = LazyLaurentSeriesRing(ZZ, sparse=False)
        sage: L.is_sparse()
        False

    We additionally provide two other methods of performing comparisons.
    The first is raising a :exc:`ValueError` and the second uses a check
    up to a (user set) finite precision. These behaviors are set using the
    options ``secure`` and ``halting_precision``. In particular,
    this applies to series that are not specified by a finite number
    of initial coefficients and a constant for the remaining coefficients.
    Equality checking will depend on the coefficients which have
    already been computed. If this information is not enough to
    check that two series are different, then if ``L.options.secure``
    is set to ``True``, then we raise a :exc:`ValueError`::

        sage: L.options.secure = True
        sage: f = 1 / (z + z^2); f
        z^-1 - 1 + z - z^2 + z^3 - z^4 + z^5 + O(z^6)
        sage: f2 = f * 2  # currently no coefficients computed
        sage: f3 = f * 3  # currently no coefficients computed
        sage: f2 == f3
        Traceback (most recent call last):
        ...
        ValueError: undecidable
        sage: f2  # computes some of the coefficients of f2
        2*z^-1 - 2 + 2*z - 2*z^2 + 2*z^3 - 2*z^4 + 2*z^5 + O(z^6)
        sage: f3  # computes some of the coefficients of f3
        3*z^-1 - 3 + 3*z - 3*z^2 + 3*z^3 - 3*z^4 + 3*z^5 + O(z^6)
        sage: f2 == f3
        False
        sage: f2a = f + f
        sage: f2 == f2a
        Traceback (most recent call last):
        ...
        ValueError: undecidable
        sage: zf = L(lambda n: 0, valuation=0)
        sage: zf == 0
        Traceback (most recent call last):
        ...
        ValueError: undecidable

    For boolean checks, an error is raised when it is not known to be nonzero::

        sage: bool(zf)
        Traceback (most recent call last):
        ...
        ValueError: undecidable

    If the halting precision is set to a finite number `p` (for unlimited
    precision, it is set to ``None``), then it will check up to `p` values
    from the current position::

        sage: L.options.halting_precision = 20
        sage: f2 = f * 2  # currently no coefficients computed
        sage: f3 = f * 3  # currently no coefficients computed
        sage: f2 == f3
        False
        sage: f2a = f + f
        sage: f2 == f2a
        True
        sage: zf = L(lambda n: 0, valuation=0)
        sage: zf == 0
        True

    TESTS:

    We reset the options::

        sage: L.options._reset()
    """
    Element = LazyLaurentSeries

    # Follow the "generic" normalization
    __classcall_private__ = LazySeriesRing.__classcall_private__

    def __init__(self, base_ring, names, sparse=True, category=None):
        """
        Initialize ``self``.

        TESTS::

            sage: LazyLaurentSeriesRing.options.halting_precision(12)

            sage: L = LazyLaurentSeriesRing(ZZ, 't')
            sage: TestSuite(L).run()
            sage: L.category()
            Category of infinite commutative no zero divisors algebras over
             (euclidean domains and noetherian rings
              and infinite enumerated sets and metric spaces)

            sage: L = LazyLaurentSeriesRing(QQ, 't')
            sage: TestSuite(L).run()
            sage: L.category()
            Join of Category of complete discrete valuation fields
             and Category of commutative algebras over (number fields and quotient fields and metric spaces)
             and Category of infinite sets

            sage: L = LazyLaurentSeriesRing(ZZ['x, y'], 't')
            sage: TestSuite(L).run()                                                    # needs sage.libs.singular
            sage: L.category()
            Category of infinite commutative no zero divisors algebras over
             (unique factorization domains and algebras with basis over
              (euclidean domains
               and noetherian rings
               and infinite enumerated sets and metric spaces)
              and commutative algebras over
               (euclidean domains
                and noetherian rings
                and infinite enumerated sets and metric spaces)
              and infinite sets)

            sage: L = LazyLaurentSeriesRing(GF(5), 't')
            sage: TestSuite(L).run()

            sage: L = LazyLaurentSeriesRing(GF(5)['x'], 't')
            sage: TestSuite(L).run()

            sage: L = LazyLaurentSeriesRing(GF(5)['x, y'], 't')
            sage: TestSuite(L).run()

            sage: L = LazyLaurentSeriesRing(Zmod(6), 't')
            sage: TestSuite(L).run(skip=['_test_revert'])
            sage: L.category()
            Category of infinite commutative algebras over
             (finite commutative rings and subquotients of monoids
              and quotients of semigroups and finite enumerated sets)

            sage: E.<x,y> = ExteriorAlgebra(QQ)
            sage: L = LazyLaurentSeriesRing(E, 't')     # not tested

            sage: LazyLaurentSeriesRing.options._reset()  # reset the options
        """
        self._sparse = sparse
        if len(names) != 1:
            raise ValueError("only univariate lazy Laurent series are implemented")
        self._arity = 1
        self._flat_data_ring = LaurentPolynomialRing(base_ring, names, sparse=sparse)
        self._stream_coefficient_ring = base_ring

        category = Algebras(base_ring.category())
        if base_ring in Fields():
            category &= CompleteDiscreteValuationFields()
        elif base_ring in IntegralDomains():
            category &= IntegralDomains()
        elif "Commutative" in base_ring.category().axioms():
            category = category.Commutative()

        if base_ring.is_zero():
            category = category.Finite()
        else:
            category = category.Infinite()

        Parent.__init__(self, base=base_ring, names=names, category=category)

    def _repr_(self):
        """
        Return a string representation of ``self``.

        EXAMPLES::

            sage: LazyLaurentSeriesRing(GF(2), 'z')
            Lazy Laurent Series Ring in z over Finite Field of size 2
        """
        return "Lazy Laurent Series Ring in {} over {}".format(self.variable_name(), self.base_ring())

    def _latex_(self):
        r"""
        Return a latex representation of ``self``.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(GF(2), 'z')
            sage: latex(L)
            \Bold{F}_{2} (\!(z)\!)
        """
        from sage.misc.latex import latex
        return latex(self.base_ring()) + r"(\!({})\!)".format(self.variable_name())

    def variable_names_recursive(self, depth=infinity):
        r"""
        Return the variable names of this ring and its base rings.

        INPUT:

        - ``depth`` -- integer or :mod:`Infinity <sage.rings.infinity>`

        EXAMPLES::

            sage: R = QQ['x']
            sage: L = LazyLaurentSeriesRing(R, 'z')
            sage: L.variable_names_recursive()
            ('x', 'z')
            sage: L.variable_names_recursive(1)
            ('z',)
        """
        return self._flat_data_ring.variable_names_recursive(depth)

    @cached_method
    def gen(self, n=0):
        r"""
        Return the ``n``-th generator of ``self``.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: L.gen()
            z
            sage: L.gen(3)
            Traceback (most recent call last):
            ...
            IndexError: there is only one generator
        """
        if n != 0:
            raise IndexError("there is only one generator")
        BR = self.base_ring()
        coeff_stream = Stream_exact([BR.one()], constant=BR.zero(), order=1)
        return self.element_class(self, coeff_stream)

    def ngens(self):
        r"""
        Return the number of generators of ``self``.

        This is always 1.

        EXAMPLES::

            sage: L.<z> = LazyLaurentSeriesRing(ZZ)
            sage: L.ngens()
            1
        """
        return 1

    @cached_method
    def gens(self) -> tuple:
        """
        Return the generators of ``self``.

        EXAMPLES::

            sage: L.<z> = LazyLaurentSeriesRing(ZZ)
            sage: L.gens()
            (z,)
            sage: 1/(1 - z)
            1 + z + z^2 + O(z^3)
        """
        return tuple([self.gen(n) for n in range(self.ngens())])

    def _an_element_(self):
        """
        Return a Laurent series in ``self``.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: L.an_element()
            z^-2 + z^3 + z^4 + z^5 + O(z^6)
        """
        return self(self._flat_data_ring.an_element(),
                    valuation=-2,
                    degree=3,
                    constant=self.base_ring().an_element())

    def some_elements(self):
        """
        Return a list of elements of ``self``.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: L.some_elements()[:7]
            [0, 1, z,
             -3*z^-4 + z^-3 - 12*z^-2 - 2*z^-1 - 10 - 8*z + z^2 + z^3,
             z^-2 + z^3 + z^4 + z^5 + O(z^6),
             -2*z^-3 - 2*z^-2 + 4*z^-1 + 11 - z - 34*z^2 - 31*z^3 + O(z^4),
             4*z^-2 + z^-1 + z + 4*z^2 + 9*z^3 + 16*z^4 + O(z^5)]

            sage: L = LazyLaurentSeriesRing(GF(2), 'z')
            sage: L.some_elements()[:7]
            [0, 1, z,
             z^-4 + z^-3 + z^2 + z^3,
             z^-2,
             1 + z + z^3 + z^4 + z^6 + O(z^7),
             z^-1 + z + z^3 + O(z^5)]

            sage: L = LazyLaurentSeriesRing(GF(3), 'z')
            sage: L.some_elements()[:7]
            [0, 1, z,
             z^-3 + z^-1 + 2 + z + z^2 + z^3,
             z^-2,
             z^-3 + z^-2 + z^-1 + 2 + 2*z + 2*z^2 + O(z^3),
             z^-2 + z^-1 + z + z^2 + z^4 + O(z^5)]
        """
        z = self.gen()
        elts = [self.zero(), self.one(), z, (z-3)*(z**-2+2+z)**2, self.an_element(),
                (1 - 2*z**-3)/(1 - z + 3*z**2),
                self(lambda n: n**2, valuation=-2),
                self(lambda n: n**2, valuation=1),
                self([3, 2, 1], valuation=1, constant=1)]
        return elts

    def series(self, coefficient, valuation, degree=None, constant=None):
        r"""
        Return a lazy Laurent series.

        INPUT:

        - ``coefficient`` -- Python function that computes coefficients or a list
        - ``valuation`` -- integer; approximate valuation of the series
        - ``degree`` -- (optional) integer
        - ``constant`` -- (optional) an element of the base ring

        Let the coefficient of index `i` mean the coefficient of the term
        of the series with exponent `i`.

        Python function ``coefficient`` returns the value of the coefficient
        of index `i` from input `s` and `i` where `s` is the series itself.

        Let ``valuation`` be `n`. All coefficients of index below `n` are zero.
        If ``constant`` is not specified, then the ``coefficient`` function is
        responsible to compute the values of all coefficients of index `\ge n`.
        If ``degree`` or ``constant`` is a pair `(c,m)`, then the ``coefficient``
        function is responsible to compute the values of all coefficients of
        index `\ge n` and `< m` and all the coefficients of index `\ge m`
        is the constant `c`.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: L.series(lambda s, i: i, 5, (1,10))
            5*z^5 + 6*z^6 + 7*z^7 + 8*z^8 + 9*z^9 + z^10 + z^11 + z^12 + O(z^13)

            sage: def g(s, i):
            ....:     if i < 0:
            ....:         return 1
            ....:     return s.coefficient(i - 1) + i
            sage: e = L.series(g, -5); e
            z^-5 + z^-4 + z^-3 + z^-2 + z^-1 + 1 + 2*z + O(z^2)
            sage: f = e^-1; f
            z^5 - z^6 - z^11 + O(z^12)
            sage: f.coefficient(10)
            0
            sage: f.coefficient(20)
            9
            sage: f.coefficient(30)
            -219

        Alternatively, the ``coefficient`` can be a list of elements of the
        base ring. Then these elements are read as coefficients of the terms of
        degrees starting from the ``valuation``. In this case, ``constant``
        may be just an element of the base ring instead of a tuple or can be
        simply omitted if it is zero. ::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: f = L.series([1,2,3,4], -5); f
            z^-5 + 2*z^-4 + 3*z^-3 + 4*z^-2
            sage: g = L.series([1,3,5,7,9], 5, constant=-1); g
            z^5 + 3*z^6 + 5*z^7 + 7*z^8 + 9*z^9 - z^10 - z^11 - z^12 + O(z^13)
        """
        if valuation is not None and valuation not in ZZ:
            raise ValueError("the valuation must be an integer")

        if isinstance(constant, (list, tuple)):
            constant, degree = constant
        if isinstance(degree, (list, tuple)):
            constant, degree = degree

        if constant is not None:
            constant = self.base_ring()(constant)

        if isinstance(coefficient, (tuple, list)):
            if constant is None:
                constant = self.base_ring().zero()
            if degree is None:
                degree = valuation + len(coefficient)
            coeff_stream = Stream_exact(coefficient, order=valuation,
                                        constant=constant, degree=degree)
            return self.element_class(self, coeff_stream)

        if degree is not None and valuation > degree and constant:
            raise ValueError('inappropriate valuation')

        t = None
        t = self(lambda n: coefficient(t, n), valuation=valuation,
                 constant=constant, degree=degree)
        return t

    def _monomial(self, c, n):
        r"""
        Return the interpretation of the coefficient ``c`` at index ``n``.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: L._monomial(1, 3)
            z^3
            sage: L._monomial(2, -4)
            2*z^-4
        """
        return self._flat_data_ring(c).shift(n)

    def _terms_of_degree(self, n, R):
        r"""
        Return the list consisting of a single element ``1`` in the given
        ring.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(ZZ, 'z')
            sage: t = L._terms_of_degree(3, ZZ['x']); t
            [1]
            sage: t[0].parent()
            Univariate Polynomial Ring in x over Integer Ring
        """
        return [R.one()]

    def uniformizer(self):
        """
        Return a uniformizer of ``self``..

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L.uniformizer()
            z
        """
        BR = self.base_ring()
        if BR not in Fields():
            raise TypeError("the base ring is not a field")
        return self.gen()

    def residue_field(self):
        """
        Return the residue field of the ring of integers of ``self``.

        EXAMPLES::

            sage: L = LazyLaurentSeriesRing(QQ, 'z')
            sage: L.residue_field()
            Rational Field
        """
        BR = self.base_ring()
        if BR not in Fields():
            raise TypeError("the base ring is not a field")
        return BR

    def taylor(self, f):
        r"""
        Return the Taylor expansion around `0` of the function ``f``.

        INPUT:

        - ``f`` -- a function such that one of the following works:

          * the substitution `f(z)`, where `z` is a generator of ``self``
          * `f` is a function of a single variable with no poles at `0`
            and has a ``derivative`` method

        EXAMPLES::

            sage: L.<z> = LazyLaurentSeriesRing(QQ)
            sage: x = SR.var('x')
            sage: f(x) = (1 + x) / (1 - x^2)
            sage: L.taylor(f)
            1 + z + z^2 + z^3 + z^4 + z^5 + z^6 + O(z^7)

        For inputs as symbolic functions/expressions, the function must
        not have any poles at `0`::

            sage: f(x) = (1 + x^2) / sin(x^2)
            sage: L.taylor(f)
            <repr(...) failed: ValueError: power::eval(): division by zero>
            sage: def g(a): return (1 + a^2) / sin(a^2)
            sage: L.taylor(g)
            z^-2 + 1 + 1/6*z^2 + 1/6*z^4 + O(z^5)
        """
        try:
            return f(self.gen())
        except (ValueError, TypeError):
            pass
        stream = Stream_taylor(f, self.is_sparse())
        return self.element_class(self, stream)

    # === special functions ===

    def q_pochhammer(self, q=None):
        r"""
        Return the infinite ``q``-Pochhammer symbol `(a; q)_{\infty}`,
        where `a` is the variable of ``self``.

        This is also one version of the quantum dilogarithm or
        the `q`-Exponential function.

        INPUT:

        - ``q`` -- (default: `q \in \QQ(q)`) the parameter `q`

        EXAMPLES::

            sage: q = ZZ['q'].fraction_field().gen()
            sage: L.<z> = LazyLaurentSeriesRing(q.parent())
            sage: qpoch = L.q_pochhammer(q)
            sage: qpoch
            1
             + (-1/(-q + 1))*z
             + (q/(q^3 - q^2 - q + 1))*z^2
             + (-q^3/(-q^6 + q^5 + q^4 - q^2 - q + 1))*z^3
             + (q^6/(q^10 - q^9 - q^8 + 2*q^5 - q^2 - q + 1))*z^4
             + (-q^10/(-q^15 + q^14 + q^13 - q^10 - q^9 - q^8 + q^7 + q^6 + q^5 - q^2 - q + 1))*z^5
             + (q^15/(q^21 - q^20 - q^19 + q^16 + 2*q^14 - q^12 - q^11 - q^10 - q^9 + 2*q^7 + q^5 - q^2 - q + 1))*z^6
             + O(z^7)

        We show that `(z; q)_n = \frac{(z; q)_{\infty}}{(q^n z; q)_{\infty}}`::

            sage: qpoch / qpoch(q*z)
            1 - z + O(z^7)
            sage: qpoch / qpoch(q^2*z)
            1 + (-q - 1)*z + q*z^2 + O(z^7)
            sage: qpoch / qpoch(q^3*z)
            1 + (-q^2 - q - 1)*z + (q^3 + q^2 + q)*z^2 - q^3*z^3 + O(z^7)
            sage: qpoch / qpoch(q^4*z)
            1 + (-q^3 - q^2 - q - 1)*z + (q^5 + q^4 + 2*q^3 + q^2 + q)*z^2
             + (-q^6 - q^5 - q^4 - q^3)*z^3 + q^6*z^4 + O(z^7)

        We can also construct part of Euler's function::

            sage: M.<a> = LazyLaurentSeriesRing(QQ)
            sage: phi = sum(qpoch[i](q=a)*a^i for i in range(10))
            sage: phi[:20] == M.euler()[:20]
            True

        TESTS::

            sage: R = ZZ['q'].fraction_field()
            sage: q = R.gen()
            sage: L.<z> = LazyLaurentSeriesRing(LazyDirichletSeriesRing(R, "s"))
            sage: z.q_pochhammer(q)
            1 + ((1/(q-1)))*z + ((q/(q^3-q^2-q+1)))*z^2 + ... + O(z^7)

        REFERENCES:

        - :wikipedia:`Q-Pochhammer_symbol`
        - :wikipedia:`Quantum_dilogarithm`
        - :wikipedia:`Q-exponential`
        """
        if q is None:
            q = ZZ['q'].fraction_field().gen()
        if q not in self.base_ring():
            raise ValueError("q must be in the base ring")
        from sage.arith.misc import binomial
        qP = q.parent()
        one = qP.one()

        def coeff(n):
            return (-1)**n * q**binomial(n, 2) / qP.prod(one - q**i for i in range(1, n+1))
        return self(coefficients=coeff, valuation=0)

    def euler(self):
        r"""
        Return the Euler function as an element of ``self``.

        The *Euler function* is defined as

        .. MATH::

            \phi(z) = (z; z)_{\infty}
            = \sum_{n=0}^{\infty} (-1)^n q^{(3n^2-n)/2}.

        EXAMPLES::

            sage: L.<q> = LazyLaurentSeriesRing(ZZ)
            sage: phi = q.euler()
            sage: phi
            1 - q - q^2 + q^5 + O(q^7)

        We verify that `1 / phi` gives the generating function
        for all partitions::

            sage: P = 1 / phi; P
            1 + q + 2*q^2 + 3*q^3 + 5*q^4 + 7*q^5 + 11*q^6 + O(q^7)
            sage: P[:20] == [Partitions(n).cardinality() for n in range(20)]            # needs sage.libs.flint
            True

        TESTS::

            sage: L.<q> = LazyLaurentSeriesRing(LazyDirichletSeriesRing(QQ, "s"))
            sage: q.euler()
            1 - q - q^2 + q^5 + O(q^7)

        REFERENCES:

        - :wikipedia:`Euler_function`
        """
        def coeff(n):
            k = ZZ(24 * n + 1)
            m, rem = k.sqrtrem()
            if rem:
                return ZZ.zero()
            return (-1) ** ((m + 1) // 6)
        return self(coefficients=coeff, valuation=0)

    def jacobi_theta(self, w, a=0, b=0):
        r"""
        Return the Jacobi function `\vartheta_{ab}(w; q)` as an
        element of ``self``.

        The *Jacobi theta functions* with nome `q = \exp(\pi i \tau)`
        for `z \in \CC` and `\tau \in \RR + \RR_{>0} i`, are defined as

        .. MATH::

            \begin{aligned}
            \vartheta_{00}(z; \tau) & = \sum_{n=0}^{\infty}
            (w^{2n} + w^{-2n}) q^{n^2},
            \|
            \vartheta_{01}(z; \tau) & = \sum_{n=0}^{\infty}
            (-1)^n (w^{2n} + w^{-2n}) q^{n^2},
            \\
            \vartheta_{10}(z; \tau) & = \sum_{n=0}^{\infty}
            (w^{2n+1} + w^{-2n+1}) q^{n^2+n},
            \\
            \vartheta_{11}(z; \tau) & = \sum_{n=0}^{\infty}
            (-1)^n (w^{2n+1} + w^{-2n+1}) q^{n^2+n},
            \end{aligned}

        where `w = \exp(\pi i z)`. We consider them as formal power
        series in `q` with the coefficients in the Laurent polynomial
        ring `R[w, w^{-1}]` (for a commutative ring `R`). Here, we
        deviate from the standard definition of `\theta_{10}` and
        `\theta_{11}` by removing the overall factor of `q^{1/4}`
        and `i q^{1/4}`, respectively.

        EXAMPLES::

            sage: R.<w> = LaurentPolynomialRing(QQ)
            sage: L.<q> = LazyPowerSeriesRing(R)
            sage: L.options.display_length = 17  # to display more coefficients
            sage: theta = q.jacobi_theta(w)
            sage: theta
            1 + ((w^-2+w^2)*q) + ((w^-4+w^4)*q^4) + ((w^-6+w^6)*q^9)
             + ((w^-8+w^8)*q^16) + O(q^17)

            sage: th3 = q.jacobi_theta(1, 0, 0); th3
            1 + 2*q + 2*q^4 + 2*q^9 + 2*q^16 + O(q^17)
            sage: th2 = q.jacobi_theta(1, 1, 0); th2
            2 + 2*q^2 + 2*q^6 + 2*q^12 + O(q^17)
            sage: th4 = q.jacobi_theta(1, 0, 1); th4
            1 + (-2*q) + 2*q^4 + (-2*q^9) + 2*q^16 + O(q^17)
            sage: th1 = -q.jacobi_theta(1, 1, 1); th1
            -2 + 2*q^2 + (-2*q^6) + 2*q^12 + O(q^17)

        We verify the Jacobi triple product formula::

            sage: JTP = L.prod(lambda n: ((1 - q^(2*n)) * (1 + w^2*q^(2*n-1))
            ....:                         * (1 + w^-2*q^(2*n-1))), 1, oo)
            sage: JTP
            1 + ((w^-2+w^2)*q) + ((w^-4+w^4)*q^4) + ((w^-6+w^6)*q^9)
             + ((w^-8+w^8)*q^16) + O(q^17)
            sage: JTP[:30] == theta[:30]
            True

        We verify the Jacobi identity::

            sage: LHS = q.jacobi_theta(1, 0, 1)^4 + q*q.jacobi_theta(1, 1, 0)^4
            sage: LHS
            1 + 8*q + 24*q^2 + 32*q^3 + 24*q^4 + 48*q^5 + 96*q^6 + 64*q^7
             + 24*q^8 + 104*q^9 + 144*q^10 + 96*q^11 + 96*q^12 + 112*q^13
             + 192*q^14 + 192*q^15 + 24*q^16 + O(q^17)
            sage: RHS = q.jacobi_theta(1, 0, 0)^4
            sage: RHS
            1 + 8*q + 24*q^2 + 32*q^3 + 24*q^4 + 48*q^5 + 96*q^6 + 64*q^7
             + 24*q^8 + 104*q^9 + 144*q^10 + 96*q^11 + 96*q^12 + 112*q^13
             + 192*q^14 + 192*q^15 + 24*q^16 + O(q^17)
            sage: LHS[:20] == RHS[:20]
            True

        We verify some relationships to the (rescaled) Dedekind eta function::

            sage: eta = q.euler()
            sage: RHS = 2 * eta(q^4)^2 / eta(q^2); RHS
            2 + 2*q^2 + 2*q^6 + 2*q^12 + O(q^17)
            sage: th2[:30] == RHS[:30]
            True

            sage: RHS = eta(q^2)^5 / (eta^2 * eta(q^4)^2); RHS
            1 + 2*q + 2*q^4 + 2*q^9 + 2*q^16 + O(q^17)
            sage: th3[:30] == RHS[:30]
            True

            sage: RHS = eta^2 / eta(q^2); RHS
            1 + (-2*q) + 2*q^4 + (-2*q^9) + 2*q^16 + O(q^17)
            sage: th4[:30] == RHS[:30]
            True

            sage: LHS = th2 * th3 * th4; LHS
            2 + (-6*q^2) + 10*q^6 + (-14*q^12) + O(q^17)
            sage: RHS = 2 * eta(q^2)^3; RHS
            2 + (-6*q^2) + 10*q^6 + (-14*q^12) + O(q^17)
            sage: LHS[:30] == RHS[:30]
            True

        We verify some derivative formulas (recall our conventions)::

            sage: LHS = th4 * th3.derivative() - th3 * th4.derivative(); LHS
            4 + (-24*q^4) + 36*q^8 + 40*q^12 + (-120*q^16) + O(q^17)
            sage: RHS = th3 * th4 * (th3^4 - th4^4) / (4*q); RHS
            4 + (-24*q^4) + 36*q^8 + 40*q^12 + O(q^16)
            sage: LHS[:30] == RHS[:30]
            True

            sage: LHS = (th2 / th3) / (4*q) + (th2 / th3).derivative(); LHS
            1/2/q - 5 + 45/2*q + (-65*q^2) + 153*q^3 + (-336*q^4) + 1375/2*q^5
             + (-1305*q^6) + 2376*q^7 + (-4181*q^8) + 7093*q^9 + (-11745*q^10)
             + 38073/2*q^11 + (-30157*q^12) + 46968*q^13 + (-72041*q^14)
             + 108810*q^15 + O(q^16)
            sage: RHS = th2 * th4^4 / (4 * q * th3); RHS
            1/2/q - 5 + 45/2*q + (-65*q^2) + 153*q^3 + (-336*q^4) + 1375/2*q^5
             + (-1305*q^6) + 2376*q^7 + (-4181*q^8) + 7093*q^9 + (-11745*q^10)
             + 38073/2*q^11 + (-30157*q^12) + 46968*q^13 + (-72041*q^14)
             + 108810*q^15 + O(q^16)
            sage: LHS[:30] == RHS[:30]
            True

            sage: LHS = (th2 / th4) / (4*q) + (th2 / th4).derivative(); LHS
            1/2/q + 5 + 45/2*q + 65*q^2 + 153*q^3 + 336*q^4 + 1375/2*q^5
             + 1305*q^6 + 2376*q^7 + 4181*q^8 + 7093*q^9 + 11745*q^10
             + 38073/2*q^11 + 30157*q^12 + 46968*q^13 + 72041*q^14
             + 108810*q^15 + O(q^16)
            sage: RHS = th2 * th3^4 / (4 * q * th4); RHS
            1/2/q + 5 + 45/2*q + 65*q^2 + 153*q^3 + 336*q^4 + 1375/2*q^5
             + 1305*q^6 + 2376*q^7 + 4181*q^8 + 7093*q^9 + 11745*q^10
             + 38073/2*q^11 + 30157*q^12 + 46968*q^13 + 72041*q^14
             + 108810*q^15 + O(q^16)
            sage: LHS[:30] == RHS[:30]
            True

            sage: LHS = (th3 / th4).derivative(); LHS
            4 + 16*q + 48*q^2 + 128*q^3 + 280*q^4 + 576*q^5 + 1120*q^6 + 2048*q^7
             + 3636*q^8 + 6240*q^9 + 10384*q^10 + 16896*q^11 + 26936*q^12
             + 42112*q^13 + 64800*q^14 + 98304*q^15 + 147016*q^16 + O(q^17)
            sage: RHS = (th3^5 - th3 * th4^4) / (4 * q * th4); RHS
            4 + 16*q + 48*q^2 + 128*q^3 + 280*q^4 + 576*q^5 + 1120*q^6 + 2048*q^7
             + 3636*q^8 + 6240*q^9 + 10384*q^10 + 16896*q^11 + 26936*q^12
             + 42112*q^13 + 64800*q^14 + 98304*q^15 + O(q^16)
            sage: LHS[:30] == RHS[:30]
            True

        We have the partition generating function::

            sage: P = th3^(-1/6) * th4^(-2/3) * ((th3^4 - th4^4)/(16*q))^(-1/24); P
            1 + q + 2*q^2 + 3*q^3 + 5*q^4 + 7*q^5 + 11*q^6 + 15*q^7 + 22*q^8
             + 30*q^9 + 42*q^10 + 56*q^11 + 77*q^12 + 101*q^13 + 135*q^14
             + 176*q^15 + 231*q^16 + O(q^17)
            sage: 1 / q.euler()
            1 + q + 2*q^2 + 3*q^3 + 5*q^4 + 7*q^5 + 11*q^6 + 15*q^7 + 22*q^8
             + 30*q^9 + 42*q^10 + 56*q^11 + 77*q^12 + 101*q^13 + 135*q^14
             + 176*q^15 + 231*q^16 + O(q^17)
            sage: oeis(P[:30])  # optional - internet
            0: A000041: a(n) is the number of partitions of n (the partition numbers).
            ...

        We have the strict partition generating function::

            sage: SP = th3^(1/6) * th4^(-1/3) * ((th3^4 - th4^4)/(16*q))^(1/24); SP
            1 + q + q^2 + 2*q^3 + 2*q^4 + 3*q^5 + 4*q^6 + 5*q^7 + 6*q^8 + 8*q^9
             + 10*q^10 + 12*q^11 + 15*q^12 + 18*q^13 + 22*q^14 + 27*q^15
             + 32*q^16 + O(q^17)
            sage: oeis(SP[:30])  # optional - internet
            0: A000009: Expansion of Product_{m >= 1} (1 + x^m);
             number of partitions of n into distinct parts;
             number of partitions of n into odd parts.
            1: A081360: Expansion of q^(-1/24) (m (1-m) / 16)^(1/24) in
             powers of q, where m = k^2 is the parameter and q is the nome
             for Jacobian elliptic functions.

        We have the overpartition generating function::

            sage: ~th4
            1 + 2*q + 4*q^2 + 8*q^3 + 14*q^4 + 24*q^5 + 40*q^6 + 64*q^7 + 100*q^8
             + 154*q^9 + 232*q^10 + 344*q^11 + 504*q^12 + 728*q^13 + 1040*q^14
             + 1472*q^15 + 2062*q^16 + O(q^17)
            sage: oeis((~th4)[:20])  # optional - internet
            0: A015128: Number of overpartitions of n: ... overlined.
            1: A004402: Expansion of 1 / Sum_{n=-oo..oo} x^(n^2).

        We give an example over the :class:`~sage.symbolic.ring.SymbolicRing` with the input
        `w = e^{\pi i z}` and verify the periodicity::

            sage: L.<q> = LazyLaurentSeriesRing(SR)
            sage: z = SR.var('z')
            sage: theta = L.jacobi_theta(exp(pi*I*z))
            sage: theta
            1 + (e^(2*I*pi*z) + e^(-2*I*pi*z))*q
             + (e^(4*I*pi*z) + e^(-4*I*pi*z))*q^4
             + (e^(6*I*pi*z) + e^(-6*I*pi*z))*q^9
             + (e^(8*I*pi*z) + e^(-8*I*pi*z))*q^16 + O(q^17)

            sage: theta.map_coefficients(lambda c: c(z=z+1))
            1 + (e^(2*I*pi*z) + e^(-2*I*pi*z))*q
             + (e^(4*I*pi*z) + e^(-4*I*pi*z))*q^4
             + (e^(6*I*pi*z) + e^(-6*I*pi*z))*q^9
             + (e^(8*I*pi*z) + e^(-8*I*pi*z))*q^16 + O(q^17)

            sage: L.options._reset()  # reset options

        REFERENCES:

        - :wikipedia:`Theta_function`
        """
        if a == 0 and b == 0:
            def coeff(n):
                if n == 0:
                    return ZZ.one()
                nrt, rem = ZZ(n).sqrtrem()
                return (w**(2*nrt) + w**(-2*nrt)) if not rem else ZZ.zero()

        if a == 0 and b == 1:
            def coeff(n):
                if n == 0:
                    return ZZ.one()
                nrt, rem = ZZ(n).sqrtrem()
                return (-1)**nrt * (w**(2*nrt) + w**(-2*nrt)) if not rem else ZZ.zero()

        if a == 1 and b == 0:
            def coeff(n):
                if n == 0:
                    return w + ~w
                nrt, rem = ZZ(n).sqrtrem()
                return (w**(2*nrt+1) + w**(-2*nrt-1)) if rem == nrt else ZZ.zero()

        if a == 1 and b == 1:
            def coeff(n):
                if n == 0:
                    return w + ~w
                nrt, rem = ZZ(n).sqrtrem()
                return (-1)**nrt * (w**(2*nrt+1) + w**(-2*nrt-1)) if rem == nrt else ZZ.zero()

        return self(coefficients=coeff, valuation=0)

    def polylog(self, s):
        r"""
        Return the polylogarithm at ``s`` as an element in ``self``.

        The *polylogarithm* at `s` is the power series in `z`

        .. MATH::

            \mathrm{Li}_s(z) = \sum_{k=1}^{\infty} \frac{z^k}{k^s}.

        EXAMPLES::

            sage: L.<z> = LazyLaurentSeriesRing(QQ)
            sage: L.polylog(1)
            z + 1/2*z^2 + 1/3*z^3 + 1/4*z^4 + 1/5*z^5 + 1/6*z^6 + 1/7*z^7 + O(z^8)
            sage: -log(1 - z)
            z + 1/2*z^2 + 1/3*z^3 + 1/4*z^4 + 1/5*z^5 + 1/6*z^6 + 1/7*z^7 + O(z^8)
            sage: L.polylog(2)
            z + 1/4*z^2 + 1/9*z^3 + 1/16*z^4 + 1/25*z^5 + 1/36*z^6 + 1/49*z^7 + O(z^8)
            sage: (-log(1-z) / z).integral()
            z + 1/4*z^2 + 1/9*z^3 + 1/16*z^4 + 1/25*z^5 + 1/36*z^6 + O(z^7)
            sage: L.polylog(0)
            z + z^2 + z^3 + O(z^4)
            sage: L.polylog(-1)
            z + 2*z^2 + 3*z^3 + 4*z^4 + 5*z^5 + 6*z^6 + 7*z^7 + O(z^8)
            sage: z / (1-z)^2
            z + 2*z^2 + 3*z^3 + 4*z^4 + 5*z^5 + 6*z^6 + 7*z^7 + O(z^8)
            sage: L.polylog(-2)
            z + 4*z^2 + 9*z^3 + 16*z^4 + 25*z^5 + 36*z^6 + 49*z^7 + O(z^8)
            sage: z * (1 + z) / (1 - z)^3
            z + 4*z^2 + 9*z^3 + 16*z^4 + 25*z^5 + 36*z^6 + 49*z^7 + O(z^8)

        We can compute the Eulerian numbers::

            sage: [L.polylog(-n) * (1-z)^(n+1) for n in range(1, 6)]
            [z + O(z^8),
             z + z^2 + O(z^8),
             z + 4*z^2 + z^3 + O(z^8),
             z + 11*z^2 + 11*z^3 + z^4 + O(z^8),
             z + 26*z^2 + 66*z^3 + 26*z^4 + z^5 + O(z^8)]

        REFERENCES:

        - :wikipedia:`Polylogarithm`
        """
        if not s:
            coeff_stream = Stream_exact([], constant=self.base_ring().one(), order=1)
            return self.element_class(self, coeff_stream)
        BR = self.base_ring()
        return self(coefficients=lambda n: BR(n) ** -s, valuation=1)

    def dilog(self):
        r"""
        Return the dilogarithm as an element in ``self``.

        .. SEEALSO::

            :meth:`polylog`

        EXAMPLES::

            sage: L.<z> = LazyLaurentSeriesRing(QQ)
            sage: L.dilog()
            z + 1/4*z^2 + 1/9*z^3 + 1/16*z^4 + 1/25*z^5 + 1/36*z^6 + 1/49*z^7 + O(z^8)
            sage: L.polylog(2)
            z + 1/4*z^2 + 1/9*z^3 + 1/16*z^4 + 1/25*z^5 + 1/36*z^6 + 1/49*z^7 + O(z^8)

            sage: L.<x> = LazyLaurentSeriesRing(SR)
            sage: L.dilog()
            x + 1/4*x^2 + 1/9*x^3 + 1/16*x^4 + 1/25*x^5 + 1/36*x^6 + 1/49*x^7 + O(x^8)

        REFERENCES:

        - :wikipedia:`Dilogarithm`
        """
        return self.polylog(2)

######################################################################


class LazyPowerSeriesRing(LazySeriesRing):
    """
    The ring of (possibly multivariate) lazy Taylor series.

    INPUT:

    - ``base_ring`` -- base ring of this Taylor series ring
    - ``names`` -- name(s) of the generator of this Taylor series ring
    - ``sparse`` -- boolean (default: ``True``); whether this series is sparse or not

    EXAMPLES::

        sage: LazyPowerSeriesRing(ZZ, 't')
        Lazy Taylor Series Ring in t over Integer Ring

        sage: L.<x, y> = LazyPowerSeriesRing(QQ); L
        Multivariate Lazy Taylor Series Ring in x, y over Rational Field
    """
    Element = LazyPowerSeries

    # Follow the "generic" normalization
    __classcall_private__ = LazySeriesRing.__classcall_private__

    def __init__(self, base_ring, names, sparse=True, category=None):
        """
        Initialize ``self``.

        TESTS::

            sage: LazyPowerSeriesRing.options.halting_precision(12)

            sage: L = LazyPowerSeriesRing(ZZ, 't')
            sage: TestSuite(L).run(skip='_test_fraction_field')
            sage: L = LazyPowerSeriesRing(ZZ, 's, t')
            sage: TestSuite(L).run(skip='_test_fraction_field')

            sage: L = LazyPowerSeriesRing(QQ, 't')
            sage: TestSuite(L).run(skip='_test_fraction_field')
            sage: L = LazyPowerSeriesRing(QQ, 's, t')
            sage: TestSuite(L).run(skip='_test_fraction_field')

            sage: L = LazyPowerSeriesRing(GF(5), 't')
            sage: TestSuite(L).run()

            sage: L = LazyPowerSeriesRing(GF(5), 's, t')
            sage: TestSuite(L).run(skip=['_test_fraction_field'])

            sage: L = LazyPowerSeriesRing(Zmod(6), 't')
            sage: TestSuite(L).run(skip=['_test_revert'])
            sage: L = LazyPowerSeriesRing(Zmod(6), 's, t')
            sage: TestSuite(L).run(skip=['_test_revert'])

            sage: L = LazyPowerSeriesRing(QQ['q'], 't')
            sage: TestSuite(L).run(skip='_test_fraction_field')
            sage: L = LazyPowerSeriesRing(QQ['q'], 's, t')
            sage: TestSuite(L).run(skip='_test_fraction_field')  # long time

            sage: L = LazyPowerSeriesRing(ZZ['q'], 't')
            sage: TestSuite(L).run(skip='_test_fraction_field')
            sage: L = LazyPowerSeriesRing(ZZ['q'], 's, t')
            sage: TestSuite(L).run(skip='_test_fraction_field')  # long time

            sage: LazyPowerSeriesRing.options._reset()  # reset the options

        Check that :issue:`34470` is fixed::

            sage: L.<t> = LazyPowerSeriesRing(QQ)
            sage: L in CompleteDiscreteValuationRings
            True
            sage: L.uniformizer()
            t
            sage: lcm(1/(1 - t^2) - 1, t)
            t^2

            sage: L.<t> = LazyPowerSeriesRing(ZZ)
            sage: L in PrincipalIdealDomains
            False

        The ideal generated by `s` and `t` is not principal::

            sage: L = LazyPowerSeriesRing(QQ, 's, t')
            sage: L in PrincipalIdealDomains
            False
        """
        self._sparse = sparse
        self._arity = len(names)
        if self._arity != 1:
            self._flat_data_ring = self._stream_coefficient_ring = PolynomialRing(base_ring, names)
        else:
            self._flat_data_ring = PolynomialRing(base_ring, names, sparse=sparse)
            self._stream_coefficient_ring = base_ring
        self._structured_coefficients = self._arity != 1
        category = Algebras(base_ring.category())
        mixin_gcd = False
        if self._arity != 1:
            if base_ring in Fields():
                category &= UniqueFactorizationDomains()
                mixin_gcd = True
        elif base_ring in Fields():
            category &= CompleteDiscreteValuationRings()
            mixin_gcd = True
        if base_ring in IntegralDomains():
            category &= IntegralDomains()
        elif base_ring in Rings().Commutative():
            category = category.Commutative()

        if mixin_gcd:
            from sage.structure.dynamic_class import dynamic_class
            self.Element = dynamic_class(
                f"{self.Element.__name__}_gcd",
                (self.Element, LazyPowerSeries_gcd_mixin),
                doccls=self.Element)

        if base_ring.is_zero():
            category = category.Finite()
        else:
            category = category.Infinite()
        Parent.__init__(self, base=base_ring, names=names,
                        category=category)

    def construction(self):
        """
        Return a pair ``(F, R)``, where ``F`` is a
        :class:`~sage.categories.pushout.CompletionFunctor` and `R` is a ring, such that
        ``F(R)`` returns ``self``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(ZZ, 't')
            sage: L.construction()
            (Completion[t, prec=+Infinity],
             Sparse Univariate Polynomial Ring in t over Integer Ring)
        """
        from sage.categories.pushout import CompletionFunctor
        if self._arity != 1:
            return (CompletionFunctor(self._names, infinity),
                    self._flat_data_ring)
        return (CompletionFunctor(self._names[0], infinity),
                self._flat_data_ring)

    def _repr_(self):
        """
        String representation of this Taylor series ring.

        EXAMPLES::

            sage: LazyPowerSeriesRing(GF(2), 'z')
            Lazy Taylor Series Ring in z over Finite Field of size 2
        """
        BR = self.base_ring()
        if len(self.variable_names()) == 1:
            return "Lazy Taylor Series Ring in {} over {}".format(self.variable_name(), BR)
        generators_rep = ", ".join(self.variable_names())
        return "Multivariate Lazy Taylor Series Ring in {} over {}".format(generators_rep, BR)

    def _latex_(self):
        r"""
        Return a latex representation of ``self``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(GF(2), 'z')
            sage: latex(L)
            \Bold{F}_{2} [\![z]\!]
        """
        from sage.misc.latex import latex
        generators_rep = ", ".join(self.variable_names())
        return latex(self.base_ring()) + r"[\![{}]\!]".format(generators_rep)

    def _monomial(self, c, n):
        r"""
        Return the interpretation of the coefficient ``c`` at index ``n``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(ZZ, 'z')
            sage: L._monomial(2, 3)
            2*z^3
        """
        m = len(self.variable_names())
        L = self._flat_data_ring
        if m == 1:
            return L(c) * L.gen() ** n
        return L(c)

    @cached_method
    def _terms_of_degree(self, n, R):
        r"""
        Return the list of monomials of degree ``n`` in the polynomial
        ring with base ring ``R``.

        EXAMPLES::

            sage: L.<x> = LazyPowerSeriesRing(ZZ)
            sage: m = L._terms_of_degree(3, QQ["z"]); m
            [1]
            sage: m[0].parent()
            Univariate Polynomial Ring in z over Rational Field
            sage: L.<x, y> = LazyPowerSeriesRing(ZZ)
            sage: m = L._terms_of_degree(3, QQ["z"]); m
            [y^3, x*y^2, x^2*y, x^3]
            sage: m[0].parent()
            Multivariate Polynomial Ring in x, y over Univariate Polynomial Ring in z over Rational Field
        """
        if self._arity != 1:
            return [m.change_ring(R)
                    for m in self._stream_coefficient_ring.monomials_of_degree(n)]
        return [R.one()]

    def variable_names_recursive(self, depth=infinity):
        r"""
        Return the variable names of this ring and its base rings.

        INPUT:

        - ``depth`` -- integer or :mod:`Infinity <sage.rings.infinity>`

        EXAMPLES::

            sage: R = QQ['q']
            sage: L = LazyPowerSeriesRing(R, 'x, y')
            sage: L.variable_names_recursive()
            ('q', 'x', 'y')
            sage: L.variable_names_recursive(2)
            ('x', 'y')
        """
        return self._flat_data_ring.variable_names_recursive(depth)

    @cached_method
    def gen(self, n=0):
        """
        Return the ``n``-th generator of ``self``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(ZZ, 'z')
            sage: L.gen()
            z
            sage: L.gen(3)
            Traceback (most recent call last):
            ...
            IndexError: there is only one generator
        """
        m = len(self.variable_names())
        if n > m:
            if m == 1:
                raise IndexError("there is only one generator")
            raise IndexError("there are only %s generators" % m)

        R = self._flat_data_ring
        BR = self.base_ring()
        if len(self.variable_names()) == 1:
            coeff_stream = Stream_exact([BR.one()], constant=BR.zero(), order=1)
        else:
            coeff_stream = Stream_exact([R.gen(n)], constant=R.zero(), order=1)
        return self.element_class(self, coeff_stream)

    def ngens(self):
        r"""
        Return the number of generators of ``self``.

        EXAMPLES::

            sage: L.<z> = LazyPowerSeriesRing(ZZ)
            sage: L.ngens()
            1
        """
        return len(self.variable_names())

    @cached_method
    def gens(self) -> tuple:
        """
        Return the generators of ``self``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(ZZ, 'x,y')
            sage: L.gens()
            (x, y)
        """
        return tuple([self.gen(n) for n in range(self.ngens())])

    def _element_constructor_(self, x=None, valuation=None, constant=None, degree=None, coefficients=None, check=True):
        """
        Construct a Taylor series from ``x``.

        INPUT:

        - ``x`` -- data used to the define a Taylor series
        - ``valuation`` -- integer (optional); a lower bound for the valuation
          of the series
        - ``constant`` -- (optional) the eventual constant of the series
        - ``degree`` -- (optional) the degree when the series is ``constant``
        - ``check`` -- (optional) check that coefficients are homogeneous of
          the correct degree when they are retrieved

        .. WARNING::

            The behaviour of ``LazyPowerSeries(c)`` for a list ``c``
            with nonzero last element `e` changed with
            :issue:`32367`.  To obtain the old behaviour, use
            ``LazyPowerSeries(c, constant=e)``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(GF(2), 'z')
            sage: L(2)
            0
            sage: L(3)
            1

            sage: L = LazyPowerSeriesRing(ZZ, 'z')
            sage: L(lambda i: i, 5, 1, 10)
            5*z^5 + 6*z^6 + 7*z^7 + 8*z^8 + 9*z^9 + z^10 + z^11 + z^12 + O(z^13)
            sage: L(lambda i: i, 5, (1, 10))
            5*z^5 + 6*z^6 + 7*z^7 + 8*z^8 + 9*z^9 + z^10 + z^11 + z^12 + O(z^13)

            sage: X = L(constant=5, degree=2); X
            5*z^2 + 5*z^3 + 5*z^4 + O(z^5)
            sage: X.valuation()
            2

            sage: e = L(lambda n: n + 1); e
            1 + 2*z + 3*z^2 + 4*z^3 + 5*z^4 + 6*z^5 + 7*z^6 + O(z^7)
            sage: f = e^-1; f
            1 - 2*z + z^2 + O(z^7)
            sage: f.coefficient(10)
            0
            sage: f[20]
            0

            sage: L(valuation=2, constant=1)
            z^2 + z^3 + z^4 + O(z^5)
            sage: L(constant=1)
            1 + z + z^2 + O(z^3)

        Alternatively, ``x`` can be a list of elements of the base ring.
        Then these elements are read as coefficients of the terms of
        degrees starting from the ``valuation``. In this case, ``constant``
        may be just an element of the base ring instead of a tuple or can be
        simply omitted if it is zero::

            sage: f = L([1,2,3,4], 1); f
            z + 2*z^2 + 3*z^3 + 4*z^4

            sage: g = L([1,3,5,7,9], 5, -1); g
            z^5 + 3*z^6 + 5*z^7 + 7*z^8 + 9*z^9 - z^10 - z^11 - z^12 + O(z^13)

        Additionally, ``x`` can be a polynomial::

            sage: P.<x> = QQ[]
            sage: p = x + 3*x^2 + x^5
            sage: L.<x> = LazyPowerSeriesRing(ZZ)
            sage: L(p)
            x + 3*x^2 + x^5

            sage: L(p, valuation=0)
            1 + 3*x + x^4

            sage: P.<x, y> = QQ[]
            sage: p = x + y^2 + x*y
            sage: L.<x,y> = LazyPowerSeriesRing(ZZ)
            sage: L(p)
            x + (x*y+y^2)

        Finally ``x`` can be in the corresponding fraction field::

            sage: R.<a,b,c> = PolynomialRing(ZZ)
            sage: L = LazyPowerSeriesRing(ZZ, 'a,b,c')
            sage: aa, bb, cc = L.gens()
            sage: f = (1 + a + b) / (1 + a*b + c^3); f
            (a + b + 1)/(c^3 + a*b + 1)
            sage: f.parent()
            Fraction Field of Multivariate Polynomial Ring in a, b, c over Integer Ring
            sage: L(f)                                                                  # needs sage.libs.singular
            1 + (a+b) - a*b - (a^2*b+a*b^2+c^3) + (a^2*b^2-a*c^3-b*c^3)
            + (a^3*b^2+a^2*b^3+2*a*b*c^3) - (a^3*b^3-2*a^2*b*c^3-2*a*b^2*c^3-c^6)
            + O(a,b,c)^7
            sage: L(f) == (1 + aa + bb) / (1 + aa*bb + cc^3)                            # needs sage.libs.singular
            True

        TESTS::

            sage: L.<x,y> = LazyPowerSeriesRing(ZZ)
            sage: L(constant=1)
            Traceback (most recent call last):
            ...
            ValueError: constant must be zero for multivariate Taylor series

            sage: L(lambda n: 0)
            O(x,y)^7

            sage: L(lambda n: n)[3];
            Traceback (most recent call last):
            ...
            ValueError: coefficient 3 at degree 3 is not a homogeneous polynomial

            sage: L([1, 2, 3]);
            Traceback (most recent call last):
            ...
            ValueError: coefficient 2 at degree 1 is not a homogeneous polynomial

            sage: L(lambda n: n, degree=3);
            Traceback (most recent call last):
            ...
            ValueError: coefficient 1 at degree 1 is not a homogeneous polynomial

        The ``coefficients`` keyword is honored (:issue:`36406`)::

            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: L(coefficients=lambda i: i, valuation=2)
            2*z^2 + 3*z^3 + 4*z^4 + 5*z^5 + 6*z^6 + 7*z^7 + 8*z^8 + O(z^9)
        """
        return super()._element_constructor_(x, valuation,
                                             degree=degree,
                                             constant=constant,
                                             coefficients=coefficients,
                                             check=check)

    # The valuation of a Taylor series is nonnegative.
    _minimal_valuation = 0
    _valuation_error_message = "the valuation of a Taylor series must be nonnegative"

    # Taylor series do not support the (transitional) tuple form of
    # ``degree``.
    _unpacks_degree_tuple = False

    def _convert_constant(self, constant):
        r"""
        Convert ``constant`` into the coefficient ring, checking the
        arity of the ring.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: L(lambda i: i, valuation=3, constant=(-1, 5))
            3*z^3 + 4*z^4 - z^5 - z^6 - z^7 + O(z^8)
        """
        if constant is not None:
            if self._arity > 1 and constant:
                raise ValueError("constant must be zero for multivariate Taylor series")
            constant = self._stream_coefficient_ring(constant)
        return constant

    def _undefined(self, valuation):
        r"""
        Return an uninitialized series (``x is None`` input).

        This is the transitional route; :meth:`undefined` is the
        intended API and the single place that constructs the
        uninitialized stream (this hook delegates to it).  The
        omitted-valuation behavior of this route differs from
        :meth:`undefined` on purpose: this route has no valuation to
        default to for univariate Taylor series, so ``L(None)``
        raises, while ``L.undefined()`` (like the multivariate route)
        defaults to valuation 0.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: L(None, valuation=1)
            Uninitialized Lazy Series
            sage: L(None)
            Traceback (most recent call last):
            ...
            ValueError: the valuation must be specified for undefined series
            sage: L.undefined(0)
            Uninitialized Lazy Series
            sage: L = LazyPowerSeriesRing(QQ, 'z,t')
            sage: L(None)
            Uninitialized Lazy Series

        ``define()`` round-trips through this route::

            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: z = L.gen()
            sage: e = L(None, valuation=1)
            sage: e.define(L.zero())
            sage: e
            0
            sage: e = L(None, valuation=1)
            sage: e.define(z + (e^2 + e(z^2))/2)
            sage: e
            z + z^2 + z^3 + 2*z^4 + 3*z^5 + 6*z^6 + 11*z^7 + O(z^8)
            sage: L = LazyPowerSeriesRing(QQ, 'z,t')
            sage: z, t = L.gens()
            sage: e = L(None, valuation=1)
            sage: e.define(z + t*e)
            sage: e
            z + z*t + z*t^2 + z*t^3 + z*t^4 + z*t^5 + z*t^6 + O(z,t)^8
        """
        if valuation is None:
            if self._arity > 1:
                valuation = 0
            else:
                raise ValueError("the valuation must be specified for undefined series")
        return self.undefined(valuation)

    def _series_from_flat_data(self, x, valuation, degree, constant):
        r"""
        Return the series defined by the polynomial ``x`` (an element
        of the ``_flat_data_ring``).

        The coefficients are the homogeneous components of ``x`` for
        multivariate rings and the coefficients of ``x`` otherwise.  If
        ``valuation`` is given, it is the valuation of the result for
        univariate rings: the series is shifted accordingly (the
        multivariate rings ignore it).

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: L(L._flat_data_ring.gen()^3)
            z^3
        """
        if not x and not constant:
            coeff_stream = Stream_zero()
        else:
            if not x:
                if valuation is not None and degree is not None and valuation > degree:
                    raise ValueError("the degree must be greater than the degree of the data")
                coeff_stream = Stream_exact([],
                                            order=valuation,
                                            degree=degree,
                                            constant=constant)
                return self.element_class(self, coeff_stream)

            if self._arity != 1:
                p_dict = x.homogeneous_components()
                v = min(p_dict.keys())
                d = max(p_dict.keys())
                p_list = [p_dict.get(i, 0) for i in range(v, d + 1)]
            else:
                v = x.valuation()
                d = x.degree()
                p_list = [x[i] for i in range(v, d + 1)]
                if valuation is not None:
                    v = valuation

            if degree is not None and degree < v + len(p_list):
                raise ValueError("the degree must be greater than the degree of the data")
            coeff_stream = Stream_exact(p_list,
                                        order=v,
                                        constant=constant,
                                        degree=degree)
        return self.element_class(self, coeff_stream)

    def _series_from_lazy_element(self, x, valuation, degree, constant):
        r"""
        Return the series obtained from the lazy power series ``x``, or
        ``None`` if ``x`` is not a lazy power series.

        The supported source parents for this ring are the lazy power
        series rings (of any arity).

        If ``valuation`` is given, it is the valuation of the result: the
        source series is shifted accordingly.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: L(L([1, 2, 3], valuation=2))
            z^2 + 2*z^3 + 3*z^4
            sage: L(L([1, 2, 3], valuation=2), valuation=5)
            z^5 + 2*z^6 + 3*z^7
        """
        if not isinstance(x, LazyPowerSeries):
            return None
        stream = x._coeff_stream
        if isinstance(stream, Stream_zero):
            return self.element_class(self, stream)
        return self._series_from_lazy_power_stream(stream, valuation,
                                                   x.parent().base_ring())

    def _series_from_coefficient_function(self, f, valuation, degree,
                                          constant, check=True):
        r"""
        Return the Taylor series whose coefficients are given by the
        function or iterator ``f``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(QQ, 'z')
            sage: L(lambda i: i^2, valuation=2)
            4*z^2 + 9*z^3 + 16*z^4 + 25*z^5 + 36*z^6 + 49*z^7 + 64*z^8 + O(z^9)

        ``check`` is only effective for multivariate rings (arity
        greater than one): coefficients are converted into the base ring
        otherwise, and there is nothing to check.

        ``constant`` is silently ignored when ``degree`` is not given
        (the Laurent series rings instead raise an error in that case).

        When ``degree`` is given, the coefficients form the finite
        initial segment of an exact stream; its representation requires
        each coefficient to be homogeneous of the correct degree, which
        is therefore validated irrespective of ``check`` (for arity
        greater than one).  A list supplies its own degree
        (``valuation + len(f)``), so ``constant`` is honoured and the
        coefficients are always validated, irrespective of ``check``.
        """
        # the ring containing the elements of the stream
        CR = self._stream_coefficient_ring
        if valuation is None:
            valuation = 0
        if isinstance(f, (tuple, list)):
            return self._series_from_coefficient_list(f, valuation, degree,
                                                      constant)
        if degree is not None:
            if callable(f):
                p = [f(i) for i in range(valuation, degree)]
            else:
                p = [c for c, _ in zip(_skip_leading_zeros(f), range(valuation, degree))]
            return self._series_from_coefficient_list(p, valuation, degree,
                                                      constant)
        if check and self._arity > 1:
            if callable(f):
                def y(n):
                    e = CR(f(n))
                    self._check_coefficient(e, n)
                    return e
                coeff_stream = Stream_function(y, self._sparse, valuation)
            else:
                def checked_iterator():
                    for i, c in enumerate(_skip_leading_zeros(f), valuation):
                        e = CR(c)
                        self._check_coefficient(e, i)
                        yield e
                coeff_stream = Stream_iterator(checked_iterator(), valuation)
        elif callable(f):
            coeff_stream = Stream_function(lambda i: CR(f(i)), self._sparse, valuation)
        else:
            coeff_stream = Stream_iterator(map(CR, _skip_leading_zeros(f)), valuation)
        return self.element_class(self, coeff_stream)

    def _check_coefficient(self, e, i):
        r"""
        Check the stream coefficient ``e`` of degree ``i``.

        For multivariate rings (arity greater than one), ``e`` must be
        a homogeneous polynomial of degree ``i``; for univariate rings
        the coefficients are scalars and there is nothing to check.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(QQ, 'x, y')
            sage: R = L._stream_coefficient_ring
            sage: x, y = R.gens()
            sage: L._check_coefficient(x^2 + y^2, 2)
            sage: L._check_coefficient(x, 1)
            sage: L._check_coefficient(x, 2)
            Traceback (most recent call last):
            ...
            ValueError: coefficient x at degree 2 is not a homogeneous polynomial
        """
        if self._arity > 1 and e and not (e.is_homogeneous() and e.degree() == i):
            raise ValueError("coefficient %s at degree %s is not a homogeneous polynomial" % (e, i))

    _conversion_error_target = "a lazy Taylor series"

    def _an_element_(self):
        """
        Return a Taylor series in ``self``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(ZZ, 'z')
            sage: L.an_element()
            z + z^2 + z^3 + O(z^4)

            sage: L = LazyPowerSeriesRing(ZZ, 'x, y')
            sage: L.an_element()
            x
        """
        if self._arity != 1:
            return self(self._flat_data_ring.an_element())
        return self(self._flat_data_ring.an_element(),
                    constant=self.base_ring().an_element())

    def uniformizer(self):
        """
        Return a uniformizer of ``self``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(QQ, 'x')
            sage: L.uniformizer()
            x
        """
        BR = self.base_ring()
        if BR not in Fields():
            raise TypeError("the base ring is not a field")
        if self._arity != 1:
            raise TypeError("the arity must be one")
        return self.gen()

    def residue_field(self):
        """
        Return the residue field of the ring of integers of ``self``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(QQ, 'x')
            sage: L.residue_field()
            Rational Field
        """
        BR = self.base_ring()
        if BR not in Fields():
            raise TypeError("the base ring is not a field")
        if self._arity != 1:
            raise TypeError("the arity must be one")
        return BR

    def fraction_field(self):
        """
        Return the fraction field of ``self``.

        If this is with a single variable over a field, then the fraction
        field is the field of (lazy) formal Laurent series.

        .. TODO::

            Implement other fraction fields.

        EXAMPLES::

            sage: L.<x> = LazyPowerSeriesRing(QQ)
            sage: L.fraction_field()
            Lazy Laurent Series Ring in x over Rational Field
        """
        if self not in IntegralDomains():
            raise TypeError("must be an integral domain")
        BR = self.base_ring()
        if self._arity != 1 or BR not in Fields():
            raise NotImplementedError("the fraction field is not yet implemented")
        return LazyLaurentSeriesRing(BR, names=self.variable_names())

    def some_elements(self):
        """
        Return a list of elements of ``self``.

        EXAMPLES::

            sage: L = LazyPowerSeriesRing(ZZ, 'z')
            sage: L.some_elements()[:6]
            [0, 1, z + z^2 + z^3 + O(z^4),
             -12 - 8*z + z^2 + z^3,
             1 + z - 2*z^2 - 7*z^3 - z^4 + 20*z^5 + 23*z^6 + O(z^7),
             z + 4*z^2 + 9*z^3 + 16*z^4 + 25*z^5 + 36*z^6 + O(z^7)]

            sage: L = LazyPowerSeriesRing(GF(3)["q"], 'z')
            sage: L.some_elements()[:6]
            [0, 1, z + q*z^2 + q*z^3 + q*z^4 + O(z^5),
             z + z^2 + z^3,
             1 + z + z^2 + 2*z^3 + 2*z^4 + 2*z^5 + O(z^6),
             z + z^2 + z^4 + z^5 + O(z^7)]

            sage: L = LazyPowerSeriesRing(GF(3), 'q, t')
            sage: L.some_elements()[:6]
            [0, 1, q,
             q + q^2 + q^3,
             1 + q + q^2 - q^3 - q^4 - q^5 - q^6 + O(q,t)^7,
             1 + (q+t) + (q^2-q*t+t^2) + (q^3+t^3) + (q^4+q^3*t+q*t^3+t^4)
             + (q^5-q^4*t+q^3*t^2+q^2*t^3-q*t^4+t^5) + (q^6-q^3*t^3+t^6) + O(q,t)^7]
        """
        z = self.gen(0)
        elts = [self.zero(), self.one(), self.an_element()]
        if self._arity != 1:
            R = self._flat_data_ring
            sum_gens = R.sum(R.gens())
            elts.extend([(z-3)*(2+z)**2, (1 - 2*z**3)/(1 - z + 3*z**2), self(lambda n: sum_gens**n)])
        else:
            elts.extend([(z-3)*(2+z)**2, (1 - 2*z**3)/(1 - z + 3*z**2), self(lambda n: n**2)])
        return elts

    def taylor(self, f):
        r"""
        Return the Taylor expansion around `0` of the function ``f``.

        INPUT:

        - ``f`` -- a function such that one of the following works:

          * the substitution `f(z_1, \ldots, z_n)`, where `(z_1, \ldots, z_n)`
            are the generators of ``self``
          * `f` is a function with no poles at `0` and has a ``derivative``
            method

        .. WARNING::

            For inputs as symbolic functions/expressions, this does not check
            that the function does not have poles at `0`.

        EXAMPLES::

            sage: L.<z> = LazyPowerSeriesRing(QQ)
            sage: x = SR.var('x')
            sage: f(x) = (1 + x) / (1 - x^3)
            sage: L.taylor(f)
            1 + z + z^3 + z^4 + z^6 + O(z^7)
            sage: (1 + z) / (1 - z^3)
            1 + z + z^3 + z^4 + z^6 + O(z^7)
            sage: f(x) = cos(x + pi/2)
            sage: L.taylor(f)
            -z + 1/6*z^3 - 1/120*z^5 + O(z^7)

        For inputs as symbolic functions/expressions, the function must
        not have any poles at `0`::

            sage: L.<z> = LazyPowerSeriesRing(QQ, sparse=True)
            sage: f = 1 / sin(x)
            sage: L.taylor(f)
            <repr(...) failed: ValueError: power::eval(): division by zero>

        Different multivariate inputs::

            sage: L.<a,b> = LazyPowerSeriesRing(QQ)
            sage: def f(x, y): return (1 + x) / (1 + y)
            sage: L.taylor(f)
            1 + (a-b) - (a*b-b^2) + (a*b^2-b^3) - (a*b^3-b^4) + (a*b^4-b^5) - (a*b^5-b^6) + O(a,b)^7
            sage: g(w, z) = (1 + w) / (1 + z)
            sage: L.taylor(g)
            1 + (a-b) - (a*b-b^2) + (a*b^2-b^3) - (a*b^3-b^4) + (a*b^4-b^5) - (a*b^5-b^6) + O(a,b)^7
            sage: y = SR.var('y')
            sage: h = (1 + x) / (1 + y)
            sage: L.taylor(h)
            1 + (a-b) - (a*b-b^2) + (a*b^2-b^3) - (a*b^3-b^4) + (a*b^4-b^5) - (a*b^5-b^6) + O(a,b)^7
        """
        try:
            return f(*self.gens())
        except (ValueError, TypeError):
            pass

        if self._arity != 1:
            R = self._flat_data_ring
            BR = R.base_ring()
            args = f.arguments()
            subs = {str(va): ZZ.zero() for va in args}
            ell = len(subs)
            from sage.combinat.integer_vector import integer_vectors_nk_fast_iter
            from sage.arith.misc import factorial

            def taylor_expand(deg):
                if deg == 0:
                    return BR(f(**subs))
                return R.sum(BR(f.diff(*sum(([g] * e for g, e in zip(args, al)), []))(**subs)
                                / ZZ.prod(factorial(a) for a in al))
                             * R.monomial(*al) for al in integer_vectors_nk_fast_iter(deg, ell))

            coeff_stream = Stream_function(taylor_expand, self._sparse, self._minimal_valuation)
        else:
            coeff_stream = Stream_taylor(f, self._sparse)
        return self.element_class(self, coeff_stream)


######################################################################


class LazyCompletionGradedAlgebra(LazySeriesRing):
    r"""
    The completion of a graded algebra consisting of formal series.

    For a graded algebra `A`, we can form a completion of `A` consisting of
    all formal series of `A` such that each homogeneous component is
    a finite linear combination of basis elements of `A`.

    INPUT:

    - ``basis`` -- a graded algebra
    - ``names`` -- name(s) of the alphabets
    - ``sparse`` -- boolean (default: ``True``); whether we use a sparse or
      a dense representation

    EXAMPLES::

        sage: NCSF = NonCommutativeSymmetricFunctions(QQ)
        sage: S = NCSF.Complete()
        sage: L = S.formal_series_ring(); L
        Lazy completion of Non-Commutative Symmetric Functions
         over the Rational Field in the Complete basis
        sage: f = 1 / (1 - L(S[1])); f
        S[] + S[1] + (S[1,1]) + (S[1,1,1]) + (S[1,1,1,1]) + (S[1,1,1,1,1])
         + (S[1,1,1,1,1,1]) + O^7
        sage: g = 1 / (1 - L(S[2])); g
        S[] + S[2] + (S[2,2]) + (S[2,2,2]) + O^7
        sage: f * g
        S[] + S[1] + (S[1,1]+S[2]) + (S[1,1,1]+S[1,2])
         + (S[1,1,1,1]+S[1,1,2]+S[2,2]) + (S[1,1,1,1,1]+S[1,1,1,2]+S[1,2,2])
         + (S[1,1,1,1,1,1]+S[1,1,1,1,2]+S[1,1,2,2]+S[2,2,2]) + O^7
        sage: g * f
        S[] + S[1] + (S[1,1]+S[2]) + (S[1,1,1]+S[2,1])
         + (S[1,1,1,1]+S[2,1,1]+S[2,2]) + (S[1,1,1,1,1]+S[2,1,1,1]+S[2,2,1])
         + (S[1,1,1,1,1,1]+S[2,1,1,1,1]+S[2,2,1,1]+S[2,2,2]) + O^7
        sage: f * g - g * f
        (S[1,2]-S[2,1]) + (S[1,1,2]-S[2,1,1])
         + (S[1,1,1,2]+S[1,2,2]-S[2,1,1,1]-S[2,2,1])
         + (S[1,1,1,1,2]+S[1,1,2,2]-S[2,1,1,1,1]-S[2,2,1,1]) + O^7
    """
    Element = LazyCompletionGradedAlgebraElement

    def __init__(self, basis, sparse=True, category=None):
        """
        Initialize ``self``.

        TESTS::

            sage: LazySymmetricFunctions.options.halting_precision(6)

            sage: s = SymmetricFunctions(QQ).s()
            sage: L = LazySymmetricFunctions(s)
            sage: TestSuite(L).run()                                                    # needs lrcalc_python
            sage: p = SymmetricFunctions(GF(5)).p()
            sage: L = LazySymmetricFunctions(p)
            sage: TestSuite(L).run()

        Reversion will only work when the base ring is a field::

            sage: s = SymmetricFunctions(ZZ).s()
            sage: L = LazySymmetricFunctions(s)
            sage: TestSuite(L).run(skip=['_test_revert'])                               # needs lrcalc_python
            sage: s = SymmetricFunctions(QQ["q"]).s()
            sage: L = LazySymmetricFunctions(s)
            sage: TestSuite(L).run(skip=['_test_revert'])                               # needs lrcalc_python

        Options are remembered across doctests::

            sage: LazySymmetricFunctions.options._reset()

        Check that :issue:`34470` is fixed.  The ideal generated by
        `p[1]` and `p[2]` is not principal::

            sage: p = SymmetricFunctions(QQ).p()
            sage: L = LazySymmetricFunctions(s)
            sage: L in PrincipalIdealDomains
            False

        Check that a basis which is not graded is not enough::

            sage: ht = SymmetricFunctions(ZZ).ht()
            sage: L = LazySymmetricFunctions(ht)
            Traceback (most recent call last):
            ...
            ValueError: basis should be in GradedAlgebrasWithBasis

        Check that :issue:`37625` is fixed::

            sage: R = algebras.Free(QQ, ('a', 'b'), degrees=(1, 2))
            sage: L = R.completion()
            sage: a, b = R.gens()
            sage: (L(a) + L(b))^2
            a^2 + (a*b+b*a) + b^2
        """
        base_ring = basis.base_ring()
        if basis in Algebras.TensorProducts:
            self._arity = len(basis._sets)
        else:
            if basis not in GradedAlgebrasWithBasis:
                raise ValueError("basis should be in GradedAlgebrasWithBasis")
            self._arity = 1
        category = Algebras(basis.category())
        if basis in IntegralDomains():
            category &= IntegralDomains()
        elif basis in Rings().Commutative():
            category = category.Commutative()

        if base_ring.is_zero():
            category = category.Finite()
        else:
            category = category.Infinite()
        # the ring attributes must precede ``Parent.__init__``: its
        # category hooks may construct elements, which would trigger
        # the ``_stream_exact_ring`` derivation too early
        self._sparse = sparse
        self._flat_data_ring = self._stream_coefficient_ring = basis
        Parent.__init__(self, base=base_ring, category=category)

    def _repr_(self):
        """
        String representation of the lazy symmetric functions ring.

        EXAMPLES::

            sage: s = SymmetricFunctions(GF(2)).s()
            sage: LazySymmetricFunctions(s)
            Lazy completion of Symmetric Functions over Finite Field of size 2 in the Schur basis
        """
        return "Lazy completion of {}".format(self._flat_data_ring)

    def _latex_(self):
        r"""
        Return a latex representation of ``self``.

        EXAMPLES::

            sage: s = SymmetricFunctions(GF(2)).s()
            sage: L = LazySymmetricFunctions(s)
            sage: latex(L)
            \text{\texttt{Symmetric{ }Functions{ }over{ }Finite{ }Field{ }of{ }size{ }2{ }in{ }the{ }Schur{ }basis}}
        """
        from sage.misc.latex import latex
        return latex(self._flat_data_ring)

    def _monomial(self, c, n):
        r"""
        Return the interpretation of the coefficient ``c`` at index ``n``.

        EXAMPLES::

            sage: m = SymmetricFunctions(ZZ).m()
            sage: s = SymmetricFunctions(ZZ).s()
            sage: L = LazySymmetricFunctions(m)
            sage: L._monomial(s[2,1], 3)
            2*m[1, 1, 1] + m[2, 1]
        """
        L = self._stream_coefficient_ring
        return L(c)

    @cached_method
    def _weight_variables(self):
        r"""
        Return the list of degree one weight variables of the base ring.

        These are raised by the Adams operations in plethysm, so that
        undetermined coefficients are refined into psi fixed
        coordinates.  There are no such variables if the base ring is a
        field (fraction fields need a separate treatment) or cannot
        decide whether it is a field (lazy series rings).

        EXAMPLES::

            sage: R.<q> = QQ[]
            sage: L = LazySymmetricFunctions(SymmetricFunctions(R).h())
            sage: L._weight_variables()
            [q]

            sage: L2 = LazySymmetricFunctions(SymmetricFunctions(QQ).h())
            sage: L2._weight_variables()
            []
        """
        from sage.combinat.sf.sfa import _variables_recursive
        try:
            is_field = self.base_ring().is_field()
        except (NotImplementedError, TypeError):
            # e.g. a lazy series ring, which cannot decide
            return []
        if is_field:
            return []
        return _variables_recursive(self.base_ring())

    def _terms_of_degree(self, n, R, weight_bound=0):
        r"""
        Return the list of basis elements of degree ``n``.

        If the base ring contains degree one weight variables, the
        terms are refined by the monomials in the weights up to weight
        degree ``2 * (n + 1) + weight_bound``.

        EXAMPLES::

            sage: s = SymmetricFunctions(ZZ).s()
            sage: L = LazySymmetricFunctions(s)
            sage: m = L._terms_of_degree(3, QQ["x"]); m
            [s[3], s[2, 1], s[1, 1, 1]]
            sage: m[0].parent()
            Symmetric Functions over Univariate Polynomial Ring in x over Rational Field in the Schur basis
            sage: L = LazySymmetricFunctions(tensor([s, s]))
            sage: m = L._terms_of_degree(3, QQ["x"]); m
            [s[3] # s[],
             s[2, 1] # s[],
             s[1, 1, 1] # s[],
             s[2] # s[1],
             s[1, 1] # s[1],
             s[1] # s[2],
             s[1] # s[1, 1],
             s[] # s[3],
             s[] # s[2, 1],
             s[] # s[1, 1, 1]]
            sage: m[0].parent()
            Symmetric Functions over Univariate Polynomial Ring in x over Rational Field in the Schur basis
             # Symmetric Functions over Univariate Polynomial Ring in x over Rational Field in the Schur basis
        """
        from sage.combinat.integer_vector import IntegerVectors
        from sage.misc.mrange import cartesian_product_iterator
        from sage.categories.tensor import tensor
        B = self._stream_coefficient_ring
        B = B.change_ring(R)
        if self._arity == 1:
            terms = list(B.homogeneous_component_basis(n))
        else:
            terms = [tensor(m)
                     for c in IntegerVectors(n, self._arity)
                     for m in cartesian_product_iterator([F.homogeneous_component_basis(p)
                                                          for F, p in zip(B.tensor_factors(), c)])]

        weights = self._weight_variables()
        if not weights:
            return terms

        # There are weight variables (degree one elements of the base
        # ring, raised by the Adams operations): refine the terms by
        # the monomials in the weights, so that an undetermined
        # coefficient is a linear combination of pool variables (which
        # are fixed by the Adams operations) times weight monomials
        # (which are raised); the implicit equations then determine
        # the pool variables.
        # the bound on the weight degree of an undetermined
        # coefficient; the implicit solver starts with a minimal
        # support and enlarges it when the linear system turns out to
        # be infeasible
        J = 2 * (n + 1) + weight_bound
        from sage.rings.polynomial.laurent_polynomial_ring import LaurentPolynomialRing_generic
        if any(isinstance(w.parent(), LaurentPolynomialRing_generic)
               for w in weights):
            # Laurent weights allow negative exponents
            from itertools import product
            ranges = [range(-J, J + 1)
                      if isinstance(w.parent(), LaurentPolynomialRing_generic)
                      else range(J + 1) for w in weights]
            monomials = []
            for exponent in product(*ranges):
                d = sum(abs(e) for e in exponent)
                if d > J:
                    continue
                m = R.one()
                for w, e in zip(weights, exponent):
                    if e:
                        m *= R(w)**e
                monomials.append(m)
        else:
            monomials = []
            for d in range(J + 1):
                for exponent in IntegerVectors(d, len(weights)):
                    m = R.one()
                    for w, e in zip(weights, exponent):
                        m *= R(w)**e
                    monomials.append(m)
        return [mon * t for t in terms for mon in monomials]

    def _element_constructor_(self, x=None, valuation=None, degree=None, constant=None, check=True, *, coefficients=None):
        r"""
        Construct a lazy element in ``self`` from ``x``.

        INPUT:

        - ``x`` -- data used to the define a lazy element
        - ``valuation`` -- integer (optional); a lower bound for the valuation
          of the series
        - ``degree`` -- (optional) the degree when the lazy element
          has finite support
        - ``coefficients`` -- (optional; keyword only) a function or a list
          giving the coefficients of the series
        - ``check`` -- (optional) check that coefficients are homogeneous of
          the correct degree when they are retrieved

        EXAMPLES::

            sage: m = SymmetricFunctions(GF(2)).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L(2)
            0
            sage: L(3)
            m[]

            sage: m = SymmetricFunctions(ZZ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: f = L(lambda i: m([i]), valuation=5, degree=10); f
            m[5] + m[6] + m[7] + m[8] + m[9]
            sage: f.coefficient(6)
            m[6]
            sage: f[20]
            0

        Alternatively, ``x`` can be a list of elements of the base ring.
        Then these elements are read as coefficients of the terms of
        degrees starting from the ``valuation``::

            sage: f = L([m[1],m[2],m[3]], valuation=1); f
            m[1] + m[2] + m[3]

        Finally, ``x`` can be a symmetric function::

            sage: m = SymmetricFunctions(ZZ).m()
            sage: s = SymmetricFunctions(ZZ).s()
            sage: L = LazySymmetricFunctions(m)
            sage: L(s.an_element())
            2*m[] + 2*m[1] + (3*m[1,1]+3*m[2])

        ``x`` can also be a lazy symmetric function in another basis.
        The conversion is lazy: constructing it does not evaluate any
        coefficient of ``x``, and the coefficients of ``x`` are converted
        only when the corresponding coefficient is retrieved -- in the
        example below, the ``2`` is printed by the coefficient function
        of ``f`` at retrieval time, and nothing is printed by the
        construction itself::

            sage: h = SymmetricFunctions(QQ).h()
            sage: p = SymmetricFunctions(QQ).p()
            sage: Lh = LazySymmetricFunctions(h)
            sage: Lp = LazySymmetricFunctions(p)
            sage: f = Lh(lambda n: (print(n) or h[n]), valuation=1)
            sage: g = Lp(f)
            sage: g[2]
            2
            1/2*p[1, 1] + 1/2*p[2]

        ``coefficients`` may be used to specify a coefficient function,
        exactly as for the other lazy series rings::

            sage: L(coefficients=lambda i: m[i], valuation=1)
            m[1] + m[2] + m[3] + m[4] + m[5] + m[6] + m[7] + O^8

            sage: L(int(0), coefficients=lambda i: m[i], valuation=1)
            m[1] + m[2] + m[3] + m[4] + m[5] + m[6] + m[7] + O^8

            sage: L(m[1], coefficients=lambda i: m[i], valuation=1)
            Traceback (most recent call last):
            ...
            ValueError: coefficients must be None if x is provided

        TESTS::

            sage: e = SymmetricFunctions(ZZ).e()
            sage: h = SymmetricFunctions(ZZ).h()
            sage: L = LazySymmetricFunctions(tensor([h, e]))
            sage: L(lambda n: 0)
            O^7

            sage: L(lambda n: tensor([h[n], e([])]) + tensor([h([]), e[n]]), degree=3)
            (2*h[]#e[]) + (h[]#e[1]+h[1]#e[]) + (h[]#e[2]+h[2]#e[])
            sage: L(lambda n: n)[3];
            Traceback (most recent call last):
            ...
            ValueError: coefficient 3*h[] # e[] should be an element
            of homogeneous degree 3 but has degree 0
            sage: L([1, 2, 3]);
            Traceback (most recent call last):
            ...
            ValueError: coefficient 2*h[] # e[] should be an element
            of homogeneous degree 1 but has degree 0
            sage: L(lambda n: n, degree=3);
            Traceback (most recent call last):
            ...
            ValueError: coefficient h[] # e[] should be an element
            of homogeneous degree 1 but has degree 0
        """
        return super()._element_constructor_(x, valuation,
                                             degree=degree,
                                             constant=constant,
                                             coefficients=coefficients,
                                             check=check)

    # The valuation of a lazy completion element is nonnegative.
    _minimal_valuation = 0
    _valuation_error_message = "the valuation of a lazy completion element must be nonnegative"

    # A completion of a graded algebra has no rational-function fallback:
    # its conversion semantics differ from those of the polynomial rings.
    _accepts_fraction_field = False

    # The stream entries are the basis elements (graded pieces).
    _structured_coefficients = True

    # Completions do not support the (transitional) tuple forms of
    # ``constant`` and ``degree``.
    _unpacks_constant_tuple = False
    _unpacks_degree_tuple = False

    def _convert_constant(self, constant):
        r"""
        Return ``constant`` unchanged.

        Nothing to do for completions: the (transitional) tuple forms of
        ``constant`` are not supported and ``constant`` is not converted
        into the basis.  Note that ``constant`` is accepted and silently
        ignored in all forms (scalar and tuple): a graded completion has
        no constant tail (the tail would have to be a single basis
        element homogeneous of every degree).

        EXAMPLES::

            sage: m = SymmetricFunctions(ZZ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L(lambda i: m[i], valuation=1, constant=2)
            m[1] + m[2] + m[3] + m[4] + m[5] + m[6] + m[7] + O^8
        """
        return constant

    def _undefined(self, valuation):
        r"""
        Return an uninitialized series (``x is None`` input).

        This is the transitional route; :meth:`undefined` is the
        intended API and the single place that constructs the
        uninitialized stream (this hook delegates to it).  An omitted
        ``valuation`` defaults to the minimal valuation 0 of a
        completion, as in :meth:`undefined`.

        EXAMPLES::

            sage: m = SymmetricFunctions(ZZ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L(None, valuation=1)
            Uninitialized Lazy Series
            sage: L(None)
            Uninitialized Lazy Series

        A ``define()`` round-trip through this route::

            sage: e = L(None, valuation=1)
            sage: e.define(L(m[1]))
            sage: e
            m[1]
            sage: e = L(None, valuation=1)
            sage: e.define(L(m[2]) + L(m[3]))
            sage: e
            m[2] + m[3]
        """
        return self.undefined(valuation)

    def _series_from_flat_data(self, x, valuation, degree, constant):
        r"""
        Return the series defined by the element ``x`` of the basis.

        Note that ``valuation`` and ``constant`` are deliberately
        ignored here.

        EXAMPLES::

            sage: m = SymmetricFunctions(ZZ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L(m[2] + m[1, 1])
            (m[1,1]+m[2])
        """
        if not x:
            coeff_stream = Stream_zero()
        else:
            p_dict = {}
            if self._arity != 1:
                for f in x.terms():
                    try:
                        d = f.degree()
                    except (TypeError, ValueError, AttributeError):
                        # FIXME: Fallback for symmetric functions in multiple variables
                        d = sum(sum(mu.size() for mu in p) for p in f.support())
                    p_dict[d] = p_dict.get(d, 0) + f
            else:
                for f in x.terms():
                    d = f.degree()
                    p_dict[d] = p_dict.get(d, 0) + f
            v = min(p_dict)
            d = max(p_dict)
            p_list = [p_dict.get(i, 0) for i in range(v, d + 1)]

            if degree is not None and degree <= d:
                raise ValueError("the degree must be greater than the degree of the data")
            coeff_stream = Stream_exact(p_list,
                                        order=v,
                                        constant=self.base_ring().zero(),
                                        degree=degree)
        return self.element_class(self, coeff_stream)

    def _series_from_lazy_element(self, x, valuation, degree, constant):
        r"""
        Return the series obtained from the lazy element ``x``, or
        ``None`` if ``x`` is not a lazy element of this ring.

        The supported source parents for this ring are the rings with
        the same element class (in particular itself).

        If ``valuation`` is given, it is the valuation of the result: the
        source series is shifted accordingly.

        The raw coefficient stream is shared with the source series; in
        particular, the raw coefficients retain the source basis (and
        its base ring) until they are accessed.  The user-visible
        coefficients are converted on access (``__getitem__`` and
        ``_repr_`` convert through this ring), so they always live in
        the basis of this ring, as lazily as possible.

        EXAMPLES::

            sage: m = SymmetricFunctions(ZZ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L(L(m[2]))
            m[2]
            sage: L(L(m[2]), valuation=5)[5]
            m[2]
        """
        if isinstance(x, self.Element):
            ret = self.element_class(self, x._coeff_stream)
            if valuation is None or isinstance(x._coeff_stream, Stream_zero):
                return ret
            return ret.shift(valuation - x._coeff_stream.order())
        return None

    def _convert_to_flat_data(self, x):
        r"""
        Return ``x`` viewed as an element of the flat data ring
        ``_flat_data_ring`` of this ring, or ``None`` if ``x`` cannot
        be so viewed.

        A list or tuple is never flat data for a graded completion:
        it always denotes the coefficients of the terms starting from
        the ``valuation``.  In particular, a list that happens to
        index a basis element -- a partition, say -- is not silently
        reinterpreted as such; use the basis instead.

        EXAMPLES::

            sage: m = SymmetricFunctions(ZZ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L._convert_to_flat_data(m[2, 1])
            m[2, 1]
            sage: L._convert_to_flat_data([2, 1]) is None
            True
        """
        if isinstance(x, (list, tuple)):
            return None
        return super()._convert_to_flat_data(x)

    def _check_coefficient(self, e, i):
        r"""
        Check the stream coefficient ``e`` of degree ``i``: a graded
        completion requires homogeneity of the correct degree.

        The coefficient may be materialized (a coefficient list, whose
        finite initial segment forms an exact stream) or lazily
        computed (a coefficient function or iterator).

        EXAMPLES::

            sage: m = SymmetricFunctions(ZZ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L._check_coefficient(m[1], 1)
            sage: L._check_coefficient(m[2], 1)
            Traceback (most recent call last):
            ...
            ValueError: coefficient m[2] should be an element of homogeneous degree 1 but has degree 2
            sage: L._check_coefficient(m[2] + m[1,1], 2)
            sage: L._check_coefficient(0, 1)
        """
        if not e:
            return
        if self._arity != 1:
            for m in e.monomials():
                try:
                    d1 = m.degree()
                except AttributeError:
                    # FIXME: Fallback for symmetric functions in multiple variables
                    for t in m.support():
                        d1 = sum(p.size() for p in t)
                        if d1 != i:
                            raise ValueError("coefficient %s should be an element of homogeneous degree %s but has degree %s" % (e, i, d1))
                except (TypeError, ValueError):
                    raise ValueError("coefficient %s should be an element of homogeneous degree %s but is not homogeneous" % (e, i))
                if d1 != i:
                    raise ValueError("coefficient %s should be an element of homogeneous degree %s but has degree %s" % (e, i, d1))
            return
        try:
            d1 = e.homogeneous_degree()
            if d1 == i:
                return
        except ValueError:
            raise ValueError("coefficient %s should be an element of homogeneous degree %s" % (e, i))
        raise ValueError("coefficient %s should be an element of homogeneous degree %s but has degree %s" % (e, i, d1))

    def _series_from_coefficient_function(self, f, valuation, degree,
                                          constant, check=True):
        r"""
        Return the series whose coefficients are given by the function
        ``f``, the list ``f``, or the iterator ``f``.

        EXAMPLES::

            sage: m = SymmetricFunctions(ZZ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L(lambda i: m[i], valuation=1)
            m[1] + m[2] + m[3] + m[4] + m[5] + m[6] + m[7] + O^8
            sage: L((m[i] for i in NN if i), valuation=1)
            m[1] + m[2] + m[3] + m[4] + m[5] + m[6] + m[7] + O^8
            sage: L((m[i] for i in NN if i), valuation=1, check=False)
            m[1] + m[2] + m[3] + m[4] + m[5] + m[6] + m[7] + O^8

        ``check`` (the default) validates lazily, on access, that each
        coefficient is homogeneous of the correct degree, for any arity
        (for arity one this is the ``homogeneous_degree`` of the
        coefficient in the basis).  With ``check=False``, the raw ``f``
        is used directly and its values are converted into the basis on
        access.

        ``constant`` is silently ignored in all forms (scalar and tuple):
        a graded completion has no constant tail.

        When ``degree`` is given, the coefficients form the finite
        initial segment of an exact stream; its representation requires
        each coefficient to be homogeneous of the correct degree,
        which is therefore validated irrespective of ``check``.
        """
        if valuation is None:
            valuation = 0
        CR = self._stream_coefficient_ring

        if isinstance(f, (tuple, list)):
            # ``constant`` is silently ignored (no constant tail)
            return self._series_from_coefficient_list(f, valuation, degree,
                                                      None)
        if degree is not None:
            # ``constant`` is silently ignored (no constant tail)
            if callable(f):
                p = [f(i) for i in range(valuation, degree)]
            else:
                p = [c for c, _ in zip(_skip_leading_zeros(f),
                                       range(valuation, degree))]
            return self._series_from_coefficient_list(p, valuation, degree,
                                                      None)
        if callable(f):
            if check:
                def y(n):
                    e = CR(f(n))
                    self._check_coefficient(e, n)
                    return e

                coeff_stream = Stream_function(y, self._sparse, valuation)
            else:
                coeff_stream = Stream_function(f, self._sparse, valuation)
            return self.element_class(self, coeff_stream)

        # an iterator of coefficients
        if check:
            def checked_iterator():
                for i, c in enumerate(_skip_leading_zeros(f), valuation):
                    e = CR(c)
                    self._check_coefficient(e, i)
                    yield e
            coeff_stream = Stream_iterator(checked_iterator(), valuation)
        else:
            coeff_stream = Stream_iterator(_skip_leading_zeros(f), valuation)
        return self.element_class(self, coeff_stream)

    _conversion_error_target = "a lazy completion element"

    def _an_element_(self):
        """
        Return a lazy symmetric function in ``self``.

        EXAMPLES::

            sage: m = SymmetricFunctions(ZZ).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L.an_element()
            2*m[] + 2*m[1] + 3*m[2]
        """
        return self(self._flat_data_ring.an_element())

    def some_elements(self):
        """
        Return a list of elements of ``self``.

        EXAMPLES::

            sage: m = SymmetricFunctions(GF(5)).m()
            sage: L = LazySymmetricFunctions(m)
            sage: L.some_elements()[:5]
            [0, m[], 2*m[] + 2*m[1] + 3*m[2], 2*m[1] + 3*m[2],
             3*m[] + 2*m[1] + (m[1,1]+m[2])
                   + (2*m[1,1,1]+m[3])
                   + (2*m[1,1,1,1]+4*m[2,1,1]+2*m[2,2])
                   + (3*m[2,1,1,1]+3*m[3,1,1]+4*m[3,2]+m[5])
                   + (2*m[2,2,1,1]+m[2,2,2]+2*m[3,2,1]+2*m[3,3]+m[4,1,1]+3*m[4,2]+4*m[5,1]+4*m[6])
                   + O^7]

            sage: NCSF = NonCommutativeSymmetricFunctions(QQ)
            sage: S = NCSF.Complete()
            sage: L = S.formal_series_ring()
            sage: L.some_elements()[:4]
            [0, S[], 2*S[] + 2*S[1] + (3*S[1,1]), 2*S[1] + (3*S[1,1])]
        """
        elt = self.an_element()
        elts = [self.zero(), self.one(), elt]
        # an element with no constant term
        elts.append(elt - elt[0])
        # the inverse of an element
        try:
            if elt.is_unit():
                elts.append(~elt)
            else:
                elts.append(~(1 - elt[0] + elt))
        except NotImplementedError:
            pass
        # an element with no constant term and an invertible
        # coefficient of the linear term
        it = iter(self._flat_data_ring.basis())
        temp = self.sum(b for _ in range(4) if (b := next(it)).degree())
        if temp:
            elts.append(temp)

        return elts

######################################################################


class LazySymmetricFunctions(LazyCompletionGradedAlgebra):
    """
    The ring of lazy symmetric functions.

    INPUT:

    - ``basis`` -- the ring of symmetric functions
    - ``names`` -- name(s) of the alphabets
    - ``sparse`` -- boolean (default: ``True``); whether we use a sparse or a
      dense representation

    EXAMPLES::

        sage: s = SymmetricFunctions(ZZ).s()
        sage: LazySymmetricFunctions(s)
        Lazy completion of Symmetric Functions over Integer Ring in the Schur basis

        sage: m = SymmetricFunctions(ZZ).m()
        sage: LazySymmetricFunctions(tensor([s, m]))
        Lazy completion of
         Symmetric Functions over Integer Ring in the Schur basis
          # Symmetric Functions over Integer Ring in the monomial basis
    """
    Element = LazySymmetricFunction

    @cached_method
    def combinatorial_logarithm(self):
        r"""
        Return the plethystic inverse of the complete homogeneous
        symmetric function series `h_1 + h_2 + \dots`.

        Let `H_+ = \sum_{n \ge 1} h_n`. This method computes the unique
        symmetric function `G` such that `H_+ \circ G = p_1`, where
        `\circ` denotes plethystic substitution.

        Because `H_+` is the symmetric function analogue of `\exp(x) - 1`,
        this series acts as the analogue of the logarithm `\ln(1 + x)`
        under plethysm.

        We use Equation (2.42) in [Labelle2013]_ for the
        implementation.

        EXAMPLES::

            sage: p = SymmetricFunctions(QQ).power()
            sage: L = LazySymmetricFunctions(p)
            sage: L.combinatorial_logarithm().truncate(5)
            p[1] + (-1/2*p[1,1]-1/2*p[2]) + (1/3*p[1,1,1]-1/3*p[3])
            + (-1/4*p[1,1,1,1]+1/4*p[2,2])

        We can verify its defining property `\Omega\circ H_+ = H_+
        \circ\Omega = p_1`::

            sage: h = SymmetricFunctions(QQ).h()
            sage: Lh = LazySymmetricFunctions(h)
            sage: H_plus = Lh(lambda n: h[n] if n > 0 else 0)
            sage: Lh.combinatorial_logarithm()(H_plus)
            h[1] + O^7

        We could also revert `H_+`, but this special case can be
        computed much faster::

            sage: pi = Partition([13, 3, 2, 1, 1, 1, 1, 1])
            sage: Lh.combinatorial_logarithm()[sum(pi)].coefficient(pi)
            42
        """
        from sage.combinat.sf.sf import SymmetricFunctions
        from sage.arith.all import divisors
        from sage.arith.misc import moebius

        p = SymmetricFunctions(self.base_ring()).power()

        def coefficient(n):
            if n == 0:
                return p.zero()
            return sum(moebius(d) * (-1)**(k - 1) * p([d] * k)
                       for d in divisors(n) if (k := n // d)) // n

        return self(coefficient)

######################################################################

class LazyDirichletSeriesRing(LazySeriesRing):
    r"""
    The ring of lazy Dirichlet series.

    INPUT:

    - ``base_ring`` -- base ring of this Dirichlet series ring
    - ``names`` -- name of the generator of this Dirichlet series ring
    - ``sparse`` -- boolean (default: ``True``); whether this series is sparse or not

    Unlike formal univariate Laurent/power series (over a field),
    the ring of formal Dirichlet series is not a
    :wikipedia:`discrete_valuation_ring`.  On the other hand, it
    is a :wikipedia:`local_ring`.  The unique maximal ideal
    consists of all non-invertible series, i.e., series with
    vanishing constant term.

    .. TODO::

        According to the answers in
        https://mathoverflow.net/questions/5522/dirichlet-series-with-integer-coefficients-as-a-ufd,
        (which, in particular, references :arxiv:`math/0105219`)
        the ring of formal Dirichlet series is actually a
        :wikipedia:`Unique_factorization_domain` over `\ZZ`.

    .. NOTE::

        An interesting valuation is described in Emil Daniel
        Schwab; Gheorghe Silberberg *A note on some discrete
        valuation rings of arithmetical functions*, Archivum
        Mathematicum, Vol. 36 (2000), No. 2, 103-109,
        http://dml.cz/dmlcz/107723.  Let `J_k` be the ideal of
        Dirichlet series whose coefficient `f[n]` of `n^s`
        vanishes if `n` has less than `k` prime factors, counting
        multiplicities.  For any Dirichlet series `f`, let `D(f)`
        be the largest integer `k` such that `f` is in `J_k`.
        Then `D` is surjective, `D(f g) = D(f) + D(g)` for
        nonzero `f` and `g`, and `D(f + g) \geq \min(D(f), D(g))`
        provided that `f + g` is nonzero.

        For example, `J_1` are series with no constant term, and
        `J_2` are series such that `f[1]` and `f[p]` for prime
        `p` vanish.

        Since this is a chain of increasing ideals, the ring of
        formal Dirichlet series is not a
        :wikipedia:`Noetherian_ring`.

        Evidently, this valuation cannot be computed for a given
        series.

    EXAMPLES::

        sage: LazyDirichletSeriesRing(ZZ, 't')
        Lazy Dirichlet Series Ring in t over Integer Ring

    The ideal generated by `2^-s` and `3^-s` is not principal::

        sage: L = LazyDirichletSeriesRing(QQ, 's')
        sage: L in PrincipalIdealDomains
        False

    A callable input, e.g. a polynomial or a rational function, is
    converted pointwise: it is evaluated at the positive integers, the
    value at `n` becoming the coefficient of `n^s`.  In particular,
    `1 + 2 n` is not the truncation `[1, 2]`::

        sage: n = polygen(QQ, 'n')
        sage: D = LazyDirichletSeriesRing(QQ, 'z')
        sage: D(1 + 2*n)
        3 + 5/2^z + 7/3^z + 9/4^z + 11/5^z + 13/6^z + 15/7^z + O(1/(8^z))
        sage: D([1, 2])
        1 + 2/2^z
    """
    Element = LazyDirichletSeries

    # Follow the "generic" normalization
    __classcall_private__ = LazySeriesRing.__classcall_private__

    def __init__(self, base_ring, names, sparse=True, category=None):
        r"""
        Initialize the ring.

        TESTS::

            sage: LazyDirichletSeriesRing.options.halting_precision(12)

            sage: L = LazyDirichletSeriesRing(ZZ, 't')
            sage: TestSuite(L).run()

            sage: L = LazyDirichletSeriesRing(QQ, 't')
            sage: TestSuite(L).run()

            sage: LazyDirichletSeriesRing.options._reset()  # reset the options
        """
        if base_ring.characteristic() > 0:
            raise ValueError("positive characteristic not allowed for Dirichlet series")

        self._sparse = sparse
        self._arity = 1
        self._flat_data_ring = PolynomialRing(base_ring, names, sparse=sparse)
        self._stream_coefficient_ring = base_ring

        category = Algebras(base_ring.category())
        if base_ring in IntegralDomains():
            category &= IntegralDomains()
        elif base_ring in Rings().Commutative():
            category = category.Commutative()
        category = category.Infinite()
        Parent.__init__(self, base=base_ring, names=names, normalize=False,
                        category=category)

    def _repr_(self):
        """
        String representation of this Dirichlet series ring.

        EXAMPLES::

            sage: LazyDirichletSeriesRing(QQbar, 'z')                                   # needs sage.rings.number_field
            Lazy Dirichlet Series Ring in z over Algebraic Field
        """
        return "Lazy Dirichlet Series Ring in {} over {}".format(self.variable_name(), self.base_ring())

    @cached_method
    def one(self):
        r"""
        Return the constant series `1`.

        EXAMPLES::

            sage: L = LazyDirichletSeriesRing(ZZ, 'z')
            sage: L.one()
            1
            sage: ~L.one()
            1 + O(1/(8^z))
        """
        BR = self.base_ring()
        coeff_stream = Stream_exact([BR.one()], constant=BR.zero(), order=1)
        return self.element_class(self, coeff_stream)

    def _coerce_map_from_(self, S):
        """
        Return ``True`` if a coercion from ``S`` exists.

        EXAMPLES::

            sage: L = LazyDirichletSeriesRing(ZZ, 'z')
            sage: L.has_coerce_map_from(ZZ)
            True
            sage: L.has_coerce_map_from(QQ)
            False
        """
        return self.base_ring().has_coerce_map_from(S)

    def _element_constructor_(self, x=None, valuation=None, degree=None, constant=None, coefficients=None, check=None):
        r"""
        Construct a Dirichlet series from ``x``.

        INPUT:

        - ``x`` -- data used to the define a Dirichlet series
        - ``valuation`` -- integer (optional); a lower bound for the exp of the
          valuation of the series
        - ``degree`` -- (optional) the degree when the series is ``constant``
        - ``constant`` -- (optional) the eventual constant of the series
        - ``coefficients`` -- (optional) a function or a list of
          coefficients defining the series
        - ``check`` -- (optional) ignored; accepted for signature
          uniformity with the rings that validate homogeneity (there is
          no homogeneity notion for Dirichlet series)

        EXAMPLES::

            sage: L = LazyDirichletSeriesRing(ZZ, 'z')
            sage: R = L(3)
            sage: R
            3
            sage: S = L(lambda i: i, constant=1, degree=6)
            sage: S
            1 + 2/2^z + 3/3^z + 4/4^z + 5/5^z + 1/(6^z) + 1/(7^z) + 1/(8^z) + O(1/(9^z))

            sage: X = L(constant=5, degree=3)
            sage: X
            5/3^z + 5/4^z + 5/5^z + O(1/(6^z))
            sage: X.valuation()
            log(3)
            sage: e = L(moebius)
            sage: e
            1 - 1/(2^z) - 1/(3^z) - 1/(5^z) + 1/(6^z) - 1/(7^z) + O(1/(8^z))

            sage: T = L([0], constant=1)
            sage: T
            1/(2^z) + 1/(3^z) + 1/(4^z) + O(1/(5^z))

            sage: U = L(constant=1)
            sage: U
            1 + 1/(2^z) + 1/(3^z) + O(1/(4^z))

            sage: V = L(lambda i: i, valuation=3)
            sage: V
            3/3^z + 4/4^z + 5/5^z + 6/6^z + 7/7^z + 8/8^z + 9/9^z + O(1/(10^z))

        Alternatively, ``x`` can be a list of elements of the base ring.
        Then these elements are read as coefficients of the terms of
        degrees starting from the ``valuation``. In this case, ``constant``
        may be just an element of the base ring instead of a tuple or can be
        simply omitted if it is zero::

            sage: f = L([1,2,3,4], 4)
            sage: f
            1/(4^z) + 2/5^z + 3/6^z + 4/7^z
            sage: g = L([1,3,5,7,9], 6, constant=-1)
            sage: g
            1/(6^z) + 3/7^z + 5/8^z + 7/9^z + 9/10^z - 1/(11^z) - 1/(12^z)
             - 1/(13^z) + O(1/(14^z))

        TESTS::

            sage: L = LazyDirichletSeriesRing(GF(2), 'z')
            Traceback (most recent call last):
            ...
            ValueError: positive characteristic not allowed for Dirichlet series

            sage: L.<z> = LazyLaurentSeriesRing(QQ)
            sage: D = LazyDirichletSeriesRing(QQ, 't')
            sage: d = D(L.one())
            sage: d
            1 + 1/(2^t) + 1/(3^t) + 1/(4^t) + 1/(5^t) + 1/(6^t) + 1/(7^t) + O(1/(8^t))

            sage: R.<z> = LaurentPolynomialRing(QQ)
            sage: D = LazyDirichletSeriesRing(QQ, 't')
            sage: dd = D(coefficients=z + z^2)
            sage: dd
            2 + 6/2^t + 12/3^t + 20/4^t + 30/5^t + 42/6^t + 56/7^t + O(1/(8^t))

            sage: s = D(lambda n: n)
            sage: d2 = D(s, valuation=2)
            sage: d2
            1/(2^t) + 2/3^t + 3/4^t + 4/5^t + 5/6^t + 6/7^t + 7/8^t + O(1/(9^t))

            sage: Ds = LazyDirichletSeriesRing(ZZ, 's')
            sage: m = Ds(moebius, valuation=2)
            sage: m
            -1/(2^s) - 1/(3^s) - 1/(5^s) + 1/(6^s) - 1/(7^s) + O(1/(9^s))
            sage: D = LazyDirichletSeriesRing(QQ, 't')
            sage: dm = D(m)                                                             # needs sage.libs.pari
            sage: dm                                                                    # needs sage.libs.pari
            -1/(2^t) - 1/(3^t) - 1/(5^t) + 1/(6^t) - 1/(7^t) + O(1/(9^t))
        """
        if isinstance(x, (list, tuple)):
            p = self._flat_data_ring(x)
            if valuation is None:
                if not p:
                    valuation = 1 + len(x)
                    x = p
                else:
                    x = p.shift(1)
        elif coefficients is None:
            BR = self.base_ring()
            if x in BR:
                if valuation is None:
                    valuation = 1
                x = BR(x)
            elif not isinstance(x, LazyDirichletSeries):
                if valuation is None:
                    valuation = 1
                if isinstance(x, LazyModuleElement) or callable(x):
                    coefficients = x
                    # x is now "omitted" (0 is the sentinel that
                    # ``Parent.__call__`` substitutes for an omitted first
                    # argument); passing ``None`` would trigger the
                    # undefined-series route of the constructor
                    x = 0
        elif valuation is None:
            # ``coefficients`` is given: only the default valuation remains
            valuation = 1

        return super()._element_constructor_(x, valuation,
                                             degree=degree,
                                             constant=constant,
                                             coefficients=coefficients)

    # The valuation of a Dirichlet series is positive.
    _minimal_valuation = 1
    _valuation_error_message = "the valuation must be a positive integer"

    # Rational functions are callable and therefore converted pointwise,
    # evaluated at the positive integers; the rational-function route
    # of ``_element_constructor_`` is never taken.
    _accepts_fraction_field = False

    # A Dirichlet series has no exact-stream polynomial ring: its
    # product is the Dirichlet convolution, not the Cauchy product.
    _stream_exact_ring = None

    def _an_element_(self):
        """
        Return a Dirichlet series in this ring.

        EXAMPLES::

            sage: L = LazyDirichletSeriesRing(ZZ, 'z')
            sage: m = L.an_element()
            sage: m
            1/(4^z) + 1/(5^z) + 1/(6^z) + O(1/(7^z))
        """
        c = self.base_ring().an_element()
        return self.element_class(self, Stream_exact([], constant=c, order=4))

    def some_elements(self):
        """
        Return a list of elements of ``self``.

        EXAMPLES::

            sage: L = LazyDirichletSeriesRing(ZZ, 'z')
            sage: l = L.some_elements()
            sage: l
            [0, 1,
             1/(4^z) + 1/(5^z) + 1/(6^z) + O(1/(7^z)),
             1/(2^z) - 1/(3^z) + 2/4^z - 2/5^z + 3/6^z - 3/7^z + 4/8^z - 4/9^z,
             1/(2^z) - 1/(3^z) + 2/4^z - 2/5^z + 3/6^z - 3/7^z + 4/8^z - 4/9^z + 1/(10^z) + 1/(11^z) + 1/(12^z) + O(1/(13^z)),
             1 + 4/2^z + 9/3^z + 16/4^z + 25/5^z + 36/6^z + 49/7^z + O(1/(8^z))]

            sage: L = LazyDirichletSeriesRing(QQ, 'z')
            sage: l = L.some_elements()
            sage: l
            [0, 1,
             1/2/4^z + 1/2/5^z + 1/2/6^z + O(1/(7^z)),
             1/2 - 1/2/2^z + 2/3^z - 2/4^z + 1/(6^z) - 1/(7^z) + 42/8^z + 2/3/9^z,
             1/2 - 1/2/2^z + 2/3^z - 2/4^z + 1/(6^z) - 1/(7^z) + 42/8^z + 2/3/9^z + 1/2/10^z + 1/2/11^z + 1/2/12^z + O(1/(13^z)),
             1 + 4/2^z + 9/3^z + 16/4^z + 25/5^z + 36/6^z + 49/7^z + O(1/(8^z))]
        """
        BR = self.base_ring()
        some_numbers = [c for c, _ in zip(BR.some_elements(), range(9))]
        elts = [self.zero(), self.one(), self.an_element(),
                self(some_numbers),
                self(some_numbers, constant=BR.an_element()),
                self(lambda n: n**2)]
        return elts

    def _monomial(self, c, n):
        r"""
        Return the interpretation of the coefficient ``c`` at index ``n``.

        EXAMPLES::

            sage: L = LazyDirichletSeriesRing(ZZ, 'z')
            sage: m = L._monomial(5, 3); m
            5/3^z
        """
        try:
            from sage.symbolic.ring import SR
            return SR(c) * SR(n) ** -SR(self.variable_name())
        except (ValueError, TypeError):
            return '({})/{}^{}'.format(self.base_ring()(c), n, self.variable_name())

    def _terms_of_degree(self, n, R):
        r"""
        Return the list consisting of a single element 1 in the base ring.

        EXAMPLES::

            sage: L = LazyDirichletSeriesRing(ZZ, 'z')
            sage: t = L._terms_of_degree(3, ZZ['x']); t
            [1]
            sage: t[0].parent()
            Univariate Polynomial Ring in x over Integer Ring
        """
        return [R.one()]

    def polylogarithm(self, z):
        r"""
        Return the polylogarithm at `z` considered as a Dirichlet series
        in ``self``.

        The *polylogarithm* at `z` is the Dirichlet series

        .. MATH::

            \mathrm{Li}_s(z) = \sum_{k=1}^{\infty} \frac{z^k}{k^s}.

        EXAMPLES::

            sage: R.<z> = ZZ[]
            sage: L = LazyDirichletSeriesRing(R, 's')
            sage: L.polylogarithm(z)
            z + z^2/2^s + z^3/3^s + z^4/4^s + z^5/5^s + z^6/6^s + z^7/7^s + O(1/(8^s))

        At `z = 1`, this is the Riemann zeta function::

            sage: L.polylogarithm(1)
            1 + 1/(2^s) + 1/(3^s) + 1/(4^s) + 1/(5^s) + 1/(6^s) + 1/(7^s) + O(1/(8^s))

        At `z = -1`, this is the negative of the Dirichlet eta function::

            sage: -L.polylogarithm(-1)
            1 - 1/(2^s) + 1/(3^s) - 1/(4^s) + 1/(5^s) - 1/(6^s) + 1/(7^s) + O(1/(8^s))

        REFERENCES:

        - :wikipedia:`Polylogarithm`
        """
        if self._arity != 1:
            raise ValueError("must has arity 1")
        return self(coefficients=lambda n: z ** n)

    polylog = polylogarithm


######################################################################


class LazyPseudoDifferentialOperatorRing(LazySeriesRing):
    r"""
    Ring of lazy (formal) pseudo-differential operators.

    INPUT:

    - ``variable`` -- the variable the differential operators act on
    - ``sparse`` -- boolean (default: ``True``); whether the implementation
      of the series is sparse or not
    - ``base_ring`` -- (default: parent of ``variable``) the base ring

    .. WARNING::

        For technical reasons, we implement the ring of pseudo-differential
        operators as a Laurent polynomial ring in `\partial^{-1}`. So for
        an element ``P``, the coefficient ``P[k]`` is the coefficient of
        `\partial^{-k}`.

    Multiplication is given by the (noncommutative) product

    .. MATH::

        (a \partial^i) (b \partial^j) = \sum_{k=0}^{\infty} \binom{i}{k}
        D^k(b) \partial^{i+j-k},

    where `D` is any derivation of the coefficient ring.
    The binomial coefficient is defined by

    .. MATH::

        \binom{i}{k} = \frac{i (i-1) \cdots (i-k+1)}{k!},

    which is (generically) nonzero for all values `i` and all `k \geq 0`.
    This is also a division ring (i.e., skew field).

    .. TODO::

        Extend this implementation to allow for derivations that are not
        the usual derivative with respect to a fixed variable.

    EXAMPLES::

        sage: a, b = PolynomialRing(QQ, 'a,b').gens()
        sage: P = PseudoDifferentialOperatorRing(a)
        sage: D = P.gen()
        sage: D * a^5
        a^5*Da + 5*a^4
        sage: D * b
        b*Da
        sage: phi = P(lambda n: (n-2) * a^(n+2) * b^(n+2), valuation=-2); phi
        -4*Da^2 - 3*a*b*Da - 2*a^2*b^2 - a^3*b^3*Da^-1 + a^5*b^5*Da^-3
         + 2*a^6*b^6*Da^-4 + O(Da^-5)
        sage: psi = ~phi; psi
        -1/4*Da^-2 + 3/16*a*b*Da^-3 + (-1/64*a^2*b^2 - 3/8*b)*Da^-4
         + (-5/256*a^3*b^3 + 13/64*a*b^2)*Da^-5
         + (-25/1024*a^4*b^4 + 45/256*a^2*b^3 - 3/8*b^2)*Da^-6
         + (-125/4096*a^5*b^5 + 75/512*a^3*b^4 - 117/256*a*b^3)*Da^-7
         + (-625/16384*a^6*b^6 + 125/1024*a^4*b^5 - 327/1024*a^2*b^4 + 9/16*b^3)*Da^-8
         + O(Da^-9)
        sage: phi * psi
        1 + O(Da^-7)
        sage: psi * phi
        1 + O(Da^-7)

    Next, we compute the Lax formulation of the KdV hierarchy. First, we
    construct the operator `L`::

        sage: x = SR.var('x')
        sage: P = PseudoDifferentialOperatorRing(x)
        sage: D = P.gen()
        sage: u = function('u', nargs=1)(x)
        sage: L = D^2 + u

    Now we compute the operator `P_m` using the general formalism of
    `P_m = (L^{m/n})_+`, where `L` is a differential operator of order `n`
    and `D_+` denotes the nonnegative part (i.e., taking the coefficients of
    `\partial^j` for `j \geq 0`). Here, we specifically take `P_3` and
    recover the KdV equation (after setting the final result to `u_t`)::

        sage: P3 = (L^(3/2)).truncate(1)
        sage: P3
        Dx^3 + 3/2*u(x)*Dx + 3/4*diff(u(x), x)
        sage: 4 * (P3 * L - L * P3)  # long time
        (6*u(x)*diff(u(x), x) + diff(u(x), x, x, x))

    We perform the same computation for the Boussinesq equation::

        sage: v = function('v', nargs=1)(x)
        sage: L = D^3 + u*D + v
        sage: P2 = (L^(2/3)).truncate(1)
        sage: P2
        Dx^2 + 2/3*u(x)
        sage: P2 * L - L * P2  # long time
        (-diff(u(x), x, x) + 2*diff(v(x), x))*Dx
         + (-2/3*u(x)*diff(u(x), x) - 2/3*diff(u(x), x, x, x) + diff(v(x), x, x))
    """
    _twisted_base_ring_multiplication = True
    Element = LazyPseudoDifferentialOperator

    @staticmethod
    def __classcall_private__(cls, variable, sparse=True, base_ring=None):
        """
        Normalize input to ensure a unique representation.

        EXAMPLES::

            sage: t = QQ['t'].gen()
            sage: L1 = PseudoDifferentialOperatorRing(t)
            sage: L2 = PseudoDifferentialOperatorRing(t, True, t.parent())
            sage: L1 is L2
            True

            sage: R = PolynomialRing(QQ, 'x,t')
            sage: L3 = PseudoDifferentialOperatorRing(t, base_ring=R)
            sage: L1 is L3
            False
            sage: L3.base_ring() is R
            True
        """
        if base_ring is None:
            base_ring = variable.parent()
        else:
            variable = base_ring(variable)
        return cls.__classcall__(cls, variable, sparse, base_ring)

    def __init__(self, variable, sparse, base_ring):
        """
        Initialize ``self``.

        EXAMPLES::

            sage: t = SR.var('t')
            sage: P = PseudoDifferentialOperatorRing(t)
            sage: TestSuite(P).run()

            sage: a = QQ['a'].gen()
            sage: R = PseudoDifferentialOperatorRing(a)
            sage: TestSuite(R).run()

            sage: x = QQ['x'].fraction_field().gen()
            sage: S = PseudoDifferentialOperatorRing(x)
            sage: TestSuite(S).run()
        """
        self._sparse = sparse
        self._arity = 1

        self._stream_coefficient_ring = base_ring
        self._flat_data_ring = LaurentPolynomialRing(base_ring, "PARTIAL", sparse=sparse)
        self._variable = variable

        category = Algebras(base_ring.category())

        if base_ring in Fields():
            category = category.Division()

        if base_ring.is_zero():
            category = category.Finite()
        else:
            category = category.Infinite()

        from sage.structure.category_object import normalize_names
        try:
            names = normalize_names(1, (str(variable),))
            names += ("d" + names[0],)
        except ValueError:
            names = None

        Parent.__init__(self, base=base_ring, category=category, names=names)

    def _repr_(self):
        r"""
        String representation of ``self``.

        EXAMPLES::

            sage: t = ZZ['t'].gen()
            sage: PseudoDifferentialOperatorRing(t)
            Pseudo-Differential Operator Ring in t over
             Univariate Polynomial Ring in t over Integer Ring
        """
        v = self._variable
        BR = self.base_ring()
        return "Pseudo-Differential Operator Ring in {} over {}".format(v, BR)

    def _latex_(self):
        r"""
        Return a LaTeX representation of ``self``.

        EXAMPLES::

            sage: t = QQ['t'].gen()
            sage: L = PseudoDifferentialOperatorRing(t)
            sage: latex(L)
            \Bold{Q}[t] (\!(\partial_{t}^{-1})\!)
        """
        from sage.misc.latex import latex
        v = latex(self._variable)
        BR = latex(self.base_ring())
        return BR + r"(\!(\partial_{{{}}}^{{-1}})\!)".format(v)

    def variable(self):
        r"""
        Return the variable that ``self`` is taking differential operators
        with respect to.

        EXAMPLES::

            sage: R = PolynomialRing(QQ, 'a,x,t')
            sage: L = PseudoDifferentialOperatorRing(R.gen(0))
            sage: L.variable()
            a
            sage: L.variable().parent() is R
            True
        """
        return self._variable

    def _monomial(self, c, n):
        r"""
        Return the interpretation of the coefficient ``c`` at index ``n``.

        EXAMPLES::

            sage: t = LaurentPolynomialRing(QQ, 't').gen()
            sage: L = PseudoDifferentialOperatorRing(t)
            sage: L._monomial(2*(t + t^2)/(t^2 + t^3), 3)
            2*t^-1
        """
        return self._stream_coefficient_ring(c)

    @cached_method
    def _terms_of_degree(self, n, R):
        r"""
        Return the list of monomials of degree ``n`` in the polynomial
        ring with base ring ``R``.

        EXAMPLES::

            sage: L.<x, y> = PolynomialRing(QQ)
            sage: P = PseudoDifferentialOperatorRing(x)
            sage: m = P._terms_of_degree(3, L); m
            [1]
            sage: m[0].parent()
            Multivariate Polynomial Ring in x, y over Rational Field
        """
        return [R.one()]

    @cached_method
    def gen(self, n=0):
        """
        Return the ``n``-th generator of ``self``.

        EXAMPLES::

            sage: t = ZZ['t'].gen()
            sage: L = PseudoDifferentialOperatorRing(t)
            sage: L.gen(0)
            Dt
            sage: L.gen(3)
            Traceback (most recent call last):
            ...
            IndexError: there is only one generator
        """
        if n != 0:
            raise IndexError("there is only one generator")
        BR = self.base_ring()
        coeff_stream = Stream_exact([BR.one()], constant=BR.zero(), order=-1)
        return self.element_class(self, coeff_stream)

    def ngens(self):
        r"""
        Return the number of generators of ``self``.

        EXAMPLES::

            sage: t = QQ['t'].gen()
            sage: L = PseudoDifferentialOperatorRing(t)
            sage: L.ngens()
            1
        """
        return ZZ.one()

    def gens(self) -> tuple:
        """
        Return the generators of ``self``.

        EXAMPLES::

            sage: t = QQ['t'].gen()
            sage: L = PseudoDifferentialOperatorRing(t)
            sage: L.gens()
            (Dt,)
        """
        return (self.gen(),)


######################################################################


def _unpack_degree_constant(degree, constant,
                            unpacks_constant_tuple, unpacks_degree_tuple):
    r"""
    Normalize the ``degree`` and ``constant`` constructor arguments.

    Syntactic normalization only: unpack the (transitional) tuple
    forms ``constant = (c, d)`` and ``degree = (c, d)``, as declared by
    the capability flags ``_unpacks_constant_tuple`` and
    ``_unpacks_degree_tuple``, rejecting malformed and overlapping uses
    with clear errors.

    EXAMPLES::

        sage: from sage.rings.lazy_series_ring import _unpack_degree_constant
        sage: _unpack_degree_constant(None, (-1, 3), True, True)
        (3, -1)

    The tuple forms must not be used to specify ``constant`` and
    ``degree`` at once, must be pairs, and the degree in them must be
    an integer::

        sage: _unpack_degree_constant((1, 4), (-1, 3), True, True)
        Traceback (most recent call last):
        ...
        ValueError: constant and degree must not both be given in tuple form
        sage: _unpack_degree_constant(None, (-1, 3, 0), True, True)
        Traceback (most recent call last):
        ...
        ValueError: the tuple form of constant must be a pair (c, d)
        sage: _unpack_degree_constant(None, (-1, 'x'), True, True)
        Traceback (most recent call last):
        ...
        ValueError: the degree must be an integer
        sage: _unpack_degree_constant((-1, 'x'), None, True, True)
        Traceback (most recent call last):
        ...
        ValueError: the degree must be an integer

    A direct (non-tuple) ``degree`` must be an integer as well, and a
    scalar ``degree`` or ``constant`` must not be given separately when
    the other argument is given in tuple form::

        sage: _unpack_degree_constant(3/2, None, True, True)
        Traceback (most recent call last):
        ...
        ValueError: the degree must be an integer
        sage: _unpack_degree_constant(4, (-1, 3), True, True)
        Traceback (most recent call last):
        ...
        ValueError: the degree must not be given separately from the tuple form of constant
        sage: _unpack_degree_constant((-1, 3), 5, True, True)
        Traceback (most recent call last):
        ...
        ValueError: the constant must not be given separately from the tuple form of degree
    """
    if unpacks_constant_tuple:
        if isinstance(constant, (tuple, list)):
            if isinstance(degree, (tuple, list)):
                raise ValueError("constant and degree must not both be given in tuple form")
            if degree is not None:
                raise ValueError("the degree must not be given separately from the tuple form of constant")
            if len(constant) != 2:
                raise ValueError("the tuple form of constant must be a pair (c, d)")
            c, d = constant
            if d is not None and d not in ZZ:
                raise ValueError("the degree must be an integer")
            constant, degree = c, d
    if unpacks_degree_tuple and isinstance(degree, (tuple, list)):
        if constant is not None:
            raise ValueError("the constant must not be given separately from the tuple form of degree")
        if len(degree) != 2:
            raise ValueError("the tuple form of degree must be a pair (c, d)")
        c, d = degree
        if d is not None and d not in ZZ:
            raise ValueError("the degree must be an integer")
        constant, degree = c, d
    if degree is not None and degree not in ZZ:
        raise ValueError("the degree must be an integer")
    return degree, constant


def _is_coefficient_data(x):
    r"""
    Return whether ``x`` may be interpreted as coefficient data of a
    lazy series: a coefficient function, a list of coefficients, or an
    iterator of coefficients.

    A list or tuple gives the coefficients of the terms starting from
    the ``valuation``.

    EXAMPLES::

        sage: from sage.rings.lazy_series_ring import _is_coefficient_data
        sage: _is_coefficient_data(lambda i: i)
        True
        sage: _is_coefficient_data([1, 2])
        True
        sage: _is_coefficient_data(filter(None, [0, 0, 1]))
        True
        sage: _is_coefficient_data('q')
        False
    """
    return (callable(x)
            or isinstance(x, (GeneratorType, map, filter, tuple, list)))


def _skip_leading_zeros(iterable):
    """
    Return an iterator which discards all leading zeros.

    A finite iterator is exhausted cleanly (an all-zero iterable yields
    nothing).

    EXAMPLES::

        sage: from sage.rings.lazy_series_ring import _skip_leading_zeros
        sage: it = map(lambda x: 0 if x < 10 else x, NN)
        sage: [x for x, _ in zip(_skip_leading_zeros(it), range(10))]
        [10, 11, 12, 13, 14, 15, 16, 17, 18, 19]

        sage: list(_skip_leading_zeros([0, 0, 1, 2]))
        [1, 2]

        sage: L = LazyLaurentSeriesRing(QQ, 'z')
        sage: L(coefficients=filter(None, [0, 0]), valuation=0, degree=3)
        0

        sage: it = map(GF(3), NN)
        sage: [x for x, _ in zip(it, range(10))]
        [0, 1, 2, 0, 1, 2, 0, 1, 2, 0]
        sage: it = map(GF(3), NN)
        sage: [x for x, _ in zip(_skip_leading_zeros(it), range(10))]
        [1, 2, 0, 1, 2, 0, 1, 2, 0, 1]
    """
    iterator = iter(iterable)
    for c in iterator:
        if c:
            yield c
            break
    else:
        return
    yield from iterator
