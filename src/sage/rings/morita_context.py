r"""
Morita context rings

Given two associative unital rings `R` and `S`, an `(R, S)`-bimodule `M`,
an `(S, R)`-bimodule `N`, and two balanced bilinear maps
`\phi : M \times N \to R` and `\psi : N \times M \to S` satisfying the mixed
associativity conditions

.. MATH::

    \phi(m, n) m' = m \psi(n, m') \quad \text{and} \quad
    \psi(n, m) n' = n \phi(m, n'),

the associated *Morita context ring* is the ring of formal `2 \times 2`
matrices

.. MATH::

    T = \begin{pmatrix} R & M \\ N & S \end{pmatrix}

with componentwise addition and multiplication

.. MATH::

    \begin{pmatrix} r_1 & m_1 \\ n_1 & s_1 \end{pmatrix}
    \begin{pmatrix} r_2 & m_2 \\ n_2 & s_2 \end{pmatrix}
    =
    \begin{pmatrix}
        r_1 r_2 + \phi(m_1, n_2) & r_1 m_2 + m_1 s_2 \\
        n_1 r_2 + s_1 n_2 & \psi(n_1, m_2) + s_1 s_2
    \end{pmatrix}.

EXAMPLES:

Constructing `M_2(\ZZ)` as a Morita context ring::

    sage: from sage.rings.morita_context import MoritaContextRing
    sage: mul = lambda a, b: a * b
    sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, mul, mul)
    sage: a = T(1, 2, 3, 4)
    sage: b = T(5, 6, 7, 8)
    sage: a * b
    [19 22]
    [43 50]
    sage: a[0, 1]
    2

Constructing an upper triangular matrix ring with trivial pairings::

    sage: zero_map = lambda x, y: ZZ.zero()
    sage: U = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, zero_map, zero_map)
    sage: U(1, 2, 0, 3) * U(4, 5, 0, 6)
    [4 17]
    [0 18]

Or using the :class:`TriangularRing` convenience subclass::

    sage: T = TriangularRing(ZZ, ZZ, ZZ)
    sage: T(1, 2, 0, 3) * T(4, 5, 0, 6)
    [4 17]
    [0 18]

REFERENCES:

- [Jac1989]_, §3.11, pp. 166–168
- [MIT18706Lec08]_

AUTHORS:

- Ryan Schwiebert (2026-12-31): initial version
"""
# ****************************************************************************
#       Copyright (C) 2026 Ryan Schwiebert
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#                  https://www.gnu.org/licenses/
# ****************************************************************************

from sage.categories.rings import Rings
from sage.modules.module import Module
from sage.structure.element import RingElement
from sage.structure.parent import Parent
from sage.structure.richcmp import richcmp, op_EQ, op_NE


class _ZeroMap:
    """
    Picklable callable that always returns the zero element of a ring.
    """

    def __init__(self, ring):
        """
        Initialize ``self``.
        """
        self._ring = ring

    def __call__(self, x, y):
        """
        Return ``self._ring.zero()``.
        """
        return self._ring.zero()

    def __eq__(self, other):
        """
        Return ``True`` if ``self`` and ``other`` wrap equal rings.
        """
        return isinstance(other, _ZeroMap) and self._ring == other._ring

    def __ne__(self, other):
        """
        Return ``True`` if ``self`` and ``other`` are not equal.
        """
        return not (self == other)

    def __hash__(self):
        """
        Return a hash value for ``self``.
        """
        return hash(("_ZeroMap", self._ring))


class _ZeroBimoduleElement:
    """
    The unique element ``0`` of :class:`_ZeroBimodule`.
    """

    def __init__(self, parent):
        """
        Initialize ``self``.
        """
        self._parent = parent

    def parent(self):
        """
        Return the parent of ``self``.
        """
        return self._parent

    def __repr__(self):
        """
        Return ``'0'``.
        """
        return "0"

    def __bool__(self):
        """
        Return ``False``.
        """
        return False

    def __add__(self, other):
        """
        Return ``self``.
        """
        return self

    def __radd__(self, other):
        """
        Return ``self``.
        """
        return self

    def __sub__(self, other):
        """
        Return ``self``.
        """
        return self

    def __neg__(self):
        """
        Return ``self``.
        """
        return self

    def __mul__(self, other):
        """
        Return ``self``.
        """
        return self

    def __rmul__(self, other):
        """
        Return ``self``.
        """
        return self

    def __eq__(self, other):
        """
        Return ``True`` if ``other`` is also a zero bimodule element.
        """
        return isinstance(other, _ZeroBimoduleElement)

    def __ne__(self, other):
        """
        Return ``True`` if ``other`` is not a zero bimodule element.
        """
        return not (self == other)

    def __hash__(self):
        """
        Return a hash value for ``self``.
        """
        return 0


class _ZeroBimodule:
    """
    Minimal picklable zero bimodule used by :meth:`MoritaContextRing.triangular`.
    """

    def __init__(self):
        """
        Initialize ``self``.
        """
        self._zero = _ZeroBimoduleElement(self)

    def __call__(self, x):
        """
        Convert ``x`` to the unique element ``0``.
        """
        if x == 0 or isinstance(x, _ZeroBimoduleElement):
            return self._zero
        raise ValueError(f"cannot convert {x!r} to the zero bimodule")

    def zero(self):
        """
        Return the zero element.
        """
        return self._zero

    def an_element(self):
        """
        Return the zero element.
        """
        return self._zero

    def __repr__(self):
        """
        Return ``'0'``.
        """
        return "0"

    def __eq__(self, other):
        """
        Return ``True`` if ``other`` is also a :class:`_ZeroBimodule`.
        """
        return isinstance(other, _ZeroBimodule)

    def __ne__(self, other):
        """
        Return ``True`` if ``other`` is not a :class:`_ZeroBimodule`.
        """
        return not (self == other)

    def __hash__(self):
        """
        Return a hash value for ``self``.
        """
        return hash("_ZeroBimodule")


class MoritaContextRingElement(RingElement):
    r"""
    An element of a :class:`MoritaContextRing`, represented as a formal
    `2 \times 2` matrix

    .. MATH::

        \begin{pmatrix} r & m \\ n & s \end{pmatrix}.

    EXAMPLES::

        sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
        sage: x = T(1, 2, 3, 4)
        sage: x[0, 0], x[0, 1], x[1, 0], x[1, 1]
        (1, 2, 3, 4)
    """

    def __init__(self, parent, r, m, n, s):
        """
        Initialize ``self``.

        TESTS::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: x = T(1, 2, 3, 4)
            sage: x.parent() is T
            True
        """
        RingElement.__init__(self, parent)
        self._r = parent._R(r)
        self._m = parent._M(m)
        self._n = parent._N(n)
        self._s = parent._S(s)

    def __getitem__(self, key):
        """
        Return the matrix entry at position ``(i, j)``.

        EXAMPLES::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: x = T(1, 2, 3, 4)
            sage: x[0, 0]
            1
            sage: x[1, 0]
            3
            sage: x[1, 1]
            4
            sage: x[2, 0]
            Traceback (most recent call last):
            ...
            IndexError: index out of range for 2x2 Morita context matrix
        """
        if not isinstance(key, tuple) or len(key) != 2:
            raise IndexError("index must be a pair (i, j) with i, j in {0, 1}")
        i, j = key
        if i == 0 and j == 0:
            return self._r
        if i == 0 and j == 1:
            return self._m
        if i == 1 and j == 0:
            return self._n
        if i == 1 and j == 1:
            return self._s
        raise IndexError("index out of range for 2x2 Morita context matrix")

    def _repr_(self):
        """
        Return a string representation of ``self``.

        EXAMPLES::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T(1, 20, 3, 4)
            [1 20]
            [3  4]
        """
        s00, s01 = repr(self._r), repr(self._m)
        s10, s11 = repr(self._n), repr(self._s)
        w0 = max(len(s00), len(s10))
        w1 = max(len(s01), len(s11))
        return f"[{s00:>{w0}} {s01:>{w1}}]\n[{s10:>{w0}} {s11:>{w1}}]"

    def _add_(self, other):
        """
        Return the sum ``self + other``.

        TESTS::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T(1, 2, 3, 4) + T(5, 6, 7, 8)
            [ 6  8]
            [10 12]
        """
        return self.__class__(
            self.parent(),
            self._r + other._r,
            self._m + other._m,
            self._n + other._n,
            self._s + other._s,
        )

    def _sub_(self, other):
        """
        Return the difference ``self - other``.

        TESTS::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T(5, 6, 7, 8) - T(1, 2, 3, 4)
            [4 4]
            [4 4]
        """
        return self.__class__(
            self.parent(),
            self._r - other._r,
            self._m - other._m,
            self._n - other._n,
            self._s - other._s,
        )

    def _neg_(self):
        """
        Return the additive inverse ``-self``.

        TESTS::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: -T(1, -2, 3, -4)
            [-1  2]
            [-3  4]
        """
        return self.__class__(
            self.parent(),
            -self._r,
            -self._m,
            -self._n,
            -self._s,
        )

    def _mul_(self, other):
        """
        Return the Morita context product ``self * other``.

        TESTS::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T(1, 2, 3, 4) * T(5, 6, 7, 8)
            [19 22]
            [43 50]
        """
        P = self.parent()
        r = self._r * other._r + P._phi(self._m, other._n)
        m = self._r * other._m + self._m * other._s
        n = self._n * other._r + self._s * other._n
        s = P._psi(self._n, other._m) + self._s * other._s
        return self.__class__(P, r, m, n, s)

    def _richcmp_(self, other, op):
        """
        Compare ``self`` and ``other``.

        Only equality and inequality are defined.

        TESTS::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T(1, 2, 3, 4) == T(1, 2, 3, 4)
            True
            sage: T(1, 2, 3, 4) != T(1, 2, 3, 5)
            True
            sage: T(1, 2, 3, 4) < T(1, 2, 3, 5)
            Traceback (most recent call last):
            ...
            TypeError: ...
        """
        if op not in (op_EQ, op_NE):
            return NotImplemented
        t1 = (self._r, self._m, self._n, self._s)
        t2 = (other._r, other._m, other._n, other._s)
        return richcmp(t1, t2, op)

    def is_zero(self):
        """
        Return ``True`` if all entries of ``self`` are zero.

        EXAMPLES::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T.zero().is_zero()
            True
            sage: T(0, 1, 0, 0).is_zero()
            False
        """
        return (
            not self._r
            and not self._m
            and not self._n
            and not self._s
        )


class MoritaContextRing(Parent):
    r"""
    The Morita context ring associated to two rings `R`, `S`, two bimodules
    `{}_R M_S` and `{}_S N_R`, and two balanced bilinear maps
    `\phi : M \times N \to R` and `\psi : N \times M \to S`.

    INPUT:

    - ``R``, ``S`` -- associative unital rings
    - ``M`` -- an ``(R, S)``-bimodule
    - ``N`` -- an ``(S, R)``-bimodule
    - ``phi`` -- a callable ``(m, n) -> r`` representing the bilinear map
      `M \times N \to R`
    - ``psi`` -- a callable ``(n, m) -> s`` representing the bilinear map
      `N \times M \to S`
    - ``check`` -- boolean (default: ``True``); whether to perform basic
      type validation on the inputs. Bilinearity and mixed associativity of
      ``phi`` and ``psi`` are not checked.
    - ``category`` -- optional category (default:
      ``Rings().Associative().Unital()``)

    EXAMPLES::

        sage: import operator
        sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, operator.mul, operator.mul)
        sage: T
        Morita context ring over (Integer Ring, Integer Ring) with bimodules (Integer Ring, Integer Ring)
        sage: TestSuite(T).run()
    """

    Element = MoritaContextRingElement

    def __init__(self, R, S, M, N, phi, psi, check=True, category=None):
        """
        Initialize ``self``.

        TESTS::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T.one()
            [1 0]
            [0 1]
            sage: MoritaContextRing(1, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            Traceback (most recent call last):
            ...
            TypeError: R and S must be rings
            sage: MoritaContextRing(ZZ, ZZ, 1, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            Traceback (most recent call last):
            ...
            TypeError: M must be a module or a ring
            sage: MoritaContextRing(ZZ, ZZ, ZZ, 1, lambda x, y: x * y, lambda x, y: x * y)
            Traceback (most recent call last):
            ...
            TypeError: N must be a module or a ring
            sage: MoritaContextRing(ZZ, ZZ, ZZ, ZZ, 1, lambda x, y: x * y)
            Traceback (most recent call last):
            ...
            TypeError: phi and psi must be callable
        """
        if check:
            rings = Rings()
            if R not in rings or S not in rings:
                raise TypeError("R and S must be rings")
            if not (isinstance(M, Module) or M in rings):
                raise TypeError("M must be a module or a ring")
            if not (isinstance(N, Module) or N in rings):
                raise TypeError("N must be a module or a ring")
            if not callable(phi) or not callable(psi):
                raise TypeError("phi and psi must be callable")

        self._R = R
        self._S = S
        self._M = M
        self._N = N
        self._phi = phi
        self._psi = psi

        if category is None:
            category = Rings().Associative().Unital()
        Parent.__init__(self, category=category)

    def _repr_(self):
        """
        Return a string representation of ``self``.

        TESTS::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: repr(T)
            'Morita context ring over (Integer Ring, Integer Ring) with bimodules (Integer Ring, Integer Ring)'
        """
        return (
            f"Morita context ring over ({self._R}, {self._S}) "
            f"with bimodules ({self._M}, {self._N})"
        )

    def __eq__(self, other):
        """
        Return ``True`` if ``self`` and ``other`` are equal Morita context rings.

        TESTS::

            sage: import operator
            sage: T1 = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, operator.mul, operator.mul)
            sage: T2 = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, operator.mul, operator.mul)
            sage: T1 == T2
            True
        """
        if not isinstance(other, MoritaContextRing):
            return False
        return (
            self._R == other._R
            and self._S == other._S
            and self._M == other._M
            and self._N == other._N
            and self._phi == other._phi
            and self._psi == other._psi
            and self.category() == other.category()
        )

    def __ne__(self, other):
        """
        Return ``True`` if ``self`` and ``other`` are not equal.

        TESTS::

            sage: import operator
            sage: T1 = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, operator.mul, operator.mul)
            sage: T2 = MoritaContextRing(QQ, QQ, QQ, QQ, operator.mul, operator.mul)
            sage: T1 != T2
            True
        """
        return not (self == other)

    def __hash__(self):
        """
        Return a hash value for ``self``.

        TESTS::

            sage: import operator
            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, operator.mul, operator.mul)
            sage: hash(T) == hash(T)
            True
        """
        return hash((
            self._R,
            self._S,
            self._M,
            self._N,
            self._phi,
            self._psi,
            self.category(),
        ))

    def _element_constructor_(self, *args):
        """
        Construct an element of ``self``.

        Accepts either four entries ``(r, m, n, s)``, an existing element of
        ``self``, or a single scalar convertible into both ``R`` and ``S``
        (placed on the diagonal).

        TESTS::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T(1, 2, 3, 4)
            [1 2]
            [3 4]
            sage: T(0)
            [0 0]
            [0 0]
            sage: T(1)
            [1 0]
            [0 1]
            sage: T(1, 2)
            Traceback (most recent call last):
            ...
            TypeError: expected four entries (r, m, n, s) or a single diagonal scalar
        """
        if len(args) == 4:
            r, m, n, s = args
            return self.element_class(self, r, m, n, s)
        if len(args) == 1:
            x = args[0]
            if isinstance(x, MoritaContextRingElement):
                if x.parent() is self:
                    return x
                if x.parent() == self:
                    return self.element_class(self, x._r, x._m, x._n, x._s)
            return self.element_class(
                self,
                self._R(x),
                self._M.zero(),
                self._N.zero(),
                self._S(x),
            )
        raise TypeError(
            "expected four entries (r, m, n, s) or a single diagonal scalar"
        )

    def _coerce_map_from_(self, S):
        """
        Return ``True`` if ``S`` coerces into ``self``.

        TESTS::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T.has_coerce_map_from(ZZ)
            True
        """
        if isinstance(S, MoritaContextRing) and S == self:
            return True
        return self._R.has_coerce_map_from(S) and self._S.has_coerce_map_from(S)

    def zero(self):
        """
        Return the zero element of ``self``.

        EXAMPLES::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T.zero()
            [0 0]
            [0 0]
        """
        return self.element_class(
            self,
            self._R.zero(),
            self._M.zero(),
            self._N.zero(),
            self._S.zero(),
        )

    def one(self):
        """
        Return the multiplicative identity of ``self``.

        EXAMPLES::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T.one()
            [1 0]
            [0 1]
        """
        return self.element_class(
            self,
            self._R.one(),
            self._M.zero(),
            self._N.zero(),
            self._S.one(),
        )

    def an_element(self):
        """
        Return a sample element of ``self``.

        EXAMPLES::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T.an_element() in T
            True
        """
        return self.element_class(
            self,
            self._R.an_element(),
            self._M.an_element(),
            self._N.an_element(),
            self._S.an_element(),
        )

    def rings(self):
        """
        Return the pair of rings ``(R, S)``.

        EXAMPLES::

            sage: T = MoritaContextRing(ZZ, QQ, QQ, QQ, lambda x, y: x * y, lambda x, y: x * y, check=False)
            sage: T.rings()
            (Integer Ring, Rational Field)
        """
        return self._R, self._S

    def bimodules(self):
        """
        Return the pair of bimodules ``(M, N)``.

        EXAMPLES::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: T.bimodules()
            (Integer Ring, Integer Ring)
        """
        return self._M, self._N

    def pairings(self):
        """
        Return the pair of bilinear pairing maps ``(phi, psi)``.

        EXAMPLES::

            sage: f = lambda x, y: x * y
            sage: g = lambda x, y: x * y
            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, f, g)
            sage: T.pairings() == (f, g)
            True
        """
        return self._phi, self._psi

    def idempotents(self):
        """
        Return the standard orthogonal idempotents ``(e_1, e_2)`` of ``self``.

        EXAMPLES::

            sage: T = MoritaContextRing(ZZ, ZZ, ZZ, ZZ, lambda x, y: x * y, lambda x, y: x * y)
            sage: e1, e2 = T.idempotents()
            sage: e1 * e1 == e1 and e2 * e2 == e2
            True
            sage: e1 * e2 == T.zero() and e1 + e2 == T.one()
            True
        """
        e1 = self.element_class(
            self, self._R.one(), self._M.zero(), self._N.zero(), self._S.zero()
        )
        e2 = self.element_class(
            self, self._R.zero(), self._M.zero(), self._N.zero(), self._S.one()
        )
        return e1, e2

    @classmethod
    def triangular(cls, R, S, M, check=True, category=None):
        r"""
        Construct the upper triangular Morita context ring

        .. MATH::

            \begin{pmatrix} R & M \\ 0 & S \end{pmatrix}

        from rings ``R``, ``S`` and an ``(R, S)``-bimodule ``M`` with trivial
        pairings and zero lower-left bimodule.

        INPUT:

        - ``R``, ``S`` -- associative unital rings
        - ``M`` -- an ``(R, S)``-bimodule
        - ``check`` -- boolean (default: ``True``); whether to perform basic
          type validation on ``R``, ``S``, and ``M``
        - ``category`` -- optional category (default:
          ``Rings().Associative().Unital()``)

        EXAMPLES::

            sage: U = MoritaContextRing.triangular(ZZ, ZZ, ZZ)
            sage: U(1, 2, 0, 3) * U(4, 5, 0, 6)
            [4 17]
            [0 18]
            sage: TestSuite(U).run()
        """
        return TriangularRing(R, S, M, check=check, category=category)


class TriangularRing(MoritaContextRing):
    r"""
    The upper triangular matrix ring

    .. MATH::

        \begin{pmatrix} R & M \\ 0 & S \end{pmatrix}

    constructed as a :class:`MoritaContextRing` with zero lower-left bimodule
    and trivial pairings.

    INPUT:

    - ``R``, ``S`` -- associative unital rings
    - ``M`` -- an ``(R, S)``-bimodule
    - ``check`` -- boolean (default: ``True``); whether to perform basic
      type validation on ``R``, ``S``, and ``M``
    - ``category`` -- optional category (default:
      ``Rings().Associative().Unital()``)

    EXAMPLES::

        sage: T = TriangularRing(ZZ, ZZ, ZZ)
        sage: T(1, 2, 0, 3) * T(4, 5, 0, 6)
        [4 17]
        [0 18]
        sage: isinstance(T, MoritaContextRing)
        True
        sage: TestSuite(T).run()
    """

    def __init__(self, R, S, M, check=True, category=None):
        """
        Initialize ``self``.

        TESTS::

            sage: T = TriangularRing(ZZ, ZZ, ZZ)
            sage: T.one()
            [1 0]
            [0 1]
        """
        if check:
            rings = Rings()
            if R not in rings or S not in rings:
                raise TypeError("R and S must be rings")
            if not (isinstance(M, Module) or M in rings):
                raise TypeError("M must be a module or a ring")
        super().__init__(
            R, S, M, _ZeroBimodule(), _ZeroMap(R), _ZeroMap(S),
            check=False, category=category,
        )
