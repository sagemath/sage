r"""
Rational point sets on a Jacobian of a general hyperelliptic curve

AUTHORS:

- Sabrina Kunzweiler, Gareth Ma, Giacomo Pope (2024): adapt to smooth model
"""

# ****************************************************************************
#       Copyright (C) 2025 Sabrina Kunzweiler <sabrina.kunzweiler@math.u-bordeaux.fr>
#                     2025 Gareth Ma <grhkm21@gmail.com>
#                     2025 Giacomo Pope <giacomopope@gmail.com>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#                  https://www.gnu.org/licenses/
# ****************************************************************************

from sage.misc.cachefunc import cached_method
from sage.misc.functional import symbolic_prod as product
from sage.misc.prandom import choice
from sage.rings.finite_rings.finite_field_base import FiniteField as FiniteField_generic
from sage.rings.integer import Integer
from sage.rings.polynomial.polynomial_ring import polygen
from sage.schemes.generic.homset import SchemeHomset_points
from sage.schemes.weighted_projective.weighted_projective_point import (
    SchemeMorphism_point_weighted_projective_ring,
)
from sage.structure.element import parent


class HyperellipticJacobianHomset(SchemeHomset_points):
    r"""
    Set of rational points of the Jacobian.
    """

    # Maximum number of positional arguments accepted by
    # :meth:`_element_constructor_`. Models with two points at infinity (the
    # split case) also accept an explicit weight, so they override this to 3.
    _max_constructor_args = 2

    def __init__(self, Y, X, **kwds) -> None:
        r"""
        Create the Hom-set of a Jacobian.

        The `K`-rational points of the Jacobian `J` over `k`
        are identified with the set of morphisms
        `\mathrm{Spec}(K) \to J`.

        INPUT:

        - ``Y`` -- domain (Spec(K) where K is the field of definition)
        - ``X`` -- codomain (the Jacobian)

        EXAMPLES::

            sage: from sage.schemes.hyperelliptic_curves.jacobian_homset_generic import HyperellipticJacobianHomset
            sage: R.<x> = QQ[]
            sage: H = HyperellipticCurve(2*x^4 - x^3 + 4*x^2 - x, x^3 + x)
            sage: J = H.jacobian()
            sage: JQ = HyperellipticJacobianHomset(Spec(QQ), J); JQ
            Abelian group of points over Rational Field on Jacobian of Hyperelliptic Curve over Rational Field defined by y^2 + (x^3 + x)*y = 2*x^4 - x^3 + 4*x^2 - x
        """
        SchemeHomset_points.__init__(self, Y, X, **kwds)
        self._morphism_element = None

    def _repr_(self) -> str:
        r"""
        Return the string representation of the Jacobian Hom-set.

        EXAMPLES::

            sage: R.<x> = GF(13)[]
            sage: H = HyperellipticCurve(x^5 + 2*x + 1)
            sage: J = H.jacobian()
            sage: J(GF(13)) # indirect doctest
            Abelian group of points over Finite Field of size 13 on Jacobian of Hyperelliptic Curve over Finite Field of size 13 defined by y^2 = x^5 + 2*x + 1
        """
        return f"Abelian group of points over {self.domain().coordinate_ring()} on {self.codomain()}"

    def _morphism(self, *args, **kwds):
        r"""
        TODO
        """
        return self._morphism_element(*args, **kwds)

    def curve(self):
        r"""
        On input the set of `L`-rational points of a Jacobian `Jac(H)` defined over `K`,
        return the curve `H`.

        .. NOTE:: The base field of `H` is not extended to `L`.

        EXAMPLES::

            sage: R.<x> = QQ[]
            sage: K.<omega> = QQ.extension(x^2+x+1)
            sage: H = HyperellipticCurve(x^6-1)
            sage: JK = Jacobian(H)(K); JK
            Abelian group of points over Number Field in omega with defining polynomial x^2 + x + 1 on Jacobian of Hyperelliptic Curve over Rational Field defined by y^2 = x^6 - 1
            sage: JK.curve()
            Hyperelliptic Curve over Rational Field defined by y^2 = x^6 - 1
        """
        return self.codomain().curve()

    def extended_curve(self):
        r"""
        On input the set of `L`-rational points of a Jacobian `Jac(H)` defined over `K`,
        return the curve `H` with base extended to `L`.

        EXAMPLES::

            sage: R.<x> = QQ[]
            sage: K.<omega> = QQ.extension(x^2+x+1)
            sage: H = HyperellipticCurve(x^6-1)
            sage: JK = Jacobian(H)(K); JK
            Abelian group of points over Number Field in omega with defining polynomial x^2 + x + 1 on Jacobian of Hyperelliptic Curve over Rational Field defined by y^2 = x^6 - 1
            sage: JK.extended_curve()
            Hyperelliptic Curve over Number Field in omega with defining polynomial x^2 + x + 1 defined by y^2 = x^6 - 1
        """
        # Code from schemes/generic/homset.py
        if "_extended_curve" in self.__dict__:
            return self._extended_curve
        R = self.domain().coordinate_ring()
        if R is not self.curve().base_ring():
            X = self.curve().base_extend(R)
        else:
            X = self.curve()
        self._extended_curve = X
        return X

    @cached_method
    def order(self) -> Integer:
        r"""
        Compute the order of the Jacobian.

        EXAMPLES:

        We compute the order of a superspecial hyperelliptic curve of genus 3::

            sage: R.<x> = GF(7)[]
            sage: H = HyperellipticCurve(x^8 - 1)
            sage: J = H.jacobian()
            sage: J(GF(7)).order() == (7+1)^3
            True
            sage: J(GF(7^2)).order() == (7+1)^6
            True
            sage: R.<x> = QQ[]
            sage: H = HyperellipticCurve(x^8 - 1)
            sage: J = H.jacobian()
            sage: J.order()
            Traceback (most recent call last):
            ...
            NotImplementedError: order computation is only implemented for Jacobians over finite fields
        """
        if isinstance(self.base_ring(), FiniteField_generic):
            return sum(self.extended_curve().frobenius_polynomial())

        raise NotImplementedError(
            "order computation is only implemented for Jacobians over finite fields"
        )

    @cached_method
    def _curve_frobenius_roots(self):
        r"""
        Return the roots of the charpoly of frobenius on the extended curve.

        EXAMPLES:

        The following genus-2 curve is supersingular. The roots of Frobenius
        over `\mathbb{F}_5` are given by `\pm \sqrt{5}`, whereas over
        `\mathbb{F}_{5^2}` Frobenius acts as multiplication by `-5`::

            sage: R.<x> = GF(5)[]
            sage: H = HyperellipticCurve(x^6-1)
            sage: J = Jacobian(H)
            sage: rts = J(GF(5))._curve_frobenius_roots()
            sage: rts[0]^2 == -5
            True
            sage: J(GF(5^2))._curve_frobenius_roots()
            [-5, -5, -5, -5]
        """
        from sage.rings.qqbar import QQbar

        roots = self.extended_curve().frobenius_polynomial().roots(QQbar)
        return [r for r, e in roots for _ in range(e)]

    def cardinality(self, extension_degree=1) -> Integer:
        r"""
        Return `|Jac(C) / \mathbb{F}_{q^n}|`.

        EXAMPLES::

            sage: R.<x> = GF(5)[]
            sage: H = HyperellipticCurve(x^6 + x + 1)
            sage: J = H.jacobian()
            sage: J(GF(5)).cardinality()
            31
            sage: J(GF(5^2)).cardinality()
            961
        """
        K = self.extended_curve().base_ring()
        if not isinstance(K, FiniteField_generic):
            raise NotImplementedError(
                "cardinality is only implemented for Jacobians over finite fields"
            )

        return Integer(
            product(1 - r**extension_degree for r in self._curve_frobenius_roots())
        )

    def count_points(self, n=1):
        r"""
        Count the number of points of the Jacobian over all finite extensions
        of the base fields of degree less than or equal to n.

        INPUT:

        - ``n`` -- a positive integer

        EXAMPLES::

            sage: R.<x> = GF(5)[]
            sage: H = HyperellipticCurve(x^6 + x + 1)
            sage: J = H.jacobian()
            sage: J.count_points(10) == [J.change_ring(GF((5, k))).order() for k in range(1, 11)]
            True
            sage: J2 = J(GF((5, 2)))
            sage: J2.count_points(5) == J.count_points(10)[1::2]
            True
        """
        try:
            n = Integer(n)
        except TypeError:
            raise TypeError("n must be a positive integer")

        if n < 1:
            raise ValueError("n must be a positive integer")

        if n == 1:
            return self.cardinality()

        return [self.cardinality(extension_degree=i) for i in range(1, n + 1)]

    def point_to_mumford_coordinates(self, P):
        r"""
        On input a point P, return the Mumford coordinates
        of (the affine part of) the divisor [P].

        EXAMPLES::

            sage: R.<x> = QQ[]
            sage: H = HyperellipticCurve(x^5 - 2*x^4 + 2*x^3 - x^2, 1)
            sage: P = H([2,3]); P
            (2 : 3 : 1)
            sage: JQ = H.jacobian()(QQ)
            sage: JQ.point_to_mumford_coordinates(P)
            (x - 2, 3)
        """
        R, x = self.extended_curve().polynomial_ring().objgen()
        X, Y, Z = P._coords
        if Z == 0:
            return R.one(), R.zero()
        u = x - X
        v = R(Y)
        return u, v

    def _element_constructor_(self, *args, check=True):
        r"""
        Return a rational point in the abstract Homset `J(K)`, given:

        1. No arguments or the integer `0`; return `0 \in J`;

        2. A point `P` on `J = Jac(C)`, return `P`;

        3. A point `P` on the curve `H` such that `J = Jac(H)`;
           return `[P - P_0]`, where `P_0` is the distinguished point of `H`.
           By default, `P_0 = \infty`;

        4. Two points `P, Q` on the curve `H` such that `J = Jac(H)`;
           return `[P - Q]`;

        5. Polynomials `(u, v)` such that `v^2 + hv - f \equiv 0 \pmod u`;
           return `[(u(x), y - v(x))]`.

        EXAMPLES:

        First consider a hyperelliptic curve with an odd-degree model,
        hence a unique point at infinity::

            sage: R.<x> = GF(13)[]
            sage: H = HyperellipticCurve(x^7 + x + 1)
            sage: J = Jacobian(H)
            sage: JH = J.point_homset()
            sage: P = H.lift_x(1)
            sage: Q = H.lift_x(2)
            sage: D1 = JH(P); D1
            (x + 12, 4)
            sage: D2 = JH(Q); D2
            (x + 11, 1)
            sage: D = JH(P,Q); D
            (x^2 + 10*x + 2, 8*x + 9)
            sage: D == D1 - D2
            True
            sage: JH(x^2+10*x+2, 8*x+9) == D
            True

        In general, a distinguished point is used to embed points of the curve
        in the Jacobian. This works for general models of hyperelliptic curves::

            sage: R.<x> = PolynomialRing(GF(13))
            sage: H = HyperellipticCurve(2*x^8 + x + 1)
            sage: H.is_inert()
            True
            sage: J = Jacobian(H)
            sage: JH = J.point_homset()
            sage: P = H.lift_x(1)
            sage: D1 = JH(P); D1
            (x^2 + 12*x, 3*x + 12 : 0)

        To understand this output, one needs to look at the distinguished
        point::

            sage: P0 = H.distinguished_point(); P0
            (0 : 1 : 1)
            sage: JH(P) == JH(P,P0)
            True
            sage: JH(P0)
            (1, 0 : 1)

        We may change the distinguished point. Of course, the divisor `[P - Q]`
        does not depend on the choice of the distinguished point::

            sage: Q = H.lift_x(3)
            sage: JH(P,Q)
            (x^2 + 9*x + 3, 4*x + 11 : 0)
            sage: H.set_distinguished_point(H.random_point())
            sage: JH(P)  # random
            (x^2 + 6*x + 6, 10*x + 5 : 0)
            sage: JH(P,Q)
            (x^2 + 9*x + 3, 4*x + 11 : 0)

        TESTS:

        Ensure that field elements are treated as mumford coordinates::

            sage: R.<x> = GF(7)[]
            sage: H = HyperellipticCurve(x^7 - x^2 - 1)
            sage: J = H.jacobian(); J
            Jacobian of Hyperelliptic Curve over Finite Field of size 7 defined by y^2 = x^7 + 6*x^2 + 6
            sage: J(H.lift_x(3))
            (x + 4, 0)
            sage: _ == J(x + 4, 0) == J(x + 4, R(0))
            True

        Ensure that element constructor is user-friendly::

            sage: R.<x> = QQ[]
            sage: f = (x^4 - 2*x^2 - 8*x + 1) * (x^3 + x + 1)
            sage: H = HyperellipticCurve(f)
            sage: J = H.jacobian()
            sage: D = J(H(0, 1))
            sage: D.base_ring()
            Rational Field
            sage: J.change_ring(GF(13))(D).parent().base_ring()
            Finite Field of size 13
            sage: R.<y> = QQ[]
            sage: J(y^3 + y + 1, 0)
            (x^3 + x + 1, 0)

        The constructor also works over an extension `L` of the base field
        `K`: points are built using the curve base-extended to `L`::

            sage: R.<x> = GF(13)[]
            sage: H = HyperellipticCurve(x^5 + 2*x + 1)
            sage: L.<z2> = GF(13^2)
            sage: JL = H.jacobian()(L)
            sage: JL.extended_curve().base_ring()
            Finite Field in z2 of size 13^2
            sage: HL = JL.extended_curve()
            sage: P = HL.lift_x(z2 + 1); Q = HL.lift_x(z2 + 5)
            sage: JL(P)
            (x + 12*z2 + 12, 4*z2 + 5)
            sage: JL(P, Q)
            (x^2 + (11*z2 + 7)*x + 7*z2 + 3, (4*z2 + 8)*x + z2 + 5)
            sage: JL(P, Q) == JL(P) - JL(Q)
            True

        A point defined over the base field `K` may also be coerced into the
        Jacobian over `L`::

            sage: D = H.jacobian()(GF(13))(H.lift_x(GF(13)(0)))
            sage: JL(D).parent() is JL
            True
        """
        if len(args) == 0 or (len(args) == 1 and args[0] == ()):
            # Subclasses such as the inert case implement ``zero`` differently,
            # so we must defer to it rather than building the element directly.
            return self.zero(check=check)

        if len(args) == 1 and isinstance(args[0], (list, tuple)):
            # Normalise to a tuple so that ``args + (...)`` below is well-defined
            # even when a list such as ``[P]`` was passed.
            args = tuple(args[0])

        if len(args) > self._max_constructor_args:
            raise ValueError(f"at most {self._max_constructor_args} arguments are allowed as input")

        if len(args) == 1:
            P1 = args[0]
            if P1 == 0:
                return self.zero(check=check)
            if isinstance(P1, self._morphism_element):
                if parent(P1) is self:
                    return P1
                # Re-coerce the Mumford coordinates (and weight, if any) into
                # this homset; handled by the coordinate branch below.
                args = tuple(P1)
            elif isinstance(P1, SchemeMorphism_point_weighted_projective_ring):
                # Embed the curve point ``P1`` as ``[P1 - P0]`` with ``P0`` the
                # distinguished point; handled by the two-point branch below.
                args = args + (self.extended_curve().distinguished_point(),)
            else:
                raise ValueError(
                    "the input must consist of one or two points, or Mumford coordinates"
                )

        P1, P2 = args[0], args[1]
        if isinstance(
            P1, SchemeMorphism_point_weighted_projective_ring
        ) and isinstance(P2, SchemeMorphism_point_weighted_projective_ring):
            # Only reachable for models accepting more than two arguments (the
            # split case, ``_max_constructor_args == 3``): reject ``J(P, Q, R)``.
            if len(args) > 2:
                raise ValueError("the input must consist of at most two points")
            coords = self._cantor_compose_points(P1, P2)
        else:
            coords = self._mumford_from_coordinates(args)

        return self._morphism_element(self, *coords, check=check)

    def _cantor_compose_points(self, P1, P2):
        r"""
        Return the Mumford coordinates of the divisor class `[P1 - P2]`.

        This is the per-model hook used by :meth:`_element_constructor_` when
        two curve points are supplied. The generic implementation returns the
        affine Mumford coordinates ``(u, v)``; the split model overrides this
        to also track the weight at infinity.

        TESTS::

            sage: R.<x> = GF(13)[]
            sage: H = HyperellipticCurve(x^7 + x + 1)
            sage: JH = Jacobian(H).point_homset()
            sage: P = H.lift_x(1)
            sage: Q = H.lift_x(2)
            sage: JH(P, Q) == JH(P) - JH(Q)
            True
        """
        u1, v1 = self.point_to_mumford_coordinates(P1)
        P2_inv = self.extended_curve().hyperelliptic_involution(P2)
        u2, v2 = self.point_to_mumford_coordinates(P2_inv)
        return self.cantor_composition(u1, v1, u2, v2)

    def _mumford_from_coordinates(self, args):
        r"""
        Return the Mumford coordinates parsed from polynomial input ``args``.

        This is the per-model hook used by :meth:`_element_constructor_` when
        the input is not a pair of points. The generic implementation coerces
        the first two arguments to polynomials ``(u, v)``; the split model
        overrides this to additionally accept an explicit weight.

        TESTS::

            sage: R.<x> = GF(13)[]
            sage: H = HyperellipticCurve(x^7 + x + 1)
            sage: JH = Jacobian(H).point_homset()
            sage: JH(x + 12, 4)
            (x + 12, 4)
        """
        R = self.extended_curve().polynomial_ring()
        try:
            u = R(args[0])
            v = R(args[1])
        except ValueError:
            raise ValueError(
                "the input must consist of one or two points, or Mumford coordinates"
            )
        return u, v

    def zero(self, check=True):
        r"""
        Return the zero element of this jacobian homset.

        EXAMPLES::

            sage: R.<x> = QQ[]
            sage: H = HyperellipticCurve(x^5 + 1)
            sage: JQ = H.jacobian()(QQ)
            sage: JQ.zero()
            (1, 0)
        """
        H = self.extended_curve()
        R = H.polynomial_ring()
        return self._morphism_element(self, R.one(), R.zero(), check=check)

    def __cantor_double_generic(self, u1, v1):
        r"""
        Efficient cantor composition for doubling an affine divisor

        Returns the Cantor composition of (u1, v1) with (u1, v1)
        together with the polynomial ``s`` such that
        `D_1 + D_1 = D_3 + \mathrm{div}(s)` on the affine part.

        """
        f, h = self.extended_curve().hyperelliptic_polynomials()

        # New mumford coordinates
        if h.is_zero():
            s, _, e2 = u1.xgcd(v1 + v1)
            u3 = (u1 // s) ** 2
            v3 = v1 + e2 * (f - v1**2) // s
        else:
            s, _, e2 = u1.xgcd(v1 + v1 + h)
            u3 = (u1 // s) ** 2
            v3 = v1 + e2 * (f - v1 * h - v1**2) // s
        v3 = v3 % u3

        return u3, v3, s

    def _cantor_composition_generic(self, u1, v1, u2, v2):
        r"""
        Helper function for the Cantor composition algorithm.

        OUTPUT:

        The Cantor composition ``(u3, v3)`` of ``(u1, v1)`` with ``(u2, v2)``,
        together with the polynomial ``s`` such that the affine divisors
        satisfy `D_1 + D_2 = D_3 + \mathrm{div}(s)` on the affine part,
        i.e. ``s`` is the product of `x - x(P)` over the pairs of
        mutually inverse points `P \in D_1`, `\iota(P) \in D_2` which cancel.

        TESTS::

            sage: R.<x> = GF(13)[]
            sage: H = HyperellipticCurve(x^5 + 2*x + 1)
            sage: JK = H.jacobian()(GF(13))
            sage: (u1,v1) = (x^2 + 1, 10*x + 6)
            sage: (u2,v2) = (x + 5, R(5))
            sage: JK._cantor_composition_generic(u1,v1,u2,v2)
            (x + 8, 4, x + 5)

        ::

            sage: (u2,v2) = (x + 5, R(8))
            sage: JK._cantor_composition_generic(u1,v1,u2,v2)
            (x^3 + 5*x^2 + x + 5, 9*x^2 + 10*x + 2, 1)
        """
        # Collect data from HyperellipticCurve
        H = self.extended_curve()
        f, h = H.hyperelliptic_polynomials()
        g = H.genus()

        # Ensure D1 and D2 are semi-reduced divisors
        assert v1.degree() < u1.degree() and v2.degree() < u2.degree(), (
            "The degree of bi must be smaller than ai"
        )
        assert u1.degree() <= 2 * g + 2 and u2.degree() <= 2 * g + 2, (
            f"The degree of ai must be smaller than 2g+2, {u1.degree()}, {u2.degree()}"
        )

        # Special case: duplication law
        if u1 == u2 and v1 == v2:
            return self.__cantor_double_generic(u1, v1)

        # Step One
        s0, _, e2 = u1.xgcd(u2)
        v1_m_v2 = v1 - v2

        # Special case: when gcd(u0, u1) == 1 we can
        # avoid many expensive steps as we have s = 1
        if s0.is_one():
            u3 = u1 * u2
            v3 = v2 + e2 * u2 * v1_m_v2
            v3 = v3 % u3
            return u3, v3, s0

        # Step Two
        w0 = v1 + v2 + h

        # Another special case, when w0 is zero we skip
        # a xgcd and can return early
        if w0.is_zero():
            u3 = (u1 * u2) // (s0**2)
            v3 = v2 + e2 * v1_m_v2 * (u2 // s0)
            v3 = v3 % u3
            return u3, v3, s0

        # Step Three
        s, c1, c2 = s0.xgcd(w0)
        u3 = (u1 * u2) // (s**2)
        v3 = v2 + (c1 * e2 * v1_m_v2 * u2 + c2 * (f - h * v2 - v2**2)) // s
        v3 = v3 % u3
        return u3, v3, s

    def _cantor_reduction_generic(self, u0, v0):
        r"""
        Helper function for the Cantor composition algorithm.

        OUTPUT:

        The reduced divisor of ``(u0, v0)``.

        TESTS::

            sage: R.<x> = GF(13)[]
            sage: H = HyperellipticCurve(x^5 + 2*x + 1)
            sage: JK = H.jacobian()(GF(13))
            sage: (u1,v1) = (x^2 + 1, 10*x + 6)
            sage: (u2,v2) = (x + 5, R(8))
            sage: (u3,v3,s) = JK._cantor_composition_generic(u1,v1,u2,v2)
            sage: JK._cantor_reduction_generic(u3,v3)
            (x^2 + 5*x + 2, 9*x + 3)
        """
        # Collect data from HyperellipticCurve
        H = self.extended_curve()
        f, h = H.hyperelliptic_polynomials()

        # Compute u' and v'
        u1 = ((v0**2 + h * v0 - f) // u0).monic()
        v1 = (-h - v0) % u1

        return u1, v1

    def cantor_composition(self, u1, v1, u2, v2):
        r"""
        Return the Cantor composition of ``(u1, v1)`` and ``(u2, v2)``.

        EXAMPLES::

            sage: R.<x> = GF(13)[]
            sage: H = HyperellipticCurve(x^7 + x^5 + x + 1)
            sage: JF = Jacobian(H).point_homset()
            sage: (u1, v1) = (x^3 + 4*x^2, 10*x^2 + 7*x + 1)
            sage: (u2, v2) = (x^3 + 8*x^2 + 11*x + 2, x^2 + 9*x + 10)
            sage: JF.cantor_composition(u1, v1, u2, v2)
            (x^6 + 12*x^5 + 4*x^4 + 7*x^3 + 8*x^2, 5*x^5 + 2*x^4 + 12*x^2 + 7*x + 1)
        """
        u3, v3, _ = self._cantor_composition_generic(u1, v1, u2, v2)
        return u3, v3

    def cantor_reduction(self, u0, v0):
        r"""
        Apply one reduction step of Cantor's algorithm to  ``(u0, v0)``.

        Note that, in general, several steps are necessary the
        representation of a reduced divisor.

        EXAMPLES::

            sage: R.<x> = GF(13)[]
            sage: H = HyperellipticCurve(x^7 + x^5 + x + 1)
            sage: g = H.genus()
            sage: JF = Jacobian(H).point_homset()
            sage: (u0, v0) = (x^6 + 12*x^5 + 4*x^4 + 7*x^3 + 8*x^2, 5*x^5 + 2*x^4 + 12*x^2 + 7*x + 1)
            sage: (u1, v1) = JF.cantor_reduction(u0, v0)
            sage: u1.degree() <= g
            False
            sage: (u2, v2) = JF.cantor_reduction(u1, v1)
            sage: u2.degree() <= g
            True

        Applying the reduction step to a reduced divisor might have unintended output,
        as is illustrated below.

            sage: (u3, v3) = JF.cantor_reduction(u2, v2)
            sage: u3.degree() >= g
            True
        """
        return self._cantor_reduction_generic(u0, v0)

    def lift_u(self, u, all=False):
        r"""
        Return one or all points with given `u`-coordinate.

        This method is deterministic: it returns the same data each time when
        called with the same `u`.

        Currently only implemented for Jacobians over a finite field.

        INPUT:

        * ``u`` -- an element of the base ring of the Jacobian

        * ``all`` -- boolean (default: ``False``); if ``True``, return a
          (possibly empty) list of all points with the given `u`-coordinate; if
          ``False``, return just one point, or raise a ``ValueError`` if there
          are none.

        OUTPUT:

        A point on this Jacobian.

        EXAMPLES::

            sage: R.<x> = GF(1993)[]
            sage: H = HyperellipticCurve(x^5 + x + 1)
            sage: J = H.jacobian()
            sage: P = J.lift_u(x^2 + 42*x + 270); P
            (x^2 + 42*x + 270, 1837*x + 838)

        TESTS:

        Make sure it also works over non-prime finite fields::

            sage: K.<z> = GF(9)
            sage: R.<x> = K[]
            sage: J = HyperellipticCurve(x^5 + z*x + 1).jacobian()
            sage: J.lift_u(x)
            (x, 2)
            sage: P = J.lift_u(x^2 + z*x + 2*z); P
            (x^2 + z*x + 2*z, (2*z + 1)*x + 2*z)
            sage: P in J
            True
        """
        H = self.extended_curve()
        K = H.base_ring()
        g = H.genus()
        R = H.polynomial_ring()

        H_is_split = H.is_split()

        if u.is_zero():
            if H_is_split:
                if not all:
                    return self._morphism_element(self, R.one(), R.zero(), 0)
                return [
                    self._morphism_element(self, R.one(), R.zero(), n)
                    for n in range(g + 1)
                ]
            if not all:
                return self.zero()
            return [self.zero()]

        if not isinstance(K, FiniteField_generic):
            raise NotImplementedError("lift_u is only implemented for Jacobians over a finite field")

        f, h = H.hyperelliptic_polynomials()
        u1, v1 = R.one(), R.zero()

        u = R(u).monic()
        u_factors = u.factor()
        vss = []

        for x, e in u_factors:
            # Solve y^2 + hy - f = 0 mod x

            # TODO: is this the most efficient method? Maybe we should write
            # a helper function which computes y^2 + hy - f = 0 mod x which
            # properly handles trivial cases like when x is linear?
            K_ext = K.extension(modulus=x, names="a")
            y_ext = polygen(K_ext, "y_ext")
            h_ = K_ext(h % x)
            f_ = K_ext(f % x)
            vs = (y_ext**2 + h_ * y_ext - f_).roots(multiplicities=False)
            if len(vs) == 0 and not all:
                raise ValueError(f"no point with u-coordinate {u} on {self}")

            # When K is not a prime field, K_ext is a quotient ring K[a]/(x)
            # rather than a finite field, so its elements do not convert to
            # R directly: lift them to polynomials first.
            if K.degree() != 1:
                vs = [R(v.lift()) for v in vs]

            vss.append(vs)

        def postprocess_uv(u1, v1, n=None):
            # This function converts (u, v) into the point being returned, handling split cases
            if H.is_split():
                if n is None or not (0 <= n <= g - u1.degree()):
                    # this is an internal function
                    raise ValueError(f"bug: n must be an integer between 0 and {g - u1.degree()}")
                return self._morphism_element(self, u1, v1, n, check=False)

            # We need to ensure the degree of u is even
            if H.is_inert():
                if u1.degree() % 2:
                    # TODO: make composition with distinguished_point its own function?
                    P0 = self.extended_curve().distinguished_point()
                    X0, Y0, _ = P0._coords
                    X = R.gen()  # TODO use better variable names in this function
                    _, h = self.extended_curve().hyperelliptic_polynomials()
                    u0 = X - X0
                    v0 = R(-Y0 - h(X0))
                    u1, v1, _ = self._cantor_composition_generic(u1, v1, u0, v0)
                assert not (u1.degree() % 2), f"{u1} must have even degree"

            return self._morphism_element(self, u1, v1, check=False)

        import itertools

        points = []
        for vv in itertools.product(*vss):
            u1, v1 = R.one(), R.zero()
            try:
                for (x, e), v in zip(u_factors, map(R, vv)):
                    for _ in range(e):
                        u1, v1, _ = self._cantor_composition_generic(u1, v1, x, v)
            # v is not rational, so we skip it
            except (ValueError, AttributeError):
                pass

            if not all:
                return postprocess_uv(u1, v1, n=0)

            if H_is_split:
                for n in range(g - u1.degree() + 1):
                    points.append(postprocess_uv(u1, v1, n=n))
            else:
                points.append(postprocess_uv(u1, v1))

        return points

    def _random_element_cover(self, degree=None):
        r"""
        Return a random element from the Jacobian.

        Distribution is not uniformly random, but returns the entire group.

        TESTS::

            sage: K = FiniteField(101)
            sage: R.<x> = K[]
            sage: H = HyperellipticCurve(x^7 + x)
            sage: JK = H.jacobian()(K)
            sage: JK._random_element_cover() # random
            (x^3 + 29*x^2 + 81*x + 66, 96*x^2 + 22*x + 32)

            sage: K = FiniteField(2)
            sage: R.<x> = K[]
            sage: H = HyperellipticCurve(x^5 + 1, x)
            sage: JK = H.jacobian()(K)
            sage: JK._random_element_cover() # random
            (x + 1, 1)

        The case "inert & odd genus" is not implemented (see :issue:`41985`)::

            sage: K = GF(101)
            sage: x = polygen(K)
            sage: f = 7*x^8 + 74*x^7 + 55*x^6 + 3*x^5 + 74*x^4 + 48*x^3 + 15*x^2 + 26*x + 97
            sage: HyperellipticCurve(f).jacobian()(K)._random_element_cover()
            Traceback (most recent call last):
            ...
            NotImplementedError: unable to perform arithmetic for inert models of odd genus; consider extending the base field to adjoin the points at infinity
        """
        H = self.extended_curve()
        R = H.polynomial_ring()
        g = H.genus()

        # For the inert case, the genus must be even
        if H.is_inert() and g % 2:
            raise NotImplementedError('unable to perform arithmetic for inert models of odd genus; '
                                      'consider extending the base field to adjoin the points at infinity')

        if degree is None:
            degree = (-1, g)

        while True:
            # TODO: i think we can skip this and simply ensure u
            #       is even degree with composition with the distinguished
            #       point?
            # if H.is_inert() and (u.degree() % 2) == 1:
            #     #TODO: better method to sample even degree polynomials
            #     continue
            u = R.random_element(degree=degree, monic=True)
            try:
                return choice(self.lift_u(u, all=True))
            # TODO: better handling rather than looping with try / except?
            except IndexError:
                pass

    def _random_element_rational(self):
        r"""
        Return a random element from the Jacobian. This algorithm is faster
        than :meth:`_random_element_cover` but is **NOT** surjective on the set
        of points.

        EXAMPLES::

            sage: R.<x> = GF(5)[]
            sage: f = x^5 + 2*x^4 + 4*x^3 + x^2 + 4*x + 3
            sage: H = HyperellipticCurve(f)
            sage: J = H.jacobian()
            sage: J.order()
            16
            sage: JH = J.point_homset()
            sage: len(set(JH._random_element_rational() for _ in range(300)))
            8

        TESTS:

        The case "inert & odd genus" is not implemented (see :issue:`41985`)::

            sage: K = GF(101)
            sage: x = polygen(K)
            sage: f = 7*x^8 + 74*x^7 + 55*x^6 + 3*x^5 + 74*x^4 + 48*x^3 + 15*x^2 + 26*x + 97
            sage: HyperellipticCurve(f).jacobian()(K)._random_element_rational()
            Traceback (most recent call last):
            ...
            NotImplementedError: unable to perform arithmetic for inert models of odd genus; consider extending the base field to adjoin the points at infinity
        """
        H = self.extended_curve()
        g = H.genus()

        # We randomly sample 2g + 1 points on the hyperelliptic curve
        points = [H.random_point() for _ in range(2 * g + 1)]

        # We create 2g + 1 divisors of the form (P) - infty
        divisors = [self(P) for P in points if P[2] != 0]

        # If we happened to only sample the point at infinity, we return this
        # Otherwise we compute the sum of all divisors.
        if not divisors:
            return self.zero()
        return sum(divisors, start=self.zero())

    def random_element(self, fast=False, *args, **kwargs):
        r"""
        Returns a random element from the Jacobian. Distribution is **NOT**
        uniformly random.

        INPUT:

        - ``fast`` -- (boolean, default ``False``) If set to ``True``, a fast
          algorithm is used, but the output is **NOT** guaranteed to cover the
          entire Jacobian. See examples below. If set to ``False``, a slower
          algorithm is used, but covers the entire Jacobian.

        EXAMPLES::

            sage: R.<x> = GF(5)[]
            sage: f = x^5 + 2*x^4 + 4*x^3 + x^2 + 4*x + 3
            sage: H = HyperellipticCurve(f)
            sage: J = H.jacobian()

        This example demonstrates that the ``fast`` algorithm is not
        necessarily surjective on the rational points of the Jacobian::

            sage: JH = J.point_homset()
            sage: len(set(JH.random_element(fast=True) for _ in range(300)))
            8
            sage: len(set(JH.random_element(fast=False) for _ in range(300)))
            16
            sage: J.order()
            16

        TESTS:

        Make sure the non-``fast`` method also works over non-prime fields::

            sage: K.<z> = GF(4)
            sage: R.<x> = K[]
            sage: H = HyperellipticCurve(x^5 + z*x + 1, x^3 + x + 1)
            sage: J = H.jacobian()
            sage: all(J.random_element() in J for _ in range(20))
            True
        """
        if not isinstance(self.base_ring(), FiniteField_generic):
            raise NotImplementedError("random element of Jacobian is only implemented over finite fields")

        if fast:
            return self._random_element_rational(*args, **kwargs)
        return self._random_element_cover(*args, **kwargs)

    def points(self):
        r"""
        Return all points on this Jacobian `J(K)`.

        .. WARNING::

            This code is not efficient at all.

        EXAMPLES::

            sage: R.<x> = GF(3)[]
            sage: H = HyperellipticCurve(x^7 + 2*x + 1)
            sage: J3 = H.jacobian()(GF(3))
            sage: Pts = J3.points()
            sage: len(Pts)
            94
            sage: Pts[10]
            (x^2 + 2, x)
            sage: Pts[-1]
            (x^3 + 2*x^2 + 2*x + 1, 1)

        TESTS:

        The function also works in the split and inert cases.

            sage: R.<x> = GF(3)[]
            sage: H = HyperellipticCurve(x^8 + x + 2)
            sage: H.is_split()
            True
            sage: J3 = H.jacobian()(GF(3))
            sage: Pts = J3.points()
            sage: len(Pts)
            35

            sage: H = HyperellipticCurve(2*x^8 + 2*x + 1)
            sage: H.is_inert()
            True
            sage: J3 = H.jacobian()(GF(3))
            sage: Pts = J3.points(); len(Pts)
            29
        """
        H = self.extended_curve()
        R = H.polynomial_ring()
        g = H.genus()

        # TODO: after `monic` argument is added, use it
        ss = []
        for u in R.polynomials(max_degree=g):
            if u.is_monic():
                for P in self.lift_u(u, all=True):
                    # UGLY HACK: it keeps overcounting 0 without this...
                    # failing example: y^2 = x^5 + x over F_5
                    if not u.is_one() and list(P)[:2] == [1, 0]:
                        continue
                    ss.append(P)

        if H.is_ramified() or H.is_split():
            assert len(ss) == self.order()
            return ss

        # TODO: remove this
        # failing example: y^2 = 2x^6 + 1 over F_5
        ss = sorted(set(ss))
        assert len(ss) == self.order()
        return ss

    rational_points = points

    @cached_method
    def abelian_group(self):
        r"""
        Return the group of rational points on this Jacobian as an
        :class:`~sage.groups.additive_abelian.additive_abelian_wrapper.AdditiveAbelianGroupWrapper`
        object.

        EXAMPLES::

            sage: x = polygen(GF(419^2))
            sage: C = HyperellipticCurve(x^4 + x - 1)
            sage: C.is_split()
            True
            sage: C.jacobian().abelian_group()
            Additive abelian group isomorphic to Z/25193 + Z/7
              embedded in Abelian group of points over Finite Field in z2 of size 419^2
                on Jacobian of Hyperelliptic Curve over Finite Field in z2 of size 419^2 defined by y^2 = x^4 + x + 418

        ::

            sage: x = polygen(GF(419))
            sage: C = HyperellipticCurve(x^5 + x)
            sage: C.is_ramified()
            True
            sage: C.jacobian().abelian_group()
            Additive abelian group isomorphic to Z/29346 + Z/6
              embedded in Abelian group of points over Finite Field of size 419
                on Jacobian of Hyperelliptic Curve over Finite Field of size 419 defined by y^2 = x^5 + x

        ::

            sage: x = polygen(GF(419))
            sage: C = HyperellipticCurve(-x^6 + x - 3)
            sage: C.is_inert()
            True
            sage: C.jacobian().abelian_group()
            Additive abelian group isomorphic to Z/174078
              embedded in Abelian group of points over Finite Field of size 419
                on Jacobian of Hyperelliptic Curve over Finite Field of size 419 defined by y^2 = 418*x^6 + x + 416

        ::

            sage: x = polygen(GF(419))
            sage: C = HyperellipticCurve(11*x^6 + x)
            sage: C.is_inert()
            True
            sage: C.jacobian().abelian_group()
            Additive abelian group isomorphic to Z/420 + Z/420
              embedded in Abelian group of points over Finite Field of size 419
                on Jacobian of Hyperelliptic Curve over Finite Field of size 419 defined by y^2 = 11*x^6 + x

        ::

            sage: x = polygen(GF(419))
            sage: C = HyperellipticCurve(x^7 - x)
            sage: C.is_ramified()
            True
            sage: C.jacobian().abelian_group()
            Additive abelian group isomorphic to Z/420 + Z/420 + Z/210 + Z/2
              embedded in Abelian group of points over Finite Field of size 419
                on Jacobian of Hyperelliptic Curve over Finite Field of size 419 defined by y^2 = x^7 + 418*x

        ::

            sage: x = polygen(GF(419))
            sage: C = HyperellipticCurve(x^8 + x)
            sage: C.is_split()
            True
            sage: C.jacobian().abelian_group()
            Additive abelian group isomorphic to Z/420 + Z/420 + Z/420
              embedded in Abelian group of points over Finite Field of size 419
                on Jacobian of Hyperelliptic Curve over Finite Field of size 419 defined by y^2 = x^8 + x
        """
        n = self.order()
        g = self.curve().genus()
        from sage.groups.additive_abelian.additive_abelian_wrapper import expand_basis, AdditiveAbelianGroupWrapper
        gens, ords = [], []
        for fast in (True, False):
            for _ in range(99 * g):
                assert len(ords) <= 2 * g
                order = product(ords)
                assert order.divides(n)
                if order == n:
                    return AdditiveAbelianGroupWrapper(self, gens, ords)
                D = self.random_element(fast=fast)
                gens, ords = expand_basis(gens, D, ords)
        raise RuntimeError('very unlikely event, or (more likely) bug in HyperellipticJacobianHomset.abelian_group()')
