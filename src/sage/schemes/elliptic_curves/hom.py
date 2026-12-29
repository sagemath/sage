"""
Elliptic-curve morphisms

This class serves as a common parent for various specializations of
morphisms between elliptic curves, with the aim of providing a common
interface regardless of implementation details.

Current implementations of elliptic-curve morphisms (child classes):

- :class:`~sage.schemes.elliptic_curves.ell_curve_isogeny.EllipticCurveIsogeny`
- :class:`~sage.schemes.elliptic_curves.weierstrass_morphism.WeierstrassIsomorphism`
- :class:`~sage.schemes.elliptic_curves.hom_composite.EllipticCurveHom_composite`
- :class:`~sage.schemes.elliptic_curves.hom_sum.EllipticCurveHom_sum`
- :class:`~sage.schemes.elliptic_curves.hom_scalar.EllipticCurveHom_scalar`
- :class:`~sage.schemes.elliptic_curves.hom_frobenius.EllipticCurveHom_frobenius`
- :class:`~sage.schemes.elliptic_curves.hom_velusqrt.EllipticCurveHom_velusqrt`
- :class:`~sage.schemes.elliptic_curves.hom_fractional.EllipticCurveHom_fractional`

AUTHORS:

- See authors of :class:`EllipticCurveIsogeny`. Some of the code
  in this class was lifted from there.

- Lorenz Panny (2021): Refactor isogenies and isomorphisms into
  the common :class:`EllipticCurveHom` interface.

- Lorenz Panny (2022): :meth:`~EllipticCurveHom.matrix_on_subgroup`

- Lorenz Panny (2023): :meth:`~EllipticCurveHom.trace`, :meth:`~EllipticCurveHom.characteristic_polynomial`

- Lorenz Panny (2026): :meth:`~EllipticCurveHom.kernel_subgroup`, :meth:`~EllipticCurveHom.kernel_gens`
"""
import operator

from sage.arith.misc import integer_floor
from sage.categories.map import Map
from sage.categories.morphism import Morphism
from sage.misc.lazy_import import lazy_import
from sage.misc.cachefunc import cached_method
from sage.rings.finite_rings import finite_field_base
from sage.rings.integer_ring import ZZ
from sage.structure.element import coercion_model, parent
from sage.structure.richcmp import op_EQ, op_NE, richcmp, richcmp_not_equal
from sage.rings.number_field import number_field_base

lazy_import('sage.schemes.elliptic_curves', 'weierstrass_morphism', as_='wm')


class EllipticCurveHom(Morphism):
    """
    Base class for elliptic-curve morphisms.
    """
    def __init__(self, *args, **kwds):
        r"""
        Constructor for elliptic-curve morphisms.

        EXAMPLES::

            sage: E = EllipticCurve(GF(257^2), [5,5])
            sage: P = E.lift_x(1)
            sage: E.isogeny(P)                        # indirect doctest
            Isogeny of degree 127 from Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field in z2 of size 257^2 to Elliptic Curve defined by y^2 = x^3 + 151*x + 22 over Finite Field in z2 of size 257^2
            sage: E.isogeny(P, codomain=EllipticCurve(GF(257^2), [3,-30]), algorithm='factored')  # indirect doctest
            Composite morphism of degree 127 = 127*1:
              From: Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field in z2 of size 257^2
              To:   Elliptic Curve defined by y^2 = x^3 + 3*x + 227 over Finite Field in z2 of size 257^2
            sage: E.isogeny(P, algorithm='velusqrt')  # indirect doctest
            Elliptic-curve isogeny (using square-root Vélu) of degree 127:
              From: Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field in z2 of size 257^2
              To:   Elliptic Curve defined by y^2 = x^3 + 119*x + 231 over Finite Field in z2 of size 257^2
            sage: E.montgomery_model(morphism=True)   # indirect doctest
            (Elliptic Curve defined by y^2 = x^3 + (199*z2+73)*x^2 + x over Finite Field in z2 of size 257^2,
             Elliptic-curve morphism:
               From: Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field in z2 of size 257^2
               To:   Elliptic Curve defined by y^2 = x^3 + (199*z2+73)*x^2 + x over Finite Field in z2 of size 257^2
               Via:  (u,r,s,t) = (88*z2 + 253, 208*z2 + 90, 0, 0))
        """
        super().__init__(*args, **kwds)

        # Over finite fields, isogenous curves have the same number of
        # rational points, hence we copy over the cached curve orders.
        if isinstance(self.base_ring(), finite_field_base.FiniteField) and self.degree():
            self._codomain._fetch_cached_order(self._domain)
            self._domain._fetch_cached_order(self._codomain)

    def _repr_type(self):
        r"""
        Return a textual representation of what kind of morphism
        this is. Used by :meth:`Morphism._repr_`.

        TESTS::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: EllipticCurveHom._repr_type(None)
            'Elliptic-curve'
        """
        return 'Elliptic-curve'

    @staticmethod
    def _composition_impl(left, right):
        r"""
        Called by :meth:`_composition_`.

        TESTS::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: EllipticCurveHom._composition_impl(None, None)
            NotImplemented
        """
        return NotImplemented

    def _composition_(self, other, homset):
        r"""
        Return the composition of this elliptic-curve morphism
        with another elliptic-curve morphism.

        EXAMPLES::

            sage: E1 = EllipticCurve(GF(19), [1,0])
            sage: phi = E1.isogeny(E1(0,0))
            sage: E2 = phi.codomain()
            sage: iso = E2.change_weierstrass_model(5,0,0,0).isomorphism_to(E2)
            sage: ~iso * phi
            Isogeny of degree 2 from Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 19 to Elliptic Curve defined by y^2 = x^3 + 2*x over Finite Field of size 19
            sage: phi.dual() * phi
            Composite morphism of degree 4 = 2^2:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 19
              To:   Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 19
        """
        if not isinstance(self, EllipticCurveHom) or not isinstance(other, EllipticCurveHom):
            raise TypeError(f'cannot compose {type(self)} with {type(other)}')

        ret = self._composition_impl(self, other)

        if ret is NotImplemented:
            ret = other._composition_impl(self, other)

        if ret is NotImplemented:
            from sage.schemes.elliptic_curves.hom_composite import EllipticCurveHom_composite
            ret = EllipticCurveHom_composite.from_factors([other, self])

        return ret

    def __mul__(self, other):
        r"""
        Compose this elliptic-curve morphism with another map, or multiply
        it by a scalar (:issue:`42789`).

        When multiplying by an integer `n` (on the left or right), the result
        is the composition `[n] \circ \phi` of the scalar-multiplication
        endomorphism on the codomain curve with this morphism.

        .. NOTE::

            ``Map.__mul__`` raises a :class:`TypeError` for non-map
            operands, and raw Python integers cannot reach Sage's coercion
            framework, so ``__mul__`` and ``__rmul__`` delegate to it.
            The scalar logic lives in ``_acted_upon_``.

        EXAMPLES::

            sage: E = EllipticCurve(GF(419), [1, 0])
            sage: phi, _ = E.isogenies_prime_degree(3)
            sage: 5 * phi
            Composite morphism of degree 75 = 3*25:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 182*x + 64 over Finite Field of size 419
            sage: phi * 5
            Composite morphism of degree 75 = 3*25:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 182*x + 64 over Finite Field of size 419
            sage: 5 * phi == phi * 5 == 5r * phi == phi * 5r
            True

        Multiplying a scalar endomorphism by an integer simplifies directly
        to an :class:`~sage.schemes.elliptic_curves.hom_scalar.EllipticCurveHom_scalar`::

            sage: sc = E.scalar_multiplication(3)
            sage: 5 * sc
            Scalar-multiplication endomorphism [15] of Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
            sage: sc * 5
            Scalar-multiplication endomorphism [15] of Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419

        Multiplying two maps computes their composition::

            sage: phi.dual() * phi
            Composite morphism of degree 9 = 3^2:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419

        Multiplying by an incompatible type raises a :class:`TypeError`::

            sage: phi * "invalid"
            Traceback (most recent call last):
            ...
            TypeError: ...

        TESTS::

            sage: 5r * phi
            Composite morphism of degree 75 = 3*25:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 182*x + 64 over Finite Field of size 419
            sage: phi * 5r
            Composite morphism of degree 75 = 3*25:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 182*x + 64 over Finite Field of size 419
            sage: (5 * phi).degree()
            75
            sage: (-5) * phi
            Composite morphism of degree 75 = 3*25:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 182*x + 64 over Finite Field of size 419
            sage: ((-5) * phi).degree()
            75
            sage: 0 * phi
            Composite morphism of degree 0 = 3*0:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 182*x + 64 over Finite Field of size 419
            sage: (0 * phi).degree()
            0
            sage: "invalid" * phi
            Traceback (most recent call last):
            ...
            TypeError: ...
            sage: phi * (1/2)
            Traceback (most recent call last):
            ...
            TypeError: ...
            sage: (1/2) * phi
            Traceback (most recent call last):
            ...
            TypeError: ...
            sage: phi * 1.5
            Traceback (most recent call last):
            ...
            TypeError: ...
            sage: "x" * phi
            Traceback (most recent call last):
            ...
            TypeError: ...
            sage: GF(419)(5) * phi
            Traceback (most recent call last):
            ...
            TypeError: ...
            sage: Mod(5, 7) * phi
            Traceback (most recent call last):
            ...
            TypeError: ...
            sage: "5" * phi
            Traceback (most recent call last):
            ...
            TypeError: ...
            sage: 2.0 * phi
            Traceback (most recent call last):
            ...
            TypeError: ...
        """
        if isinstance(other, Map):
            return super().__mul__(other)
        return coercion_model.bin_op(self, other, operator.mul)

    def __rmul__(self, other):
        r"""
        Multiply this elliptic-curve morphism by a scalar on the left
        (:issue:`42789`).

        TESTS::

            sage: E = EllipticCurve(GF(419), [1, 0])
            sage: phi, _ = E.isogenies_prime_degree(3)
            sage: 5 * phi
            Composite morphism of degree 75 = 3*25:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 182*x + 64 over Finite Field of size 419
            sage: 5r * phi
            Composite morphism of degree 75 = 3*25:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 182*x + 64 over Finite Field of size 419
        """
        return coercion_model.bin_op(other, self, operator.mul)

    def _acted_upon_(self, scalar, self_on_left):
        r"""
        Implement the action of integers on elliptic-curve morphisms within
        Sage's coercion framework (:issue:`42789`).

        TESTS::

            sage: E = EllipticCurve(GF(419), [1, 0])
            sage: phi, _ = E.isogenies_prime_degree(3)
            sage: phi._acted_upon_(5, False)
            Composite morphism of degree 75 = 3*25:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 182*x + 64 over Finite Field of size 419
            sage: phi._acted_upon_(5, True)
            Composite morphism of degree 75 = 3*25:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 182*x + 64 over Finite Field of size 419
            sage: phi._acted_upon_("invalid", False) is None
            True
            sage: phi._acted_upon_(1/2, False) is None
            True
            sage: phi._acted_upon_(1.5, False) is None
            True
            sage: phi._acted_upon_(GF(419)(5), False) is None
            True
            sage: phi._acted_upon_(Mod(5, 7), False) is None
            True
            sage: phi._acted_upon_("5", False) is None
            True
            sage: phi._acted_upon_(2.0, False) is None
            True
        """
        try:
            if not ZZ.has_coerce_map_from(parent(scalar)):
                return None
            n = ZZ(scalar)
        except (TypeError, ValueError):
            return None
        return self.codomain().scalar_multiplication(n) * self

    def _add_(self, other):
        r"""
        Add two :class:`EllipticCurveHom` objects by constructing a
        formal :class:`EllipticCurveHom_sum`.

        EXAMPLES::

            sage: E = EllipticCurve(GF(101), [5,5])
            sage: phi = E.isogenies_prime_degree(7)[0]
            sage: phi + phi  # indirect doctest
            Sum morphism:
              From: Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field of size 101
              To:   Elliptic Curve defined by y^2 = x^3 + 29*x + 51 over Finite Field of size 101
              Via:  (Isogeny of degree 7 from Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field of size 101 to Elliptic Curve defined by y^2 = x^3 + 29*x + 51 over Finite Field of size 101, Isogeny of degree 7 from Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field of size 101 to Elliptic Curve defined by y^2 = x^3 + 29*x + 51 over Finite Field of size 101)
        """
        from sage.schemes.elliptic_curves.hom_sum import EllipticCurveHom_sum
        phis = []
        if isinstance(self, EllipticCurveHom_sum):
            phis += self.summands()
        else:
            phis.append(self)
        if isinstance(other, EllipticCurveHom_sum):
            phis += other.summands()
        else:
            phis.append(other)

        #TODO should probably try to simplify some more?

        assert other.domain() == self.domain() and other.codomain() == self.codomain()
        return EllipticCurveHom_sum(phis, domain=self.domain(), codomain=self.codomain())

    def _sub_(self, other):
        r"""
        Subtract two :class:`EllipticCurveHom` objects by negating
        and constructing a formal :class:`EllipticCurveHom_sum`.

        EXAMPLES::

            sage: E = EllipticCurve(GF(101), [5,5])
            sage: phi = E.isogenies_prime_degree(7)[0]
            sage: phi - phi  # indirect doctest
            Sum morphism:
              From: Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field of size 101
              To:   Elliptic Curve defined by y^2 = x^3 + 29*x + 51 over Finite Field of size 101
              Via:  (Isogeny of degree 7 from Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field of size 101 to Elliptic Curve defined by y^2 = x^3 + 29*x + 51 over Finite Field of size 101, Isogeny of degree 7 from Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field of size 101 to Elliptic Curve defined by y^2 = x^3 + 29*x + 51 over Finite Field of size 101)
        """
        return self + (-other)

    @staticmethod
    def _comparison_impl(left, right, op):
        r"""
        Called by :meth:`_richcmp_`.

        TESTS::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: EllipticCurveHom._comparison_impl(None, None, None)
            NotImplemented
        """
        return NotImplemented

    def _richcmp_(self, other, op):
        r"""
        Compare :class:`EllipticCurveHom` objects.

        ALGORITHM:

        The method first makes sure that domain, codomain and degree match.
        Then, it determines if there is a specialized comparison method by
        trying :meth:`_comparison_impl` on either input. If not, it falls
        back to comparing :meth:`rational_maps`.

        EXAMPLES::

            sage: # needs database_cremona_mini_ellcurve
            sage: E = EllipticCurve(QQ, [0,0,0,1,0])
            sage: phi_v = EllipticCurveIsogeny(E, E((0,0)))
            sage: phi_k = EllipticCurveIsogeny(E, [0,1])
            sage: phi_k == phi_v
            True
            sage: E_F17 = EllipticCurve(GF(17), [0,0,0,1,0])
            sage: phi_p = EllipticCurveIsogeny(E_F17, [0,1])
            sage: phi_p == phi_v
            False
            sage: E = EllipticCurve('11a1')
            sage: phi = E.isogeny(E(5,5))
            sage: phi == phi
            True
            sage: phi == -phi
            False
            sage: psi = E.isogeny(phi.kernel_polynomial())
            sage: phi == psi
            True
            sage: phi.dual() == psi.dual()
            True

        ::

            sage: from sage.schemes.elliptic_curves.weierstrass_morphism import WeierstrassIsomorphism, identity_morphism
            sage: E = EllipticCurve([9,9])
            sage: F = E.change_ring(GF(71))
            sage: wE = identity_morphism(E)
            sage: wF = identity_morphism(F)
            sage: mE = E.scalar_multiplication(1)
            sage: mE == wE
            True
            sage: [a == wF for a in (wE,mE)]
            [False, False]

        .. SEEALSO::

            - :meth:`_comparison_impl`
            - :func:`compare_via_evaluation`
        """
        if not isinstance(self, EllipticCurveHom) or not isinstance(other, EllipticCurveHom):
            raise TypeError(f'cannot compare {type(self)} to {type(other)}')

        if op == op_NE:
            return not self._richcmp_(other, op_EQ)

        # We first compare domain, codomain, and degree; cf. Issue #11327

        lx, rx = self.domain(), other.domain()
        if lx != rx:
            return richcmp_not_equal(lx, rx, op)

        lx, rx = self.codomain(), other.codomain()
        if lx != rx:
            return richcmp_not_equal(lx, rx, op)

        lx, rx = self.degree(), other.degree()
        if lx != rx:
            return richcmp_not_equal(lx, rx, op)

        # Check the Weierstraß scaling factor, too (should be fast)

        if op == op_EQ or op == op_NE:
            lx, rx = self.scaling_factor(), other.scaling_factor()
            if lx != rx:
                return richcmp_not_equal(lx, rx, op)

        # Do self or other have specialized comparison methods?

        ret = self._comparison_impl(self, other, op)
        if ret is not NotImplemented:
            return ret

        ret = other._comparison_impl(self, other, op)
        if ret is not NotImplemented:
            return ret

        # If not, fall back to comparing rational maps; cf. Issue #11327

        return richcmp(self.rational_maps(), other.rational_maps(), op)

    def degree(self):
        r"""
        Return the degree of this elliptic-curve morphism.

        EXAMPLES::

            sage: E = EllipticCurve(QQ, [0,0,0,1,0])
            sage: phi = EllipticCurveIsogeny(E, E((0,0)))
            sage: phi.degree()
            2
            sage: phi = EllipticCurveIsogeny(E, [0,1,0,1])
            sage: phi.degree()
            4

            sage: E = EllipticCurve(GF(31), [1,0,0,1,2])
            sage: phi = EllipticCurveIsogeny(E, [17, 1])
            sage: phi.degree()
            3

        Degrees are multiplicative, so the degree of a composite isogeny
        is the product of the degrees of the individual factors::

            sage: from sage.schemes.elliptic_curves.hom_composite import EllipticCurveHom_composite
            sage: E = EllipticCurve(GF(419), [1,0])
            sage: P, = E.gens()
            sage: phi = EllipticCurveHom_composite(E, P+P)
            sage: phi.degree()
            210
            sage: phi.degree() == prod(f.degree() for f in phi.factors())
            True

        Isomorphisms always have degree `1` by definition::

            sage: E1 = EllipticCurve([1,2,3,4,5])
            sage: E2 = EllipticCurve_from_j(E1.j_invariant())
            sage: E1.isomorphism_to(E2).degree()
            1

        TESTS::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: EllipticCurveHom.degree(None)
            Traceback (most recent call last):
            ...
            NotImplementedError: ...
        """
        try:
            return self._degree
        except AttributeError:
            raise NotImplementedError('children must implement')

    @cached_method
    def trace(self):
        r"""
        Return the trace of this elliptic-curve morphism, which must
        be an endomorphism.

        ALGORITHM: :func:`compute_trace_generic`

        EXAMPLES::

            sage: E = EllipticCurve(QQ, [42, 42])
            sage: m5 = E.scalar_multiplication(5)
            sage: m5.trace()
            10

        ::

            sage: E = EllipticCurve(GF(71^2), [45, 45])
            sage: P = E.lift_x(27)
            sage: P.order()
            71
            sage: tau = E.isogeny(P, codomain=E)
            sage: tau.trace()
            1

        TESTS:

        Make sure the cached value of the trace is not accidentally
        copied on composition with automorphisms::

            sage: aut = E.automorphisms()[1]  # [-1]
            sage: (aut * tau).trace()
            -1

        It also works for more complicated :class:`EllipticCurveHom`
        children::

            sage: tau = E.isogeny(P, codomain=E, algorithm='velusqrt')
            sage: tau.trace()
            1

        Check that negation commutes with taking the trace::

            sage: (-tau).trace()
            -1

        The trace is only defined for endomorphisms. If this method is called
        on an isogeny that is not an endomorphism a ``ValueError`` will be raised.
        The elliptic curve below does not have CM and the isogeny phi is of
        degree 2, hence it is not an endomorphism::

            sage: E = EllipticCurve([17,42])
            sage: phi =  E.isogenies_prime_degree()[0]
            sage: phi.trace()
            Traceback (most recent call last):
            ...
            ValueError: trace only makes sense for endomorphisms
        """
        F = self.domain().base_field()
        if F.characteristic().is_zero():
            if self.domain() != self.codomain():
                raise ValueError('trace only makes sense for endomorphisms')
            d = self.degree()
            s = self.scaling_factor()
            return ZZ(s + d/s)
        return compute_trace_generic(self)

    def trace_pairing(self, psi):
        r"""
        Return the integer `\deg(\phi+\psi) - \deg(\phi) - \deg(\psi)`
        where `\phi` is this elliptic-curve morphism and `\psi`
        is another elliptic-curve morphism *between the same pair
        of elliptic curves*.

        This map defines a symmetric positive definite bilinear form
        on `\mathrm{Hom}(E, E')` with values in `\ZZ`.

        EXAMPLES::

            sage: p = 0xc8f9
            sage: GF((p, 2)).inject_variables()
            Defining z2
            sage: x = polygen(GF((p, 2)))
            sage: E = EllipticCurve([9931*z2 + 48137, 50831*z2 + 23876])
            sage: K_phi = E.lift_x(51312*z2 + 41070)
            sage: K_psi = E.lift_x(44298*z2 + 37360)
            sage: K_phi.order(), K_psi.order()
            (50, 35)
            sage: phi = E.isogeny(K_phi, algorithm='factored')
            sage: psi = E.isogeny(K_psi, algorithm='factored', codomain=phi.codomain())
            sage: phi.trace_pairing(psi)
            -9
            sage: psi.trace_pairing(phi)
            -9
            sage: {(phi.dual() * psi).trace(), (phi * psi.dual()).trace(),
            ....:  (psi.dual() * phi).trace(), (psi * phi.dual()).trace()}
            {-9}

        TESTS::

            sage: psi = E.isogeny(K_psi)
            sage: psi.codomain() == phi.codomain()
            False
            sage: phi.trace_pairing(psi)
            Traceback (most recent call last):
            ...
            ValueError: given morphism must have the same domain and codomain as this morphism

        ALGORITHM: Thin wrapper around :meth:`dual` and :meth:`trace`.
        """
        if self.parent() != psi.parent():
            raise ValueError('given morphism must have the same domain and codomain as this morphism')
        if self.degree() < psi.degree():
            pair = self.dual() * psi
        else:
            pair = self * psi.dual()
        return pair.trace()

    def characteristic_polynomial(self):
        r"""
        Return the characteristic polynomial of this elliptic-curve
        morphism, which must be an endomorphism.

        .. SEEALSO::

            - :meth:`degree`
            - :meth:`trace`

        EXAMPLES::

            sage: E = EllipticCurve(QQ, [42, 42])
            sage: m5 = E.scalar_multiplication(5)
            sage: m5.characteristic_polynomial()
            x^2 - 10*x + 25

        ::

            sage: E = EllipticCurve(GF(71), [42, 42])
            sage: pi = E.frobenius_endomorphism()
            sage: pi.characteristic_polynomial()
            x^2 - 8*x + 71
            sage: E.frobenius().charpoly()
            x^2 - 8*x + 71

        TESTS::

            sage: m5.characteristic_polynomial().parent()
            Univariate Polynomial Ring in x over Integer Ring
            sage: pi.characteristic_polynomial().parent()
            Univariate Polynomial Ring in x over Integer Ring
        """
        R = ZZ['x']
        return R([self.degree(), -self.trace(), 1])

    def kernel_polynomial(self):
        r"""
        Return the kernel polynomial of this elliptic-curve morphism.

        Implemented by child classes. For examples, see:

        - :meth:`EllipticCurveIsogeny.kernel_polynomial`
        - :meth:`sage.schemes.elliptic_curves.weierstrass_morphism.WeierstrassIsomorphism.kernel_polynomial`
        - :meth:`sage.schemes.elliptic_curves.hom_composite.EllipticCurveHom_composite.kernel_polynomial`
        - :meth:`sage.schemes.elliptic_curves.hom_sum.EllipticCurveHom_sum.kernel_polynomial`
        - :meth:`sage.schemes.elliptic_curves.hom_scalar.EllipticCurveHom_scalar.kernel_polynomial`
        - :meth:`sage.schemes.elliptic_curves.hom_frobenius.EllipticCurveHom_frobenius.kernel_polynomial`
        - :meth:`sage.schemes.elliptic_curves.hom_velusqrt.EllipticCurveHom_velusqrt.kernel_polynomial`
        - :meth:`sage.schemes.elliptic_curves.hom_fractional.EllipticCurveHom_fractional.kernel_polynomial`

        TESTS::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: EllipticCurveHom.kernel_polynomial(None)
            Traceback (most recent call last):
            ...
            NotImplementedError: ...
        """
        raise NotImplementedError('children must implement')

    def kernel_points(self):
        """
        Return an iterator over the points in the kernel of this
        elliptic-curve morphism.

        EXAMPLES::

            sage: E.<P, Q> = EllipticCurve(GF(5^2), [1, 2, 3, 3, 1])
            sage: f = E.isogeny([P*3, Q*3])
            sage: set(f.kernel_points())
            {(0 : 1 : 0), (4 : 4 : 1), (2*z2 + 4 : 4*z2 + 4 : 1), (3*z2 + 1 : z2 + 3 : 1)}

        In the inseparable case::

            sage: E = EllipticCurve(GF(23), [1,1])
            sage: set(E.scalar_multiplication(23).kernel_points())
            {(0 : 1 : 0)}

        Check that the result is consistent with
        :meth:`~sage.schemes.elliptic_curves.ell_point.EllipticCurvePoint_field.division_points`::

            sage: set(E.scalar_multiplication(4).kernel_points()) == set(E(0).division_points(4))
            True
        """
        E = self.domain()
        yield E.zero()
        for x in self.kernel_polynomial().roots(multiplicities=False):
            yield from E.lift_x(x, all=True)

    def kernel_subgroup(self, *, extend=False, algorithm=None):
        r"""
        Return the kernel subgroup of this isogeny as an
        :class:`AdditiveAbelianGroupWrapper`.

        If ``extend`` is set to ``False`` (the default)
        and the subgroup does not consist of points defined
        over the base field, a :class:`ValueError` is raised.

        INPUT:

        - ``extend`` -- boolean (default: ``False``);
          whether or not to extend the base field as necessary
          to find all kernel points.

        - ``algorithm`` -- string (optional); must be
          one of the following:

          * ``"kerpoly"`` -- works in general
          * ``"structure"`` -- works for finite base fields

        ALGORITHM:

        If ``algorithm`` is ``"kerpoly"``: Factor the kernel
        polynomial to find points in the kernel until they
        generate a large enough subgroup.

        If ``algorithm`` is ``"structure"``: Determine a
        set of independent generators of either the group
        of *rational* `n`-torsion points (if ``extend`` is
        ``False``), or of the (full) `n`-torsion subgroup,
        where `n` is the degree of this isogeny, and compute
        the kernel using :meth:`matrix_on_subgroup` combined
        with linear algebra.

        If no algorithm is specified, this method selects
        the most suitable algorithm automatically.

        EXAMPLES::

            sage: E0 = EllipticCurve(GF(419^2), [1,0])
            sage: P,Q = E0.torsion_basis(7)
            sage: phi = E0.isogeny(P)
            sage: E1 = phi.codomain()
            sage: psi = E1.isogeny(phi(Q))
            sage: (psi * phi).kernel_subgroup()
            Additive abelian group isomorphic to Z/7 + Z/7
             embedded in Abelian group of points
              on Elliptic Curve defined by y^2 = x^3 + x
               over Finite Field in z2 of size 419^2

        ::

            sage: E0 = EllipticCurve(GF(419^2), [1,0])
            sage: P,Q = E0.torsion_basis(5)
            sage: phi = E0.isogeny(P)
            sage: E1 = phi.codomain()
            sage: T1 = (elt.element() for elt in E1.torsion_subgroup(5))
            sage: R = next(pt for pt in T1 if not pt.weil_pairing(phi(Q), 5).is_one())
            sage: chi = E1.isogeny(R)
            sage: (chi * phi).kernel_subgroup()
            Traceback (most recent call last):
            ...
            ValueError: kernel subgroup has no generating points over the base field
            sage: (chi * phi).kernel_subgroup(extend=True)
            Additive abelian group isomorphic to Z/25
              embedded in Abelian group of points on Elliptic Curve defined by y^2 = x^3 + x
                over Finite Field in t of size 419^10

        ::

            sage: E = EllipticCurve(GF(101^7), [5,5])
            sage: pi = E.frobenius_endomorphism(); pi
            Frobenius endomorphism of degree 107213535210701 = 101^7:
              From: Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field in z7 of size 101^7
              To:   Elliptic Curve defined by y^2 = x^3 + 5*x + 5 over Finite Field in z7 of size 101^7
            sage: pi.kernel_subgroup()
            Trivial group
              embedded in Abelian group of points on Elliptic Curve defined by y^2 = x^3 + 5*x + 5
                over Finite Field in z7 of size 101^7

        We can check that the (now proven insecure) key exchange "SIDH" works::

            sage: a, b = 91, 57
            sage: p = 2^a * 3^b - 1
            sage: F.<i> = GF((p,2), modulus=[1,0,1])
            sage: E = EllipticCurve(F, [1,0])
            sage: E.set_order((p + 1)^2)
            sage: P2, Q2 = E.torsion_basis(2^a)
            sage: P3, Q3 = E.torsion_basis(3^b)
            sage: K2 = P2 + randrange(2^a) * Q2; K2.set_order(2^a)
            sage: K3 = P3 + randrange(3^b) * Q3; K3.set_order(3^b)
            sage: phi2 = E.isogeny(K2); E2 = phi2.codomain()
            sage: phi3 = E.isogeny(K3); E3 = phi3.codomain()
            sage: psi2 = E3.isogeny(phi3(K2))
            sage: psi3 = E2.isogeny(phi2(K3))
            sage: ker23 = (psi3 * phi2).kernel_subgroup()
            sage: [d.factor() for d in ker23.invariants()]
            [2^91 * 3^57]
            sage: ker32 = (psi2 * phi3).kernel_subgroup()
            sage: [d.factor() for d in ker32.invariants()]
            [2^91 * 3^57]
            sage: ker23 == ker32
            True

        TESTS:

        Make sure :issue:`42047` is fixed::

            sage: E = EllipticCurve(GF(2), [1,0,0,0,1])
            sage: x = polygen(GF(2))
            sage: phi = E.isogeny(x^3 + x^2 + 1)
            sage: phi.kernel_subgroup(extend=True)
            Additive abelian group isomorphic to Z/7
              embedded in Abelian group of points on Elliptic Curve defined by y^2 + x*y = x^3 + 1
                over Finite Field in t of size 2^42

        Make sure :issue:`42506` is fixed; the ``'kerpoly'`` algorithm used to
        fail immediately with a :exc:`NameError`::

            sage: E = EllipticCurve(QQ, [0, 0, 0, -1, 0])
            sage: phi = E.isogeny(E(0, 0))
            sage: phi.kernel_subgroup(algorithm='kerpoly').invariants()
            (2,)

        When the `y`-coordinate of a root only exists over a further extension
        `L`, both the points found so far and the roots not yet processed must
        be mapped into `L`.  Here that extension is needed for the very first
        root, so no point has been accumulated yet::

            sage: E = EllipticCurve(QQ, [0, 0, 0, 0, 2])
            sage: x = polygen(QQ)
            sage: phi = E.isogeny(x)
            sage: G = (phi.dual() * phi).kernel_subgroup(extend=True, algorithm='kerpoly')
            sage: G.invariants()
            (3, 3)

        Here it is needed only after a `2`-torsion point has been accumulated,
        so the points found so far really do have to be remapped::

            sage: E = EllipticCurve(GF(11), [0, 1])
            sage: phi3 = E.isogenies_prime_degree(3)[1]
            sage: phi2 = phi3.codomain().isogenies_prime_degree(2)[0]
            sage: G = (phi2 * phi3).kernel_subgroup(extend=True, algorithm='kerpoly')
            sage: G.invariants()
            (6,)
            sage: G.universe()
            Abelian group of points on Elliptic Curve defined by y^2 = x^3 + 1
             over Finite Field in v of size 11^2
        """
        if algorithm is None:
            if self.domain().base_ring().is_finite():
                algorithm = 'structure'
            else:
                algorithm = 'kerpoly'

        from sage.groups.additive_abelian.additive_abelian_wrapper import AdditiveAbelianGroupWrapper

        #TODO: a specialized implementation for EllipticCurveHom_composite might be beneficial
        #TODO: a specialized implementation for EllipticCurveHom_fractional might be beneficial

        try:
            return AdditiveAbelianGroupWrapper.from_generators(self.__EllipticCurveIsogeny_kernel_list)
        except AttributeError:
            pass

        if self.separable_degree().is_one():
            # purely inseparable
            return AdditiveAbelianGroupWrapper(self.domain().point_homset(), [], [])

        if algorithm == 'structure':
            n = self.separable_degree()
            T1 = self.domain().torsion_subgroup(n, extend=extend)
            F = T1.universe().codomain().base_field()
            T2 = self.codomain().change_ring(F).torsion_subgroup(n)

            if T1.order().is_one():
                raise ValueError('kernel subgroup has no generating points over the base field')

            Ps = [g.element() for g in T1.gens()]
            imPs = [self._eval(P) for P in Ps]
            o = T2.exponent()
            for imP in imPs:
                imP.set_order(multiple=o)
            if len(T2.invariants()) == 1:
                R, = (g.element() for g in T2.gens())
                mylog = lambda pt: (pt.log(R),)
            else:
                R, S = (g.element() for g in T2.gens())
                mylog = lambda pt: pt.log([R,S])

            from sage.matrix.constructor import matrix
            from sage.matrix.special import diagonal_matrix
            M = matrix(ZZ, map(mylog, imPs)).stack(diagonal_matrix([elt.order() for elt in T2.gens()]))
            K = M.left_kernel_matrix()[:,:len(Ps)]

            V = K.row_space(ZZ) / diagonal_matrix([P.order() for P in Ps]).row_space(ZZ)
            G = [g.lift() for g in V.gens()]

            gens = []
            for s, row in zip(V.invariants(), G):
                if s.is_one():
                    continue
                Q = sum(c * P for c,P in zip(row, Ps))
                assert not self._eval(Q)
                Q.set_order(s)
                gens.append(Q)

            A = AdditiveAbelianGroupWrapper(T1.universe(), gens, [pt._order for pt in gens])
            assert A.order().divides(self.separable_degree())
            if A.order() != self.separable_degree():
                raise ValueError('kernel subgroup has no generating points over the base field')
            return A

        if algorithm != 'kerpoly':
            raise ValueError(f"invalid algorithm {algorithm}")

        E = self.domain()
        f = self.kernel_polynomial()

        pts = []

        if not extend:
            for x in f.roots(multiplicities=False):
                try:
                    pts.append(E.lift_x(x))
                except ValueError:
                    continue
                A = AdditiveAbelianGroupWrapper.from_generators(pts)
                pts = [g.element() for g in A.gens()]
                if A.order() == self.separable_degree():
                    return A
            raise ValueError('kernel subgroup has no generating points over the base field')

        _, to_K = f.splitting_field('u', map=True)
        EE = E.change_ring(to_K)

        roots = f.change_ring(to_K).roots(multiplicities=False)
        while roots:
            x = roots.pop(0)
            h = EE.defining_polynomial()(x=x, z=1).univariate_polynomial()
            try:
                y = h.any_root()
            except ValueError:
                L, to_L = h.splitting_field('v', map=True)
                EE = EE.change_ring(to_L)
                # everything computed so far still lives over the old field
                pts = [P.change_ring(to_L) for P in pts]
                x = to_L(x)
                roots = [to_L(r) for r in roots]
                y = h.change_ring(to_L).any_root()
            pts.append(EE(x, y))

            A = AdditiveAbelianGroupWrapper.from_generators(pts)
            pts = [g.element() for g in A.gens()]
            if A.order() == self.separable_degree():
                break

        return A

    def kernel_gens(self, **kwds):
        r"""
        Return a list of points which generate the kernel subgroup
        of this isogeny.

        ALGORITHM: Returns the kernel generators given at construction
        time if available; otherwise a thin convenience wrapper around
        :meth:`kernel_subgroup`.

        EXAMPLES::

            sage: E = EllipticCurve(GF(419^2), [1,0])
            sage: iota = E.automorphisms()[-1]
            sage: pi = E.frobenius_isogeny()
            sage: endo = 3 + iota
            sage: endo.characteristic_polynomial()
            x^2 - 6*x + 10
            sage: P, = endo.kernel_gens()
            sage: P.order()
            10
            sage: (3 + iota)(P)
            (0 : 1 : 0)

        ::

            sage: endo = 4 + iota
            sage: endo.characteristic_polynomial()
            x^2 - 8*x + 17
            sage: P, = endo.kernel_gens(extend=True)
            sage: P.order()
            17
            sage: (4 + iota)._eval(P)
            (0 : 1 : 0)

        TESTS::

            sage: F.<i> = GF((2^127-1, 2), modulus=[1,0,1])
            sage: E0 = EllipticCurve(F, [1,0])
            sage: E0.abelian_group()
            Additive abelian group isomorphic to Z/170141183460469231731687303715884105728 + Z/170141183460469231731687303715884105728
              embedded in Abelian group of points on Elliptic Curve defined by y^2 = x^3 + x
                over Finite Field in i of size 170141183460469231731687303715884105727^2
            sage: phi = E0.identity_morphism()
            sage: for _ in range(99):
            ....:     phi = choice(phi.codomain().isogenies_prime_degree(2)) * phi
            sage: assert phi.kernel_subgroup().order() == 2^99
            sage: ker = phi.kernel_gens()
            sage: assert E0.isogeny(ker) == phi

        ::

            sage: p = random_prime(50)
            sage: q = p^randrange(1,4)
            sage: E = choice(EllipticCurve(j=GF(q).random_element()).twists())
            sage: while True:
            ....:     l = random_prime(20)
            ....:     if l == p:
            ....:         continue
            ....:     try:
            ....:         phi = choice(E.isogenies_prime_degree(l))
            ....:     except IndexError:
            ....:         continue
            ....:     break
            sage: ker = phi.kernel_subgroup(extend=True)
            sage: ker.order() == l
            True
            sage: P, = phi.kernel_gens(extend=True)
            sage: phi._eval(P)
            (0 : 1 : 0)
            sage: h = E.kernel_polynomial_from_point(P)
            sage: h == phi.kernel_polynomial()
            True
        """
        if not hasattr(self, '_kernel_gens'):
            self._kernel_gens = tuple(g.element() for g in self.kernel_subgroup(**kwds).gens())
        return list(self._kernel_gens)

    def dual(self, algorithm=None):
        r"""
        Return the dual of this elliptic-curve morphism.

        Implemented by child classes. For examples, see:

        - :meth:`EllipticCurveIsogeny.dual`
        - :meth:`sage.schemes.elliptic_curves.weierstrass_morphism.WeierstrassIsomorphism.dual`
        - :meth:`sage.schemes.elliptic_curves.hom_composite.EllipticCurveHom_composite.dual`
        - :meth:`sage.schemes.elliptic_curves.hom_sum.EllipticCurveHom_sum.dual`
        - :meth:`sage.schemes.elliptic_curves.hom_scalar.EllipticCurveHom_scalar.dual`
        - :meth:`sage.schemes.elliptic_curves.hom_frobenius.EllipticCurveHom_frobenius.dual`
        - :meth:`sage.schemes.elliptic_curves.hom_velusqrt.EllipticCurveHom_velusqrt.dual`
        - :meth:`sage.schemes.elliptic_curves.hom_fractional.EllipticCurveHom_fractional.dual`

        TESTS::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: EllipticCurveHom.dual(None)
            Traceback (most recent call last):
            ...
            NotImplementedError: ...
        """
        raise NotImplementedError('children must implement')

    def rational_maps(self):
        r"""
        Return the pair of explicit rational maps defining this
        elliptic-curve morphism as fractions of bivariate
        polynomials in `x` and `y`.

        Implemented by child classes. For examples, see:

        - :meth:`EllipticCurveIsogeny.rational_maps`
        - :meth:`sage.schemes.elliptic_curves.weierstrass_morphism.WeierstrassIsomorphism.rational_maps`
        - :meth:`sage.schemes.elliptic_curves.hom_composite.EllipticCurveHom_composite.rational_maps`
        - :meth:`sage.schemes.elliptic_curves.hom_sum.EllipticCurveHom_sum.rational_maps`
        - :meth:`sage.schemes.elliptic_curves.hom_scalar.EllipticCurveHom_scalar.rational_maps`
        - :meth:`sage.schemes.elliptic_curves.hom_frobenius.EllipticCurveHom_frobenius.rational_maps`
        - :meth:`sage.schemes.elliptic_curves.hom_velusqrt.EllipticCurveHom_velusqrt.rational_maps`
        - :meth:`sage.schemes.elliptic_curves.hom_fractional.EllipticCurveHom_fractional.rational_maps`

        TESTS::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: EllipticCurveHom.rational_maps(None)
            Traceback (most recent call last):
            ...
            NotImplementedError: ...
        """
        raise NotImplementedError('children must implement')

    def x_rational_map(self):
        r"""
        Return the `x`-coordinate rational map of this elliptic-curve
        morphism as a univariate rational expression in `x`.

        Implemented by child classes. For examples, see:

        - :meth:`EllipticCurveIsogeny.x_rational_map`
        - :meth:`sage.schemes.elliptic_curves.weierstrass_morphism.WeierstrassIsomorphism.x_rational_map`
        - :meth:`sage.schemes.elliptic_curves.hom_composite.EllipticCurveHom_composite.x_rational_map`
        - :meth:`sage.schemes.elliptic_curves.hom_sum.EllipticCurveHom_sum.x_rational_map`
        - :meth:`sage.schemes.elliptic_curves.hom_scalar.EllipticCurveHom_scalar.x_rational_map`
        - :meth:`sage.schemes.elliptic_curves.hom_frobenius.EllipticCurveHom_frobenius.x_rational_map`
        - :meth:`sage.schemes.elliptic_curves.hom_velusqrt.EllipticCurveHom_velusqrt.x_rational_map`
        - :meth:`sage.schemes.elliptic_curves.hom_fractional.EllipticCurveHom_fractional.x_rational_map`

        TESTS::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: EllipticCurveHom.x_rational_map(None)
            Traceback (most recent call last):
            ...
            NotImplementedError: ...
        """
        # TODO: could have a default implementation that simply
        # returns the first component of rational_maps()
        raise NotImplementedError('children must implement')

    def inverse_image(self, Q, /, *, all=False):
        """
        Return an arbitrary element ``P`` in the domain such that
        ``self(P) == Q``, or raise ``ValueError`` if no such
        element exists.

        INPUT:

        - ``Q`` -- a point
        - ``all`` -- if true, returns an iterator over all points
          in the inverse image

        EXAMPLES::

            sage: E.<P, Q> = EllipticCurve(GF(5^2), [1, 2, 3, 3, 1])
            sage: f = E.isogeny([P*3])
            sage: f(f.inverse_image(f(Q))) == f(Q)
            True
            sage: E.scalar_multiplication(-1).inverse_image(P) == -P
            True
            sage: Ts = [pt for pt in f.codomain() if pt.weil_pairing(f(Q), f(Q).order())**3 != 1]
            sage: f.inverse_image(choice(Ts))
            Traceback (most recent call last):
            ...
            ValueError: ...
            sage: len(list(f.inverse_image(f(Q), all=True)))
            2

        Check that the result is consistent with
        :meth:`~sage.schemes.elliptic_curves.ell_point.EllipticCurvePoint_field.division_points`::

            sage: # needs database_cremona_mini_ellcurve
            sage: E = EllipticCurve('37a'); E
            Elliptic Curve defined by y^2 + y = x^3 - x over Rational Field
            sage: P = E(0, -1)
            sage: (P * 5).division_points(5)
            [(0 : -1 : 1)]
            sage: E.scalar_multiplication(5).inverse_image(P * 5)
            (0 : -1 : 1)

        Points from wrong curves cannot be passed in::

            sage: f.inverse_image(Q)
            Traceback (most recent call last):
            ...
            TypeError: input must be a point in the codomain

        TESTS::

            sage: # needs database_cremona_mini_ellcurve
            sage: f.inverse_image(E.zero())
            Traceback (most recent call last):
            ...
            TypeError: input must be a point in the codomain
            sage: f.inverse_image(f.codomain().zero())
            (0 : 1 : 0)

        Make sure the inverse image of zero is returned on the correct curve (:issue:`41529`)::

            sage: f.inverse_image(0).curve() is f.domain()
            True

        You can give a tuple as input::

            sage: f.inverse_image((0, 2))  # random
            (2 : 3*z2 + 1 : 1)
            sage: f(f.inverse_image((0, 2)))
            (0 : 2 : 1)

        Stress test::

            sage: # long time
            ....: for p in primes(2, 12):
            ....:     for a in range(p):
            ....:         for b in range(p):
            ....:             try: E = EllipticCurve(GF(p), [a, b]); P = E.0
            ....:             except: continue  # maybe singular curve or E.0 doesn't exist
            ....:             for n in P.order().divisors():
            ....:                 f = E.isogeny(P*n)
            ....:                 for R in E:
            ....:                     Q = f(R)
            ....:                     assert f(f.inverse_image(Q)) == Q
            ....:                 for Q in f.codomain():
            ....:                     try:
            ....:                         ignore = f.inverse_image(Q)
            ....:                     except ValueError:  # no inverse image found
            ....:                         continue
        """
        if Q not in self.codomain():
            raise TypeError('input must be a point in the codomain')
        Q = self.codomain()(Q)
        if Q.is_zero():
            if all:
                return self.kernel_points()
            return self.domain().zero()
        if all:
            try:
                P = self.inverse_image(Q)
            except ValueError:
                return ()
            return (K + P for K in self.kernel_points())
        if not self.base_ring().is_exact():
            from warnings import warn
            warn('computing inverse image over inexact base ring is not guaranteed to be correct')
        E = self.domain()
        for Px in (self.x_rational_map() - Q.x()).numerator().roots(multiplicities=False):
            for P in E.lift_x(Px, all=True):
                if self(P) == Q:
                    return P
        if self.base_ring().is_exact():
            raise ValueError('no inverse image found')
        else:
            raise NotImplementedError

    def scaling_factor(self):
        r"""
        Return the Weierstrass scaling factor associated to this
        elliptic-curve morphism.

        The scaling factor is the constant `u` (in the base field)
        such that `\varphi^* \omega_2 = u \omega_1`, where
        `\varphi: E_1\to E_2` is this morphism and `\omega_i` are
        the standard Weierstrass differentials on `E_i` defined by
        `\mathrm dx/(2y+a_1x+a_3)`.

        Implemented by child classes. For examples, see:

        - :meth:`EllipticCurveIsogeny.scaling_factor`
        - :meth:`sage.schemes.elliptic_curves.weierstrass_morphism.WeierstrassIsomorphism.scaling_factor`
        - :meth:`sage.schemes.elliptic_curves.hom_composite.EllipticCurveHom_composite.scaling_factor`
        - :meth:`sage.schemes.elliptic_curves.hom_sum.EllipticCurveHom_sum.scaling_factor`
        - :meth:`sage.schemes.elliptic_curves.hom_scalar.EllipticCurveHom_scalar.scaling_factor`
        - :meth:`sage.schemes.elliptic_curves.hom_velusqrt.EllipticCurveHom_velusqrt.scaling_factor`
        - :meth:`sage.schemes.elliptic_curves.hom_fractional.EllipticCurveHom_fractional.scaling_factor`

        TESTS::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: EllipticCurveHom.scaling_factor(None)
            Traceback (most recent call last):
            ...
            NotImplementedError: ...
        """
        # TODO: could have a default implementation that simply
        #       returns .formal()[1], but it seems safer to fail
        #       visibly to make sure we would notice regressions
        raise NotImplementedError('children must implement')

    def formal(self, prec=20):
        r"""
        Return the formal isogeny associated to this elliptic-curve
        morphism as a power series in the variable `t=-x/y` on the
        domain curve.

        INPUT:

        - ``prec`` -- (default: 20) the precision with which the
          computations in the formal group are carried out

        EXAMPLES::

            sage: E = EllipticCurve(GF(13),[1,7])
            sage: phi = E.isogeny(E(10,4))
            sage: phi.formal()
            t + 12*t^13 + 2*t^17 + 8*t^19 + 2*t^21 + O(t^23)

        ::

            sage: E = EllipticCurve([0,1])
            sage: phi = E.isogeny(E(2,3))
            sage: phi.formal(prec=10)
            t + 54*t^5 + 255*t^7 + 2430*t^9 + 19278*t^11 + O(t^13)

        ::

            sage: # needs database_cremona_mini_ellcurve
            sage: E = EllipticCurve('11a2')
            sage: R.<x> = QQ[]
            sage: phi = E.isogeny(x^2 + 101*x + 12751/5)
            sage: phi.formal(prec=7)
            t - 2724/5*t^5 + 209046/5*t^7 - 4767/5*t^8 + 29200946/5*t^9 + O(t^10)
        """
        Eh = self._domain.formal()
        f, g = self.rational_maps()
        xh = Eh.x(prec=prec)
        assert not self.is_separable() or xh.valuation() == -2, f"xh has valuation {xh.valuation()} (should be -2)"
        yh = Eh.y(prec=prec)
        assert not self.is_separable() or yh.valuation() == -3, f"yh has valuation {yh.valuation()} (should be -3)"
        fh = f(xh,yh)
        assert not self.is_separable() or fh.valuation() == -2, f"fh has valuation {fh.valuation()} (should be -2)"
        gh = g(xh,yh)
        assert not self.is_separable() or gh.valuation() == -3, f"gh has valuation {gh.valuation()} (should be -3)"
        th = -fh/gh
        assert not self.is_separable() or th.valuation() == +1, f"th has valuation {th.valuation()} (should be +1)"
        return th

    def is_normalized(self) -> bool:
        r"""
        Determine whether this morphism is a normalized isogeny.

        .. NOTE::

            An isogeny `\varphi\colon E_1\to E_2` between two given
            Weierstrass equations is said to be *normalized* if the
            `\varphi^*(\omega_2) = \omega_1`, where `\omega_1` and
            `\omega_2` are the invariant differentials on `E_1` and
            `E_2` corresponding to the given equation.

        EXAMPLES::

            sage: from sage.schemes.elliptic_curves.weierstrass_morphism import WeierstrassIsomorphism
            sage: E = EllipticCurve(GF(7), [0,0,0,1,0])
            sage: R.<x> = GF(7)[]
            sage: phi = EllipticCurveIsogeny(E, x)
            sage: phi.is_normalized()
            True
            sage: isom = WeierstrassIsomorphism(phi.codomain(), (3, 0, 0, 0))
            sage: phi = isom * phi
            sage: phi.is_normalized()
            False
            sage: isom = WeierstrassIsomorphism(phi.codomain(), (5, 0, 0, 0))
            sage: phi = isom * phi
            sage: phi.is_normalized()
            True
            sage: isom = WeierstrassIsomorphism(phi.codomain(), (1, 1, 1, 1))
            sage: phi = isom * phi
            sage: phi.is_normalized()
            True

        ::

            sage: F = GF(2^5, 'alpha'); alpha = F.gen()
            sage: E = EllipticCurve(F, [1,0,1,1,1])
            sage: R.<x> = F[]
            sage: phi = EllipticCurveIsogeny(E, x+1)
            sage: isom = WeierstrassIsomorphism(phi.codomain(), (alpha, 0, 0, 0))
            sage: phi.is_normalized()
            True
            sage: phi = isom * phi
            sage: phi.is_normalized()
            False
            sage: isom = WeierstrassIsomorphism(phi.codomain(), (1/alpha, 0, 0, 0))
            sage: phi = isom * phi
            sage: phi.is_normalized()
            True
            sage: isom = WeierstrassIsomorphism(phi.codomain(), (1, 1, 1, 1))
            sage: phi = isom * phi
            sage: phi.is_normalized()
            True

        ::

            sage: # needs database_cremona_mini_ellcurve
            sage: E = EllipticCurve('11a1')
            sage: R.<x> = QQ[]
            sage: f = x^3 - x^2 - 10*x - 79/4
            sage: phi = EllipticCurveIsogeny(E, f)
            sage: isom = WeierstrassIsomorphism(phi.codomain(), (2, 0, 0, 0))
            sage: phi.is_normalized()
            True
            sage: phi = isom * phi
            sage: phi.is_normalized()
            False
            sage: isom = WeierstrassIsomorphism(phi.codomain(), (1/2, 0, 0, 0))
            sage: phi = isom * phi
            sage: phi.is_normalized()
            True
            sage: isom = WeierstrassIsomorphism(phi.codomain(), (1, 1, 1, 1))
            sage: phi = isom * phi
            sage: phi.is_normalized()
            True

        ALGORITHM: We check if :meth:`scaling_factor` returns `1`.
        """
        return self.scaling_factor().is_one()

    def inseparable_degree(self):
        r"""
        Return the inseparable degree of this isogeny.

        Implemented by child classes. For examples, see:

        - :meth:`EllipticCurveIsogeny.inseparable_degree`
        - :meth:`sage.schemes.elliptic_curves.weierstrass_morphism.WeierstrassIsomorphism.inseparable_degree`
        - :meth:`sage.schemes.elliptic_curves.hom_composite.EllipticCurveHom_composite.inseparable_degree`
        - :meth:`sage.schemes.elliptic_curves.hom_sum.EllipticCurveHom_sum.inseparable_degree`
        - :meth:`sage.schemes.elliptic_curves.hom_scalar.EllipticCurveHom_scalar.inseparable_degree`
        - :meth:`sage.schemes.elliptic_curves.hom_frobenius.EllipticCurveHom_frobenius.inseparable_degree`
        - :meth:`sage.schemes.elliptic_curves.hom_velusqrt.EllipticCurveHom_velusqrt.inseparable_degree`
        - :meth:`sage.schemes.elliptic_curves.hom_fractional.EllipticCurveHom_fractional.inseparable_degree`

        TESTS::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: EllipticCurveHom.inseparable_degree(None)
            Traceback (most recent call last):
            ...
            NotImplementedError: ...
        """
        raise NotImplementedError('children must implement')

    def separable_degree(self):
        r"""
        Return the separable degree of this isogeny.

        The separable degree is the result of dividing the :meth:`degree`
        by the :meth:`inseparable_degree`.

        EXAMPLES::

            sage: E = EllipticCurve(GF(11), [5,5])
            sage: E.is_supersingular()
            False
            sage: E.scalar_multiplication(-77).separable_degree()
            539
            sage: E = EllipticCurve(GF(11), [5,0])
            sage: E.is_supersingular()
            True
            sage: E.scalar_multiplication(-77).separable_degree()
            49
        """
        return self.degree() // self.inseparable_degree()

    def is_separable(self) -> bool:
        r"""
        Determine whether or not this morphism is a separable isogeny.

        EXAMPLES::

            sage: E = EllipticCurve(GF(17), [0,0,0,3,0])
            sage: phi = EllipticCurveIsogeny(E,  E((0,0)))
            sage: phi.is_separable()
            True

        ::

            sage: # needs database_cremona_mini_ellcurve
            sage: E = EllipticCurve('11a1')
            sage: phi = EllipticCurveIsogeny(E, E.torsion_points())
            sage: phi.is_separable()
            True

        ::

            sage: E = EllipticCurve(GF(31337), [0,1])                                   # needs sage.rings.finite_rings
            sage: {f.is_separable() for f in E.automorphisms()}                         # needs sage.rings.finite_rings
            {True}

        ::

            sage: # needs sage.rings.finite_rings
            sage: from sage.schemes.elliptic_curves.hom_composite import EllipticCurveHom_composite
            sage: E = EllipticCurve(GF(7^2), [3,2])
            sage: P = E.lift_x(1)
            sage: phi = EllipticCurveHom_composite(E, P); phi
            Composite morphism of degree 7:
              From: Elliptic Curve defined by y^2 = x^3 + 3*x + 2 over Finite Field in z2 of size 7^2
              To:   Elliptic Curve defined by y^2 = x^3 + 3*x + 2 over Finite Field in z2 of size 7^2
            sage: phi.is_separable()
            True

        ::

            sage: E = EllipticCurve(GF(11), [4,4])
            sage: E.scalar_multiplication(11).is_separable()
            False
            sage: E.scalar_multiplication(-11).is_separable()
            False
            sage: E.scalar_multiplication(777).is_separable()
            True
            sage: E.scalar_multiplication(-1).is_separable()
            True
            sage: E.scalar_multiplication(77).is_separable()
            False
            sage: E.scalar_multiplication(121).is_separable()
            False

        ::

            sage: from sage.schemes.elliptic_curves.hom_frobenius import EllipticCurveHom_frobenius
            sage: E = EllipticCurve(GF(11), [1,1])
            sage: pi = EllipticCurveHom_frobenius(E)
            sage: pi.degree()
            11
            sage: pi.is_separable()
            False
            sage: pi = EllipticCurveHom_frobenius(E, 0)
            sage: pi.degree()
            1
            sage: pi.is_separable()
            True

        ::

            sage: E = EllipticCurve(GF(17), [0,0,0,3,0])
            sage: phi = E.isogeny(E((1,2)), algorithm='velusqrt')
            sage: phi.is_separable()
            True
        """
        if self.is_zero():
            raise ValueError('constant zero map is not an isogeny')
        return self.inseparable_degree().is_one()

    def is_surjective(self) -> bool:
        r"""
        Determine whether or not this morphism is surjective.

        EXAMPLES::

            sage: # needs database_cremona_mini_ellcurve
            sage: E = EllipticCurve('11a1')
            sage: R.<x> = QQ[]
            sage: f = x^2 + x - 29/5
            sage: phi = EllipticCurveIsogeny(E, f)
            sage: phi.is_surjective()
            True

        ::

            sage: E = EllipticCurve(GF(7), [0,0,0,1,0])
            sage: phi = EllipticCurveIsogeny(E,  E((0,0)))
            sage: phi.is_surjective()
            True

        ::

            sage: F = GF(2^5, 'omega')
            sage: E = EllipticCurve(j=F(0))
            sage: R.<x> = F[]
            sage: phi = EllipticCurveIsogeny(E, x)
            sage: phi.is_surjective()
            True
        """
        return bool(self.degree())

    def is_injective(self) -> bool:
        r"""
        Determine whether or not this morphism has trivial kernel.

        The kernel is trivial if and only if this morphism is a
        purely inseparable isogeny.

        EXAMPLES::

            sage: # needs database_cremona_mini_ellcurve
            sage: E = EllipticCurve('11a1')
            sage: R.<x> = QQ[]
            sage: f = x^2 + x - 29/5
            sage: phi = EllipticCurveIsogeny(E, f)
            sage: phi.is_injective()
            False
            sage: phi = EllipticCurveIsogeny(E, R(1))
            sage: phi.is_injective()
            True

        ::

            sage: F = GF(7)
            sage: E = EllipticCurve(j=F(0))
            sage: phi = EllipticCurveIsogeny(E, [ E((0,-1)), E((0,1))])
            sage: phi.is_injective()
            False
            sage: phi = EllipticCurveIsogeny(E, E(0))
            sage: phi.is_injective()
            True

        ::

            sage: from sage.schemes.elliptic_curves.hom_composite import EllipticCurveHom_composite
            sage: E = EllipticCurve([1,0])
            sage: phi = EllipticCurveHom_composite(E, E(0,0))
            sage: phi.is_injective()
            False
            sage: E = EllipticCurve_from_j(GF(3).algebraic_closure()(0))
            sage: nu = EllipticCurveHom_composite.from_factors(E.automorphisms())
            sage: nu
            Composite morphism of degree 1 = 1^12:
              From: Elliptic Curve defined by y^2 = x^3 + x
                    over Algebraic closure of Finite Field of size 3
              To:   Elliptic Curve defined by y^2 = x^3 + x
                    over Algebraic closure of Finite Field of size 3
            sage: nu.is_injective()
            True

        ::

            sage: E = EllipticCurve(GF(23), [1,0])
            sage: E.scalar_multiplication(4).is_injective()
            False
            sage: E.scalar_multiplication(5).is_injective()
            False
            sage: E.scalar_multiplication(1).is_injective()
            True
            sage: E.scalar_multiplication(-1).is_injective()
            True
            sage: E.scalar_multiplication(23).is_injective()
            True
            sage: E.scalar_multiplication(-23).is_injective()
            True
            sage: E.scalar_multiplication(0).is_injective()
            False

        ::

            sage: from sage.schemes.elliptic_curves.hom_frobenius import EllipticCurveHom_frobenius
            sage: E = EllipticCurve(GF(11), [1,1])
            sage: pi = EllipticCurveHom_frobenius(E, 5)
            sage: pi.is_injective()
            True
        """
        if self.is_zero():
            return False
        return self.separable_degree().is_one()

    def is_zero(self) -> bool:
        r"""
        Check whether this elliptic-curve morphism is the zero map.

        EXAMPLES::

            sage: E = EllipticCurve(j=GF(7)(0))
            sage: phi = EllipticCurveIsogeny(E, [E(0,1), E(0,-1)])
            sage: phi.is_zero()
            False
        """
        return not self.degree()

    def __neg__(self):
        r"""
        Return the negative of this elliptic-curve morphism. In other
        words, return `[-1]\circ\varphi` where `\varphi` is ``self``
        and `[-1]` is the negation automorphism on the codomain curve.

        EXAMPLES::

            sage: from sage.schemes.elliptic_curves.hom import EllipticCurveHom
            sage: E = EllipticCurve(GF(1019), [5,5])
            sage: phi = E.isogeny(E.lift_x(73))
            sage: f,g = phi.rational_maps()
            sage: psi = EllipticCurveHom.__neg__(phi)
            sage: psi.rational_maps() == (f, -g)
            True
        """
        from sage.schemes.elliptic_curves import weierstrass_morphism

        return weierstrass_morphism.negation_morphism(self.codomain()) * self

    @cached_method
    def __hash__(self):
        r"""
        Return a hash value for this elliptic-curve morphism.

        ALGORITHM:

        Hash a tuple containing the domain, codomain, and kernel
        polynomial of this morphism. (The base field is factored
        into the computation as part of the (co)domain hashes.)

        EXAMPLES::

            sage: E = EllipticCurve(QQ, [0,0,0,1,0])
            sage: phi_v = EllipticCurveIsogeny(E, E((0,0)))
            sage: phi_k = EllipticCurveIsogeny(E, [0,1])
            sage: phi_k.__hash__() == phi_v.__hash__()
            True
            sage: E_F17 = EllipticCurve(GF(17), [0,0,0,1,1])
            sage: phi_p = EllipticCurveIsogeny(E_F17, E_F17([0,1]))
            sage: phi_p.__hash__() == phi_v.__hash__()
            False

        ::

            sage: # needs database_cremona_mini_ellcurve
            sage: E = EllipticCurve('49a3')
            sage: R.<X> = QQ[]
            sage: EllipticCurveIsogeny(E,X^3-13*X^2-58*X+503,check=False)
            Isogeny of degree 7 from Elliptic Curve defined by y^2 + x*y = x^3 - x^2 - 107*x + 552 over Rational Field to Elliptic Curve defined by y^2 + x*y = x^3 - x^2 - 5252*x - 178837 over Rational Field
        """
        return hash((self.domain(), self.codomain(), self.kernel_polynomial(), self.scaling_factor()))

    def as_morphism(self):
        r"""
        Return ``self`` as a morphism of projective schemes.

        EXAMPLES::

            sage: k = GF(11)
            sage: E = EllipticCurve(k, [1,1])
            sage: Q = E(6,5)
            sage: phi = E.isogeny(Q)
            sage: mor = phi.as_morphism()
            sage: mor.domain() == E
            True
            sage: mor.codomain() == phi.codomain()
            True
            sage: mor(Q) == phi(Q)
            True

        TESTS::

            sage: mor(0*Q)
            (0 : 1 : 0)
            sage: mor(1*Q)
            (0 : 1 : 0)
        """
        from sage.schemes.curves.constructor import Curve
        X_affine = Curve(self.domain()).affine_patch(2)
        Y_affine = Curve(self.codomain()).affine_patch(2)
        return X_affine.hom(self.rational_maps(), Y_affine).homogenize(2)

    def matrix_on_subgroup(self, domain_gens, codomain_gens=None):
        r"""
        Return the matrix by which this isogeny acts on the
        `n`-torsion subgroup with respect to the given bases.

        INPUT:

        - ``domain_gens`` -- basis `(P,Q)` of some `n`-torsion
          subgroup on the domain of this elliptic-curve morphism

        - ``codomain_gens`` -- basis `(R,S)` of the `n`-torsion
          on the codomain of this morphism, or (default) ``None``
          if ``self`` is an endomorphism

        OUTPUT:

        A `2\times 2` matrix `M` over `\ZZ/n`, such that the
        image of any point `[a]P + [b]Q` under this morphism
        equals `[c]R + [d]S` where `(c\ d)^T = (a\ b) M`.

        EXAMPLES::

            sage: F.<i> = GF(419^2, modulus=[1,0,1])
            sage: E = EllipticCurve(F, [1,0])
            sage: P = E(3, 176*i)
            sage: Q = E(i+7, 67*i+48)
            sage: P.weil_pairing(Q, 420).multiplicative_order()
            420
            sage: iota = E.automorphisms()[2]; iota
            Elliptic-curve endomorphism of Elliptic Curve defined by y^2 = x^3 + x over Finite Field in i of size 419^2
              Via:  (u,r,s,t) = (i, 0, 0, 0)
            sage: iota^2 == E.scalar_multiplication(-1)
            True
            sage: mat = iota.matrix_on_subgroup((P,Q)); mat
            [301 386]
            [ 83 119]
            sage: mat.parent()
            Full MatrixSpace of 2 by 2 dense matrices over Ring of integers modulo 420
            sage: iota(P) == 301*P + 386*Q
            True
            sage: iota(Q) == 83*P + 119*Q
            True
            sage: a,b = 123, 456
            sage: c,d = vector((a,b)) * mat; (c,d)
            (111, 102)
            sage: iota(a*P + b*Q) == c*P + d*Q
            True

        One important application of this is to compute generators of
        the kernel subgroup of an isogeny, when the `n`-torsion subgroup
        containing the kernel is accessible::

            sage: K = E(83*i-16, 9*i-147)
            sage: K.order()
            7
            sage: phi = E.isogeny(K)
            sage: R,S = phi.codomain().gens()
            sage: mat = phi.matrix_on_subgroup((P,Q), (R,S))
            sage: mat  # random -- depends on R,S
            [124 263]
            [115 141]
            sage: kermat = mat.left_kernel_matrix(); kermat
            [300  60]
            sage: ker = [ZZ(v[0])*P + ZZ(v[1])*Q for v in kermat]
            sage: {phi(T) for T in ker}
            {(0 : 1 : 0)}
            sage: phi == E.isogeny(ker)
            True

        We can also compute the matrix of a Frobenius endomorphism
        (:class:`~sage.schemes.elliptic_curves.hom_frobenius.EllipticCurveHom_frobenius`)
        on a large enough subgroup to verify point-counting results::

            sage: F.<a> = GF((101, 36))
            sage: E = EllipticCurve(GF(101), [1,1])
            sage: EE = E.change_ring(F)
            sage: P,Q = EE.torsion_basis(37)
            sage: pi = EE.frobenius_isogeny()
            sage: M = pi.matrix_on_subgroup((P,Q))
            sage: M.parent()
            Full MatrixSpace of 2 by 2 dense matrices over Ring of integers modulo 37
            sage: M.trace()
            34
            sage: E.trace_of_frobenius()
            -3

        .. SEEALSO::

            To compute a basis of the `n`-torsion, you may use
            :meth:`~sage.schemes.elliptic_curves.ell_field.EllipticCurve_field.torsion_basis`.
        """
        if codomain_gens is None:
            if not self.is_endomorphism():
                raise ValueError('basis of codomain subgroup is required for non-endomorphisms')
            codomain_gens = domain_gens

        P,Q = domain_gens
        R,S = codomain_gens

        ords = {P.order() for P in (P,Q,R,S)}
        if len(ords) != 1:
            #TODO: Is there some meaningful way to lift this restriction?
            raise ValueError('generator points must all have the same order')
        n, = ords

        if P.weil_pairing(Q, n).multiplicative_order() != n:
            raise ValueError('generator points on domain are not independent')
        if R.weil_pairing(S, n).multiplicative_order() != n:
            raise ValueError('generator points on codomain are not independent')

        imP = self._eval(P)
        imQ = self._eval(Q)

        vecP = imP.log([R, S])
        vecQ = imQ.log([R, S])

        from sage.matrix.constructor import matrix
        from sage.rings.finite_rings.integer_mod_ring import Zmod
        return matrix(Zmod(n), [vecP, vecQ])

    def __truediv__(self, other):
        r"""
        Internal helper function to provide the `\phi/d` syntax
        for dividing an isogeny by an integer.

        To divide an isogeny by another isogeny (on the left or
        right), use :meth:`divide_left` or :meth:`divide_right`.

        EXAMPLES::

            sage: E = EllipticCurve(GF(419), [-1, 0])
            sage: (E.frobenius_isogeny() + 1) / 2
            Fractional elliptic-curve morphism of degree 105:
              Numerator:   Sum morphism:
                From: Elliptic Curve defined by y^2 = x^3 + 418*x over Finite Field of size 419
                To:   Elliptic Curve defined by y^2 = x^3 + 418*x over Finite Field of size 419
                Via:  (Frobenius endomorphism of degree 419:
                         From: Elliptic Curve defined by y^2 = x^3 + 418*x over Finite Field of size 419
                         To:   Elliptic Curve defined by y^2 = x^3 + 418*x over Finite Field of size 419,
                       Scalar-multiplication endomorphism [1]
                         of Elliptic Curve defined by y^2 = x^3 + 418*x over Finite Field of size 419)
              Denominator: 2
        """
        from sage.rings.integer import Integer
        if not isinstance(other, (int, Integer)):
            return NotImplemented
        from sage.schemes.elliptic_curves.hom_fractional import (
            EllipticCurveHom_fractional,
        )
        return EllipticCurveHom_fractional(self, other)

    def divide_left(self, psi):
        r"""
        Return an isogeny `\chi` such that `\psi\circ\chi = \varphi`,
        where `\varphi` is this isogeny, if such a `\chi` exists.

        EXAMPLES::

            sage: # needs database_cremona_mini_ellcurve
            sage: E = EllipticCurve('54.b2')
            sage: K = next(T for T in E.torsion_points() if T.order() == 9)
            sage: phi, psi = E.isogeny(K).factors()
            sage: chain = psi * phi; chain
            Composite morphism of degree 9 = 3^2:
              From: Elliptic Curve defined by y^2 + x*y + y = x^3 - x^2 - 14*x + 29 over Rational Field
              To:   Elliptic Curve defined by y^2 + x*y + y = x^3 - x^2 - 2324*x - 43091 over Rational Field
            sage: chain.divide_right(phi)
            Fractional elliptic-curve morphism of degree 3:
              Numerator:   Composite morphism of degree 27 = 3^3:
              From: Elliptic Curve defined by y^2 + x*y + y = x^3 - x^2 + 106*x - 323 over Rational Field
              To:   Elliptic Curve defined by y^2 + x*y + y = x^3 - x^2 - 2324*x - 43091 over Rational Field
              Denominator: 3
            sage: chain.divide_right(phi) == psi
            True
        """
        from sage.schemes.elliptic_curves.hom_fractional import (
            EllipticCurveHom_fractional,
        )
        numer = psi.dual() * self
        denom = psi.degree()
        return EllipticCurveHom_fractional(numer, denom)

    def divide_right(self, psi):
        r"""
        Return an isogeny `\chi` such that `\chi\circ\psi = \varphi`,
        where `\varphi` is this isogeny, if such a `\chi` exists.

        EXAMPLES::

            sage: # needs database_cremona_mini_ellcurve
            sage: E = EllipticCurve('54.b2')
            sage: K = next(T for T in E.torsion_points() if T.order() == 9)
            sage: phi, psi = E.isogeny(K).factors()
            sage: chain = psi * phi; chain
            Composite morphism of degree 9 = 3^2:
              From: Elliptic Curve defined by y^2 + x*y + y = x^3 - x^2 - 14*x + 29 over Rational Field
              To:   Elliptic Curve defined by y^2 + x*y + y = x^3 - x^2 - 2324*x - 43091 over Rational Field
            sage: chain.divide_left(psi)
            Fractional elliptic-curve morphism of degree 3:
              Numerator:   Composite morphism of degree 27 = 3^3:
              From: Elliptic Curve defined by y^2 + x*y + y = x^3 - x^2 - 14*x + 29 over Rational Field
              To:   Elliptic Curve defined by y^2 + x*y + y = x^3 - x^2 + 106*x - 323 over Rational Field
              Denominator: 3
            sage: chain.divide_left(psi) == phi
            True

        If the quotient is an isomorphism, it is found much more quickly::

            sage: E = EllipticCurve(GF(419^2), [1,0])
            sage: K = E.lift_x(28)
            sage: phi = E.isogeny(K)
            sage: psi = E.isogeny(K, model='montgomery')
            sage: iso = psi.divide_right(phi); iso
            Elliptic-curve morphism:
              From: Elliptic Curve defined by y^2 = x^3 + 333*x + 200 over Finite Field in z2 of size 419^2
              To:   Elliptic Curve defined by y^2 = x^3 + (156*z2+341)*x^2 + x over Finite Field in z2 of size 419^2
              Via:  (u,r,s,t) = (225*z2 + 261, 351, 0, 0)
            sage: psi == iso * phi
            True
        """
        if self.degree() == psi.degree():
            # quotient is an isomorphism; use specialized implementation
            # TODO brute-forcing the quotient isogeny could also be done
            #          (1) for .divide_left() if we had find_pre_isomorphism()
            #          (2) for other quotient isogenies of "small" degree > 1
            return find_post_isomorphism(psi, self)

        from sage.schemes.elliptic_curves.hom_fractional import (
            EllipticCurveHom_fractional,
        )
        numer = self * psi.dual()
        denom = psi.degree()
        return EllipticCurveHom_fractional(numer, denom)

    def minimal_polynomial(self):
        r"""
        Return a minimal polynomial of the kernel subgroup of this isogeny, as
        defined in [EPSV2023]_, Definition 15: That is, some polynomial `f` such
        that the points on the domain curve whose `x`-coordinates are roots of `f`
        generate the kernel of this isogeny.

        .. SEEALSO::

            :meth:`~sage.schemes.elliptic_curves.ell_field.EllipticCurve_field.kernel_polynomial_from_divisor`

        EXAMPLES::

            sage: E = EllipticCurve(GF(419), [32, 41])
            sage: phi = E.isogeny(E.lift_x(30)); phi
            Isogeny of degree 7
             from Elliptic Curve defined by y^2 = x^3 + 32*x + 41 over Finite Field of size 419
             to Elliptic Curve defined by y^2 = x^3 + 316*x + 241 over Finite Field of size 419
            sage: f = phi.minimal_polynomial(); f  # random -- one of x+161, x+201, x+389
            x + 161
            sage: f.divides(phi.kernel_polynomial())
            True
            sage: E.kernel_polynomial_from_divisor(f, 7) == phi.kernel_polynomial()
            True

        It also works for rational isogenies with irrational kernel points::

            sage: E = EllipticCurve(GF(127^2), [1,0])
            sage: phi = E.isogenies_prime_degree(17)[0]; phi
            Isogeny of degree 17
              from Elliptic Curve defined by y^2 = x^3 + x over Finite Field in z2 of size 127^2
              to Elliptic Curve defined by y^2 = x^3 + (16*z2+26)*x over Finite Field in z2 of size 127^2
            sage: phi.kernel_polynomial()
            x^8 + (68*z2 + 97)*x^6 + (59*z2 + 40)*x^4 + (59*z2 + 38)*x^2 + 4*z2 + 13
            sage: phi.kernel_polynomial().factor()
            (x^4 + (11*z2 + 32)*x^2 + 48*z2 + 70) * (x^4 + (57*z2 + 65)*x^2 + 20*z2 + 25)
            sage: phi.minimal_polynomial().factor()
            x^4 + (57*z2 + 65)*x^2 + 20*z2 + 25
        """
        #FIXME This can probably be implemented better!
        h = self.kernel_polynomial()
        for f,_ in reversed(h.factor()):
            if self.domain().kernel_polynomial_from_divisor(f, self.degree()) == h:
                return f
        raise ValueError('not a cyclic isogeny')

    def push_subgroup(self, f):
        r"""
        Given a minimal polynomial (see :meth:`minimal_polynomial`) of a
        subgroup `G` of the domain curve of this isogeny, return a minimal
        polynomial of the image of `G` under this isogeny.

        ALGORITHM: [EPSV2023]_, Algorithm 5 (``PushSubgroup``)

        EXAMPLES::

            sage: E = EllipticCurve(GF(419), [32, 41])
            sage: K = E.lift_x(30)
            sage: phi = E.isogeny(K); phi
            Isogeny of degree 7
              from Elliptic Curve defined by y^2 = x^3 + 32*x + 41 over Finite Field of size 419
              to Elliptic Curve defined by y^2 = x^3 + 316*x + 241 over Finite Field of size 419
            sage: psi = E.isogeny(E.lift_x(54), algorithm='factored'); psi
            Composite morphism of degree 15 = 3*5:
              From: Elliptic Curve defined by y^2 = x^3 + 32*x + 41 over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 36*x + 305 over Finite Field of size 419
            sage: f = phi.minimal_polynomial(); f   # random -- one of x+161, x+201, x+389
            x + 161
            sage: g = psi.push_subgroup(f); g       # random -- one of x+148, x+333, x+249
            x + 148
            sage: h = psi.codomain().kernel_polynomial_from_divisor(g, phi.degree()); h
            x^3 + 311*x^2 + 196*x + 44
            sage: chi = psi.codomain().isogeny(h); chi
            Isogeny of degree 7
              from Elliptic Curve defined by y^2 = x^3 + 36*x + 305 over Finite Field of size 419
              to Elliptic Curve defined by y^2 = x^3 + 186*x + 37 over Finite Field of size 419
            sage: (chi * psi)(K)
            (0 : 1 : 0)

        It also works for rational isogenies with irrational kernel points::

            sage: E = EllipticCurve(GF(127^2), [1,0])
            sage: phi = E.isogenies_prime_degree(13)[0]; phi
            Isogeny of degree 13
              from Elliptic Curve defined by y^2 = x^3 + x over Finite Field in z2 of size 127^2
              to Elliptic Curve defined by y^2 = x^3 + x over Finite Field in z2 of size 127^2
            sage: psi = E.isogenies_prime_degree(17)[0]; psi
            Isogeny of degree 17
              from Elliptic Curve defined by y^2 = x^3 + x over Finite Field in z2 of size 127^2
              to Elliptic Curve defined by y^2 = x^3 + (16*z2+26)*x over Finite Field in z2 of size 127^2
            sage: f_phi = phi.minimal_polynomial()
            sage: g_phi = psi.push_subgroup(f_phi)
            sage: h_phi = psi.codomain().kernel_polynomial_from_divisor(g_phi, phi.degree())
            sage: phi_pushed = psi.codomain().isogeny(h_phi); phi_pushed
            Isogeny of degree 13 from Elliptic Curve defined by y^2 = x^3 + (16*z2+26)*x over Finite Field in z2 of size 127^2 to Elliptic Curve defined by y^2 = x^3 + (110*z2+61)*x over Finite Field in z2 of size 127^2
            sage: f_psi = psi.minimal_polynomial()
            sage: g_psi = phi.push_subgroup(f_psi)
            sage: h_psi = phi.codomain().kernel_polynomial_from_divisor(g_psi, psi.degree())
            sage: psi_pushed = phi.codomain().isogeny(h_psi); psi_pushed
            Isogeny of degree 17 from Elliptic Curve defined by y^2 = x^3 + x over Finite Field in z2 of size 127^2 to Elliptic Curve defined by y^2 = x^3 + (16*z2+26)*x over Finite Field in z2 of size 127^2
            sage: any(iso * psi_pushed * phi == phi_pushed * psi
            ....:     for iso in psi_pushed.codomain().isomorphisms(phi_pushed.codomain()))
            True

        If the subgroup represented by `f` intersects nontrivially with the
        kernel of this isogeny, the method still works correctly::

            sage: E = EllipticCurve(GF(419), [1,0])
            sage: phi = next(E.isogenies_degree(7)); phi
            Isogeny of degree 7
              from Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              to Elliptic Curve defined by y^2 = x^3 + 285*x + 87 over Finite Field of size 419
            sage: psi = next(E.isogenies_degree(21)); psi
            Composite morphism of degree 21 = 7*3:
              From: Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 419
              To:   Elliptic Curve defined by y^2 = x^3 + 134*x + 230 over Finite Field of size 419
            sage: phi.kernel_polynomial().gcd(psi.kernel_polynomial())
            x^3 + 274*x^2 + 350*x + 6
            sage: f = phi.minimal_polynomial()
            sage: psi.push_subgroup(f)
            1

        The image subgroup may have zero as its `x`-coordinate::

            sage: F.<a> = GF(2^2)
            sage: E = EllipticCurve(F, [0, 0, a, 0, 0])
            sage: phi = E.isogeny(E(0, a))
            sage: R.<x> = F[]
            sage: phi.push_subgroup(x^3 + a + 1)
            x
        """
        g = self.x_rational_map()
        g1, g2 = g.numerator(), g.denominator()
        gker = g2.gcd(f)
        f1 = f // gker
        R = f1.parent()
        if f1.degree() == 0:
            return R.one()
        S = R.quotient_ring(f1)
        alpha = S(g1 * g2.inverse_mod(f1))
        return alpha.minpoly()

    def xEVAL(self, xP):
        r"""
        Return the `x`-coordinate of `\varphi(P)` given the `x`-coordinate of `P`.

        INPUT:

        - ``xP`` -- `x`-coordinate of a point `P` on the domain of this isogeny,
          or :class:`Infinity <sage.rings.infinity.PlusInfinity>`; alternatively, a tuple `(X,Z)`
          representing the `x`-coordinate `X/Z`.

        OUTPUT:

        `x`-coordinate of `\varphi(P)`, or :class:`Infinity <sage.rings.infinity.PlusInfinity>`;
        alternatively, a tuple `(X,Y)` representing the `x`-coordinate `X/Z`.

        EXAMPLES:

        Example for
        :class:`~sage.schemes.elliptic_curves.weierstrass_morphism.WeierstrassIsomorphism`::

            sage: E = EllipticCurve(GF(101), [1,1,1,1,1])
            sage: iso = E.isomorphism_to(E.short_weierstrass_model())
            sage: iso(E.lift_x(42)).x()
            12
            sage: iso.xEVAL(42)
            12
            sage: iso.xEVAL(oo)
            +Infinity

        Projectively::

            sage: xP = seq((16, 10), E.base_field())
            sage: iso.xEVAL(xP)
            (19, 10)
            sage: iso.xEVAL((1, 0))
            (1, 0)

        Example for :class:`EllipticCurveIsogeny` (Vélu)::

            sage: E = EllipticCurve(GF(101^2), [1, 1, 1, 1, 1])
            sage: K = (E.cardinality() // 11) * E.gens()[0]
            sage: phi = E.isogeny(K, algorithm='velu', model='montgomery'); phi
            Isogeny of degree 11 from Elliptic Curve defined by y^2 + x*y + y = x^3 + x^2 + x + 1 over Finite Field in z2 of size 101^2 to Elliptic Curve defined by y^2 = x^3 + 40*x^2 + x over Finite Field in z2 of size 101^2
            sage: phi(E.lift_x(42)).x()
            5
            sage: phi.xEVAL(42)
            5
            sage: phi.xEVAL((2*K).x())
            +Infinity
            sage: phi.xEVAL(oo)
            +Infinity

        Projectively::

            sage: xP = seq((16, 10), E.base_field())
            sage: phi.xEVAL(xP)
            (48, 50)
            sage: xK2 = (2*K)[0]*5, (2*K)[2]*5
            sage: phi.xEVAL(xK2)
            (1, 0)
            sage: phi.xEVAL((1, 0))
            (1, 0)

        Example for :class:`EllipticCurveIsogeny` (Kohel)::

            sage: x = polygen(E.base_field())
            sage: h = x^5 + 5*x^4 + 98*x^3 + 43*x^2 + 12*x + 23
            sage: psi = E.isogeny(h, algorithm='kohel', model='montgomery'); psi
            Isogeny of degree 11 from Elliptic Curve defined by y^2 + x*y + y = x^3 + x^2 + x + 1 over Finite Field in z2 of size 101^2 to Elliptic Curve defined by y^2 = x^3 + 40*x^2 + x over Finite Field in z2 of size 101^2
            sage: psi(E.lift_x(42)).x()
            5
            sage: psi.xEVAL(42)
            5
            sage: psi.xEVAL((2*K).x())
            +Infinity
            sage: psi.xEVAL(oo)
            +Infinity

        Projectively::

            sage: xP = seq((16, 10), E.base_field())
            sage: psi.xEVAL(xP)
            (48, 50)
            sage: xK2 = (2*K)[0]*5, (2*K)[2]*5
            sage: psi.xEVAL(xK2)
            (1, 0)
            sage: psi.xEVAL((1, 0))
            (1, 0)

        Example for
        :class:`~sage.schemes.elliptic_curves.hom_frobenius.EllipticCurveHom_frobenius`::

            sage: pi = E.frobenius_isogeny(); pi
            Frobenius endomorphism of degree 101:
              From: Elliptic Curve defined by y^2 + x*y + y = x^3 + x^2 + x + 1 over Finite Field in z2 of size 101^2
              To:   Elliptic Curve defined by y^2 + x*y + y = x^3 + x^2 + x + 1 over Finite Field in z2 of size 101^2
            sage: E.base_field().inject_variables()
            Defining z2
            sage: pi(E.lift_x(z2-1)).x()
            100*z2 + 3
            sage: pi.xEVAL(z2-1)
            100*z2 + 3
            sage: pi.xEVAL(oo)
            +Infinity

        Projectively::

            sage: xP = (3*z2 - 2, z2)
            sage: pi.xEVAL(xP)
            (98*z2 + 10, 100*z2 + 4)
            sage: pi.xEVAL((1, 0))
            (1, 0)

        Example for
        :class:`~sage.schemes.elliptic_curves.hom_fractional.EllipticCurveHom_fractional`::

            sage: pi = E.frobenius_isogeny()
            sage: chi = (1 + pi) / 2; chi
            Fractional elliptic-curve morphism of degree 22:
              Numerator:   Sum morphism:
              From: Elliptic Curve defined by y^2 + x*y + y = x^3 + x^2 + x + 1 over Finite Field in z2 of size 101^2
              To:   Elliptic Curve defined by y^2 + x*y + y = x^3 + x^2 + x + 1 over Finite Field in z2 of size 101^2
              Via:  (Scalar-multiplication endomorphism [1] of Elliptic Curve defined by y^2 + x*y + y = x^3 + x^2 + x + 1 over Finite Field in z2 of size 101^2, Frobenius endomorphism of degree 101:
              From: Elliptic Curve defined by y^2 + x*y + y = x^3 + x^2 + x + 1 over Finite Field in z2 of size 101^2
              To:   Elliptic Curve defined by y^2 + x*y + y = x^3 + x^2 + x + 1 over Finite Field in z2 of size 101^2)
              Denominator: 2
            sage: chi(E.lift_x(z2-1)).x()
            100*z2 + 1
            sage: chi.xEVAL(z2-1)
            100*z2 + 1
            sage: chi.xEVAL(oo)
            +Infinity

        Projectively::

            sage: xP = (3*z2 - 2, z2)
            sage: chi.xEVAL(xP)
            (64*z2 + 54, 84*z2 + 88)
            sage: chi.xEVAL((1, 0))
            (1, 0)

        .. TODO ::

            For (at least)
            :class:`~sage.schemes.elliptic_curves.hom_fractional.EllipticCurveHom_fractional`,
            a specialized implementation could be (much) faster.
        """
        from sage.rings.infinity import Infinity as oo
        proj = isinstance(xP, (tuple, list))
        if proj:
            if not xP[1]:
                return xP
        elif xP == oo:
            return oo
        xmap = self.x_rational_map()
        n = xmap.numerator()
        d = xmap.denominator()
        if proj:
            m = max(n.degree(), d.degree())
            x,z = n.parent().base_ring()['x,z'].gens()
            n = n(x=x).homogenize('z') * z**(m - n.degree())
            d = d(x=x).homogenize('z') * z**(m - d.degree())
            dx = d(xP[0], xP[1])
        else:
            dx = d(xP)
        if not dx:
            if proj:
                return d.parent().one(), dx
            return oo
        nx = n(xP[0], xP[1]) if proj else n(xP)
        if proj:
            return nx, dx
        return nx / dx


def compare_via_evaluation(left, right):
    r"""
    Test if two elliptic-curve morphisms are equal by evaluating
    them at enough points.

    INPUT:

    - ``left``, ``right`` -- :class:`EllipticCurveHom` objects

    ALGORITHM:

    We use the fact that two isogenies of equal degree `d` must be
    the same if and only if they behave identically on more than
    `4d` points. (It suffices to check this on a few points that
    generate a large enough subgroup.)

    If the domain curve does not have sufficiently many rational
    points, the base field is extended first: Taking an extension
    of degree `O(\log(d))` suffices.

    EXAMPLES::

        sage: E = EllipticCurve(GF(83), [1,0])
        sage: phi = E.isogeny(12*E.0, model='montgomery'); phi
        Isogeny of degree 7 from Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 83 to Elliptic Curve defined by y^2 = x^3 + 70*x^2 + x over Finite Field of size 83
        sage: psi = phi.dual(); psi
        Isogeny of degree 7 from Elliptic Curve defined by y^2 = x^3 + 70*x^2 + x over Finite Field of size 83 to Elliptic Curve defined by y^2 = x^3 + x over Finite Field of size 83
        sage: from sage.schemes.elliptic_curves.hom_composite import EllipticCurveHom_composite
        sage: mu = EllipticCurveHom_composite.from_factors([phi, psi])
        sage: from sage.schemes.elliptic_curves.hom import compare_via_evaluation
        sage: compare_via_evaluation(mu, E.scalar_multiplication(7))
        True

    .. SEEALSO::

        - ``EllipticCurveHom_composite._richcmp_``
    """
    if left.domain() != right.domain():
        return False
    if left.codomain() != right.codomain():
        return False
    if left.degree() != right.degree():
        return False

    E = left.domain()
    F = E.base_ring()

    d = left.degree()
    if isinstance(F, finite_field_base.FiniteField):
        # check at a random rational point first
        P = E.random_point()
        if left(P) != right(P):
            return False

        # then extend to a field with enough points to conclude
        q = F.cardinality()
        e = integer_floor(1 + 2 * (2*d.sqrt() + 1).log(q))  # from Hasse bound
        e = next(i for i, n in enumerate(E.count_points(e+1), 1) if n > 4*d)
        EE = E.base_extend(F.extension(e, 'U'))  # named extension is faster
        Ps = EE.gens()
        return all(left._eval(P) == right._eval(P) for P in Ps)

    if isinstance(F, number_field_base.NumberField):
        for _ in range(100):
            P = E.lift_x(F.random_element(), extend=True)
            if P._has_order_at_least(4*d + 1, attempts=50):
                # if P.height(precision=250) == 0:  # slow sometimes
                return left._eval(P) == right._eval(P)
        assert False, "couldn't find a point of large enough order"

    else:
        raise NotImplementedError('not implemented for this base field')


def find_post_isomorphism(phi, psi):
    r"""
    Given two isogenies `\phi: E\to E'` and `\psi: E\to E''`
    which are equal up to post-isomorphism defined over the
    same field, find that isomorphism.

    In other words, this function computes an isomorphism
    `\alpha: E'\to E''` such that `\alpha\circ\phi = \psi`.

    ALGORITHM:

    Start with a list of all isomorphisms `E'\to E''`. Then
    repeatedly evaluate `\phi` and `\psi` at random points
    `P` to filter the list for isomorphisms `\alpha` with
    `\alpha(\phi(P)) = \psi(P)`. Once only one candidate is
    left, return it. Periodically extend the base field to
    avoid getting stuck (say, if all candidate isomorphisms
    act the same on all rational points).

    EXAMPLES::

        sage: from sage.schemes.elliptic_curves.hom import find_post_isomorphism
        sage: E = EllipticCurve(GF(7^2), [1,0])
        sage: f = E.scalar_multiplication(1)
        sage: g = choice(E.automorphisms())
        sage: find_post_isomorphism(f, g) == g
        True

    ::

        sage: from sage.schemes.elliptic_curves.weierstrass_morphism import WeierstrassIsomorphism
        sage: from sage.schemes.elliptic_curves.hom_composite import EllipticCurveHom_composite
        sage: x = polygen(ZZ, 'x')
        sage: F.<i> = GF(883^2, modulus=x^2+1)
        sage: E = EllipticCurve(F, [1,0])
        sage: P = E.lift_x(117)
        sage: Q = E.lift_x(774)
        sage: w = WeierstrassIsomorphism(E, [i,0,0,0])
        sage: phi = EllipticCurveHom_composite(E, [P,w(Q)]) * w
        sage: psi = EllipticCurveHom_composite(E, [Q,w(P)])
        sage: phi.kernel_polynomial() == psi.kernel_polynomial()
        True
        sage: find_post_isomorphism(phi, psi)
        Elliptic-curve morphism:
          From: Elliptic Curve defined by y^2 = x^3 + 320*x + 482 over Finite Field in i of size 883^2
          To:   Elliptic Curve defined by y^2 = x^3 + 320*x + 401 over Finite Field in i of size 883^2
          Via:  (u,r,s,t) = (882*i, 0, 0, 0)
    """
    E = phi.domain()
    if psi.domain() != E:
        raise ValueError('domains do not match')

    isos = phi.codomain().isomorphisms(psi.codomain())
    if not isos:
        raise ValueError('codomains not isomorphic')

    F = E.base_ring()

    if isinstance(F, finite_field_base.FiniteField):
        while len(isos) > 1:
            for _ in range(20):
                P = E.random_point()
                im_phi, im_psi = (phi._eval(P), psi._eval(P))
                isos = [iso for iso in isos if iso._eval(im_phi) == im_psi]
                if len(isos) <= 1:
                    break
            else:
                E = E.base_extend(E.base_field().extension(2, 'U'))  # named extension is faster

    elif isinstance(F, number_field_base.NumberField):
        for _ in range(100):
            P = E.lift_x(F.random_element(), extend=True)
            if P.has_finite_order():
                continue
            break
        else:
            assert False, "couldn't find a point of infinite order"
        im_phi, im_psi = (phi._eval(P), psi._eval(P))
        isos = [iso for iso in isos if iso._eval(im_phi) == im_psi]

    else:
        # fall back to generic method
        sc = psi.scaling_factor() / phi.scaling_factor()
        isos = [iso for iso in isos if iso.u == sc]

    assert len(isos) <= 1
    if isos:
        return isos[0]

    # found no suitable isomorphism -- either doesn't exist or a bug
    raise ValueError('isogenies not equal up to post-isomorphism')


def compute_trace_generic(phi):
    r"""
    Compute the trace of the given elliptic-curve endomorphism.

    ALGORITHM: Simple variant of Schoof's algorithm.
    For enough small primes `\ell`, we find an order-`\ell` point `P`
    on `E` and use a discrete-logarithm calculation to find the unique
    scalar `t_\ell \in \{0,...,\ell-1\}` such that
    `\varphi^2(P)+[\deg(\varphi)]P = [t_\ell]\varphi(P)`.
    Then `t_\ell` equals the trace of `\varphi` modulo `\ell`, which
    can therefore be recovered using the Chinese remainder theorem.

    EXAMPLES:

    It works over finite fields::

        sage: from sage.schemes.elliptic_curves.hom import compute_trace_generic
        sage: E = EllipticCurve(GF(31337), [1,1])
        sage: compute_trace_generic(E.frobenius_endomorphism())
        314

    It works over `\QQ`::

        sage: from sage.schemes.elliptic_curves.hom import compute_trace_generic
        sage: E = EllipticCurve(QQ, [1,2,3,4,5])
        sage: dbl = E.scalar_multiplication(2)
        sage: compute_trace_generic(dbl)
        4

    It works over number fields (for a CM curve)::

        sage: from sage.schemes.elliptic_curves.hom import compute_trace_generic
        sage: x = polygen(QQ)
        sage: K.<t> = NumberField(5*x^2 - 2*x + 1)
        sage: E = EllipticCurve(K, [1,0])
        sage: phi = E.isogeny([t,0,1], codomain=E)  # phi = 2 + i
        sage: compute_trace_generic(phi)
        4

    TESTS:

    Check on random elliptic curves over finite fields that
    the result for Frobenius matches
    :meth:`~sage.schemes.elliptic_curves.ell_finite_field.EllipticCurve_finite_field.trace_of_frobenius`::

        sage: from sage.schemes.elliptic_curves.hom import compute_trace_generic
        sage: p = random_prime(10^3)
        sage: e = randrange(1, ceil(log(10^5,p)))
        sage: F.<t> = GF((p, e))
        sage: E = choice(EllipticCurve(j=F.random_element()).twists())
        sage: pi = E.frobenius_endomorphism()
        sage: compute_trace_generic(pi) == E.trace_of_frobenius()
        True

    Check that the nonexistence of `p`-torsion for supersingular curves
    does not cause trouble::

        sage: from sage.schemes.elliptic_curves.hom import compute_trace_generic
        sage: E = EllipticCurve(GF(5), [0,1])
        sage: E.division_polynomial(5)
        4
        sage: m7 = E.scalar_multiplication(7)
        sage: compute_trace_generic(-m7)
        -14
    """
    from sage.groups.generic import discrete_log
    from sage.rings.finite_rings.integer_mod import Mod
    from sage.schemes.elliptic_curves.ell_field import point_of_order
    from sage.sets.primes import Primes

    E = phi.domain()
    if phi.codomain() != E:
        raise ValueError('trace only makes sense for endomorphisms')

    d = phi.degree()

    M = 4 * d.isqrt() + 1  # |trace| <= 2 sqrt(deg)
    tr = Mod(0,1)

    F = E.base_field()
    p = F.characteristic()
    if p:
        s = phi.scaling_factor()
        if s:
            tr = Mod(ZZ(s + d/s), p)

    for l in Primes():
        if tr.modulus() >= M:
            break
        if l == p:
            continue
        P = point_of_order(E, l)

        Q = phi._eval(P)
        if not Q:  # we learn nothing when P lies in the kernel
            continue
        R = phi._eval(Q)
        t = discrete_log(R + d*P, Q, ord=l, operation='+')
#        assert not R - t*Q + d*P

        tr = tr.crt(Mod(t, l))

    return tr.lift_centered()
