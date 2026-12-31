# sage.doctest: needs sage.rings.finite_rings
r"""
Drinfeld module morphisms

This module provides the class
:class:`sage.rings.function_field.drinfeld_modules.morphism.DrinfeldModuleMorphism`.

AUTHORS:
- Antoine Leudière (2022-04)
"""

# *****************************************************************************
#        Copyright (C) 2022 Antoine Leudière <antoine.leudiere@inria.fr>
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 2 of the License, or
#  (at your option) any later version.
#                   http://www.gnu.org/licenses/
# *****************************************************************************


from sage.categories.morphism import Morphism
from sage.matrix.constructor import matrix
from sage.matrix.special import block_diagonal_matrix, companion_matrix
from sage.misc.inherit_comparison import InheritComparisonClasscallMetaclass
from sage.misc.latex import latex
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.structure.element import coerce_binop
from sage.structure.unique_representation import UniqueRepresentation


class DrinfeldModuleMorphism(Morphism, UniqueRepresentation,
                             metaclass=InheritComparisonClasscallMetaclass):
    r"""
    This class represents Drinfeld `\GF{q}[T]`-module morphisms.

    Let `\phi` and `\psi` be two Drinfeld `\GF{q}[T]`-modules over
    a field `K`. A *morphism of Drinfeld modules* `\phi \to \psi` is an
    Ore polynomial `f \in K\{\tau\}` such that `f \phi_a = \psi_a f` for
    every `a \in \GF{q}[T]`. In our case, this is equivalent to `f
    \phi_T = \psi_T f`. An *isogeny* is a nonzero morphism.

    To create a morphism object, the user should never explicitly
    instantiate :class:`DrinfeldModuleMorphism`, but rather call the
    parent homset with the defining Ore polynomial::

        sage: Fq = GF(4)
        sage: A.<T> = Fq[]
        sage: K.<z> = Fq.extension(3)
        sage: phi = DrinfeldModule(A, [z, z^2 + z, z^2 + z])
        sage: tau = phi.ore_variable()
        sage: ore_pol = tau + z^5 + z^3 + z + 1
        sage: psi = phi.velu(ore_pol)
        sage: morphism = Hom(phi, psi)(ore_pol)
        sage: morphism
        Drinfeld Module morphism:
          From: Drinfeld module defined by T |--> (z^2 + z)*τ^2 + (z^2 + z)*τ + z
          To:   Drinfeld module defined by T |--> (z^5 + z^2 + z + 1)*τ^2 + (z^4 + z + 1)*τ + z
          Defn: τ + z^5 + z^3 + z + 1


    The given Ore polynomial must indeed define a morphism::

        sage: morphism = Hom(phi, psi)(1)
        Traceback (most recent call last):
        ...
        ValueError: Ore polynomial does not define a morphism

    One can get basic data on the morphism::

        sage: morphism.domain()
        Drinfeld module defined by T |--> (z^2 + z)*τ^2 + (z^2 + z)*τ + z
        sage: morphism.domain() is phi
        True

        sage: morphism.codomain()
        Drinfeld module defined by T |--> (z^5 + z^2 + z + 1)*τ^2 + (z^4 + z + 1)*τ + z
        sage: morphism.codomain() is psi
        True

    ::

        sage: morphism.ore_polynomial()
        τ + z^5 + z^3 + z + 1
        sage: morphism.ore_polynomial() is ore_pol
        True

    One can check various properties::

        sage: morphism.is_zero()
        False
        sage: morphism.is_isogeny()
        True
        sage: morphism.is_endomorphism()
        False
        sage: morphism.is_isomorphism()
        False

    TESTS::

        sage: morphism.parent() is Hom(phi, psi)
        True
        sage: Hom(phi, psi)(morphism) == morphism
        True

    ::

        sage: phi.frobenius_endomorphism().parent() == End(phi)
        True
        sage: End(phi)(0).parent() == End(phi)
        True

    For the sake of completeness, we explain how the user can directly
    instantiate the class, even though this should never be explicitly
    done::

        sage: from sage.rings.function_field.drinfeld_modules.morphism import DrinfeldModuleMorphism
        sage: DrinfeldModuleMorphism(Hom(phi, psi), ore_pol)
        Drinfeld Module morphism:
          From: Drinfeld module defined by T |--> (z^2 + z)*τ^2 + (z^2 + z)*τ + z
          To:   Drinfeld module defined by T |--> (z^5 + z^2 + z + 1)*τ^2 + (z^4 + z + 1)*τ + z
          Defn: τ + z^5 + z^3 + z + 1
        sage: DrinfeldModuleMorphism(Hom(phi, psi), ore_pol) is morphism
        True
    """
    @staticmethod
    def __classcall_private__(cls, parent, x):
        """
        Create the morphism.

        INPUT:

        - ``cls`` -- the class ``DrinfeldModuleMorphism``

        - ``parent`` -- the Drinfeld module homset

        - ``x`` -- a morphism of Drinfeld modules or an element
          (either an Ore polynomial or an element in the base
          ring) defining it

        TESTS::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: End(phi)(T + 1)
            Endomorphism of Drinfeld module defined by T |--> τ^2 + τ + z6
              Defn: τ^2 + τ + z6 + 1

        ::

            sage: tau = phi.ore_variable()
            sage: psi = DrinfeldModule(A, [z6, z6^4 + z6^2 + 1, 1])
            sage: morphism = Hom(phi, psi)(tau + z6^5 + z6^2 + 1)
            sage: morphism is Hom(phi, psi)(morphism)
            True

        ::

            sage: from sage.rings.function_field.drinfeld_modules.morphism import DrinfeldModuleMorphism
            sage: morphism = DrinfeldModuleMorphism(Sets(), tau + 1)
            Traceback (most recent call last):
            ...
            TypeError: parent should be a DrinfeldModuleHomset
        """
        from sage.rings.function_field.drinfeld_modules.homset import (
            DrinfeldModuleHomset,
        )
        if not isinstance(parent, DrinfeldModuleHomset):
            raise TypeError('parent should be a DrinfeldModuleHomset')
        domain = parent.domain()
        codomain = parent.codomain()
        A = domain.category().function_ring()
        # NOTE: it used to be x.parent() is parent, but this was False.
        # DrinfeldModuleHomset inherits Homset, which does NOT inherit
        # UniqueRepresentation
        if x.parent() == parent:
            # x is a DrinfeldModuleMorphism
            ore_pol = x.ore_polynomial()
        elif domain is codomain and A.has_coerce_map_from(x.parent()):
            # x is in the function field; we return the endomorphism phi_x
            ore_pol = domain(A(x))
        else:
            # x is an Ore polynomial
            ore_pol = domain.ore_polring()(x)
        if ore_pol * domain.gen() != codomain.gen() * ore_pol:
            raise ValueError('Ore polynomial does not define a morphism')
        return cls.__classcall__(cls, parent, ore_pol)

    def __init__(self, parent, ore_pol) -> None:
        r"""
        Initialize ``self``.

        INPUT:

        - ``parent`` -- the Drinfeld module homset

        - ``ore_pol`` -- the Ore polynomial that defines the morphism

        TESTS::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: psi = DrinfeldModule(A, [z6, z6^4 + z6^2 + 1, 1])
            sage: tau = phi.ore_variable()
            sage: morphism = Hom(phi, psi)(tau + z6^5 + z6^2 + 1)
            sage: morphism._domain is phi
            True
            sage: morphism._codomain is psi
            True
            sage: morphism._ore_polynomial == tau + z6^5 + z6^2 + 1
            True
        """
        super().__init__(parent)
        self._domain = parent.domain()
        self._codomain = parent.codomain()
        self._ore_polynomial = ore_pol

    def _latex_(self) -> str:
        r"""
        Return a LaTeX representation of the morphism.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: psi = DrinfeldModule(A, [z6, z6^4 + z6^2 + 1, 1])
            sage: tau = phi.ore_variable()
            sage: morphism = Hom(phi, psi)(tau + z6^5 + z6^2 + 1)
            sage: latex(morphism)
            τ + z_{6}^{5} + z_{6}^{2} + 1
        """
        return f'{latex(self._ore_polynomial)}'

    def _repr_(self) -> str:
        r"""
        Return a string representation of the morphism.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: psi = DrinfeldModule(A, [z6, z6^4 + z6^2 + 1, 1])
            sage: tau = phi.ore_variable()
            sage: morphism = Hom(phi, psi)(tau + z6^5 + z6^2 + 1)
            sage: morphism
            Drinfeld Module morphism:
              From: Drinfeld module defined by T |--> τ^2 + τ + z6
              To:   Drinfeld module defined by T |--> τ^2 + (z6^4 + z6^2 + 1)*τ + z6
              Defn: τ + z6^5 + z6^2 + 1
        """
        if self.is_identity():
            return f'Identity morphism of {self._domain}'
        if self.is_endomorphism():
            return f'Endomorphism of {self._domain}\n' \
                   f'  Defn: {self._ore_polynomial}'
        return f'Drinfeld Module morphism:\n' \
                   f'  From: {self._domain}\n'  \
                   f'  To:   {self._codomain}\n' \
                   f'  Defn: {self._ore_polynomial}'

    def __hash__(self) -> int:
        r"""
        Return a hash of ``self``.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: psi = DrinfeldModule(A, [z6, z6^4 + z6^2 + 1, 1])
            sage: tau = phi.ore_variable()
            sage: morphism = Hom(phi, psi)(tau + z6^5 + z6^2 + 1)
            sage: hash(morphism)  # random
            -4214883752078138009
        """
        return hash((self._domain, self._codomain, self._ore_polynomial))

    def is_zero(self) -> bool:
        r"""
        Return ``True`` whether the morphism is the zero morphism.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: psi = DrinfeldModule(A, [z6, z6^4 + z6^2 + 1, 1])
            sage: tau = phi.ore_variable()
            sage: morphism = Hom(phi, psi)(tau + z6^5 + z6^2 + 1)
            sage: morphism.is_zero()
            False

        ::

            sage: zero_morphism = End(phi)(0)
            sage: zero_morphism.is_zero()
            True
        """
        return self._ore_polynomial.is_zero()

    def is_identity(self) -> bool:
        r"""
        Return ``True`` whether the morphism is the identity morphism.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: morphism = End(phi)(1)
            sage: morphism.is_identity()
            True

        ::

            sage: psi = DrinfeldModule(A, [z6, z6^4 + z6^2 + 1, 1])
            sage: tau = phi.ore_variable()
            sage: morphism = Hom(phi, psi)(tau + z6^5 + z6^2 + 1)
            sage: morphism.is_identity()
            False
        """
        return self._ore_polynomial == 1

    def is_isogeny(self) -> bool:
        r"""
        Return ``True`` whether the morphism is an isogeny.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: psi = DrinfeldModule(A, [z6, z6^4 + z6^2 + 1, 1])
            sage: tau = phi.ore_variable()
            sage: morphism = Hom(phi, psi)(tau + z6^5 + z6^2 + 1)
            sage: morphism.is_isogeny()
            True

        ::

            sage: zero_morphism = End(phi)(0)
            sage: zero_morphism.is_isogeny()
            False

        ::

            sage: identity_morphism = End(phi)(1)
            sage: identity_morphism.is_isogeny()
            True

        ::

            sage: frobenius_endomorphism = phi.frobenius_endomorphism()
            sage: frobenius_endomorphism.is_isogeny()
            True
        """
        return not self.is_zero()

    def is_isomorphism(self) -> bool:
        r"""
        Return ``True`` whether the morphism is an isomorphism.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: psi = DrinfeldModule(A, [z6, z6^4 + z6^2 + 1, 1])
            sage: tau = phi.ore_variable()
            sage: morphism = Hom(phi, psi)(tau + z6^5 + z6^2 + 1)
            sage: morphism.is_isomorphism()
            False

        ::

            sage: zero_morphism = End(phi)(0)
            sage: zero_morphism.is_isomorphism()
            False

        ::

            sage: identity_morphism = End(phi)(1)
            sage: identity_morphism.is_isomorphism()
            True

        ::

            sage: frobenius_endomorphism = phi.frobenius_endomorphism()
            sage: frobenius_endomorphism.is_isomorphism()
            False
        """
        return self.is_isogeny() and self._ore_polynomial.degree() == 0

    def ore_polynomial(self):
        r"""
        Return the Ore polynomial that defines the morphism.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: psi = DrinfeldModule(A, [z6, z6^4 + z6^2 + 1, 1])
            sage: tau = phi.ore_variable()
            sage: morphism = Hom(phi, psi)(tau + z6^5 + z6^2 + 1)
            sage: ore_pol = morphism.ore_polynomial()
            sage: ore_pol
            τ + z6^5 + z6^2 + 1

        ::

            sage: ore_pol * phi(T) == psi(T) * ore_pol
            True
        """
        return self._ore_polynomial

    def degree(self):
        r"""
        Return the degree of this isogeny, that is, by definition,
        the `\tau`-degree of its defining Ore polynomial.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z6> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z6, 1, 1])
            sage: f = phi.frobenius_endomorphism()
            sage: f
            Endomorphism of Drinfeld module defined by T |--> τ^2 + τ + z6
              Defn: τ^6
            sage: f.degree()
            6
        """
        return self._ore_polynomial.degree()

    @coerce_binop
    def __add__(self, other):
        r"""
        Return the sum of this morphism and ``other``.

        INPUT:

        - ``other`` -- a morphism of Drinfeld modules in the
          same category

        TESTS::

            sage: Fq = GF(5)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 0, 1, z])
            sage: tau = phi.ore_variable()
            sage: f = phi.hom(tau + 1)
            sage: g = T * f
            sage: f + g  # indirect doctest
            Drinfeld Module morphism:
              From: Drinfeld module defined by T |--> z*τ^3 + τ^2 + z
              To:   Drinfeld module defined by T |--> (2*z^2 + 4*z + 4)*τ^3 + (3*z^2 + 2*z + 2)*τ^2 + (2*z^2 + 3*z + 4)*τ + z
              Defn: (2*z^2 + 4*z + 4)*τ^4 + (z + 1)*τ^3 + τ^2 + (2*z^2 + 4*z)*τ + z + 1

        We check that coercion from the function ring works::

            sage: F = phi.frobenius_endomorphism()
            sage: F + T
            Endomorphism of Drinfeld module defined by T |--> z*τ^3 + τ^2 + z
              Defn: (z + 1)*τ^3 + τ^2 + z
        """
        return self.parent()(self.ore_polynomial() + other.ore_polynomial())

    def _composition_(self, other, H):
        r"""
        Return the composite of this morphism and ``other``.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 1, z, z^2])
            sage: f = phi.frobenius_endomorphism()
            sage: f
            Endomorphism of Drinfeld module defined by T |--> z^2*τ^3 + z*τ^2 + τ + z
              Defn: τ^3
            sage: f * f  # indirect doctest
            Endomorphism of Drinfeld module defined by T |--> z^2*τ^3 + z*τ^2 + τ + z
              Defn: τ^6
        """
        return H(self.ore_polynomial() * other.ore_polynomial())

    def inverse(self):
        r"""
        Return the inverse of this morphism.

        Only morphisms defined by constant nonzero Ore
        polynomials are invertible.

        EXAMPLES::

            sage: Fq = GF(5)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 1, z, z^2])
            sage: f = phi.hom(2); f
            Endomorphism of Drinfeld module defined by T |--> z^2*τ^3 + z*τ^2 + τ + z
              Defn: 2
            sage: f.inverse()
            Endomorphism of Drinfeld module defined by T |--> z^2*τ^3 + z*τ^2 + τ + z
              Defn: 3

        Inversion of general isomorphisms between different Drinfeld modules
        also works::

            sage: g = phi.hom(z); g
            Drinfeld Module morphism:
              From: Drinfeld module defined by T |--> z^2*τ^3 + z*τ^2 + τ + z
              To:   Drinfeld module defined by T |--> z^2*τ^3 + (z^2 + 2*z + 3)*τ^2 + (z^2 + 3*z)*τ + z
              Defn: z
            sage: g.inverse()
            Drinfeld Module morphism:
              From: Drinfeld module defined by T |--> z^2*τ^3 + (z^2 + 2*z + 3)*τ^2 + (z^2 + 3*z)*τ + z
              To:   Drinfeld module defined by T |--> z^2*τ^3 + z*τ^2 + τ + z
              Defn: 3*z^2 + 4

        When the morphism is not invertible, an error is raised::

            sage: F = phi.frobenius_endomorphism()
            sage: F.inverse()
            Traceback (most recent call last):
            ...
            ZeroDivisionError: this morphism is not invertible
        """
        return self.__invert__()

    def __invert__(self):
        r"""
        Return the inverse of this morphism.

        TESTS::

            sage: Fq = GF(5)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: coeffs = [z] + [K.random_element() for _ in range(10)]
            sage: phi = DrinfeldModule(A, coeffs)
            sage: a = K.random_element()
            sage: while a.is_zero():
            ....:     a = K.random_element()
            sage: f = phi.hom(a)
            sage: g = ~f
            sage: (f*g).is_identity()
            True
            sage: (g*f).is_identity()
            True
        """
        if not self.is_isomorphism():
            raise ZeroDivisionError("this morphism is not invertible")
        H = self.codomain().Hom(self.domain())
        return H(~(self.ore_polynomial()[0]))

    def right_gcd(self, other):
        r"""
        Return the right gcd of this morphism and ``other``.

        If `u` and `v` are separable isogenies with the same domain,
        their right gcd is the separable isogeny whose kernel is
        `\ker u \cap \ker v`.

        INPUT:

        - ``other`` -- a morphism of Drinfeld modules with the
          same domain

        EXAMPLES::

            sage: Fq = GF(7)
            sage: A.<T> = Fq[]
            sage: F.<z> = Fq.extension(2)
            sage: phi = DrinfeldModule(A, [z, z, z, 1])
            sage: tau = phi.ore_variable()
            sage: u = phi.hom(tau + 3)
            sage: v = phi.hom(tau + 5)
            sage: u.right_gcd(v)
            Identity morphism of Drinfeld module defined by T |--> τ^3 + z*τ^2 + z*τ + z

        We underline that the right gcd of isogenies does not make sense
        when the isogenies have different domains::

            sage: psi = DrinfeldModule(A, [z, z, 1, 1])
            sage: w = psi.hom(tau + 1)
            sage: u.right_gcd(w)
            Traceback (most recent call last):
            ...
            ValueError: the two morphisms must have the same domain

        .. SEEALSO::

            :meth:`left_lcm`
        """
        if (not isinstance(other, DrinfeldModuleMorphism)
         or other.domain() is not self.domain()):
            raise ValueError("the two morphisms must have the same domain")
        u = self.ore_polynomial().right_gcd(other.ore_polynomial())
        return self.domain().hom(u)

    def left_lcm(self, other):
        r"""
        Return the left lcm of this morphism and ``other``.

        If `u` and `v` are separable isogenies with the same domain,
        their right gcd is the separable isogeny whose kernel is
        `\ker u + \ker v`.

        INPUT:

        - ``other`` -- a morphism of Drinfeld modules with the
          same domain

        EXAMPLES::

            sage: Fq = GF(7)
            sage: A.<T> = Fq[]
            sage: F.<z> = Fq.extension(2)
            sage: phi = DrinfeldModule(A, [z, z, z, 1])
            sage: tau = phi.ore_variable()
            sage: u = phi.hom(tau + 3)
            sage: v = phi.hom(tau + 5)
            sage: u.left_lcm(v)
            Drinfeld Module morphism:
              From: Drinfeld module defined by T |--> τ^3 + z*τ^2 + z*τ + z
              To:   Drinfeld module defined by T |--> τ^3 + z*τ^2 + (6*z + 1)*τ + z
              Defn: τ^2 + τ + 1

        We underline that the left lcm of isogenies does not make sense
        when the isogenies have different domains::

            sage: psi = DrinfeldModule(A, [z, z, 1, 1])
            sage: w = psi.hom(tau + 1)
            sage: v.left_lcm(w)
            Traceback (most recent call last):
            ...
            ValueError: the two morphisms must have the same domain

        .. SEEALSO::

            :meth:`right_gcd`
        """
        if (not isinstance(other, DrinfeldModuleMorphism)
         or other.domain() is not self.domain()):
            raise ValueError("the two morphisms must have the same domain")
        u = self._ore_polynomial.left_lcm(other._ore_polynomial)
        return self.domain().hom(u)

    def _motive_matrix(self):
        r"""
        Return the matrix giving the action of this morphism
        on the motives of the underlying Drinfeld modules.

        For internal use. Do not call this method directly.

        EXAMPLES::

            sage: Fq = GF(5)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 0, 1])
            sage: tau = phi.ore_variable()
            sage: u = tau^2 + (2*z^2 + 3*z + 3)*tau + (2*z + 3)
            sage: f = phi.hom(u)
            sage: f._motive_matrix()
            [                      T + 3 + z                 3 + 3*z + 2*z^2]
            [(1 + z + z^2)*T + 3 + 2*z - z^2               T + 2 - z + 2*z^2]
        """
        phi = self.domain()
        phiT = phi.gen()
        r = phiT.degree()
        K = phi.base_over_constants_field()
        S = phi.ore_polring()
        Frob = S.twisting_morphism()
        KT = PolynomialRing(K, name='T')

        # The first row:
        # we write u = u0 + u1*phiT + u2*phiT^2 + ...
        u = self.ore_polynomial()
        us = []
        while not u.is_zero():
            u, ui = u.right_quo_rem(phiT)
            us.append(ui)
        l = len(us)
        row = [KT([us[i][j] for i in range(l)]) for j in range(r)]
        rows = [row]

        # The next rows:
        # each row is obtained from the previous one by
        # applying the semi-linear transformation f |-> t*f
        inv = ~phiT[r]
        B = inv * phiT
        T = KT.gen()
        for i in range(1, r):
            twist = [c.map_coefficients(Frob) for c in row]
            row = [(inv * T - B[0]) * twist[-1]]
            row += [twist[j - 1] - B[j] * twist[-1] for j in range(1, r)]
            rows.append(row)

        return matrix(KT, rows)

    def norm(self, ideal=True):
        r"""
        Return the norm of this isogeny.

        INPUT:

        - ``ideal`` -- boolean (default: ``True``); if ``True``, return the
          norm as an ideal in the function ring of the Drinfeld modules; if
          ``False``, return the norm as an element in this function ring (only
          relevant for endomorphisms)

        EXAMPLES::

            sage: Fq = GF(5)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 0, 1, z])
            sage: tau = phi.ore_variable()
            sage: f = phi.hom(tau + 1)
            sage: f.norm()
            Principal ideal (T + 4) of Univariate Polynomial Ring in T over Finite Field of size 5

        The norm of the Frobenius endomorphism is equal to the characteristic::

            sage: F = phi.frobenius_endomorphism()
            sage: F.norm()
            Principal ideal (T^3 + 3*T + 3) of Univariate Polynomial Ring in T over Finite Field of size 5
            sage: phi.characteristic()
            T^3 + 3*T + 3

        For `a` in the underlying function ring, the norm of the
        endomorphism given by `\phi_a` is `a^r` where `r` is the rank::

            sage: g = phi.hom(T)
            sage: g.norm()
            Principal ideal (T^3) of Univariate Polynomial Ring in T over Finite Field of size 5

            sage: h = phi.hom(T+1)
            sage: h.norm()
            Principal ideal (T^3 + 3*T^2 + 3*T + 1) of Univariate Polynomial Ring in T over Finite Field of size 5

        For endomorphisms, the norm is not an ideal of `A` but it makes
        sense as an actual element of `A`. We can get this element by passing
        in the argument ``ideal=False``::

            sage: phi.hom(2*T).norm(ideal=False)
            3*T^3

            sage: f.norm(ideal=False)
            Traceback (most recent call last):
            ...
            ValueError: norm is defined as an actual element only for endomorphisms
        """
        nu = self._motive_matrix().det()
        # We cast to A
        A = self.domain().function_ring()
        if ideal:
            nu = A([c.in_base() for c in nu.monic().list()])
            return A.ideal(nu)
        if self.domain() is self.codomain():
            return A([c.in_base() for c in nu.list()])
        raise ValueError("norm is defined as an actual element only for endomorphisms")

    def dual_isogeny(self):
        r"""
        Return a dual isogeny to this morphism.

        By definition, a dual isogeny of `f : \phi \to \psi` is an
        isogeny `g : \psi \to \phi` such that the composite `g \circ f`
        is the multiplication by a generator of the norm of `f`.

        EXAMPLES::

            sage: Fq = GF(5)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 0, 1, z])
            sage: tau = phi.ore_variable()
            sage: f = phi.hom(tau + 1)
            sage: f
            Drinfeld Module morphism:
              From: Drinfeld module defined by T |--> z*τ^3 + τ^2 + z
              To:   Drinfeld module defined by T |--> (2*z^2 + 4*z + 4)*τ^3 + (3*z^2 + 2*z + 2)*τ^2 + (2*z^2 + 3*z + 4)*τ + z
              Defn: τ + 1
            sage: g = f.dual_isogeny()
            sage: g
            Drinfeld Module morphism:
              From: Drinfeld module defined by T |--> (2*z^2 + 4*z + 4)*τ^3 + (3*z^2 + 2*z + 2)*τ^2 + (2*z^2 + 3*z + 4)*τ + z
              To:   Drinfeld module defined by T |--> z*τ^3 + τ^2 + z
              Defn: z*τ^2 + (4*z + 1)*τ + z + 4

        We check that `f \circ g` (resp. `g \circ f`) is the multiplication
        by the norm of `f`::

            sage: a = f.norm().gen(); a
            T + 4
            sage: g * f == phi.hom(a)
            True

            sage: psi = f.codomain()
            sage: f * g == psi.hom(a)
            True

        TESTS::

            sage: zero = phi.hom(0)
            sage: zero.dual_isogeny()
            Traceback (most recent call last):
            ...
            ValueError: the dual isogeny of the zero morphism is not defined
        """
        if not self.is_isogeny():
            raise ValueError("the dual isogeny of the zero morphism is not defined")
        nu = self._motive_matrix().det().monic()
        A = self.domain().function_ring()
        nu = A([c.in_base() for c in nu.list()])
        dual = self.domain()(nu) // self.ore_polynomial()
        return self.codomain().hom(dual, codomain=self.domain())

    def characteristic_polynomial(self, var='X'):
        r"""
        Return the characteristic polynomial of this endomorphism.

        INPUT:

        - ``var`` -- string (default: ``X``), the name of the
          variable of the characteristic polynomial

        EXAMPLES::

            sage: Fq = GF(5)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 0, 1, z])

            sage: f = phi.frobenius_endomorphism()
            sage: f.characteristic_polynomial()
            X^3 + (T + 1)*X^2 + (2*T + 3)*X + 2*T^3 + T + 1

        We verify, on an example, that the characteristic polynomial
        of a morphism corresponding to `\phi_a` is `(X-a)^r` where `r`
        is the rank::

            sage: g = phi.hom(T^2 + 1)
            sage: chi = g.characteristic_polynomial()
            sage: chi.factor()
            (X + 4*T^2 + 4)^3

        An example with another variable name::

            sage: f.characteristic_polynomial(var='Y')
            Y^3 + (T + 1)*Y^2 + (2*T + 3)*Y + 2*T^3 + T + 1

        TESTS::

            sage: tau = phi.ore_variable()
            sage: isog = phi.hom(tau + 1)
            sage: isog.characteristic_polynomial()
            Traceback (most recent call last):
            ...
            ValueError: characteristic polynomial is only defined for endomorphisms
        """
        if self.domain() is not self.codomain():
            raise ValueError("characteristic polynomial is only defined for endomorphisms")
        P = self._motive_matrix().charpoly()
        # We cast to the correct parent
        A = self.domain().function_ring()
        parent = PolynomialRing(A, name=var)
        return parent([A([c.in_base() for c in co.list()]) for co in P.list()])

    def charpoly(self, var='X'):
        r"""
        Return the characteristic polynomial of this endomorphism.

        INPUT:

        - ``var`` -- string (default: ``'X'``); the name of the
          variable of the characteristic polynomial

        EXAMPLES::

            sage: Fq = GF(5)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 0, 1, z])

            sage: f = phi.frobenius_endomorphism()
            sage: chi = f.charpoly()
            sage: chi
            X^3 + (T + 1)*X^2 + (2*T + 3)*X + 2*T^3 + T + 1

        We check that the characteristic polynomial annihilates the
        morphism (Cayley-Hamilton's theorem)::

            sage: chi(f)
            Endomorphism of Drinfeld module defined by T |--> z*τ^3 + τ^2 + z
              Defn: 0

        We verify, on an example, that the characteristic polynomial
        of the morphism corresponding to `\phi_a` is `(X-a)^r` where `r`
        is the rank::

            sage: g = phi.hom(T^2 + 1)
            sage: g.charpoly().factor()
            (X + 4*T^2 + 4)^3

        An example with another variable name::

            sage: f.charpoly(var='Y')
            Y^3 + (T + 1)*Y^2 + (2*T + 3)*Y + 2*T^3 + T + 1
        """
        return self.characteristic_polynomial(var)

    def anderson_motive(self, names_domain=None, names_codomain=None):
        r"""
        Return the morphism giving the action of this morphism on
        the Anderson motives.

        INPUT:

        - ``names_domain`` -- a string of a list of strings (default:
          ``None``), the names of the vector of the canonical basis
          of the Anderson motive of the domain of this isogeny; if
          ``None``, elements are represented as row vectors

        - ``names_codomain`` -- a string of a list of strings (default:
          ``None``), the same with the codomain

        EXAMPLES::

            sage: Fq = GF(5)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 0, 1, z])
            sage: tau = phi.ore_variable()
            sage: u = phi.hom(tau + 1)
            sage: f = u.anderson_motive()
            sage: f
            Morphism:
              From: Anderson motive of Drinfeld module defined by T |--> (2*z^2 + 4*z + 4)*τ^3 + (3*z^2 + 2*z + 2)*τ^2 + (2*z^2 + 3*z + 4)*τ + z
              To:   Anderson motive of Drinfeld module defined by T |--> z*τ^3 + τ^2 + z
            sage: f.matrix()
            [                1                 1                 0]
            [                0                 1                 1]
            [(3*z^2 + 4)*T + 4                 0         2*z^2 + 2]

        We underline that this construction is contravariant: the domain
        of `f` is the Anderson motive of the codomain of `u` and vice versa::

            sage: psi = u.codomain()
            sage: f.domain() is psi.anderson_motive()
            True
            sage: f.codomain() is phi.anderson_motive()
            True

        An example with given names::

            sage: f = u.anderson_motive(names_domain='a', names_codomain='b')
            sage: f
            Morphism:
              From: Anderson motive <b0, b1, b2> of Drinfeld module defined by T |--> (2*z^2 + 4*z + 4)*τ^3 + (3*z^2 + 2*z + 2)*τ^2 + (2*z^2 + 3*z + 4)*τ + z
              To:   Anderson motive <a0, a1, a2> of Drinfeld module defined by T |--> z*τ^3 + τ^2 + z

        .. SEEALSO::

            :mod:`sage.rings.function_field.drinfeld_modules.anderson_motive`
        """
        M = self.domain().anderson_motive(names=names_domain)
        N = self.codomain().anderson_motive(names=names_codomain)
        H = N.Hom(M)
        return H(self)

    def kernel_invariants(self, frobenius=False):
        r"""
        Return the invariant factors of the kernel of the morphism, relative to
        the fixed basis of the base field; optionally, return a Frobenius
        decomposition.

        Let `u` be the name of the morphism, let `\phi` be its domain.
        Then the rational points in the kernel of `u` form a finite
        submodule `\phi(\ker(u))` of the module of rational points of
        `\phi`. Consequently, there exist polynomials `d_1,\dots,
        d_\ell` in the function ring `A` such that `d_1 \mid d_2 \mid
        \cdots \mid d_\ell` and

        .. MATH::

            \phi(\ker(u)) \simeq A/(d_1) \times \cdots \times A/(d_\ell).

        The polynomials `d_1,\dots, d_\ell` are called the *invariant factors*
        of `\phi(\ker(u))`.

        Furthermore, there exist (non necessarily unique) rational
        points `x_1,\dots, x_\ell` such that, for every index
        `1\leqslant i \leqslant \ell`, `A/(d_i)` is isomorphic to the
        cyclic submodule `Ax_i` generated by `x_i`. In particular, we
        have

        .. MATH::

            \phi(\ker(u)) \simeq A x_1 \times \oplus \times A x_\ell.

        The family `x_1,\dots, x_\ell` is called a *Frobenius decomposition* of
        `\phi(\ker(u))`.

        .. NOTE::

            If the base field `K` is the same as the field of constants
            `\GF{q}`, this method assumes that the fixed `\GF{q}`-basis
            of `K` is `(1)`.

        INPUT:

        - ``frobenius`` (optional) -- if `True`, return a Frobenius
          decomposition

        OUTPUT:

        - If ``frobenius`` is set to ``False`` (default), then return a list of
          polynomials.
        - Otherwise, return a 2-tuple containing a list of polynomials and a
          list of elements in the base field.

        EXAMPLES::

            sage: Fq = GF(2)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(6)
            sage: phi = DrinfeldModule(A, [z, 1, 1])
            sage: psi = DrinfeldModule(A, [z, z^4 + z^2 + 1, 1])
            sage: t = phi.ore_variable()
            sage: u = Hom(phi, psi)(t + z^5 + z^2 + 1)
            sage: u.kernel_invariants(frobenius=True)
            ...
            ([T], [z^5 + z^2 + 1])

        ::

            sage: Fq = GF(3)
            sage: A.<T> = Fq[]
            sage: Fpp.<zpp> = Fq.extension(2)
            sage: K.<z> = Fpp.extension(8)
            sage: phi = DrinfeldModule(A, [K(zpp), 1, K(zpp)])
            sage: t = phi.ore_variable()
            sage: ore_pol = phi(T^3 + T + 1).right_gcd(t^2 - phi(T))
            sage: u = phi.hom(ore_pol)
            sage: invariant_factors, frobenius_decomposition = u.kernel_invariants(frobenius=True)
            sage: invariant_factors
            [T + 2]
            sage: frobenius_decomposition
            [2*z^15 + 2*z^14 + z^13 + z^11 + z^10 + z^8 + z^7 + z^5 + z^4 + z^3 + 1]

        In the example above, we observe that the kernel of the isogeny `u` is
        a cyclic module isomorphic to `\GF{q}[T]/(T + 2)`. This is not
        surprising: the isogeny has `\tau`-degree one, so its kernel is either
        trivial or one-dimensional over `\GF{q}`. We even observe that the
        unique invariant factor is the `norm` (see :meth:`norm`)::

            sage: [d1] = invariant_factors
            sage: [x1] = frobenius_decomposition
            sage: u.norm().gen() == d1
            True
            sage: u.ore_polynomial().right_divides(phi(d1))
            True

        ALGORITHM:

        The algorithm works by computing the Frobenius rational form of
        the matrix of the Ore polynomial `\phi_T` acting on the kernel
        of `u` (computed as an `\GF{q}`-vector space). See [LS2026]_,
        Algorithm 4, for details.

        TESTS:

        The base field must be finite::

            sage: Fq = GF(4)
            sage: A.<T> = Fq[]
            sage: K = A.fraction_field()
            sage: phi = DrinfeldModule(A, [K(T), 1, 0, 1, 0, 1])
            sage: phi.hom(0).kernel_invariants()
            Traceback (most recent call last):
            ...
            ValueError: the base field of the domain must be finite
            sage: phi.hom(1).kernel_invariants()
            Traceback (most recent call last):
            ...
            ValueError: the base field of the domain must be finite

        `frobenius` must be a boolean::

            sage: Fq = GF(7^7)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 1, z^2])
            sage: phi.frobenius_endomorphism().kernel_invariants(frobenius='Anne Quéffelec')
            Traceback (most recent call last):
            ...
            ValueError: `frobenius` must be a boolean

        The method works even if there is only one rational point in the
        kernel::

            sage: Fq = GF(7^7)
            sage: A.<T> = Fq[]
            sage: K.<z> = Fq.extension(3)
            sage: phi = DrinfeldModule(A, [z, 1, 2, 3, 4, 5, 6, 7*z^2])
            sage: u = phi.hom(T^10 + 6)
            sage: u.kernel_invariants(frobenius=True)
            ([], [0])

        The method works for Drinfeld modules for which the base field
        is also `\GF{q}`. First, we look at the case in which the kernel
        has only one rational point::

            sage: Fq.<z> = GF(9)
            sage: A.<T> = Fq[]
            sage: phi = DrinfeldModule(A, [z, 1, 2])
            sage: phi(T)(1) == 0
            False
            sage: phi.hom(T).kernel_invariants(frobenius=True)
            ([], [0])

        Now, we look at the case in which the kernel is all of the base
        field::

            sage: Fq.<z> = GF(131)
            sage: A.<T> = Fq[]
            sage: t = DrinfeldModule(A, [z, 1]).ore_variable()
            sage: phi_T = (t - 1)^4
            sage: phi = DrinfeldModule(A, phi_T)
            sage: phi(T)(1) == 0
            True
            sage: phi.hom(T).kernel_invariants(frobenius=True)
            ([T], [1])

        """
        # Check the input:
        if not isinstance(frobenius, bool):
            raise ValueError("`frobenius` must be a boolean")
        if not self.domain().is_finite():
            raise ValueError("the base field of the domain must be finite")

        # Get context objects:
        phi = self.domain()
        phi_T = phi.gen()
        K = phi.base_over_constants_field()
        A = phi.function_ring()
        Fq = A.base_ring()
        n = phi._base_degree_over_constants

        # The case in which the base field is the same as the field of
        # constants can be treated manually. In this scenario, there are
        # two possibilities:
        # 1. The kernel of u is one-dimensional, we can pick (1) as its
        #    basis, and the matrix of the action of phi on this kernel
        #    is simply the 1-1 matrix with entry phi_T(1). Its
        #    characteristic matrix is then the 1-1 whose sole entry is
        #    (T), and it is its own Smith normal form.
        # 2. The kernel of u only contains zero, and we conclude right
        #    away.
        if n == 1:
            if self.ore_polynomial()(K.one()) == 0:
                invariant_factors = [A.gen()]
                frobenius_decomposition = [K.one()]
            else:
                invariant_factors = []
                frobenius_decomposition = [K.zero()]
            return (invariant_factors, frobenius_decomposition) if frobenius else invariant_factors

        basis = K.basis_over(Fq)
        assert n == len(basis)

        # This function is useful shortly after:
        def vec_to_K(bi):
            """
            If `bi` is a vector of elements in Fq representing an element
            of K, return that element.
            """
            return sum(K(bi[i] * basis[i]) for i in range(n))

        # Compute an Fq-basis of the kernel of the morphism
        # (considering only rational points):
        ore = self.ore_polynomial()
        mat_ore = matrix([K(ore(ei)).vector() for ei in basis])
        ker_ore = mat_ore.left_kernel().basis()

        # If the kernel is trivial, we are done:
        if ker_ore == []:
            invariant_factors = []
            frobenius_decomposition = [K.zero()]
        else:
            # Put the result in a matrix:
            N = matrix(ker_ore).transpose()

            # Now, we compute the action of phi_T relative to said basis:
            Y = matrix([K(phi_T(vec_to_K(bi))).vector() for bi in ker_ore]).transpose()
            X = N.solve_right(Y)  # This is the action of phi_T

            # We can now compute the invariant factors of the morphism kernel:
            invariant_factors = [A(inv) for inv in X.rational_form(format='invariants')]

            # If the user asks for the Frobenius decomposition, there is still
            # work to do. Namely, get the Frobenius decomposition relative to
            # the basis of the kernel, and get the representation of these
            # vectors relative to the original basis.
            #
            # Unfortunately, at the moment, SageMath does not compute the
            # change-of-basis matrix along with the Frobenius normal form.
            # Consequently, we have to use the method ``is_similar`` with the
            # flag ``transformation`` set to ``True``, which is very costly.

            if frobenius:

                # Reconstruct the Frobenius normal form:
                F = block_diagonal_matrix([companion_matrix(A(inv)) \
                                           for inv in invariant_factors])

                # Compute the change-of-basis matrix:
                _, _S = F.is_similar(X, transformation=True)
                # Make sure we use a matrix with entries in Fq:
                base_S = _S.parent().base_ring()
                if base_S.is_finite() and base_S.has_coerce_map_from(Fq):
                    S = _S.change_ring(Fq)
                elif base_S == Fq.algebraic_closure():
                    S = _S.apply_map(lambda x:
                                     Fq(x.as_finite_field_element(minimal=True)[1]))
                else:
                    raise ValueError("could not convert _S to a matrix with entries in Fq")
                # Convert the elements of the change-of-basis matrix to elements
                # represented in the original basis:
                frobenius_matrix = N * S

                # Pick the correct columns:
                cols = frobenius_matrix.columns()
                frobenius_decomposition = []
                counter = 0
                for deg in [inv.degree() for inv in invariant_factors]:
                    frobenius_decomposition.append(phi.base_ring()(vec_to_K(cols[counter])))
                    counter += deg

        if frobenius:
            return invariant_factors, frobenius_decomposition
        return invariant_factors
