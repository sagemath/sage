r"""
Double Supersymmetric Functions

AUTHORS:

- Shriya M
"""
from sage.categories.graded_hopf_algebras import GradedHopfAlgebras
from sage.categories.principal_ideal_domains import PrincipalIdealDomains
from sage.categories.rings import Rings
from sage.categories.unique_factorization_domains import UniqueFactorizationDomains
from sage.structure.parent import Parent
from sage.structure.unique_representation import UniqueRepresentation
from . import double_hom_el
from . import double_schur

class DoubleSupersymmetricFunctions(UniqueRepresentation, Parent):
    r"""
    The abstract ring of commutative double supersymmetric functions.

    A *double supersymmetric function* is a function `f(\mathbf{x}|\mathbf{y}||\mathbf{\alpha})` defined
    over the variable sets `\mathbf{x}=(x_1, \cdots, x_m)`, `\mathbf{y}=(y_1, \cdots, y_n)` and
    `\mathbf{\alpha}=(\alpha_1, \cdots, \alpha_k)` such that it is supersymmetric in the `\mathbf{x}` variables and
    the `\mathbf{y}` variables and admits a multiparameter generalization `\mathbf{\alpha}` as well.

    INPUT:

    - ``R`` -- commutative ring

    REFERENCES:

    - [BHS25]_

    EXAMPLES::

        sage: from sage.combinat.super_sf.double_supersym import DoubleSupersymmetricFunctions
        sage: R = DoubleSupersymmetricFunctions(QQ)
        sage: TestSuite(R).run(skip="_test_fraction_field")
    """
    def __init__(self, R):
        if R not in Rings().Commutative():
            raise ValueError("the base ring must be a commutative ring")
        cat = GradedHopfAlgebras(R).Commutative().Cocommutative()
        if R in PrincipalIdealDomains():
            cat &= UniqueFactorizationDomains()
        Parent.__init__(self, base=R, category=cat.WithRealizations())

    def homogeneous(self):
        r"""
        The homogeneous basis of double supersymmetric functions.

        .. SEEALSO::

            :mod:`sage.combinat.super_sf.double_hom_el`

        EXAMPLES::

            sage: from sage.combinat.super_sf.double_supersym import DoubleSupersymmetricFunctions
            sage: s = DoubleSupersymmetricFunctions(QQ)
            sage: s.homogeneous()
            Supersymmetric functions over Rational Field in the homogeneous basis
        """
        return double_hom_el.double_SupersymFunctionAlgebra_hom_el(self)

    h = homogeneous

    def elementary(self):
        r"""
        The elementary basis of double supersymmetric functions.

        .. SEEALSO::

            :mod:`sage.combinat.super_sf.double_hom_el`

        EXAMPLES::

            sage: from sage.combinat.super_sf.double_supersym import DoubleSupersymmetricFunctions
            sage: s = DoubleSupersymmetricFunctions(QQ)
            sage: s.elementary()
            Supersymmetric functions over Rational Field in the homogeneous basis
        """
        return double_hom_el.double_SupersymFunctionAlgebra_hom_el(self, basis_name="double elementary")

    e = elementary

    def schur(self):
        r"""
        The Schur basis of double supersymmetric functions.

        .. SEEALSO::

            :mod:`sage.combinat.super_sf.double_schur`

        EXAMPLES::

            sage: from sage.combinat.super_sf.double_supersym import DoubleSupersymmetricFunctions
            sage: sym = DoubleSupersymmetricFunctions(QQ)
            sage: sym.schur()
            Supersymmetric functions over Rational Field in the Schur basis
        """
        return double_schur.double_SupersymFunctionAlgebra_schur(self)

    s = schur

    def _repr_(self):
        r"""
        Return the string representation of ``self``.

        EXAMPLES::

            sage: from sage.combinat.super_sf.double_supersym import DoubleSupersymmetricFunctions
            sage: R = DoubleSupersymmetricFunctions(QQ)
            sage: R._repr_()
            'Double Supersymmetric functions over Rational Field'
        """
        return "Double Supersymmetric functions over %s" % self._base
    