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
from sage.combinat.free_module import CombinatorialFreeModule
from . import double_hom_el
from . import double_schur

class DoubleSupersymmetricFunctions(UniqueRepresentation, Parent):
    def __init__(self, R):
        if R not in Rings().Commutative():
            raise ValueError("the base ring must be a commutative ring")
        cat = GradedHopfAlgebras(R).Commutative().Cocommutative()
        if R in PrincipalIdealDomains():
            cat &= UniqueFactorizationDomains()
        Parent.__init__(self, base=R, category=cat.WithRealizations())

    def homogeneous(self):
        return double_hom_el.double_SupersymFunctionAlgebra_hom_el(self)

    h = homogeneous

    def elementary(self):
        return double_hom_el.double_SupersymFunctionAlgebra_hom_el(self, basis_name="double elementary")

    e = elementary

    def schur(self):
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
    