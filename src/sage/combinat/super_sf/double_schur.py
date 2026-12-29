r"""
Schur Basis of Double Supersymmetric Functions

AUTHORS:

- Shriya M
"""
from . import super_sfa

class double_SupersymFunctionAlgebra_schur(super_sfa.SuperSymAlgebra_generic):
    r"""
    Schur double supersymmetric functions.

    The *double Schur supersymmetric function* defined on variables `\mathbf{x}`,
    `\mathbf{y}`, and `\mathbf{\alpha}`, `s_\lambda(\mathbf{x} \mid \mathbf{y}) \mid \mid \mathbf{\alpha}`,
    is given as

    .. MATH::

        s_\lambda \ \mu(\mathbf{x} \mid \mathbf{y}) = \text{det}([h_{\lambda_i - \mu_j - i + j}(\mathbf{x} \mid \mathbf{y} \mid \mid \sigma^{\mu_j - j + 1} \mathbf{\alpha})]_{i,j=1}^{l})

    where `\lambda = (\lambda_1, \lambda_2, \ldots, \lambda_l)` is a partition and `l = \mid \lambda \mid`.

    These form a non-graded multiplicative basis for the ring of supersymmetric
    functions.

    REFERENCES:

    - [BHS25]_

    INPUT:

    - ``Supersym`` -- ring of double supersymmetric functions

    EXAMPLES::

        sage: from sage.combinat.super_sf.double_supersym import DoubleSupersymmetricFunctions
        sage: Sym = DoubleSuperSymmetricFunctions(QQ)
        sage: s = Sym.s()
        sage: s
        Supersymmetric functions over Rational Field in the double Schur basis
    """
    def __init__(self, Supersym, basis_name="double Schur"):
        super_sfa.SuperSymAlgebra_generic.__init__(self, SuperSym=Supersym, graded=False,
                                                    prefix='s', basis_name=basis_name)
    class Element:
        def expand(self)