r"""
Homogeneous and Elementary Basis of Double Supersymmetric Functions

AUTHORS:

- Shriya M
"""
from . import super_sfa
from itertools import combinations, combinations_with_replacement
from sage.misc.misc_c import prod
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.combinat.partition import _Partitions

class double_SupersymFunctionAlgebra_hom_el(super_sfa.SuperSymAlgebra_generic):
    r"""
    Double homogeneous and elementary supersymmetric functions.

    The *double homogeneous supersymmetric function* on variables `\mathbf{x}`,
    `\mathbf{y}` and `\mathbf{\alpha}` is defined as

    .. MATH::

        h_k(\mathbf{x} / \mathbf{y} \mid \mid \mathbf{\alpha}) = \sum_{a+b=k}\sum_{\substack{i_1 \geq \cdots \geq i_b \\ j_1 < \cdots < j_a}}
        (y_{j_1} - \alpha_{1 - j_1}) \cdots (y_{j_a} - \alpha_{a - j_a}) (x_{i_1} - \alpha_{a + 1 - i_1})
        \cdots (x_{i_b} - \alpha_{k - i_b}).

    The *double elementary supersymmetric function* is defined as

    .. MATH::

        e_k(\mathbf{x} / \mathbf{y} \mid \mid \mathbf{\alpha}) = \sum_{a+b=k}\sum_{\substack{i_1 > \cdots > i_b \\ j_1 \leq \cdots \leq j_a}}
        (y_{j_1} - \alpha_{1 - j_1}) \cdots (y_{j_a} - \alpha_{- a - j_a}) (x_{i_1} - \alpha_{- a - 1 - i_1})
        \cdots (x_{i_b} - \alpha_{- k - i_b}).

    These form multiplicative non-graded bases for the ring of supersymmetric
    functions.

    REFERENCES:

    - [BHS25]_

    INPUT:

    - ``Supersym`` -- the ring of supersymmetric functions
    - ``basis_name`` -- string (default: ``'double homogeneous'``); one of the following

        * ``'double homogeneous'`` - homogeneous basis of supersymmetric functions
        * ``'double elementary'`` - elementary basis of supersymmetric functions

    EXAMPLES::

        sage: from sage.combinat.super_sf.double_supersym import DoubleSupersymmetricFunctions
        sage: s = DoubleSupersymmetricFunctions(QQ)
        sage: h = s.h()
        sage: h
        Supersymmetric functions over Rational Field in the double homogeneous basis
        sage: e = s.e()
        sage: e
        Supersymmetric functions over Rational Field in the double elementary basis
    """
    def __init__(self, Supersym, basis_name="double homogeneous"):
        r"""
        Initialize ``self``.

        EXAMPLES::

            sage: from sage.combinat.super_sf.double_supersym import DoubleSupersymmetricFunctions
            sage: s = DoubleSupersymmetricFunctions(QQ)
            sage: h = s.h()
            sage: TestSuite(h).run()
        """
        prefix = ''
        if basis_name == 'double homogeneous':
            prefix = 'h'
        elif basis_name == 'double elementary':
            prefix = 'e'
        else:
            raise ValueError("invalid basis name")
        super_sfa.SuperSymAlgebra_generic.__init__(self, SuperSym=Supersym, graded=False,
                                                    prefix=prefix, basis_name=basis_name)

    def antipode(self, x):
        r"""
        Return the antipode of ``x``.

        INPUT:

        - ``x`` -- element of ``self``

        EXAMPLES::

            sage: from sage.combinat.super_sf.double_supersym import DoubleSupersymmetricFunctions
            sage: s = DoubleSupersymmetricFunctions(QQ)
            sage: e = s.e()
            sage: h = s.h()
            sage: f = e[6,5]

            sage: # Tests
            sage: h.antipode(h[2])
            h[1, 1] - h[2]
            sage: e(h.antipode(h[2]))
            e[2]
            sage: all(e(h[la].antipode()) == e[la] for la in Partitions(6))
            True
        """
        if self.basis_name == 'homogeneous':
            e = self.realization_of().e()
            el = e(x)
        elif self.basis_name == 'elementary':
            h = self.realization_of().h()
            el = h(x)

        return self.sum_of_terms((lam, (-1)**(sum(lam) % 2) * a)
                                    for lam, a in el)

    def coproduct_on_generators(self, n):
        r"""
        Return the coproduct on `h_n`.

        INPUT:

        - ``n`` -- integer

        EXAMPLES::

            sage: from sage.combinat.super_sf.super_sf import SuperSymmetricFunctions
            sage: s = SuperSymmetricFunctions(QQ)
            sage: h = s.h()
            sage: h.coproduct_on_generators(5)
            h[] # h[5] + h[1] # h[4] + h[2] # h[3] + h[3] # h[2] + h[4] # h[1] + h[5] # h[]
        """
        def P(i):
            return _Partitions([i]) if i else _Partitions([])

        T = self.tensor_square()
        return T.sum_of_monomials((P(j), P(n - j)) for j in range(n + 1))

    class Element(super_sfa.SuperSymAlgebra_generic.Element):
        def expand(self, n, m, l, alphabet_x='x', alphabet_y='y', alphabet_alpha='alpha'):
            basis_name = self.parent().basis_name
            monomial_coeff = self.monomial_coefficients()
            x_gens = [alphabet_x + str(i) for i in range(n)]
            y_gens = [alphabet_y + str(i) for i in range(m)]
            alpha_gens = [alphabet_alpha + str(i) for i in range(l)]
            R = PolynomialRing(self.base_ring(), x_gens + y_gens + alpha_gens)
            R_gens = R.gens_dict()
            x_gens = [R_gens[gen] for gen in x_gens]
            y_gens = [R_gens[gen] for gen in y_gens]
            alpha_gens = [R_gens[gen] for gen in alpha_gens]
            def el_i(i, X_gens, Y_gens, alpha_gens):
                return R.sum(
                    sum(prod(seq1)
                        for seq1 in combinations(Y_gens, i - p))
                    * sum(prod(seq2)
                            for seq2 in combinations_with_replacement(X_gens, p))
                    for p in range(i + 1))

            if basis_name == 'homogeneous':

                fin_res = R.zero()
                for part in monomial_coeff:
                    res_prod = R.prod(el_i(p, x_gens, y_gens, n, m)
                                        for p in part)
                    fin_res += monomial_coeff[part] * res_prod
                return fin_res

            if basis_name == 'elementary':

                fin_res = R.zero()
                for part in monomial_coeff:
                    res_prod = R.prod(el_i(p, y_gens, x_gens, m, n)
                                        for p in part)
                    # Same function el_i used for hom and el,
                    # except with gens swapped as per definition
                    fin_res += monomial_coeff[part] * res_prod
                return fin_res
            