from . import super_sfa
from itertools import combinations, combinations_with_replacement

from sage.combinat.partition import Partitions, _Partitions
from sage.misc.misc_c import prod
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing

class double_SupersymFunctionAlgebra_hom_el(super_sfa.SuperSymAlgebra_generic):
    def __init__(self, Supersym, basis_name="double homogeneous"):
        prefix = ''
        if basis_name == 'homogeneous':
            prefix = 'h'
        elif basis_name == 'elementary':
            prefix = 'e'
        else:
            raise ValueError("invalid basis name")
        super_sfa.SuperSymAlgebra_generic.__init__(self, SuperSym=Supersym, graded=False,
                                                    prefix=prefix, basis_name=basis_name)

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
            def el_i(i, X_gens, Y_gens, x_count, y_count):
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
            