from . import super_sfa
class double_SupersymFunctionAlgebra_schur(super_sfa.SuperSymAlgebra_generic):
    def __init__(self, Supersym, basis_name="double Schur"):
        super_sfa.SuperSymAlgebra_generic.__init__(self, SuperSym=Supersym, graded=False,
                                                    prefix='s', basis_name=basis_name)
    class Element:
        def expand()