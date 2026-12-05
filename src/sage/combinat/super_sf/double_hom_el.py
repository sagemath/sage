from . import super_sfa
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
    