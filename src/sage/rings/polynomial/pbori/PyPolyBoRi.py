r"""
PolyBoRi's interface to libpolybori/BRiAL

This file makes interfaces to PolyBoRi's runtime libraries available in Python via sage.


AUTHOR:

- The PolyBoRi Team, 2007-2012

    EXAMPLES::

        sage: # needs brial
        sage: from sage.rings.polynomial.pbori.pbori import *
        sage: from sage.rings.polynomial.pbori.blocks import declare_ring
        sage: r=declare_ring(["x0","x1","x2","y0","y1","y2"], globals())
        sage: x0>x1
        True
        sage: x0>x1*x2
        True
        sage: y0>y1
        True
        sage: y0>y1*y2
        True

        sage: # needs brial
        sage: r = r.clone(ordering=dlex)
        sage: r(x0) > r(x1)
        True
        sage: r(x0) > r(x1*x2)
        False

        sage: # needs brial
        sage: r = r.clone(ordering=dp_asc)
        sage: r(x0) > r(x1)
        False
        sage: r(x0) > r(x1*x2)
        False

        sage: # needs brial
        sage: r = r.clone(ordering=block_dlex, blocks=[3])
        sage: r(x0) > r(x1)
        True
        sage: r(x0) > r(x1*x2)
        False
        sage: r(x0) > r(y0*y1*y2)
        True

        sage: # needs brial
        sage: r = r.clone(ordering=block_dp_asc)
        sage: r(x0) > r(x1)
        False
        sage: r(x0) > r(y0)
        False
        sage: r(x0) > r(x1*x2)
        False

        sage: # needs brial
        sage: r = r.clone(ordering=block_dp_asc, blocks=[3])
        sage: r(x0) > r(y0)
        True

        sage: # needs brial
        sage: r(x0) > r(y0*y1)
        True

        sage: # needs brial
        sage: r = r.clone(names=["z17", "z7"])
        sage: [r.variable(idx) for idx in range(3)]
        [z17, z7, x2]
        sage: r = r.clone(names='abcde')
        sage: [r.variable(idx) for idx in range(6)]
        [a, b, c, d, e, y2]
"""

def Ring(n, order='lp', names=None, blocks=None):
    from sage.rings.polynomial.pbori.pbori import (
        BooleanPolynomialRing,
        TermOrder_from_pb_order
    )
    if blocks is None:
        blocks = []
    pbnames = names
    if pbnames is None:
        pbnames = ['x(' + str(idx) + ')' for idx in range(n)]
    order = TermOrder_from_pb_order(n, order, blocks)
    return BooleanPolynomialRing(n, names=pbnames, order=order)



# todo: PolyBoRi's original interface uses its WeakRingPtr here
def WeakRingRef(ring):
    import weakref
    return weakref.weakref(ring)


def add_up_polynomials(polys, init):
    r"""
    Add up the polynomials in polys (which should be a
    ``BooleanPolynomialVector`` or a sequence of ???
    """
    from sage.rings.polynomial.pbori.pbori import (
        BooleanPolynomialVector,
        add_up_polynomials as _add_up_polynomials
    )
    if not isinstance(polys, BooleanPolynomialVector):
        vec = BooleanPolynomialVector
        for p in polys:
            vec.append(p)
        polys = vec

    return _add_up_polynomials(polys, init)


def gauss_on_polys(l):
    from sage.rings.polynomial.pbori.pbori import (
        BooleanPolynomialVector,
        gauss_on_polys as _gauss_on_polys
    )
    vec = BooleanPolynomialVector(l)
    return list(_gauss_on_polys(vec))
