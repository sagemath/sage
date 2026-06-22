def dense_system(I):
    from sage.rings.polynomial.pbori.pbori import Polynomial
    I = (Polynomial(p) for p in I)
    I = (p for p in I if not p.is_zero())
    for p in I:
        d = p.deg()
        if d == 1:
            continue
        try:
            if len(p) > 2**d + 5:
                return True
        except OverflowError:
            return True
    return False


def gauss_on_linear(I):
    from sage.rings.polynomial.pbori.pbori import (
        Polynomial,
        gauss_on_polys
    )
    I = (Polynomial(p) for p in I)
    linear = []
    non_linear = []
    for p in I:
        if p.is_zero():
            continue
        if p.deg() <= 1:
            linear.append(p)
        else:
            non_linear.append(p)
    if not linear:
        return non_linear
    linear = list(gauss_on_polys(linear))
    return linear + non_linear
