# sage.doctest: needs sage.rings.number_field sage.rings.padics
r"""
Primitive solutions of Thue--Mahler equations
"""

from itertools import product

from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ


def _local_bound(f, p):
    """
    Bound the valuation if no projective root lifts modulo p squared.

    EXAMPLES::

        sage: from sage.rings.number_field.thue_mahler import _local_bound
        sage: t = polygen(ZZ)
        sage: [_local_bound(t^3 - 2, p) for p in (2, 7, 5)]
        [1, 0, None]
    """
    from sage.rings.finite_rings.finite_field_constructor import GF

    # Handle the point at infinity in the reciprocal chart.
    bound = 0
    if not f.leading_coefficient() % p:
        if f[f.degree() - 1] % p or not f.leading_coefficient() % (p*p):
            return None
        bound = 1
    derivative = f.derivative()
    for root in f.roots(GF(p), multiplicities=False):
        r = ZZ(root)
        # Simple roots lift. At singular roots all lifts give the same
        # value modulo p squared.
        if derivative(r) % p or not f(r) % (p*p):
            return None
        bound = 1
    return bound


def _unit_candidates(f, primes, prec, proof):
    """
    Yield primitive pairs from both orders of each unit solution.

    EXAMPLES::

        sage: from sage.rings.number_field.thue_mahler import _unit_candidates
        sage: t = polygen(ZZ)
        sage: pairs = set(_unit_candidates(t^3 - 1, {3}, 200, True))
        sage: {(1, 0), (0, -1), (2, -1)} <= pairs
        True
    """
    K = f.splitting_field('a')
    a, b, c = f.roots(K, multiplicities=False)[:3]
    support = primes.union(f.leading_coefficient().prime_divisors(),
                           f.discriminant().prime_divisors())
    places = [P for p in sorted(support) for P in K.primes_above(p)]
    units = K.S_unit_solutions(places, prec=prec, proof=proof,
                               include_exponents=False)
    for pair in units:
        for u in pair:
            # v = (x-ay)/(x-cy)
            v = u * (b-a) / (b-c)
            if v == 1:
                x, y = ZZ.one(), ZZ.zero()
            else:
                slope = (v*c-a) / (v-1)
                if slope not in QQ:
                    continue
                q = QQ(slope)
                x, y = q.numerator(), q.denominator()
            yield x, y
            yield -x, -y


def _cyclic_cubic_bound(f, p, prec, proof):
    r"""
    Bound the exponent for a monic irreducible cyclic cubic with right
    hand side plus or minus a power of a completely split prime.

    Require the root differences to be associates, so their ratios
    introduce no additional primes into the unit equation.

    For positive exponent e, exactly one of x-ay, x-by, x-cy has
    valuation e at each place over p, by primitivity and distinctness
    of the roots modulo p. Choose the place where x-ay vanishes.
    The second summand v is then 1 modulo p^e. Its norm is a sign
    since the factors are conjugate. Its exponent vector therefore
    satisfies two linear equalities (valuation and norm valuation)
    and a logarithmic congruence modulo p^e.

    EXAMPLES::

        sage: from sage.rings.number_field.thue_mahler import _cyclic_cubic_bound
        sage: t = polygen(ZZ)
        sage: _cyclic_cubic_bound(t^3 - 3*t - 1, ZZ(3), 106, True) is None
        True
    """
    from sage.matrix.constructor import matrix
    from sage.rings.number_field.S_unit_solver import cx_LLL_bound, p_adic_LLL_bound
    from sage.rings.number_field.unit_group import UnitGroup
    from sage.rings.padics.factory import Qp

    if not f.discriminant() % p:
        return None
    K = f.splitting_field('a')
    a, b, c = f.roots(K, multiplicities=False)
    if not ((b-c)/(b-a)).is_integral() or not ((c-a)/(b-a)).is_integral():
        return None
    places = K.primes_above(p)
    if len(places) != 3:
        return None
    U = UnitGroup(K, S=tuple(places), proof=proof)
    roots = K.roots_of_unity()
    B = ZZ(max(4, cx_LLL_bound(U, roots, prec),
               p_adic_LLL_bound(U, roots, prec)))
    gens = U.fundamental_units()
    norms = [g.norm().valuation(p) for g in gens]
    n = len(gens)
    # Each nonzero constraint coordinate exceeds the allowed length.
    scale = n*B + 1
    limit = n*B**2
    digits = 3*scale.ndigits(p) + 4
    embeddings = K.embeddings(Qp(p, digits + 12))
    if len(embeddings) != 3:
        return None
    bound = 0
    for h in embeddings:
        images = [h(g) for g in gens]
        if any(z.is_zero() for z in images):
            return None
        vals = [z.valuation() for z in images]
        logs = [z.log(p_branch=0) for z in images]
        # Even if the logarithmic test fails, the valuation of the
        # first summand is bounded by the original unit exponents.
        cap = B * sum(abs(v) for v in vals)
        for k in range(max(2, bound + 1), min(digits, cap + 1) + 1):
            if any(z.precision_absolute() < k for z in logs):
                break
            M = matrix(ZZ, n+1, n+3)
            for i in range(n):
                M[i, i] = 1
                M[i, n] = scale*vals[i]
                M[i, n+1] = scale*norms[i]
                M[i, n+2] = scale*(ZZ(logs[i].lift()) % p**k)
            M[n, n+2] = scale*p**k
            # A nonzero vector is at least as long as the shortest
            # Gram-Schmidt vector. The free exponent vector cannot
            # vanish: v is not 1 and -1 is not 1 modulo p^k for k >= 2.
            orthogonal, _ = M.LLL().change_ring(QQ).gram_schmidt()
            if all(row*row > limit for row in orthogonal.rows()):
                cap = k - 1
                break
        bound = max(bound, cap)
    return bound


def solve_thue_mahler(f, S, m=1, *, exponent_bounds=None, prec=106, proof=None):
    r"""
    Solve the Thue--Mahler equation in coprime integers

    .. MATH::

        F(x,y) = m \prod_{i=1}^s p_i^{e_i}.

    INPUT:

    - ``f`` -- univariate integral polynomial, squarefree over the
      rationals with at least one nonlinear factor, of degree `d \geq 3`. The binary form is
      `F(X,Y) = Y^d f(X/Y)`.
    - ``S`` -- ordered iterable of distinct positive primes
    - ``m`` -- nonzero integer (default: 1), including the desired sign
    - ``exponent_bounds`` -- optional inclusive nonnegative upper bounds
      in the order of ``S``. By default all exponents are unrestricted.
    - ``prec`` -- initial precision for the unit solver (default: 106)
    - ``proof`` -- number field proof flag (default: global setting)

    OUTPUT:

    Sorted triples ``(x, y, (e1, ..., es))`` with nonnegative exponents.

    EXAMPLES::

        sage: t = polygen(ZZ)
        sage: solve_thue_mahler(t^3 - 2, [])
        [(-1, -1, ()), (1, 0, ())]
        sage: solve_thue_mahler(t^3 - 2, [2, 7])
        [(-1, -1, (0, 0)), (0, -1, (1, 0)), (1, 0, (0, 0))]
        sage: (2, 1, (1, 1)) in solve_thue_mahler(t^3 - 2, [3, 2],
        ....:                                      exponent_bounds=[1, 1])
        True
        sage: solve_thue_mahler(t^3 - 2, [], -1)
        [(-1, 0, ()), (1, 1, ())]
        sage: solve_thue_mahler(t^3 - 2, [4])
        Traceback (most recent call last):
        ...
        ValueError: S must consist of distinct positive primes

    A split prime in a cyclic cubic, with no supplied bound::

        sage: sols = solve_thue_mahler(t^3 - 3*t - 1, [19])  # long time
        sage: [sum(v == (e,) for x, y, v in sols) for e in range(3)]  # long time
        [6, 3, 3]

    A reducible cubic with unrestricted exponent::

        sage: solve_thue_mahler(t^3 - 1, [3], prec=200)
        [(0, -1, (0,)), (1, -2, (2,)), (1, 0, (0,)), (2, -1, (2,))]

    ALGORITHM:

    First bound valuations using projective roots modulo prime squares.
    For monic irreducible cyclic cubics supported at one split prime,
    when the root differences are associates, use the norm and local
    valuation constraints on the unit equation below. A lattice of
    p-adic logarithms bounds the exponent without enumerating unit
    solutions. For irreducible forms with finite bounds, solve each
    resulting Thue equation using PARI.

    Otherwise work in the splitting field. Outside primes dividing the leading
    coefficient, discriminant or right hand side, the roots are integral,
    their differences are units and every factor `x-ay` is a unit.
    For three distinct roots `a,b,c`, solve

    .. MATH::

        \frac{(b-c)(x-ay)}{(b-a)(x-cy)}
        + \frac{(c-a)(x-by)}{(b-a)(x-cy)} = 1.

    Each summand determines a projective point. Recover both primitive
    representatives of rational points and check the equation exactly.
    This reduction can be very expensive even for cubics when the
    splitting field has high unit rank or many primes above the support.
    """
    from sage.libs.pari import pari
    from sage.structure.proof.proof import get_flag

    if f.parent().ngens() != 1:
        raise ValueError("expected a univariate polynomial")
    f = f.change_ring(ZZ)
    g = f.change_ring(QQ)
    if f.degree() < 3 or not g.is_squarefree():
        raise ValueError("expected a squarefree polynomial of degree at least 3")
    irreducible = g.is_irreducible()
    if not irreducible and len(g.roots()) == g.degree():
        raise ValueError("the polynomial must have a nonlinear factor")
    m = ZZ(m)
    if not m:
        raise ValueError("m must be nonzero")
    S = tuple(ZZ(p) for p in S)
    if len(set(S)) != len(S) or not all(p.is_prime() for p in S):
        raise ValueError("S must consist of distinct positive primes")
    if exponent_bounds is None:
        bounds = [None] * len(S)
    else:
        bounds = [ZZ(e) for e in exponent_bounds]
        if len(bounds) != len(S) or any(e < 0 for e in bounds):
            raise ValueError("expected one nonnegative bound per prime")

    proof = get_flag(proof, 'number_field')
    support = set(m.prime_divisors())
    for i, p in enumerate(S):
        limit = None if not f.content() % p else _local_bound(f, p)
        if limit is not None:
            limit -= m.valuation(p)
            if limit < 0:
                return []
            if bounds[i] is None or limit < bounds[i]:
                bounds[i] = limit
        if bounds[i] != 0:
            support.add(p)

    if (irreducible and f.degree() == 3 and f.is_monic()
            and f.discriminant().is_square() and len(support) == 1
            and None in bounds):
        i = bounds.index(None)
        limit = _cyclic_cubic_bound(f, S[i], prec, proof)
        if limit is not None:
            bounds[i] = limit - m.valuation(S[i])
            if bounds[i] < 0:
                return []

    if irreducible and None not in bounds:
        thue = pari(f).thueinit(int(proof))
        solutions = []
        for exponents in product(*(range(b+1) for b in bounds)):
            rhs = m
            for p, e in zip(S, exponents):
                rhs *= p**e
            for X, Y in thue.thue(rhs):
                x, y = ZZ(X), ZZ(Y)
                if x.gcd(y) == 1:
                    solutions.append((x, y, exponents))
        return sorted(solutions)

    solutions = set()
    for x, y in _unit_candidates(f, support, prec, proof):
        if y:
            value = ZZ(f(QQ(x)/y) * y**f.degree())
        else:
            value = f.leading_coefficient() * x**f.degree()
        if not value or value % m:
            continue
        rest = value // m
        exponents = []
        for p, bound in zip(S, bounds):
            e, rest = rest.val_unit(p)
            if bound is not None and e > bound:
                break
            exponents.append(e)
        else:
            if rest == 1:
                solutions.add((x, y, tuple(exponents)))
    return sorted(solutions)
