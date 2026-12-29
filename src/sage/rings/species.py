r"""
Polynomial virtual weighted multisort species

A combinatorial species, as introduced by Joyal, is a functor from
the category of finite sets with bijections to the category of finite
sets with bijections.  Alternatively, we can regard a combinatorial
species as a formal sum of group actions of the symmetric groups
`\mathfrak S_n`, for `n\in\NN`.  For example, the trivial action of
`\mathfrak S_n` corresponds to the species `\mathcal E_n` of sets of
cardinality `n`.

More generally, a weighted multisort species in `k` sorts is a
functor from the category of `k`-tuples of finite sets with
bijections to the category of weighted finite sets with
weight-preserving bijections.  We may think of the sorts as
variables, traditionally denoted by `X, Y, Z`.

Such a species is equivalent to a formal sum of group actions of
groups `\mathfrak S_{n_1} \times \cdots \times \mathfrak S_{n_k}` with
`(n_1,\ldots,n_k)\in\NN^k`, together with a weight on the orbits of
each group action.  Yet more generally, a virtual weighted multisort
species is a formal difference of weighted multisort species.

The class :class:`PolynomialSpecies` represents polynomial virtual
weighted multisort species, that is, formal sums of finitely many
actions.

AUTHORS:

- Mainak Roy and Martin Rubey (2024-11): Initial version
"""

from itertools import accumulate, chain, product
from collections import defaultdict

from sage.arith.misc import divisors, is_prime, primes
from sage.categories.graded_algebras_with_basis import GradedAlgebrasWithBasis
from sage.categories.modules import Modules
from sage.categories.monoids import Monoids
from sage.categories.sets_cat import cartesian_product
from sage.categories.sets_with_grading import SetsWithGrading
from sage.categories.tensor import tensor
from sage.combinat.cyclic_sieving_phenomenon import orbit_decomposition
from sage.combinat.free_module import CombinatorialFreeModule
from sage.combinat.integer_vector import IntegerVectors
from sage.combinat.integer_vector_weighted import WeightedIntegerVectors
from sage.combinat.partition import Partitions, _Partitions
from sage.combinat.set_partition_ordered import OrderedSetPartitions
from sage.combinat.sf.sf import SymmetricFunctions
from sage.functions.other import factorial
from sage.groups.perm_gps.constructor import PermutationGroupElement
from sage.groups.perm_gps.permgroup import PermutationGroup, PermutationGroup_generic
from sage.groups.perm_gps.permgroup_named import SymmetricGroup
from sage.libs.gap.libgap import libgap
from sage.misc.cachefunc import cached_method, cached_function
from sage.misc.derivative import derivative_parse, multi_derivative
from sage.misc.fast_methods import WithEqualityById
from sage.misc.inherit_comparison import InheritComparisonClasscallMetaclass
from sage.misc.misc_c import prod
from sage.modules.free_module_element import vector
from sage.monoids.indexed_free_monoid import (IndexedFreeAbelianMonoid,
                                              IndexedFreeAbelianMonoidElement)
from sage.rings.rational_field import QQ
from sage.rings.infinity import Infinity
from sage.rings.integer import Integer
from sage.rings.integer_ring import ZZ
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.sets.set import Set
from sage.structure.category_object import normalize_names
from sage.structure.element import Element, parent
from sage.structure.factorization import Factorization
from sage.structure.global_options import GlobalOptions
from sage.structure.parent import Parent
from sage.structure.richcmp import op_LT, op_LE, op_EQ, op_NE, op_GT, op_GE
from sage.structure.unique_representation import (UniqueRepresentation,
                                                  WithPicklingByInitArgs)

GAP_FAIL = libgap.eval('fail')

# for each key (order, orbit lengths) the canonical representatives of
# the conjugacy classes of directly indecomposable groups with this
# key; the GAP group of a representative is its memoized gap()
_canonical_group_cache = dict()

# the normalizer of each canonical representative in the full
# symmetric group of its degree
_normalizer_cache = dict()


@cached_function
def _SymmetricGroup(n):
    r"""
    Return the full symmetric group of degree ``n`` quickly.

    The group is cached, so that it is the identical object on every
    call, and its GAP group is memoized on the instance, so that
    ``_SymmetricGroup(n).gap()`` returns the identical GAP group on
    every call.

    EXAMPLES::

        sage: from sage.rings.species import _SymmetricGroup
        sage: _SymmetricGroup(1)
        Symmetric group of order 1! as a permutation group
        sage: _SymmetricGroup(3).gap() is _SymmetricGroup(3).gap()
        True
    """
    return SymmetricGroup(n)


def _perm_to_contiguous(blocks):
    r"""
    Return the GAP permutation which maps the points of the blocks
    onto the contiguous sets of numbers, in the order of the blocks.

    The blocks must partition the points ``{1, ..., n}``, where ``n``
    is the sum of the block sizes.

    Conjugating a permutation group whose orbits, or whose domain
    partition, are the blocks by the returned permutation moves each
    block onto a contiguous set of numbers.

    EXAMPLES::

        sage: from sage.rings.species import _perm_to_contiguous
        sage: mp = _perm_to_contiguous([[2, 3], [1, 4]])
        sage: [i ** mp for i in range(1, 5)]
        [3, 1, 2, 4]
    """
    flat = [e for b in blocks for e in b]
    return libgap.PermList(libgap(flat)).Inverse()


def _canonical_group(G_gap, orbits):
    r"""
    Return a group conjugate to the GAP group ``G_gap`` whose orbits
    are contiguous sets of numbers, with larger orbits having smaller
    numbers, together with the conjugating map.

    All groups with the same key -- the same order and orbit lengths
    -- are conjugate to one of the canonical representatives of
    their key; they are converted by conjugating them onto such a
    representative, see ``AtomicSpeciesElement.__classcall__``.

    The group ``G_gap`` must be fixed point free, so that the
    concatenation of its orbits is the image list of a permutation.

    The returned GAP group is assigned to the ``_libgap`` attribute of
    the Sage permutation group constructed from it, so that its
    ``gap()`` returns it; the cache in ``AtomicSpeciesElement.__classcall__``
    therefore stores only the Sage group.

    EXAMPLES::

        sage: from sage.rings.species import _canonical_group
        sage: G = PermutationGroup([[(1, 4, 2, 5), (3, 6)]])
        sage: orbits = sorted(G.gap().Orbits().sage(), key=len, reverse=True)
        sage: canonical, mp = _canonical_group(G.gap(), orbits)
        sage: sorted(PermutationGroup(gap_group=canonical).orbits())
        [(1, 2, 3, 4), (5, 6)]
    """
    # the permutation mapping the points of the orbits to the
    # contiguous sets of numbers
    mp = _perm_to_contiguous(orbits)
    # the canonical group is presented by a sorted small generating
    # set, so that its generator order is stable; the order
    # reproduces Sage's sorted(set(gens)) and affects only the
    # presentation, not the group
    gens = libgap.SortedList(G_gap.SmallGeneratingSet())
    if not gens:
        # the trivial group has no generators, so we present it by the
        # identity permutation
        gens = [libgap.PermList([1])]
    return libgap.ConjugateGroup(libgap.GroupWithGenerators(gens), mp), mp


# The keys (order, orbit lengths) that determine the conjugacy class
# of a subgroup of the symmetric group on sum(orbits) points without
# fixed points, which are not decided by one of the theorems
# implemented in _conjugacy_class_determined,
# _transitive_class_determined and _sylow_subgroup_determined;
# tabulated for all degrees up to ten;
# see _conjugacy_class_determined for the exact statement and for a
# verification of this table
_MOLECULAR_DETERMINED_KEYS = {
    # subgroups of the symmetric group on 6 points
    (6, (3, 3)),
    (18, (6,)),
    (48, (6,)),
    (60, (6,)),
    (72, (6,)),
    (120, (6,)),
    # subgroups of the symmetric group on 7 points
    (36, (3, 4)),
    (40, (2, 5)),
    (48, (3, 4)),
    (168, (7,)),
    # subgroups of the symmetric group on 8 points
    (12, (2, 3, 3)),
    (12, (4, 4)),
    (15, (3, 5)),
    (18, (2, 6)),
    (24, (4, 4)),
    (32, (2, 2, 4)),
    (56, (8,)),
    (64, (4, 4)),
    (96, (2, 6)),
    (120, (3, 5)),
    (144, (2, 6)),
    (144, (4, 4)),
    (180, (3, 5)),
    (192, (4, 4)),
    (240, (2, 6)),
    (288, (8,)),
    (336, (8,)),
    (384, (8,)),
    (1152, (8,)),
    (1344, (8,)),
    # subgroups of the symmetric group on 9 points
    (6, (3, 3, 3)),
    (27, (3, 3, 3)),
    (28, (2, 7)),
    (36, (3, 3, 3)),
    (48, (3, 6)),
    (60, (4, 5)),
    (80, (2, 2, 5)),
    (84, (2, 7)),
    (96, (2, 3, 4)),
    (108, (9,)),
    (144, (9,)),
    (160, (4, 5)),
    (180, (3, 6)),
    (216, (9,)),
    (288, (3, 6)),
    (336, (2, 7)),
    (432, (3, 6)),
    (432, (9,)),
    (504, (9,)),
    (720, (3, 6)),
    (720, (4, 5)),
    (960, (4, 5)),
    (1080, (3, 6)),
    (1296, (9,)),
    (1512, (9,)),
    # subgroups of the symmetric group on 10 points
    (10, (5, 5)),
    (18, (2, 2, 6)),
    (20, (5, 5)),
    (24, (2, 2, 3, 3)),
    (40, (10,)),
    (48, (3, 3, 4)),
    (50, (10,)),
    (60, (5, 5)),
    (60, (10,)),
    (63, (3, 7)),
    (64, (2, 2, 2, 4)),
    (80, (10,)),
    (84, (3, 7)),
    (108, (3, 3, 4)),
    (112, (2, 8)),
    (120, (5, 5)),
    (128, (2, 4, 4)),
    (192, (2, 2, 6)),
    (240, (2, 3, 5)),
    (240, (10,)),
    (252, (3, 7)),
    (288, (2, 2, 6)),
    (288, (2, 8)),
    (288, (3, 3, 4)),
    (300, (5, 5)),
    (360, (10,)),
    (384, (2, 4, 4)),
    (384, (4, 6)),
    (400, (5, 5)),
    (480, (2, 2, 6)),
    (504, (3, 7)),
    (640, (10,)),
    (672, (2, 8)),
    (720, (4, 6)),
    (768, (2, 8)),
    (800, (10,)),
    (960, (4, 6)),
    (960, (10,)),
    (1008, (3, 7)),
    (1152, (4, 6)),
    (1440, (10,)),
    (1728, (4, 6)),
    (2304, (2, 8)),
    (2400, (5, 5)),
    (2688, (2, 8)),
    (3600, (5, 5)),
    (3840, (10,)),
    (4320, (4, 6)),
    (5760, (4, 6)),
    (7200, (10,)),
    (7560, (3, 7)),
    (28800, (10,)),
}


def _transitive_class_determined(order, n):
    r"""
    Return whether a transitive permutation group of degree ``n`` and
    order ``order`` is the unique subgroup of its order, up to
    conjugacy, of the symmetric group on ``n`` points.

    This is the case for the symmetric group, the alternating group
    and for the subgroups of prime degree ``p`` and order ``p d`` with
    ``d`` dividing ``p - 1``.

    - The symmetric group and the alternating group are the unique
      subgroups of their order and of index two, respectively, in the
      symmetric group on `n` points.

    - A group of prime degree `p` and order `p d` has a normal Sylow
      subgroup of order `p`, since the number of Sylow subgroups
      divides `d < p` and is congruent to one modulo `p`; the group is
      therefore a subgroup of the affine group `AGL(1, p)`, the
      normalizer of its Sylow subgroup, whose cyclic point
      stabilizer has a unique subgroup of order `d` for each divisor
      `d` of `p - 1`.

    EXAMPLES::

        sage: from sage.rings.species import _transitive_class_determined
        sage: _transitive_class_determined(12, 4)   # A_4
        True
        sage: _transitive_class_determined(24, 4)   # S_4
        True
        sage: _transitive_class_determined(22, 11)  # dihedral of degree 11
        True
        sage: _transitive_class_determined(4, 4)     # C_4 and V_4
        False
        sage: _transitive_class_determined(24, 6)   # S_4 on six points, and another
        False
        sage: _transitive_class_determined(1, 2)     # A_2 is not transitive
        False

    TESTS:

    Every order which this function accepts is the order of exactly
    one conjugacy class of transitive subgroups, up to degree twelve,
    the limit of GAP's table of marks (without the package, the
    classes are computed from the subgroup lattice)::

        sage: # optional - gap_package_tomlib
        sage: from collections import Counter
        sage: from sage.rings.species import _transitive_class_determined
        sage: for n in range(2, 13):
        ....:     counts = Counter(H.cardinality() for H in
        ....:                     SymmetricGroup(n).conjugacy_classes_subgroups()
        ....:                     if len(H.orbits()) == 1)
        ....:     assert {o for o in counts if _transitive_class_determined(o, n)} <= \
        ....:         {o for o, c in counts.items() if c == 1}
    """
    if order == factorial(n):
        # the symmetric group is the unique subgroup of its order in
        # the symmetric group on n points
        return True
    if n >= 3 and 2 * order == factorial(n):
        # the alternating group is the unique subgroup of index two
        # of the symmetric group on n points; the trivial group, the
        # unique subgroup of index two of S_2, is not transitive
        return True
    if is_prime(n) and order % n == 0 and (n - 1) % (order // n) == 0:
        # a group of prime degree n and order n * d, with d dividing
        # n - 1, is the unique subgroup of its order in AGL(1, n)
        return True
    return False


def _sylow_subgroup_determined(order, n):
    r"""
    Return whether a subgroup of order ``order`` of the symmetric
    group on ``n`` points is a Sylow subgroup.

    This is the case if and only if the order is `p^{v_p(n!)}` for
    some prime `p` at most `n/2`; the prime orders `p` with
    `v_p(n!) = 1`, arising for `p` larger than `n/2`, are decided by
    the theorem on groups of prime order, see
    :func:`_conjugacy_class_determined`.  All Sylow subgroups are
    conjugate, and the orbit lengths of a Sylow `p`-subgroup are the
    digits of `n` in base `p`, so that its order alone determines its
    key.

    EXAMPLES::

        sage: from sage.rings.species import _sylow_subgroup_determined
        sage: _sylow_subgroup_determined(8, 4)     # Sylow 2 of S_4
        True
        sage: _sylow_subgroup_determined(16, 6)     # Sylow 2 of S_6
        True
        sage: _sylow_subgroup_determined(81, 9)    # Sylow 3 of S_9
        True
        sage: _sylow_subgroup_determined(8, 6)     # not a prime power part
        False

    TESTS:

    Every order which this function accepts is the order of exactly
    one conjugacy class of subgroups, up to degree twelve, the limit
    of GAP's table of marks (without the package, the classes are
    computed from the subgroup lattice)::

        sage: # optional - gap_package_tomlib
        sage: from collections import Counter
        sage: from sage.rings.species import _sylow_subgroup_determined
        sage: for n in range(2, 13):
        ....:     counts = Counter(H.cardinality() for H in
        ....:                     SymmetricGroup(n).conjugacy_classes_subgroups())
        ....:     assert all(counts[o] == 1 for o in counts
        ....:                 if _sylow_subgroup_determined(o, n))
    """
    # the restriction to p <= n/2 omits the prime orders p with
    # v_p(n!) == 1, decided by the theorem on groups of prime order
    for p in primes(2, n // 2 + 1):
        e = 0
        q = n
        while q:
            q //= p
            e += q
        if order == p ** e:
            return True
    return False


def _conjugacy_class_determined(order, orbits):
    r"""
    Return whether the order and the orbit lengths determine the
    conjugacy class of a permutation group without fixed points whose
    orbits have these lengths.

    This is the case if and only if exactly one conjugacy class of
    subgroups of the symmetric group on sum(orbits) points without
    fixed points has this order and these orbit lengths.  The keys
    which are not decided by one of the theorems below are tabulated
    in ``_MOLECULAR_DETERMINED_KEYS``, through degree ten.

    A permutation group of prime order ``p`` without fixed points is
    generated by a product of disjoint cycles of length ``p``, and all
    such groups are conjugate.

    A permutation group whose orbits have lengths `m_1, \ldots, m_k`
    embeds into the direct product of the symmetric groups on its
    orbits, which has order `m_1! \cdots m_k!`; if the orders agree,
    the group is this direct product, a Young subgroup, and all Young
    subgroups with these orbit lengths are conjugate.

    A transitive permutation group is determined by its order and its
    degree if it is an alternating group or a subgroup of prime
    degree `p` and order `p d` with `d` dividing `p - 1`, see
    :func:`_transitive_class_determined`, and a subgroup of order
    `p^{v_p(n!)}` of the symmetric group on `n` points is a Sylow
    subgroup, whose orbit lengths are the digits of `n` in base `p`,
    see :func:`_sylow_subgroup_determined`.

    The keys of these groups are determined for every number of
    points, without consulting the table.

    EXAMPLES::

        sage: from sage.rings.species import _conjugacy_class_determined
        sage: _conjugacy_class_determined(2, (2,))
        True
        sage: _conjugacy_class_determined(3, (3, 3))
        True

    The cyclic and the Klein four group are both transitive subgroups
    of order four of the symmetric group on four points::

        sage: _conjugacy_class_determined(4, (4,))
        False

    The symmetric group on six points has two conjugacy classes of
    transitive subgroups of order twenty-four::

        sage: _conjugacy_class_determined(24, (6,))
        False

    The keys decided by the theorems are determined for every number
    of points, the tabulated ones only up to the degree of the table::

        sage: _conjugacy_class_determined(2, (2,) * 6)
        True
        sage: _conjugacy_class_determined(12, (4,))       # A_4
        True
        sage: _conjugacy_class_determined(16, (2, 4))      # Sylow 2 of S_6
        True
        sage: _conjugacy_class_determined(22, (11,))      # dihedral of degree 11
        True
        sage: _conjugacy_class_determined(17280, (3, 4, 5))   # S_3 x S_4 x S_5
        True
        sage: _conjugacy_class_determined(120, (12,))
        False

    TESTS:

    The table together with the theorems agrees with a computation
    from GAP's table of marks (without the package, the classes are
    computed from the subgroup lattice)::

        sage: # optional - gap_package_tomlib
        sage: from collections import Counter
        sage: from sage.rings.species import _MOLECULAR_DETERMINED_KEYS
        sage: computed = set()
        sage: for m in range(2, 11):
        ....:     counts = Counter()
        ....:     for H in SymmetricGroup(m).conjugacy_classes_subgroups():
        ....:         orbits = tuple(sorted(len(o) for o in H.orbits()))
        ....:         if orbits[0] == 1:
        ....:             continue
        ....:         counts[(H.cardinality(), orbits)] += 1
        ....:     computed |= {k for k, v in counts.items() if v == 1}
        sage: prime = {(p, (p,) * k)
        ....:          for p in [2, 3, 5, 7] for k in range(1, 11) if p * k <= 10}
        sage: young = {(prod(factorial(m) for m in comp), tuple(reversed(comp)))
        ....:          for n in range(2, 11) for comp in Partitions(n, min_part=2)}
        sage: alternating = {(factorial(n) // 2, (n,)) for n in range(3, 11)}
        sage: sylow = set()
        sage: for n in range(2, 11):
        ....:     for p in [q for q in range(2, n) if is_prime(q)]:
        ....:         digits = []
        ....:         for i in range(1, 5):
        ....:             digits += [p**i] * ((n // p**i) % p)
        ....:         sylow.add((p ** sum(n // p**i for i in range(1, 5)),
        ....:                    tuple(sorted(digits))))
        sage: affine = {(p * d, (p,)) for p in [2, 3, 5, 7] for d in divisors(p - 1)}
        sage: predicted = prime | young | alternating | sylow | affine
        sage: computed == _MOLECULAR_DETERMINED_KEYS | predicted
        True
        sage: # the table holds exactly the keys the theorems do not decide
        sage: not (_MOLECULAR_DETERMINED_KEYS & predicted)
        True
    """
    if orbits and all(l == order for l in orbits) and is_prime(order):
        # a permutation group of prime order without fixed points is
        # generated by a product of disjoint cycles of prime length,
        # and all such groups are conjugate
        return True
    if order == prod(factorial(m) for m in orbits):
        # a permutation group whose orbits have lengths m_1, ..., m_k
        # embeds into the direct product of the symmetric groups on
        # its orbits; if the orders agree, the group is this direct
        # product, a Young subgroup, and all Young subgroups with
        # these orbit lengths are conjugate
        return True
    if len(orbits) == 1 and _transitive_class_determined(order, orbits[0]):
        # the restriction of the group to its single orbit is
        # transitive of degree orbits[0]
        return True
    if _sylow_subgroup_determined(order, sum(orbits)):
        # a subgroup of order p^v_p(n!) of the symmetric group on
        # sum(orbits) points is a Sylow subgroup
        return True
    return (order, orbits) in _MOLECULAR_DETERMINED_KEYS


# The keys (order, pattern) such that the data of any assignment of
# the orbits to sorts with this pattern -- the multiset of the lengths
# and sorts of the orbits -- determines the atomic species of a
# directly indecomposable permutation group, where the pattern records
# the lengths of the orbits in each sort; tabulated for all degrees up
# to eight -- the groups arising in practice decompose into directly
# indecomposable factors of smaller degree, so that atomic
# conversions of larger degree are rare and go through the conjugacy
# tests -- see _atomic_species_determined for the exact statement and
# for a verification of this table
_ATOMIC_DETERMINED_KEYS = {
    # directly indecomposable subgroups of the symmetric group on 5 points
    (6, ((2,), (3,))),
    (6, ((2, 3),)),
    # directly indecomposable subgroups of the symmetric group on 6 points
    (4, ((2,), (2,), (2,))),
    (4, ((2,), (2, 2))),
    (4, ((2, 2, 2),)),
    (6, ((3,), (3,))),
    (6, ((3, 3),)),
    (18, ((3,), (3,))),
    (18, ((3, 3),)),
    (18, ((6,),)),
    (24, ((2,), (4,))),
    (24, ((2, 4),)),
    (48, ((6,),)),
    (60, ((6,),)),
    (72, ((6,),)),
    (120, ((6,),)),
    # directly indecomposable subgroups of the symmetric group on 7 points
    (6, ((2,), (2,), (3,))),
    (6, ((2,), (2, 3))),
    (6, ((2, 2), (3,))),
    (6, ((2, 2, 3),)),
    (10, ((2,), (5,))),
    (10, ((2, 5),)),
    (12, ((2,), (2,), (3,))),
    (12, ((2,), (2, 3))),
    (12, ((2, 2), (3,))),
    (12, ((2, 2, 3),)),
    (20, ((2,), (5,))),
    (20, ((2, 5),)),
    (72, ((3,), (4,))),
    (72, ((3, 4),)),
    (120, ((2,), (5,))),
    (120, ((2, 5),)),
    (168, ((7,),)),
    # directly indecomposable subgroups of the symmetric group on 8 points
    (4, ((2, 2, 2, 2),)),
    (6, ((2,), (3,), (3,))),
    (6, ((2,), (3, 3))),
    (6, ((2, 3), (3,))),
    (6, ((2, 3, 3),)),
    (8, ((2,), (2,), (2,), (2,))),
    (8, ((2,), (2,), (2, 2))),
    (8, ((2,), (2, 2, 2))),
    (8, ((2, 2), (2, 2))),
    (8, ((2, 2, 2, 2),)),
    (12, ((4,), (4,))),
    (12, ((4, 4),)),
    (18, ((2,), (3,), (3,))),
    (18, ((2,), (3, 3))),
    (18, ((2,), (6,))),
    (18, ((2, 3), (3,))),
    (18, ((2, 3, 3),)),
    (18, ((2, 6),)),
    (24, ((2,), (2,), (4,))),
    (24, ((2,), (2, 4))),
    (24, ((2, 2), (4,))),
    (24, ((2, 2, 4),)),
    (24, ((4,), (4,))),
    (24, ((4, 4),)),
    (30, ((3,), (5,))),
    (30, ((3, 5),)),
    (36, ((2,), (3,), (3,))),
    (36, ((2,), (3, 3))),
    (36, ((2, 3), (3,))),
    (36, ((2, 3, 3),)),
    (48, ((2,), (2,), (4,))),
    (48, ((2,), (2, 4))),
    (48, ((2, 2), (4,))),
    (48, ((2, 2, 4),)),
    (56, ((8,),)),
    (60, ((3,), (5,))),
    (60, ((3, 5),)),
    (120, ((2,), (6,))),
    (120, ((2, 6),)),
    (288, ((4,), (4,))),
    (288, ((4, 4),)),
    (288, ((8,),)),
    (336, ((8,),)),
    (360, ((3,), (5,))),
    (360, ((3, 5),)),
    (384, ((8,),)),
    (720, ((2,), (6,))),
    (720, ((2, 6),)),
    (1152, ((8,),)),
    (1344, ((8,),)),
}


def _atomic_species_determined(order, orbits, orbit_sorts):
    r"""
    Return whether the order together with the length and the sort of
    each orbit determine the atomic species of a directly indecomposable
    permutation group without fixed points.

    The trivial group is decided first: it is the unique subgroup of
    its order, so that its key determines the atomic species; the
    orbits passed for it are empty, since GAP's orbits see only the
    moved points.

    A directly indecomposable permutation group together with an
    assignment of its orbits to sorts gives an atomic species, and two
    such pairs give the same atomic species if and only if some element
    of the symmetric group conjugates the group and carries each sort
    block onto the corresponding sort block.  In particular, the
    multiset of the lengths and sorts of the orbits, the *data* of the
    pair, is a conjugacy invariant, and the data determines the atomic
    species if exactly one class of pairs has this data.

    For a conjugacy class of subgroups, the classes of pairs are the
    orbits of the normalizer on the assignments of the orbits to sorts,
    so the data of an assignment determines the atomic species if no
    other orbit of the normalizer has this data.  Since a relabelling
    of the sorts commutes with the action of the normalizer, the number
    of classes of pairs is the same for all data sharing the *pattern*,
    which records the lengths of the orbits in each sort, but not the
    sort of a given length: an orbit of length two and an orbit of
    length three may go to the two sorts in either way, with the same
    pattern but different data, and non-conjugate pairs.  It therefore
    suffices to tabulate the conclusive patterns: the data of any
    assignment whose (order, pattern) is tabulated determines the
    atomic species.

    A group of prime order ``p`` without fixed points is generated by
    a product of ``k`` disjoint cycles of length ``p``.  All such
    groups are conjugate, and the normalizer of such a group permutes
    the ``k`` orbits arbitrarily -- mapping each cycle of the
    generator onto a cycle of the generator conjugates the generator
    to itself -- so that all its data determine the atomic species,
    for every degree.  These keys are decided without consulting the
    table.

    A directly indecomposable transitive permutation group has a
    single orbit, all of whose points carry the same sort, so that its
    data determines the atomic species if its conjugacy class is
    determined by its order and its degree, see
    :func:`_transitive_class_determined`: the symmetric groups, the
    alternating groups and the groups of prime degree ``p`` and order
    ``p d`` with ``d`` dividing ``p - 1``.  A directly indecomposable
    subgroup of order `p^{v_p(n!)}` is a Sylow subgroup, hence
    transitive, see :func:`_sylow_subgroup_determined`.  These keys are
    also decided for every degree, without consulting the table.

    The order and the orbit lengths do not characterize the conjugacy
    class of the group in general -- the cyclic and the Klein four
    group are both directly indecomposable transitive subgroups of
    order four -- so the table is a finite classification, through
    degree eight.  The keys of directly indecomposable groups of
    larger degree are not tabulated: the groups arising in practice
    decompose into directly indecomposable factors of smaller
    degree, so that atomic conversions of larger degree are rare;
    they go through the conjugacy tests.

    INPUT:

    - ``order`` -- the order of the group
    - ``orbits`` -- the orbits of the group
    - ``orbit_sorts`` -- the sort of each orbit

    EXAMPLES::

        sage: from sage.rings.species import _atomic_species_determined
        sage: _atomic_species_determined(1, [], [])   # the trivial group
        True
        sage: _atomic_species_determined(2, [(1, 2), (3, 4)], [0, 1])
        True

    The cyclic and the Klein four group are both directly
    indecomposable transitive subgroups of order four::

        sage: _atomic_species_determined(4, [(1, 2, 3, 4)], [0])
        False

    The pattern does not determine the atomic species, the data does:
    the symmetric group on three points acting on an additional pair
    of points is, with either assignment of its two orbits to the
    two sorts, the only directly indecomposable subgroup of its order
    with these orbit lengths up to conjugacy, but the two assignments
    are not conjugate::

        sage: from sage.rings.species import AtomicSpecies
        sage: A = AtomicSpecies("X, Y")
        sage: G = PermutationGroup([[(1,2,3)], [(1,2),(4,5)]])
        sage: A(G, {0: [4,5], 1: [1,2,3]}) == A(G, {0: [1,2,3], 1: [4,5]})
        False
        sage: _atomic_species_determined(6, [(4, 5), (1, 2, 3)], [0, 1])
        True

    The Klein four group acting diagonally on three pairs of
    points is the only directly indecomposable subgroup of its order
    with these orbit lengths::

        sage: _atomic_species_determined(4, [(1, 2), (3, 4), (5, 6)], [0, 0, 1])
        True

    Keys of groups of prime order and of transitive groups whose
    class is determined by their order and degree are decided for
    every degree, the others only up to the degree of the table::

        sage: _atomic_species_determined(2, [(1, 2), (3, 4), (5, 6),
        ....:                                 (7, 8), (9, 10), (11, 12)], [0, 0, 0, 1, 1, 1])
        True

        sage: _atomic_species_determined(12, [list(range(1, 13))], [0])
        False
        sage: _atomic_species_determined(181440, [list(range(1, 10))], [0])  # A_9
        True
        sage: _atomic_species_determined(362880, [list(range(1, 10))], [0])  # S_9
        True
        sage: _atomic_species_determined(22, [list(range(1, 12))], [0])  # dihedral of degree 11
        True

    TESTS:

    The table agrees with a computation from GAP's table of marks
    (without the package, the classes are computed from the subgroup
    lattice)::

        sage: # optional - gap_package_tomlib
        sage: from collections import Counter
        sage: from itertools import product
        sage: from sage.rings.species import _ATOMIC_DETERMINED_KEYS
        sage: def determined_patterns(m):
        ....:     S = SymmetricGroup(m)
        ....:     indecomp = [H for H in S.conjugacy_classes_subgroups()
        ....:                 if sorted(len(o) for o in H.orbits())[0] > 1
        ....:                 and H.disjoint_direct_product_decomposition().cardinality() == 1]
        ....:     counts = Counter((H.cardinality(),
        ....:                        tuple(sorted(len(o) for o in H.orbits())))
        ....:                       for H in indecomp)
        ....:     res = set()
        ....:     for H in indecomp:
        ....:         if counts[(H.cardinality(),
        ....:                     tuple(sorted(len(o) for o in H.orbits())))] != 1:
        ....:             continue
        ....:         orbit_list = sorted((sorted(o) for o in H.orbits()), key=len)
        ....:         pos = {tuple(o): i for i, o in enumerate(orbit_list)}
        ....:         N = libgap.Normalizer(libgap.SymmetricGroup(m), H.gap())
        ....:         gens = []
        ....:         for nu in N.GeneratorsOfGroup():
        ....:             g = [None] * len(orbit_list)
        ....:             for i, o in enumerate(orbit_list):
        ....:                 g[pos[tuple(sorted(libgap.OnSets(libgap(o), nu).sage()))]] = i
        ....:             gens.append(tuple(g))
        ....:         k = len(orbit_list)
        ....:         seen = set()
        ....:         cnt = Counter()
        ....:         for coloring in product(range(k), repeat=k):
        ....:             if coloring in seen:
        ....:                 continue
        ....:             stack = [coloring]
        ....:             seen.add(coloring)
        ....:             while stack:
        ....:                 c = stack.pop()
        ....:                 for g in gens:
        ....:                     c2 = tuple(c[g[i]] for i in range(k))
        ....:                     if c2 not in seen:
        ....:                         seen.add(c2)
        ....:                         stack.append(c2)
        ....:             cnt[tuple(sorted((len(orbit_list[i]), s)
        ....:                             for i, s in enumerate(coloring)))] += 1
        ....:         for data, c in cnt.items():
        ....:             if c != 1:
        ....:                 continue
        ....:             blocks = {}
        ....:             for l, s in data:
        ....:                 blocks.setdefault(s, []).append(l)
        ....:             res.add((H.cardinality(),
        ....:                      tuple(sorted(tuple(sorted(b)) for b in blocks.values()))))
        ....:     return res
        sage: computed = set().union(*(determined_patterns(m) for m in range(2, 9)))
        sage: prime = {(p, tuple(sorted((p,) * s for s in sizes)))
        ....:          for p in [2, 3, 5, 7] for k in range(1, 9) if p * k <= 8
        ....:          for sizes in Partitions(k)}
        sage: alternating = {(factorial(n) // 2, ((n,),)) for n in range(3, 9)}
        sage: sylow = {(p ** sum(n // p**i for i in range(1, 5)), ((n,),))
        ....:          for p in [2, 3, 5, 7] for n in [p, p * p, p * p * p] if n <= 8}
        sage: affine = {(p * d, ((p,),)) for p in [2, 3, 5, 7] for d in divisors(p - 1)}
        sage: symmetric = {(factorial(n), ((n,),)) for n in range(2, 9)}
        sage: predicted = prime | alternating | sylow | affine | symmetric
        sage: computed == _ATOMIC_DETERMINED_KEYS | predicted
        True
        sage: # the table holds exactly the keys the theorems do not decide
        sage: not (_ATOMIC_DETERMINED_KEYS & predicted)
        True
        sage: # the theorems are claimed for every degree; verify them through ten
        sage: computed10 = set().union(*(determined_patterns(m) for m in (9, 10)))
        sage: prime10 = {(p, tuple(sorted((p,) * s for s in sizes)))
        ....:           for p in [2, 3, 5, 7] for k in range(1, 11) if p * k in (9, 10)
        ....:           for sizes in Partitions(k)}
        sage: alternating10 = {(factorial(n) // 2, ((n,),)) for n in (9, 10)}
        sage: symmetric10 = {(factorial(n), ((n,),)) for n in (9, 10)}
        sage: prime10 | alternating10 | symmetric10 | {(81, ((9,),))} <= computed10
        True
    """
    if order == 1:
        # the trivial group is the unique subgroup of its order
        return True
    if orbits and all(len(o) == order for o in orbits) and is_prime(order):
        # a group of prime order without fixed points is generated by a
        # product of disjoint cycles of prime length; all such groups
        # are conjugate, and the normalizer permutes the orbits
        # arbitrarily, so that all its data determine the atomic species
        return True
    if len(orbits) == 1 and _transitive_class_determined(order, len(orbits[0])):
        # a directly indecomposable transitive group has a single
        # orbit, all of whose points carry the same sort, so that its
        # data determines the atomic species if its conjugacy class is
        # determined by its order and degree
        return True
    if _sylow_subgroup_determined(order, sum(map(len, orbits))):
        # a directly indecomposable subgroup of order p^v_p(n!) is a
        # Sylow subgroup, hence transitive, with a single orbit
        return True
    blocks = {}
    for o, s in zip(orbits, orbit_sorts):
        blocks.setdefault(s, []).append(len(o))
    pattern = tuple(sorted(tuple(sorted(b)) for b in blocks.values()))
    return (order, pattern) in _ATOMIC_DETERMINED_KEYS


def _label_sets(arity, labels):
    r"""
    Return labels as a list of tuples.

    INPUT:

    - ``arity`` -- the arity of the species
    - ``labels`` -- an iterable of iterables

    EXAMPLES::

        sage: from sage.rings.species import _label_sets
        sage: _label_sets(2, [[1, 2], ["x", "y", "z"]])
        [(1, 2), ('x', 'y', 'z')]

    TESTS::

        sage: _label_sets(2, [[1, 1], ["x", "y", "z"]])
        Traceback (most recent call last):
        ...
        ValueError: The argument labels must be a set, but [[1, 1], ['x', 'y', 'z']] has duplicates

        sage: _label_sets(2, [[1, 2]])
        Traceback (most recent call last):
        ...
        ValueError: arity of must be equal to the number of arguments provided
    """
    if len(labels) != arity:
        raise ValueError("arity of must be equal to the number of arguments provided")

    label_sets = [set(U) for U in labels]
    if not all(len(U) == len(V) for U, V in zip(labels, label_sets)):
        raise ValueError(f"The argument labels must be a set, but {labels} has duplicates")
    try:
        label_sets_sorted = [sorted(x) for x in label_sets]
    except TypeError:
        label_sets_sorted = [sorted(x, key=str) for x in label_sets]

    return [tuple(U) for U in label_sets_sorted]


class AtomicSpeciesElement(WithEqualityById,
                           Element,
                           WithPicklingByInitArgs,
                           metaclass=InheritComparisonClasscallMetaclass):
    r"""
    An atomic species.

    Two atomic species are equal if the underlying groups are
    conjugate, and their domain partitions are equal under the
    conjugating element.

    INPUT:

    - ``group`` -- a directly indecomposable permutation group
    - ``domain_partition`` -- a `k`-tuple of ``frozenset`` entries,
      where `k` is the arity, representing the assignment of each
      element of the domain of ``group`` to a sort
    """
    @staticmethod
    def __classcall__(cls, parent, G, dompart):
        r"""
        Normalize the input for unique representation.

        INPUT:

        - ``G`` -- a directly indecomposable permutation group
        - ``dompart`` -- a `k`-tuple of iterables, where `k` is the
          arity, representing the assignment of each element of the
          domain of ``group`` to a sort

        Two atomic species are conjugate if and only if some element
        of the symmetric group conjugates their groups and carries
        each sort block onto the corresponding sort block.  The
        elements are cached by the order and the canonical
        representative of the group, and verified by conjugacy tests.
        Keys that determine the atomic species -- the order together
        with the length and the sort of each orbit, see
        :func:`_atomic_species_determined` -- are cached directly,
        without conjugacy tests.

        .. WARNING::

            We do not check whether ``G`` is indeed directly
            indecomposable; the conclusive keys are computed for
            directly indecomposable groups, so a decomposable group,
            even a fixed point free one, whose order and orbit lengths
            coincide with a conclusive key gives wrong results and
            pollutes the conclusive cache.

        TESTS::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X")
            sage: G = PermutationGroup([(2,3), (1,2,3)])
            sage: A(G)
            E_3
            sage: G = CyclicPermutationGroup(4)
            sage: A(G)
            C_4
            sage: G = PermutationGroup([[(1,2), (3,4)], [(1,4), (2,3)]])
            sage: A(G)
            Pb_4

        Check that the domain is irrelevant::

            sage: A = AtomicSpecies("X, Y")
            sage: G = PermutationGroup([[("a", "b", "c", "d"), ("e", "f")]])
            sage: a = A(G, {0: "abcd", 1: "ef"}); a  # random
            {((1,2,3,4)(5,6),): ({1, 2, 3, 4}, {5, 6})}
            sage: H = PermutationGroup([[(1,2,3,4), (5,6)]])
            sage: a is A(H, {0: [1,2,3,4], 1: [5,6]})
            True

        The advantage of the unique representation is that we can
        rename the species::

            sage: a.rename("CD(X,Y)"); a
            CD(X,Y)

        We create two different atomic species `a` and `b` with the
        same multicardinality and the same underlying permutation
        group::

            sage: G = PermutationGroup([[(1,2),(3,4),(5,6),(7,8,9,10)]]); G
            Permutation Group with generators [(1,2)(3,4)(5,6)(7,8,9,10)]
            sage: H = PermutationGroup([[(1,2,3,4),(5,6),(7,8),(9,10)]]); H
            Permutation Group with generators [(1,2,3,4)(5,6)(7,8)(9,10)]
            sage: a = A(G, {0: [1,2,3,4], 1: [5,6,7,8,9,10]}); a
            {((1,2,3,4)(5,6)(7,8)(9,10),): ({5, 6, 7, 8}, {1, 2, 3, 4, 9, 10})}
            sage: b = A(H, {0: [1,2,3,4], 1: [5,6,7,8,9,10]}); b
            {((1,2,3,4)(5,6)(7,8)(9,10),): ({1, 2, 3, 4}, {5, 6, 7, 8, 9, 10})}
            sage: c = A(G, {0: [1,2,5,6], 1: [3,4,7,8,9,10]}); c
            {((1,2,3,4)(5,6)(7,8)(9,10),): ({5, 6, 7, 8}, {1, 2, 3, 4, 9, 10})}
            sage: a == b
            False
            sage: a is c
            True

        Check that :issue:`42821` is fixed::

            sage: G = PermutationGroup([[(2,3),(4,5)], [(1,2),(4,6)]])
            sage: a = A(G, {0: [1,2,3], 1: [4,5,6]})
            sage: b = A(G, {0: [4,5,6], 1: [1,2,3]})
            sage: a == b
            True

        Conclusive keys are answered without conjugacy tests, which
        also applies to groups on other domains::

            sage: G = PermutationGroup([[(1,3),(2,4)]])
            sage: a = A(G, {0: [1,3], 1: [2,4]})
            sage: b = A(PermutationGroup([[(5,7),(6,8)]], domain=[5,6,7,8]), {0: [5,7], 1: [6,8]})
            sage: a is b
            True
        """
        # a directly indecomposable group has no fixed points, so we
        # can use the gap group without worrying about the domain
        G_gap = G.gap()
        dompart = [[ZZ(G._domain_to_gap[e]) for e in b] for b in dompart]
        orbits = sorted(G_gap.Orbits().sage(), key=len, reverse=True)
        # the sort of each orbit, checking that each orbit lies within
        # a single sort
        orbit_sorts = []
        for orbit in orbits:
            for s, b in enumerate(dompart):
                if set(orbit).issubset(b):
                    orbit_sorts.append(s)
                    break
            else:
                o = [G._domain_from_gap[e] for e in orbit]
                raise ValueError(f"All elements of orbit {o} must have the same sort")

        order = G_gap.Size().sage()
        n = G.degree()
        determined = False
        # a directly indecomposable group of order greater than one
        # has no fixed points, and one of order one has at most a
        # single point; an input violating this is not directly
        # indecomposable, so its key must not be cached conclusively
        if not (order > 1 and sum(map(len, orbits)) != n
                or order == 1 and n > 1):
            # the key consisting of the order and the length and the
            # sort of each orbit determines the atomic species for
            # conclusive keys, see _atomic_species_determined
            data = tuple(sorted((len(o), s)
                                for o, s in zip(orbits, orbit_sorts)))
            if order == 1 and n:
                # the single point of the trivial group carries the sort
                data = ((1, next(s for s, b in enumerate(dompart) if b)),)
            determined = _atomic_species_determined(order, orbits,
                                                     orbit_sorts)
            if determined:
                elm = parent._conclusive.get((order, data))
                if elm is not None:
                    return elm

        n = G.degree()
        S = _SymmetricGroup(n)
        S_gap = S.gap()
        group_key = order, tuple([len(o) for o in orbits])
        if order == factorial(n):
            # the full symmetric group is the unique subgroup of its
            # order, so it is the canonical representative of its
            # key.  GAP's Orbits sees only moved points, so the
            # trivial groups of degrees zero and one share the key
            # (1, ()); since both are the full symmetric group of
            # their degree, overwriting the entry is harmless
            canonical = S
            conjugator = libgap.RepresentativeAction(S_gap, G_gap, S_gap)
            _canonical_group_cache[group_key] = [canonical]
        elif group_key in _canonical_group_cache:
            canonicals = _canonical_group_cache[group_key]
            for canonical in canonicals:
                conjugator = libgap.RepresentativeAction(S_gap, G_gap, canonical.gap())
                if conjugator != GAP_FAIL:
                    break
            else:
                canonical_gap, conjugator = _canonical_group(G_gap, orbits)
                canonical = PermutationGroup(gap_group=canonical_gap)
                canonicals.append(canonical)
        else:
            canonical_gap, conjugator = _canonical_group(G_gap, orbits)
            canonical = PermutationGroup(gap_group=canonical_gap)
            _canonical_group_cache[group_key] = [canonical]

        dompart = [[ZZ(e ** conjugator) for e in b] for b in dompart]
        mc = tuple([len(b) for b in dompart])
        element_key = (mc, canonical)
        if element_key in parent._cache:
            lookup = parent._cache[element_key]
            if parent._arity == 1 and lookup:
                assert len(lookup) == 1
                return lookup[0]

            norm_gap = _normalizer_cache.get(canonical)
            if norm_gap is None:
                norm_gap = libgap.Normalizer(S_gap, canonical.gap())
                _normalizer_cache[canonical] = norm_gap

            dompart_gap = libgap([sorted(b) for b in dompart])

            for elm in lookup:
                # check whether the assignment to sorts given by
                # dompart and by elm._dompart are the same
                elm_dompart_gap = libgap([sorted(b) for b in elm._dompart])
                sort_conjugator = libgap.RepresentativeAction(
                    norm_gap,
                    elm_dompart_gap,
                    dompart_gap,
                    libgap.OnTuplesSets
                )
                if sort_conjugator != GAP_FAIL:
                    return elm
        else:
            lookup = parent._cache[element_key] = []

        dompart = tuple([frozenset(b) for b in dompart])
        elm = WithPicklingByInitArgs.__classcall__(cls, parent, canonical,
                                                   dompart)
        lookup.append(elm)
        if determined:
            parent._conclusive[(order, data)] = elm
        return elm

    def __init__(self, parent, group, domain_partition) -> None:
        r"""
        Initialize an atomic species.

        TESTS::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X")
            sage: G = PermutationGroup([[(1,3),(4,7)], [(2,5),(6,8)], [(1,4),(2,5),(3,7)]])
            sage: TestSuite(A(G)).run()

            sage: loads(dumps(A(G))) is A(G)
            True
        """
        Element.__init__(self, parent)
        self._group = group
        self._dompart = domain_partition
        self._mc = tuple([len(v) for v in self._dompart])
        self._tc = sum(self._mc)

    def _repr_(self):
        r"""
        Return a string representation of ``self``.

        TESTS::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X, Y")
            sage: G = PermutationGroup([[(1,2),(3,4),(5,6),(7,8,9,10)]]); G
            Permutation Group with generators [(1,2)(3,4)(5,6)(7,8,9,10)]
            sage: a = A(G, {0: [1,2,3,4], 1: [5,6,7,8,9,10]}); a
            {((1,2,3,4)(5,6)(7,8)(9,10),): ({5, 6, 7, 8}, {1, 2, 3, 4, 9, 10})}
            sage: a = A(G, {1: [1,2,3,4,5,6,7,8,9,10]}); a
            {((1,2,3,4)(5,6)(7,8)(9,10),): ({}, {1, 2, 3, 4, 5, 6, 7, 8, 9, 10})}
        """
        P = self.parent()
        renamed = False
        if self._tc not in P._renamed:
            P._renamed.add(self._tc)
            P._rename(self._tc)
            renamed = True
        if (self._tc not in P._renamed_set_like
            and self._tc <= P.options.rename()):
            P._renamed.add(self._tc)
            P._renamed_set_like.add(self._tc)
            _atomic_set_like_species(self._tc, P._names)
            renamed = True

        if renamed:
            return repr(self)

        if self.parent()._arity == 1:
            return "{" + f"{self._group.gens()}" + "}"
        dompart = ', '.join("{" + repr(sorted(b))[1:-1] + "}"
                            for b in self._dompart)
        return "{" + f"{self._group.gens()}: ({dompart})" + "}"

    def grade(self):
        r"""
        Return the grade of ``self``.

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X, Y")
            sage: G = PermutationGroup([[(1,2),(3,4),(5,6),(7,8,9,10)]])
            sage: a = A(G, {0: [1,2,3,4], 1: [5,6,7,8,9,10]})
            sage: a.grade()
            [4, 6]
        """
        S = self.parent().grading_set()
        return S(self._mc)

    def __lt__(self, other) -> bool:
        r"""
        Return whether ``self`` is less than ``other``.

        ``self`` is less than or equal to ``other`` if it is
        conjugate to a subgroup of ``other`` in the parent group.

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X")
            sage: A(DihedralGroup(4)) < A(CyclicPermutationGroup(4))
            True

        We create the poset of atomic species of degree four::

            sage: P = Poset([A.subset(4), lambda b, c: b <= c])
            sage: len(P.cover_relations())
            7
            sage: sorted(P.cover_relations(), key=str)
            [[C_4, E_2(X^2)],
             [E_2(E_2), C_4],
             [E_2(E_2), Pb_4],
             [E_4, E_2(E_2)],
             [E_4, Eo_4],
             [Eo_4, Pb_4],
             [Pb_4, E_2(X^2)]]

        TESTS::

            sage: A = AtomicSpecies("X")
            sage: [(a, b) for a, b in Subsets(A.subset(4), 2) if (a < b) != (b > a)]
            []
            sage: [(a, b) for a, b in Subsets(A.subset(4), 2) if (a <= b) != (b >= a)]
            []
            sage: A = AtomicSpecies("X, Y")
            sage: [(a, b) for a, b in Subsets(A.subset(3), 2) if (a < b) != (b > a)]
            []
        """
        # the arities match because the parents are equal
        if self._mc != other._mc:
            # X should come before Y
            return (sum(self._mc) < sum(other._mc)
                    or (sum(self._mc) == sum(other._mc)
                        and self._mc > other._mc))
        S = _SymmetricGroup(sum(self._mc)).young_subgroup(self._mc)
        # conjugate self and other to match S
        conj_self = _perm_to_contiguous(self._dompart)
        G = libgap.ConjugateGroup(self._group, conj_self)
        conj_other = _perm_to_contiguous(other._dompart)
        H = libgap.ConjugateGroup(other._group, conj_other)
        return GAP_FAIL != libgap.ContainedConjugates(S, G, H, True)

    def __le__(self, other) -> bool:
        r"""
        Return whether ``self`` is less than or equal to ``other``.

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X")
            sage: A(SymmetricGroup(3)) <= A(SymmetricGroup(3))
            True
        """
        return self is other or self < other

    def structures(self, *labels):
        r"""
        Iterate over the structures on the given set of labels.

        This yields a list of relabelled representatives of the
        cosets of corresponding groups.

        The relabelling is such that the first few labels correspond
        to the first sort, etc.

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X, Y")
            sage: G = PermutationGroup([[("a", "b", "c", "d"), ("e", "f")]])
            sage: a = A(G, {0: "abcd", 1: "ef"})
            sage: list(a.structures([1, 2, 3, 4], ["a", "b"]))
            [(1, 2, 3, 4, 'a', 'b'),
             (1, 2, 3, 4, 'b', 'a'),
             (1, 2, 4, 3, 'a', 'b'),
             (1, 2, 4, 3, 'b', 'a'),
             (1, 3, 2, 4, 'a', 'b'),
             (1, 3, 2, 4, 'b', 'a'),
             (1, 3, 4, 2, 'a', 'b'),
             (1, 3, 4, 2, 'b', 'a'),
             (1, 4, 2, 3, 'a', 'b'),
             (1, 4, 2, 3, 'b', 'a'),
             (1, 4, 3, 2, 'a', 'b'),
             (1, 4, 3, 2, 'b', 'a')]

            sage: G = PermutationGroup([[(2,3),(4,5)]], domain=[2,3,4,5])
            sage: a = A(G, {0: [2, 3], 1: [4, 5]})
            sage: list(a.structures([1, 2],["a", "b"]))
            [(1, 2, 'a', 'b'), (1, 2, 'b', 'a')]
        """
        labels = _label_sets(self.parent()._arity, labels)
        n = tuple([len(U) for U in labels])
        S = _SymmetricGroup(sum(n)).young_subgroup(n)
        l = [e for l in labels for e in l]
        if self._mc == n:
            for rep in libgap.RightTransversal(S, self._group):
                yield tuple(S(rep)._act_on_list_on_position(l))

    def __call__(self, *args):
        r"""
        Substitute `M_1,\ldots, M_k` into ``self``.

        ``self`` must not be a singleton.  The arguments must all
        have the same parent and must all be molecular.  The number
        of arguments must be equal to the arity of ``self``.

        The result is an atomic species, whose parent has the
        same variable names as the arguments.

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies, MolecularSpecies
            sage: A = AtomicSpecies("X")
            sage: M = MolecularSpecies("X")
            sage: Xmol = M(SymmetricGroup(1))
            sage: E2atom = M(SymmetricGroup(2))
            sage: E2mol = M(SymmetricGroup(2))
            sage: E2atom(Xmol)
            E_2
            sage: E2atom(E2mol)
            E_2(E_2)

        A multisort example::

            sage: A = AtomicSpecies("X")
            sage: M2 = MolecularSpecies("X, Y")
            sage: C3 = A(CyclicPermutationGroup(3))
            sage: X = M2(SymmetricGroup(1), {0: [1]})
            sage: Y = M2(SymmetricGroup(1), {1: [1]})
            sage: C3(X*Y)
            {((1,2,3)(4,5,6),): ({1, 2, 3}, {4, 5, 6})}
        """
        if sum(self._mc) == 1:
            raise ValueError("self must not be a singleton")
        if len(args) != self.parent()._arity:
            raise ValueError("number of args must match arity of self")
        if len(set(arg.parent() for arg in args)) > 1:
            raise ValueError("all args must have the same parent")
        if not all(isinstance(arg, MolecularSpecies.Element) for arg in args):
            raise ValueError("all args must be molecular species")

        Mlist = [None] * sum(self.grade())
        G = self._group
        dompart = self._dompart
        for i, v in enumerate(dompart):
            for k in v:
                Mlist[k - 1] = args[i]
        starts = list(accumulate([sum(M.grade()) for M in Mlist],
                                 initial=0))

        # gens from self
        gens = [[tuple([k + starts[i - 1] for i in cyc])
                 for cyc in gen.cycle_tuples()
                 for k in range(1, sum(Mlist[cyc[0] - 1].grade()) + 1)]
                for gen in G.gens()]

        # gens from M_i and dompart
        P = args[0].parent()
        pi = {i: [] for i in range(P._arity)}
        for start, M in zip(starts, Mlist):
            K, K_dompart = M.permutation_group()
            for i, v in enumerate(K_dompart):
                pi[i].extend(start + k for k in v)
            gens.extend([tuple([start + k for k in cyc])
                         for cyc in gen.cycle_tuples()]
                        for gen in K.gens())

        H = PermutationGroup(gens, domain=range(1, starts[-1] + 1))
        return P._indices(H, pi, check=False)


class AtomicSpecies(UniqueRepresentation, Parent):
    r"""
    The set of multisort atomic species.

    INPUT:

    - ``names`` -- an iterable of strings for the sorts of the
      species
    """
    class options(GlobalOptions):
        r"""
        Set and display the options for species.

        If no parameters are set, then the function returns a copy of
        the options dictionary.

        The ``options`` to species can be accessed using
        :class:`LazyCombinatorialSpecies.options`.

        @OPTIONS@

        EXAMPLES:

        The species corresponding to the symmetric, cyclic, dihedral
        and alternating groups are always renamed::

            sage: L.<X> = LazyCombinatorialSpecies(QQ)
            sage: L(SymmetricGroup(20))
            E_20

        By contrast, the species `E_2(E_3)` of subsets of size three
        of a six element set is only renamed, if the option
        ``rename`` is at least six::

           sage: L.options.rename = 5
           sage: F = L(SymmetricGroup(2))(L(SymmetricGroup(3)))
           sage: F
           ({((1,2,4)(3,6),(1,3)(2,5)(4,6))}) + O^13

           sage: L.options.rename = 6
           sage: F
           E_2(E_3) + O^13

        The default is chosen such that there is only a small delay
        when printing a species.  Note that there are already 1001
        atomic set like species in four alphabets of size twelve.::

            sage: L.options._reset()
        """
        NAME = 'species'
        module = 'sage.rings.species'
        rename = dict(default=12,
                      description='the maximal size of set like species to rename',
                      checker=lambda x: x is Infinity or x in ZZ and x >= 0)

    @staticmethod
    def __classcall__(cls, names):
        """
        Normalize the arguments.

        TESTS::

            sage: from sage.rings.species import AtomicSpecies
            sage: A1 = AtomicSpecies("X")
            sage: A2 = AtomicSpecies("Y")
            sage: A3 = AtomicSpecies("X, Y")
            sage: A4 = AtomicSpecies(["X", "Y"])
            sage: A1 == A2
            False
            sage: A3 is A4
            True
        """
        names = normalize_names(-1, names)
        return super().__classcall__(cls, names)

    def __init__(self, names) -> None:
        r"""
        Initialize the class of atomic species.

        TESTS:

        We have to exclude ``_test_graded_components``, because
        :meth:`~sage.combinat.integer_vector.IntegerVectors.some_elements`
        yields degrees that are too large::

            sage: from sage.rings.species import AtomicSpecies
            sage: A1 = AtomicSpecies(["X"])
            sage: A2 = AtomicSpecies(["X", "Y"])
            sage: TestSuite(A1).run(skip="_test_graded_components")
            sage: TestSuite(A2).run(skip="_test_graded_components")
        """
        category = SetsWithGrading().Infinite()
        Parent.__init__(self, names=names, category=category)
        self._arity = len(names)

        # for each multicardinality and canonical representative, a
        # list of atomic species - more than one beginning with 2
        # sorts and cardinality 8
        self._cache = dict()

        # the elements of conclusive keys, whose data -- the order
        # together with the length and the sort of each orbit --
        # determines the atomic species, see
        # AtomicSpeciesElement.__classcall__
        self._conclusive = dict()

        # the degrees that have been renamed already
        self._renamed = set()
        # the degrees of set like species that have been renamed already
        self._renamed_set_like = set()

    def _repr_(self):
        r"""
        Return a string representation of ``self``.

        TESTS::

            sage: from sage.rings.species import AtomicSpecies
            sage: AtomicSpecies("X")
            Atomic species in X
            sage: AtomicSpecies("X, Y")
            Atomic species in X, Y
        """
        if len(self._names) == 1:
            return f"Atomic species in {self._names[0]}"
        return f"Atomic species in {', '.join(self._names)}"

    def _element_constructor_(self, G, pi=None, check=True):
        r"""
        Construct the atomic species with the given data.

        INPUT:

        - ``G`` -- element of ``self`` (in this case ``pi`` must be
          ``None``) or a permutation group
        - ``pi`` -- `k`-tuple or list of iterables or a dict mapping
          sorts to iterables whose union is the domain; if `k=1`,
          ``pi`` can be omitted
        - ``check`` -- boolean (default: ``True``); skip input
          checking if ``False``

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X, Y")
            sage: A(DihedralGroup(5), {0: [1,2,3,4,5]})
            P_5(X)

            sage: G = PermutationGroup([[(1,2),(3,4,5,6)]])
            sage: pi = {0: [1,2], 1: [3,4,5,6]}
            sage: a = A(G, pi)  # random
            {((1,2,3,4)(5,6),): ({5, 6}, {1, 2, 3, 4})}

        The assignment of domain elements to sorts can be given as a
        tuple::

            sage: a is A(G, ([1,2], [3,4,5,6]))
            True

        TESTS::

            sage: G = PermutationGroup([[(1,3),(5,7)]], domain=[1,3,5,7])
            sage: A(G, ([1,3], [5,7]))
            E_2(X*Y)

        Test that errors are raised on some possible misuses::

            sage: G = SymmetricGroup(0)
            sage: A(G)
            Traceback (most recent call last):
            ...
            ValueError: Symmetric group of order 0! as a permutation group is not directly indecomposable

            sage: A(PermutationGroup([(1,2), (3,4)]))
            Traceback (most recent call last):
            ...
            ValueError: Permutation Group with generators [(3,4), (1,2)] is not directly indecomposable

            sage: A = AtomicSpecies("X, Y")
            sage: G = PermutationGroup([[(1,2), (3,4,5,6)]])
            sage: a = A(G, {0:[1,2], 1:[3,4,5,6]})
            sage: A(a) == a
            True
            sage: A(a, {0:[3,4,5,6], 1:[1,2]})
            Traceback (most recent call last):
            ...
            ValueError: cannot reassign sorts to an atomic species

            sage: A(G)
            Traceback (most recent call last):
            ...
            ValueError: the assignment of sorts to the domain elements must be
             provided

            sage: A(G, {0:[1,2], 1:[]})
            Traceback (most recent call last):
            ...
            ValueError: values of pi (=dict_values([[1, 2], []])) must
             partition the domain of G (={1, 2, 3, 4, 5, 6})

            sage: A(G, {1:[1,2], 2:[3,4,5,6]})
            Traceback (most recent call last):
            ...
            ValueError: keys of pi (=dict_keys([1, 2])) must be in range(2)

            sage: A(G, {0:[1], 1:[2,3,4,5,6]})
            Traceback (most recent call last):
            ...
            ValueError: All elements of orbit [1, 2] must have the same sort

            sage: A(0)
            Traceback (most recent call last):
            ...
            ValueError: 0 must be a permutation group
        """
        if check:
            if parent(G) is self:
                # pi cannot be None because of framework
                raise ValueError("cannot reassign sorts to an atomic species")
            if not isinstance(G, PermutationGroup_generic):
                raise ValueError(f"{G} must be a permutation group")
            if len(G.disjoint_direct_product_decomposition()) != 1:
                raise ValueError(f"{G} is not directly indecomposable")
        if pi is None:
            if self._arity == 1:
                pi = {0: G.domain()}
            else:
                raise ValueError("the assignment of sorts to the domain elements must be provided")
        elif not isinstance(pi, dict):
            pi = dict(enumerate(pi))
        if check:
            if not set(pi).issubset(range(self._arity)):
                raise ValueError(f"keys of pi (={pi.keys()}) must be in range({self._arity})")
            if (sum(len(p) for p in pi.values()) != len(G.domain())
                or set(chain.from_iterable(pi.values())) != set(G.domain())):
                raise ValueError(f"values of pi (={pi.values()}) must partition the domain of G (={G.domain()})")
        dompart = [pi.get(s, []) for s in range(self._arity)]
        elm = self.element_class(self, G, dompart)
        return elm

    def _rename(self, n):
        r"""
        Give common species of degree `n` their traditional names.

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies(["X", "Y"])
            sage: A(SymmetricGroup(4), {0: range(1, 5)})  # indirect doctest
            E_4(X)
            sage: A(SymmetricGroup(4), {1: range(1, 5)})
            E_4(Y)
            sage: A(CyclicPermutationGroup(4), {0: range(1, 5)})
            C_4(X)
            sage: A(CyclicPermutationGroup(4), {1: range(1, 5)})
            C_4(Y)
            sage: A(DihedralGroup(4), {0: range(1, 5)})
            P_4(X)
            sage: A(DihedralGroup(4), {1: range(1, 5)})
            P_4(Y)
            sage: A(AlternatingGroup(4), {0: range(1, 5)})
            Eo_4(X)
            sage: A(AlternatingGroup(4), {1: range(1, 5)})
            Eo_4(Y)

        The species of bicoloured polygons `P^{bic}_{2n}`, polygons
        with `2n` vertices whose edges are alternately coloured with
        two colours, is defined in Example 2.6.28 of [BLL1998]_ (see
        :issue:`42858`)::

            sage: A = AtomicSpecies("X")
            sage: G = graphs.CycleGraph(6)
            sage: len([G.set_edge_label(2*i, 2*i+1, "x") for i in range(3)])
            3
            sage: A(G.automorphism_group(edge_labels=True))
            Pb_6
            sage: G = graphs.CycleGraph(8)
            sage: len([G.set_edge_label(2*i, 2*i+1, "x") for i in range(4)])
            4
            sage: A(G.automorphism_group(edge_labels=True))
            Pb_8
        """
        from sage.groups.perm_gps.permgroup import PermutationGroup
        from sage.groups.perm_gps.permgroup_named import (AlternatingGroup,
                                                          CyclicPermutationGroup,
                                                          DihedralGroup,
                                                          SymmetricGroup)

        for s in range(self._arity):
            pi = {s: range(1, n+1)}
            if n == 1:
                self(_SymmetricGroup(1), pi, check=False).rename(self._names[s])

            if self._arity == 1:
                sort = ""
            else:
                sort = f"({self._names[s]})"

            if n >= 2:
                self(_SymmetricGroup(n), pi, check=False).rename(f"E_{n}" + sort)

            if n >= 3:
                self(CyclicPermutationGroup(n), pi, check=False).rename(f"C_{n}" + sort)

            if n >= 4:
                self(DihedralGroup(n), pi, check=False).rename(f"P_{n}" + sort)

            if n >= 4:
                self(AlternatingGroup(n), pi, check=False).rename(f"Eo_{n}" + sort)

            if n >= 4 and not n % 2:
                gens = [[(i, n-i+1) for i in range(1, n//2 + 1)],
                        [(1, 2)] + [(i, n - i + 3) for i in range(3, n//2 + 2)]]
                self(PermutationGroup(gens), pi, check=False).rename(f"Pb_{n}" + sort)

    def __contains__(self, x) -> bool:
        r"""
        Return whether ``x`` is in ``self``.

        TESTS::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X")
            sage: G = PermutationGroup([[(1,2)], [(3,4)]]); G
            Permutation Group with generators [(3,4), (1,2)]
            sage: G.disjoint_direct_product_decomposition()
            {{1, 2}, {3, 4}}
            sage: G in A
            False

        For convenience, directly indecomposable permutation groups
        are regarded as being in `AtomicSpecies`::

            sage: G = PermutationGroup([(1,2)])
            sage: G in AtomicSpecies("X")
            True
            sage: A(G) in A
            True
            sage: G in AtomicSpecies("X, Y")
            False
            sage: (G, {0: [1,2]}) in AtomicSpecies("X, Y")
            True
            sage: (G, {3: [1,2]}) in AtomicSpecies("X, Y")
            False
            sage: (G, {0: [1]}) in AtomicSpecies("X, Y")
            False
            sage: (G, {0: [1], 1: [2]}) in AtomicSpecies("X, Y")
            False
            sage: (0, {0: []}) in AtomicSpecies("X, Y")
            False
        """
        if parent(x) is self:
            return True
        if isinstance(x, PermutationGroup_generic):
            if self._arity == 1:
                G = x
                pi = {0: G.domain()}
            else:
                return False
        else:
            G, pi = x
        if not isinstance(G, PermutationGroup_generic):
            return False
        if not set(pi).issubset(range(self._arity)):
            return False
        if (sum(len(p) for p in pi.values()) != len(G.domain())
            or set(chain.from_iterable(pi.values())) != set(G.domain())):
            return False
        for orbit in G.orbits():
            if not any(set(orbit).issubset(p) for p in pi.values()):
                return False
        return len(G.disjoint_direct_product_decomposition()) <= 1

    def grading_set(self):
        r"""
        Return the set of non-negative integer vectors, whose length is
        the arity of ``self``.

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies
            sage: AtomicSpecies(["X"]).grading_set()
            Integer vectors of length 1
        """
        return IntegerVectors(length=self._arity)

    def subset(self, size):
        """
        Return the set of atomic species with given total cardinality.

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies(["X", "Y"])
            sage: sorted(A.subset(3))
            [E_3(X), C_3(X), E_3(Y), C_3(Y)]
        """
        result = Set()
        for grade in IntegerVectors(size, length=self._arity):
            result = result.union(self.graded_component(grade))
        return result

    def graded_component(self, mc):
        """
        Return the set of atomic species with given multicardinality.

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies(["X", "Y"])
            sage: len(A.graded_component([2, 3]))
            1
            sage: A.graded_component([2, 3])  # random
            {{((2,3)(4,5), (1,2,3)): ({4, 5}, {1, 2, 3})}}

        TESTS::

            sage: A.graded_component([0])
            Traceback (most recent call last):
            ...
            ValueError: invalid degree
        """
        if len(mc) != self._arity:
            raise ValueError("invalid degree")
        S = _SymmetricGroup(sum(mc)).young_subgroup(mc)
        domain = S.domain()
        pi = {i: domain[sum(mc[:i]): sum(mc[:i+1])] for i in range(len(mc))}
        return Set([self(G, pi, check=False) for G in S.conjugacy_classes_subgroups()
                    if len(G.disjoint_direct_product_decomposition()) <= 1])

    def _an_element_(self):
        """
        Return an element of ``self``.

        TESTS::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X")
            sage: A.an_element()
            E_2

            sage: A = AtomicSpecies("X, Y")
            sage: a = A.an_element(); a
            E_2(X*Y)
        """
        G = PermutationGroup([[(2 * s + 1, 2 * s + 2) for s in range(self._arity)]])
        m = {s: [2 * s + 1, 2 * s + 2] for s in range(self._arity)}
        return self._element_constructor_(G, m)

    Element = AtomicSpeciesElement


def _stabilizer_subgroups(G, X, a, side='right', check=True):
    r"""
    Return subgroups conjugate to the stabilizer subgroups of the
    given group action.

    INPUT:

    - ``G`` -- the acting group
    - ``X`` -- the set ``G`` is acting on
    - ``a`` -- the action, a function `G\times X\to X` if ``side`` is
      ``'left'``, `X\times G\to X` if ``side`` is ``'right'``

    EXAMPLES::

        sage: from sage.rings.species import _stabilizer_subgroups
        sage: S = SymmetricGroup(4)
        sage: X = SetPartitions(S.degree(), [2,2])
        sage: a = lambda g, x: SetPartition([[g(e) for e in b] for b in x])
        sage: _stabilizer_subgroups(S, X, a, side='left')
        [Permutation Group with generators [(1,2), (1,3)(2,4)]]

        sage: S = SymmetricGroup(8)
        sage: X = SetPartitions(S.degree(), [3,3,2])
        sage: _stabilizer_subgroups(S, X, a, side='left', check=False)
        [Permutation Group with generators [(7,8), (6,7), (4,5), (1,3)(2,6)(4,7)(5,8), (1,3)]]

        sage: S = SymmetricGroup(4)
        sage: X = SetPartitions(S.degree(), 2)
        sage: _stabilizer_subgroups(S, X, a, side='left')
        [Permutation Group with generators [(1,4), (1,3,4)],
         Permutation Group with generators [(1,3)(2,4), (1,4)]]

    Let us keep 3 and 6 in separate blocks, and check that the
    returned subgroups have the proper domains::

        sage: S = SymmetricGroup([1,2,4,5,3,6]).young_subgroup([4, 2])
        sage: X = [pi for pi in SetPartitions(6, [3,3]) if all(sum(1 for e in b if e % 3) == 2 for b in pi)]
        sage: _stabilizer_subgroups(S, X, a, side='left')
        [Permutation Group with generators [(1,2), (4,5), (1,4)(2,5)(3,6)]]

    TESTS::

        sage: _stabilizer_subgroups(SymmetricGroup(2), [1], lambda pi, H: H, side='left')
        [Permutation Group with generators [(1,2)]]

        sage: _stabilizer_subgroups(SymmetricGroup(2), [1, 1], lambda pi, H: H, side='left')
        Traceback (most recent call last):
        ...
        ValueError: The argument X must be a set, but [1, 1] contains duplicates

        sage: G = SymmetricGroup(3)
        sage: X = [1, 2, 3]
        sage: _stabilizer_subgroups(G, X, lambda pi, x: pi(x), side='left')
        [Permutation Group with generators [(2,3)]]

    Be warned that the product in permutation groups is left-to-right composition::

        sage: _stabilizer_subgroups(G, X, lambda x, pi: pi(x), side='right')
        [Permutation Group with generators [(2,3)]]

        sage: _stabilizer_subgroups(G, X, lambda x, pi: pi.inverse()(x), side='right')
        Traceback (most recent call last):
        ...
        ValueError: The given function is not a right group action: g=(1,3,2), h=(2,3), x=1 do not satisfy the condition
    """
    to_gap = {x: i for i, x in enumerate(X, 1)}

    X_set = set(X)  # because orbit_decomposition turns X into a set

    if len(X_set) != len(X):
        raise ValueError(f"The argument X must be a set, but {X} contains duplicates")

    if side == "left":
        if check:
            for g, h, x in product(G, G, X):
                # Warning: the product in permutation groups is left-to-right composition
                if not a(h * g, x) == a(g, a(h, x)):
                    raise ValueError(f"The given function is not a left group action: g={g}, h={h}, x={x} do not satisfy the condition")

        g_orbits = [orbit_decomposition(X_set, lambda x: a(g, x))
                    for g in G.gens()]
    elif side == "right":
        if check:
            for g, h, x in product(G, G, X):
                if not a(x, h * g) == a(a(x, h), g):
                    raise ValueError(f"The given function is not a right group action: g={g}, h={h}, x={x} do not satisfy the condition")

        g_orbits = [orbit_decomposition(X_set, lambda x: a(x, g))
                    for g in G.gens()]
    else:
        raise ValueError(f"The argument side must be 'left' or 'right' but is {side}")

    gens = [PermutationGroupElement([tuple([to_gap[x] for x in o])
                                     for o in g_orbit])
            for g_orbit in g_orbits]
    result = []
    M = set(range(1, len(to_gap) + 1))
    while M:
        p = M.pop()
        OS = libgap.OrbitStabilizer(G, p, G.gens(), gens)
        result.append(PermutationGroup(gap_group=OS["stabilizer"],
                                       domain=G.domain()))
        M.difference_update(OS["orbit"].sage())
    return result


class MolecularSpecies(IndexedFreeAbelianMonoid):
    r"""
    The monoid of multisort molecular species.

    INPUT:

    - ``names`` -- an iterable of strings for the sorts of the
      species

    EXAMPLES::

        sage: from sage.rings.species import MolecularSpecies
        sage: M = MolecularSpecies("X,Y")
        sage: G = PermutationGroup([[(1,2),(3,4)], [(5,6)]])
        sage: M(G, {0: [5,6], 1: [1,2,3,4]})
        E_2(X)*E_2(Y^2)
    """
    @staticmethod
    def __classcall__(cls, names):
        """
        Normalize the arguments.

        EXAMPLES::

            sage: from sage.rings.species import MolecularSpecies
            sage: MolecularSpecies("X,Y") is MolecularSpecies(["X", "Y"])
            True

            sage: MolecularSpecies("X,Y") == MolecularSpecies(["X", "Z"])
            False
        """
        names = normalize_names(-1, names)
        return UniqueRepresentation.__classcall__(cls, names)

    def __init__(self, names) -> None:
        r"""
        Initialize the monoid of molecular species.

        TESTS:

        We have to exclude ``_test_graded_components``, because
        :meth:`~sage.combinat.integer_vector.IntegerVectors.some_elements`
        yields degrees that are too large::

            sage: from sage.rings.species import MolecularSpecies
            sage: M1 = MolecularSpecies("X")
            sage: TestSuite(M1).run(skip="_test_graded_components")
            sage: M2 = MolecularSpecies(["X", "Y"])
            sage: TestSuite(M2).run(skip="_test_graded_components")
        """
        indices = AtomicSpecies(names)
        category = Monoids().Commutative() & SetsWithGrading().Infinite()
        IndexedFreeAbelianMonoid.__init__(self, indices, prefix='',
                                          bracket=False, category=category)
        self._arity = indices._arity
        # caches for the construction from permutation groups: the
        # terms of singletons; buckets of triples (gap group, action on
        # its moved points, term), keyed by (number of points, order,
        # orbit lengths); and the terms of the keys that determine the
        # conjugacy class, see ``_element_from_single_sort``
        self._singleton_terms = {}
        self._group_cache = {}
        self._group_conclusive = {}

    def _repr_(self):
        r"""
        Return a string representation of ``self``.

        TESTS::

            sage: from sage.rings.species import MolecularSpecies
            sage: MolecularSpecies("X")
            Molecular species in X
            sage: MolecularSpecies("A, B")
            Molecular species in A, B
        """
        if len(self._indices._names) == 1:
            return f"Molecular species in {self._indices._names[0]}"
        return f"Molecular species in {', '.join(self._indices._names)}"

    def _element_constructor_(self, G, pi=None, check=True):
        r"""
        Construct the molecular species with the given data.

        INPUT:

        - ``G`` -- one of the following:

          - an element of ``self`` (in this case ``pi`` must be
            ``None``)
          - a permutation group
          - a triple ``(X, a, side)`` consisting of a finite set, a
            transitive action and a string 'left' or 'right'; the
            side can be omitted, it is then assumed to be 'right',
          - a ``dict`` from ``AtomicSpecies`` to integers (in this case ``pi`` must be
            ``None``)

        - ``pi`` -- ``dict`` mapping sorts to iterables whose union
          is the domain of ``G`` (if ``G`` is a permutation group) or
          the domain of the acting symmetric group (if ``G`` is a
          triple ``(X, a, side)``); if `k=1` and ``G`` is a
          permutation group, ``pi`` can be omitted

        - ``check`` -- boolean (default: ``True``); skip input
          checking if ``False``

        EXAMPLES:

        Create a molecular species given a permutation group::

            sage: from sage.rings.species import MolecularSpecies
            sage: M = MolecularSpecies(["X", "Y"])
            sage: G = PermutationGroup([[(1,2)], [(3,4)]])
            sage: M(G, {0: [1,2], 1: [3,4]})
            E_2(X)*E_2(Y)

            sage: M(SymmetricGroup(0))
            1

        Create a molecular species given an action::

            sage: M = MolecularSpecies("X")
            sage: a = lambda g, x: SetPartition([[g(e) for e in b] for b in x])
            sage: X = SetPartitions(4, [2, 2])
            sage: M((X, a, 'left'), {0: X.base_set()})
            E_2(E_2)

            sage: X = SetPartitions(8, [4, 2, 2])
            sage: M((X, a, 'left'), {0: X.base_set()}, check=False)
            E_4*E_2(E_2)

        Create a molecular species from a ``dict`` of :class:`AtomicSpecies`::

            sage: from sage.rings.species import AtomicSpecies
            sage: A = AtomicSpecies("X, Y")
            sage: M = MolecularSpecies("X, Y")
            sage: M({a: 1 for a in A.subset(3)})
            E_3(X)*C_3(X)*E_3(Y)*C_3(Y)

        Note that the action of the group on the set of structures is
        transitive, which is not the same as transitivity of the
        permutation group::

            sage: M = MolecularSpecies("X")
            sage: G = PermutationGroup([[(1,2),(3,4)]])
            sage: G.is_transitive()
            False
            sage: M(G)
            E_2(X^2)

        TESTS::

            sage: M = MolecularSpecies(["X", "Y"])
            sage: M(CyclicPermutationGroup(4), {0: [1,2], 1: [3,4]})
            Traceback (most recent call last):
            ...
            ValueError: All elements of orbit [1, 2, 3, 4] must have the same sort

            sage: G = PermutationGroup([[(2,3),(4,5)]], domain=[2,3,4,5])
            sage: M(G, {0: [2, 3], 1: [4, 5]})
            E_2(X*Y)

            sage: X = SetPartitions(4, 2)
            sage: a = lambda g, x: SetPartition([[g(e) for e in b] for b in x])
            sage: M((X, a, 'left'), {0: [1,2], 1: [3,4]})
            Traceback (most recent call last):
            ...
            ValueError: action is not transitive

            sage: G = PermutationGroup([[(1,3),(5,7)]], domain=[1,3,5,7])
            sage: M(G, ([1,3], [5,7]))
            E_2(X*Y)

            sage: G = PermutationGroup([[(1,2), (3,4,5,6)]])
            sage: a = M(G, {0:[1,2], 1:[3,4,5,6]})
            sage: M(a) == a
            True
            sage: M(a, {0:[3,4,5,6], 1:[1,2]})
            Traceback (most recent call last):
            ...
            ValueError: cannot reassign sorts to a molecular species

            sage: M(G)
            Traceback (most recent call last):
            ...
            ValueError: the assignment of sorts to the domain elements must be
             provided

            sage: M(G, {0:[1,2], 1:[]})
            Traceback (most recent call last):
            ...
            ValueError: values of pi (=dict_values([[1, 2], []])) must
             partition the domain of G (={1, 2, 3, 4, 5, 6})

            sage: M(G, {1:[1,2], 2:[3,4,5,6]})
            Traceback (most recent call last):
            ...
            ValueError: keys of pi (=dict_keys([1, 2])) must be in range(2)

            sage: M(0)
            Traceback (most recent call last):
            ...
            ValueError: 0 must be a permutation group or a pair (X, a)
             specifying a group action of the symmetric group on pi=None

        Input checking is skipped if ``check`` is ``False``::

            sage: M = MolecularSpecies("X")
            sage: G = PermutationGroup([[(1,2),(3,4)]])
            sage: M(G, {0: [1,2,3,4,4]}, check=False)
            E_2(X^2)
            sage: M(G, {0: [1,2,3,4,4]})
            Traceback (most recent call last):
            ...
            ValueError: values of pi (=dict_values([[1, 2, 3, 4, 4]])) must partition the domain of G (={1, 2, 3, 4})

        The result of the construction does not depend on ``check``::

            sage: G = PermutationGroup([[(1,2), (3,4,5,6)]])
            sage: M(G) == M(G, check=False)
            True
            sage: G = PermutationGroup([[(1,2),(3,4)], [(5,6)]])
            sage: M(G) == M(G, check=False)
            True
        """
        if parent(G) is self:
            # pi cannot be None because of framework
            raise ValueError("cannot reassign sorts to a molecular species")

        if isinstance(G, dict):
            if check:
                if not all(A.parent() == self._indices for A in G):
                    raise ValueError(f"all keys of the dict {G} must be {self._indices}")
                if not all(isinstance(e, Integer) for e in G.values()):
                    raise ValueError(f"all values of the dict {G} must be Integers")
            return self.element_class(self, G)

        if isinstance(G, tuple):
            if len(G) == 2:
                X, a = G
                side = 'right'
            else:
                X, a, side = G
                if side not in ['left', 'right']:
                    raise ValueError(f"the side must be 'right' or 'left', but is {side}")
            dompart = [sorted(pi.get(s, [])) for s in range(self._arity)]
            S = PermutationGroup([tuple(b) for b in dompart if len(b) > 2]
                                 + [(b[0], b[1]) for b in dompart if len(b) > 1],
                                 domain=list(chain(*dompart)))
            H = _stabilizer_subgroups(S, X, a, side=side, check=check)
            if len(H) > 1:
                raise ValueError("action is not transitive")
            G = H[0]

        if isinstance(G, PermutationGroup_generic):
            if pi is None:
                if self._arity == 1:
                    pi = {0: G.domain()}
                elif not G.degree():
                    pi = {}
                else:
                    raise ValueError("the assignment of sorts to the domain elements must be provided")
            elif not isinstance(pi, dict):
                pi = dict(enumerate(pi))
            domain = [e for p in pi.values() for e in p]
            if check:
                if not set(pi).issubset(range(self._arity)):
                    raise ValueError(f"keys of pi (={pi.keys()}) must be in range({self._arity})")
                if len(domain) != len(set(domain)) or set(G.domain()) != set(domain):
                    raise ValueError(f"values of pi (={pi.values()}) must partition the domain of G (={G.domain()})")

            if (self._arity == 1 and domain
                    and set(domain) == set(G.domain())):
                return self._element_from_single_sort(G)

            return self._element_from_components(G, pi)

        raise ValueError(f"{G} must be a permutation group or a pair (X, a) specifying a group action of the symmetric group on pi={pi}")

    def _singleton_term(self, k):
        r"""
        Return the molecular species consisting of a single label of
        sort ``k``.

        EXAMPLES::

            sage: from sage.rings.species import MolecularSpecies
            sage: MolecularSpecies("X")._singleton_term(0)
            X
            sage: MolecularSpecies("X, Y")._singleton_term(1)
            Y
        """
        term = self._singleton_terms.get(k)
        if term is None:
            term = self.gen(self._indices(_SymmetricGroup(1), {k: [1]}))
            self._singleton_terms[k] = term
        return term

    def _element_from_components(self, G, pi):
        r"""
        Return the molecular species of the permutation group ``G``,
        decomposing it into the direct product of its restrictions to
        the components of the direct product decomposition.

        The assignment ``pi`` of the domain elements to sorts is assumed
        to be valid: its keys and values have already been checked by
        the caller.  Therefore the factors, which are directly
        indecomposable by construction, are constructed without
        further checks.

        TESTS::

            sage: from sage.rings.species import MolecularSpecies
            sage: M = MolecularSpecies("X")
            sage: G = PermutationGroup([[(1,2),(3,4)]], domain=[1,2,3,4,5,6])
            sage: M._element_from_components(G, {0: [1,2,3,4,5,6]})
            X^2*E_2(X^2)
        """
        components = G.disjoint_direct_product_decomposition()
        if len(components) == 1:
            # G is directly indecomposable, since its direct product
            # decomposition consists of a single component
            return self.gen(self._indices(G, pi, check=False))

        elm = self.one()
        for component in components:
            if len(component) == 1:
                c = set(component).pop()
                sorts = [k for k, v in pi.items() if c in v]
                if len(sorts) == 1:
                    # the component consists of a single label
                    elm = elm * self._singleton_term(sorts[0])
                    continue
                H = _SymmetricGroup(1)
                pi_H = {k: [1] if c in v else [] for k, v in pi.items()}
            else:
                gens = [[cyc for cyc in gen.cycle_tuples() if cyc[0] in component]
                        for gen in G.gens()]
                H = PermutationGroup([gen for gen in gens if gen],
                                     domain=component)
                pi_H = {k: [e for e in v if e in component]
                        for k, v in pi.items()}
            # H is directly indecomposable, since the components of
            # the direct product decomposition are
            a = self._indices(H, pi_H, check=False)
            elm *= self.gen(a)
        return elm

    def _element_from_single_sort(self, G):
        r"""
        Return the molecular species of the permutation group ``G``
        acting on its full domain, using a cache.

        Two permutation groups acting on the same number of points have
        the same molecular species if and only if they are conjugate
        subgroups of the symmetric group.  Therefore we cache the
        molecular species of each conjugacy class, keyed by the number
        of points, the order of the group and the lengths of its orbits
        on the moved points, and verify cache hits by an explicit
        conjugacy test.

        A key determines the conjugacy class, and thus the molecular
        species, if exactly one conjugacy class of subgroups of the
        symmetric group on the moved points has this order and these
        orbit lengths (:func:`_conjugacy_class_determined`).  The
        molecular species of such a key is cached and returned without
        a conjugacy test.

        The trivial subgroup and the full symmetric group are the
        unique subgroups of the symmetric group on their domain of
        their respective order.  For such groups the key is determined
        for every number of points, without consulting the table.

        Otherwise, since the key contains the number of points and
        the lengths of the orbits on the moved points, all groups
        with the same key have the same number of fixed points.  Two
        permutation groups with the same number of fixed points are
        conjugate if and only if their restrictions to their moved
        points are conjugate.  Therefore the conjugacy test is carried
        out on the restrictions to the moved points, where the groups
        act on fewer points.

        EXAMPLES:

        Conjugate groups have the same molecular species, even if
        their generators differ::

            sage: from sage.rings.species import MolecularSpecies
            sage: M = MolecularSpecies("X")
            sage: H = PermutationGroup([[(1,2),(3,4)], [(5,6),(7,8)]])
            sage: M(H)
            E_2(X^2)^2
            sage: K = H.conjugate(PermutationGroupElement([(1,3),(2,4)]))
            sage: M(K) is M(H)
            True

        Groups with the same order and orbit lengths, but which are
        not conjugate, have different molecular species::

            sage: M(PermutationGroup([[(1,2,3,4)]])) is M(PermutationGroup([[(1,2),(3,4)], [(1,4),(2,3)]]))
            False

        The trivial group and the full symmetric group are unique in
        their conjugacy class, so groups with the same key are
        conjugate even if their domains differ::

            sage: M(PermutationGroup([()], domain=[1, 2, 3]))
            X^3
            sage: M(PermutationGroup([()], domain=[4, 5, 6])) is M(PermutationGroup([()], domain=[1, 2, 3]))
            True
            sage: M(SymmetricGroup(3)) is M(PermutationGroup([(1, 2), (2, 3)]))
            True

        Groups with fixed points are verified on their moved points,
        which also applies to groups on different domains::

            sage: G = PermutationGroup([[(1,2),(3,4)]], domain=[1,2,3,4,5,6])
            sage: H = PermutationGroup([[(2,3),(4,5)]], domain=[1,2,3,4,5,6])
            sage: M(G) is M(H)
            True

        For many further groups the order and the orbit lengths
        determine the conjugacy class::

            sage: M(PermutationGroup([[(1,2,3),(4,5,6)]])) is M(PermutationGroup([[(1,3,2),(4,6,5)]]))
            True
        """
        n = G.degree()
        # the order is computed without constructing the GAP group
        # where possible: it is one for a group without generators
        # and the element order for a group with a single generator
        order = G.cardinality()
        G_gap = None
        if order == 1 or order == factorial(n):
            # the trivial subgroup and the full symmetric group are
            # the unique subgroups of the symmetric group on their
            # domain of their respective order, so their key
            # determines the conjugacy class; their orbits on the
            # moved points are stated without consulting GAP
            orbits = (n,) if order > 1 else ()
            determined = True
        else:
            G_gap = G.gap()
            # the orbits on the moved points
            orbits = tuple(sorted(libgap.List(G_gap.Orbits(),
                                             libgap.Length).sage()))
            determined = _conjugacy_class_determined(order, orbits)
        key = (n, order, orbits)

        term = self._group_conclusive.get(key)
        if term is not None:
            # the key has been found to determine the conjugacy class
            return term

        if determined:
            # the order and the orbit lengths determine the conjugacy
            # class, so all groups with this key have the same
            # molecular species; the factors of the direct product
            # decomposition are directly indecomposable, so no check
            # is needed
            term = self._element_from_components(G, {0: G.domain()})
            self._group_conclusive[key] = term
            return term

        bucket = self._group_cache.get(key)
        if bucket is None:
            bucket = self._group_cache[key] = []
        else:
            for stored_gap, stored_action, term in bucket:
                if stored_gap is G_gap:
                    # the same group has already been converted
                    return term

        # all groups with this key have the same number of fixed
        # points, so it suffices to test conjugacy of the
        # restrictions to the moved points
        moved = G_gap.MovedPoints()
        action = libgap.Action(G_gap, moved)
        if bucket:
            S_m = _SymmetricGroup(len(moved)).gap()
            for stored_gap, stored_action, term in bucket:
                if libgap.RepresentativeAction(S_m, action, stored_action) != GAP_FAIL:
                    return term

        # the factors of the direct product decomposition are directly
        # indecomposable, so no check is needed
        term = self._element_from_components(G, {0: G.domain()})
        bucket.append((G_gap, action, term))
        return term

    def grading_set(self):
        r"""
        Return the set of non-negative integer vectors, whose length is
        the arity of ``self``.

        EXAMPLES::

            sage: from sage.rings.species import MolecularSpecies
            sage: MolecularSpecies(["X", "Y"]).grading_set()
            Integer vectors of length 2
        """
        return IntegerVectors(length=self._arity)

    def subset(self, size):
        """
        Return the set of molecular species with given total cardinality.

        EXAMPLES::

            sage: from sage.rings.species import MolecularSpecies
            sage: M = MolecularSpecies(["X", "Y"])
            sage: M.subset(3)  # random
            {X*E_2(Y), X*Y^2, C_3(Y), E_3(X), Y^3, Y*E_2(Y), C_3(X), X^2*Y,
             E_3(Y), E_2(X)*Y, X*E_2(X), X^3}
        """
        result = Set()
        for grade in IntegerVectors(size, length=self._arity):
            result = result.union(self.graded_component(grade))
        return result

    def graded_component(self, mc):
        """
        Return the set of molecular species with given multicardinality.

        EXAMPLES::

            sage: from sage.rings.species import MolecularSpecies
            sage: M = MolecularSpecies(["X", "Y"])
            sage: M.graded_component([3, 2])  # random
            {E_3(X)*Y^2, X^3*Y^2, X*E_2(X)*E_2(Y), X^3*E_2(Y),
             {((1,2,3), (1,3)(4,5)): ({1, 2, 3}, {4, 5})},
             X*{((1,2)(3,4),): ({1, 2}, {3, 4})}, X*E_2(X)*Y^2, E_3(X)*E_2(Y),
             C_3(X)*Y^2, C_3(X)*E_2(Y)}

        TESTS::

            sage: M.graded_component([0])
            Traceback (most recent call last):
            ...
            ValueError: invalid degree
        """
        if len(mc) != self._arity:
            raise ValueError("invalid degree")
        S = _SymmetricGroup(sum(mc)).young_subgroup(mc)
        domain = S.domain()
        pi = {i: domain[sum(mc[:i]): sum(mc[:i+1])] for i in range(len(mc))}
        return Set([self(G, pi, check=False) for G in S.conjugacy_classes_subgroups()])

    class Element(IndexedFreeAbelianMonoidElement):
        r"""
        A molecular species.

        EXAMPLES::

            sage: from sage.rings.species import MolecularSpecies
            sage: M = MolecularSpecies("X")
            sage: M(CyclicPermutationGroup(3))
            C_3

        TESTS::

            sage: X = M(SymmetricGroup(1))
            sage: C3 = M(CyclicPermutationGroup(3))
            sage: TestSuite(X*C3).run()
        """
        @cached_method
        def grade(self):
            r"""
            Return the grade of ``self``.

            EXAMPLES::

                sage: from sage.rings.species import MolecularSpecies
                sage: M = MolecularSpecies("X, Y")
                sage: G = PermutationGroup([[(1,2),(3,4),(5,6),(7,8,9,10)]]); G
                Permutation Group with generators [(1,2)(3,4)(5,6)(7,8,9,10)]
                sage: a = M(G, {0: [1,2,3,4], 1: [5,6,7,8,9,10]}); a
                {((1,2,3,4)(5,6)(7,8)(9,10),): ({5, 6, 7, 8}, {1, 2, 3, 4, 9, 10})}
                sage: a.grade()
                [4, 6]

            TESTS::

                sage: M.one().grade()
                [0, 0]
            """
            P = self.parent()
            S = P.grading_set()
            mons = self._monomial
            if not mons:
                return S([0] * P._arity)
            mc = sum(n * vector(a._mc) for a, n in mons.items())
            return S(mc)

        def _richcmp_(self, other, op):
            r"""
            Compare ``self`` with ``other`` with respect to the
            comparison operator ``op``.

            ``self`` is less than or equal to ``other`` if it is
            conjugate to a subgroup of ``other`` in the parent group.

            EXAMPLES::

                sage: from sage.rings.species import MolecularSpecies
                sage: M = MolecularSpecies("X")
                sage: M(DihedralGroup(4)) < M(CyclicPermutationGroup(4))
                True

            We create the poset of molecular species of degree four::

                sage: P = Poset([M.subset(4), lambda b, c: b <= c])
                sage: len(P.cover_relations())
                17
                sage: sorted(P.cover_relations(), key=str)
                [[C_4, E_2(X^2)],
                 [E_2(E_2), C_4],
                 [E_2(E_2), E_2^2],
                 [E_2(E_2), Pb_4],
                 [E_2(X^2), X^4],
                 [E_2^2, E_2(X^2)],
                 [E_2^2, X^2*E_2],
                 [E_4, E_2(E_2)],
                 [E_4, Eo_4],
                 [E_4, X*E_3],
                 [Eo_4, Pb_4],
                 [Eo_4, X*C_3],
                 [Pb_4, E_2(X^2)],
                 [X*C_3, X^4],
                 [X*E_3, X*C_3],
                 [X*E_3, X^2*E_2],
                 [X^2*E_2, X^4]]

            TESTS::

                sage: [(a, b) for a, b in Subsets(M.subset(4), 2) if (a < b) != (b > a)]
                []
                sage: [(a, b) for a, b in Subsets(M.subset(4), 2) if (a <= b) != (b >= a)]
                []

                sage: M = MolecularSpecies("S, T")
                sage: S = M(SymmetricGroup(1), {0: [1]})
                sage: T = M(SymmetricGroup(1), {1: [1]})
                sage: E2S = M(SymmetricGroup(2), {0: [1,2]})
                sage: T * E2S < S^2 * T
                True
            """
            if op is op_EQ or op is op_NE:
                return super()._richcmp_(other, op)
            if op is op_LE:
                return self == other or self < other
            if op is op_GE:
                return other <= self
            if op is op_GT:
                return other < self
            if op is op_LT:
                # the arities match because the parents are equal
                if self.grade() != other.grade():
                    # X should come before Y
                    return (sum(self.grade()) < sum(other.grade())
                            or (sum(self.grade()) == sum(other.grade())
                                and self.grade() > other.grade()))

                S = _SymmetricGroup(sum(self.grade())).young_subgroup(self.grade())
                # conjugate self and other to match S
                G, G_dompart = self.permutation_group()
                conj_self = _perm_to_contiguous(G_dompart)
                G = libgap.ConjugateGroup(G, conj_self)
                H, H_dompart = other.permutation_group()
                conj_other = _perm_to_contiguous(H_dompart)
                H = libgap.ConjugateGroup(H, conj_other)
                return GAP_FAIL != libgap.ContainedConjugates(S, G, H, True)

        @cached_method
        def permutation_group(self):
            r"""
            Return the permutation group corresponding to
            ``self``, together with the partition of the domain into
            sorts.

            EXAMPLES::

                sage: from sage.rings.species import MolecularSpecies
                sage: M = MolecularSpecies("X,Y")
                sage: G = PermutationGroup([[(1,2),(3,4)], [(5,6)]])
                sage: A = M(G, {0: [5,6], 1: [1,2,3,4]}); A
                E_2(X)*E_2(Y^2)
                sage: A.permutation_group()
                (Permutation Group with generators [(3,4)(5,6), (1,2)],
                 (frozenset({1, 2}), frozenset({3, 4, 5, 6})))

            Note that we cannot rely on blocks of the partition being
            consecutive::

                sage: A = M(PermutationGroup([(3,4)]), {0:[1,3,4], 1:[2]})
                sage: A
                X*Y*E_2(X)
                sage: A.permutation_group()[1]
                (frozenset({1, 3, 4}), frozenset({2}))

            TESTS::

                sage: B = M(PermutationGroup([(1,2,3)]), {0: [1,2,3]}); B
                C_3(X)
                sage: B.permutation_group()
                (Permutation Group with generators [(1,2,3)],
                 (frozenset({1, 2, 3}), frozenset()))

                sage: G = PermutationGroup([[(1,2),(3,4)], [(5,6)]])
                sage: A = M(G, {0: [5,6], 1: [1,2,3,4]})
                sage: A * B
                E_2(X)*C_3(X)*E_2(Y^2)
                sage: (A*B).permutation_group()
                (Permutation Group with generators [(6,7)(8,9), (3,4,5), (1,2)],
                 (frozenset({1, 2, 3, 4, 5}), frozenset({6, 7, 8, 9})))

                sage: C = M(PermutationGroup([(2,3)]), {0: [1], 1: [2,3]}); C
                X*E_2(Y)
                sage: C.permutation_group()
                (Permutation Group with generators [(2,3)],
                 (frozenset({1}), frozenset({2, 3})))

                sage: (C^3).permutation_group()
                (Permutation Group with generators [(8,9), (6,7), (4,5)],
                 (frozenset({1, 2, 3}), frozenset({4, 5, 6, 7, 8, 9})))

                sage: M = MolecularSpecies("X")
                sage: F = M(SymmetricGroup(1)) * M(SymmetricGroup(2))
                sage: F.permutation_group()
                (Permutation Group with generators [(2,3)], (frozenset({1, 2, 3}),))

                sage: F = M(PermutationGroup([(1,2),(3,)]))
                sage: F.permutation_group()[0].domain()
                {1, 2, 3}

                sage: F = M(AlternatingGroup(2))
                sage: F.permutation_group()[0].domain()
                {1, 2}
            """
            def shift_gens(gens, n):
                """
                Given a list of generators ``gens``, increase every element of the
                domain by ``n``.
                """
                return tuple([tuple([tuple([n + e for e in cyc])
                                     for cyc in gen.cycle_tuples()])
                              for gen in gens])

            factors = list(self)
            if not factors:
                k = self.parent()._arity
                return _SymmetricGroup(0), tuple([frozenset()]*k)

            if len(factors) == 1:
                A, n = factors[0]
                if n == 1:
                    a = list(A._monomial)[0]  # as atomic species
                    return a._group, a._dompart

                if n % 2 == 1:
                    # split off a single monomial
                    a = list(A._monomial)[0]  # as atomic species
                    b, b_dompart = (A ** (n-1)).permutation_group()
                    gens = a._group.gens() + shift_gens(b.gens(), a._tc)
                    new_dompart = tuple([frozenset(list(p_a) + [a._tc + e for e in p_b])
                                         for p_a, p_b in zip(a._dompart, b_dompart)])
                    domain = range(1, n * a._tc + 1)
                else:
                    f, f_dompart = (A ** (n // 2)).permutation_group()
                    tc = sum(len(p) for p in f_dompart)
                    gens = f.gens() + shift_gens(f.gens(), tc)
                    new_dompart = tuple([frozenset(list(p) + [tc + e for e in p])
                                         for p in f_dompart])
                    domain = range(1, 2 * tc + 1)

                G = PermutationGroup(gens, domain=domain)
                return G, new_dompart

            f_dompart_list = [(A ** n).permutation_group() for A, n in factors]
            f_list = [f for f, _ in f_dompart_list]
            dompart_list = [f_dompart for _, f_dompart in f_dompart_list]
            tc_list = list(accumulate([sum(len(b) for b in f_dompart)
                                       for f_dompart in dompart_list],
                                      initial=0))
            gens = [gen
                    for f, tc in zip(f_list, tc_list)
                    for gen in shift_gens(f.gens(), tc) if gen]  # gen is a tuple
            G = PermutationGroup(gens, domain=range(1, tc_list[-1]+1))
            new_dompart = tuple([frozenset(chain(*[[tc + e for e in p]
                                                   for p, tc in zip(f_dompart, tc_list)]))
                                 for f_dompart in zip(*dompart_list)])

            return G, new_dompart

        def cycle_index(self, parent=None):
            r"""
            Return the cycle index of ``self``.

            This is essentially a variant of
            :meth:`~sage.categories.finite_permutation_groups.FinitePermutationGroups.ParentMethods.cycle_index`
            for subgroups of a Young subgroup of the symmetric group.

            EXAMPLES::

                sage: from sage.rings.species import MolecularSpecies
                sage: M = MolecularSpecies("X,Y")
                sage: G = PermutationGroup([[(1,2),(3,4)], [(5,6)]])
                sage: A = M(G, {0: [5,6], 1: [1,2,3,4]})
                sage: A.cycle_index()
                1/4*p[1, 1] # p[1, 1, 1, 1] + 1/4*p[1, 1] # p[2, 2] + 1/4*p[2] # p[1, 1, 1, 1] + 1/4*p[2] # p[2, 2]

            For multisort species, the result is a tensor product of
            symmetric functions::

                sage: h = SymmetricFunctions(QQ).h()
                sage: tensor([h, h])(A.cycle_index())
                h[2] # h[1, 1, 1, 1] - 2*h[2] # h[2, 1, 1] + 2*h[2] # h[2, 2]

            For unisort species, the result is a symmetric function:

                sage: M = MolecularSpecies("X")
                sage: h(M(SymmetricGroup(3)).cycle_index())
                h[3]

            Find two molecular species with the same cycle index::

                sage: M = MolecularSpecies("X")
                sage: n = 6
                sage: Ms = M.subset(n)  # long time
                sage: Cs = [m.cycle_index() for m in Ms]  # long time
                sage: d = [m for m in Ms if Cs.count(m.cycle_index()) > 1]  # long time
                sage: len(d)  # long time
                2
                sage: Pb_4 = M(PermutationGroup([[(1,2), (3,4)], [(1,4), (2,3)]]))
                sage: X = M(SymmetricGroup(1))
                sage: X^2*Pb_4 in d  # long time
                True

            Find two atomic species with the same cycle index::

                sage: from sage.rings.species import AtomicSpecies
                sage: A = AtomicSpecies("X")
                sage: n = 8
                sage: As = A.subset(n)  # long time
                sage: Cs = [M({a: 1}).cycle_index() for a in As]  # long time
                sage: len([a for a in As if Cs.count(M({a: 1}).cycle_index()) > 1])  # long time
                10

            TESTS:

            Check that we support different parents::

                sage: F = CombinatorialFreeModule(QQ, Partitions())
                sage: M = MolecularSpecies("X,Y")
                sage: A = M(G, {0: [5,6], 1: [1,2,3,4]})
                sage: P = A.cycle_index(parent=tensor([F, F]))
                sage: P
                1/4*B[[1, 1]] # B[[1, 1, 1, 1]] + 1/4*B[[1, 1]] # B[[2, 2]] + 1/4*B[[2]] # B[[1, 1, 1, 1]] + 1/4*B[[2]] # B[[2, 2]]
                sage: P.parent() is tensor([F, F])
                True

            This parent should be a module with basis indexed by partitions::

                sage: A.cycle_index(parent=QQ)
                Traceback (most recent call last):
                  ...
                ValueError: `parent` should be a module with basis indexed by partitions
            """
            k = self.parent()._arity
            if parent is None:
                p = SymmetricFunctions(QQ).powersum()
                if k == 1:
                    parent = p
                else:
                    parent = tensor([p]*k)
            elif parent not in Modules.WithBasis:
                raise ValueError("`parent` should be a module with basis indexed by partitions")
            base_ring = parent.base_ring()
            G, dompart = self.permutation_group()
            pi = {}
            for i, s in enumerate(dompart):
                pi.update(dict.fromkeys(s, i))


            def cycle_type(g):
                tuples = g.cycle_tuples(singletons=True)
                cycle_type = [[] for _ in range(k)]
                for c in tuples:
                    cycle_type[pi[c[0]]].append(len(c))
                parts = [_Partitions(sorted(c, reverse=True))
                         for c in cycle_type]
                if k == 1:
                    return parts[0]
                return tuple(parts)

            return (parent.sum_of_terms([cycle_type(C.an_element()),
                                         base_ring(C.cardinality())]
                                        for C in G.conjugacy_classes())
                    / G.cardinality())

        def __call__(self, *args):
            r"""
            Substitute `M_1,\ldots, M_k` into ``self``.

            The arguments must all have the same parent and must all
            be molecular.  The number of arguments must be equal to
            the arity of ``self``.

            The result is a molecular species, whose parent is the
            same as those of the arguments.

            EXAMPLES::

                sage: from sage.rings.species import MolecularSpecies
                sage: M = MolecularSpecies("X")
                sage: X = M(SymmetricGroup(1))
                sage: E2 = M(SymmetricGroup(2))
                sage: E2(X)
                E_2
                sage: E2(X^2)
                E_2(X^2)
                sage: (X^2)(E2^3)
                E_2^6
                sage: X(E2)
                E_2
                sage: E2(E2)
                E_2(E_2)

                sage: M = MolecularSpecies(["X","Y"])
                sage: X = M(SymmetricGroup(1), {0: [1]})
                sage: Y = M(SymmetricGroup(1), {1: [1]})
                sage: (X*Y)(X, Y^2)
                X*Y^2

            A multisort example::

                sage: M1 = MolecularSpecies("X")
                sage: M2 = MolecularSpecies("X, Y")
                sage: C3 = M1(CyclicPermutationGroup(3))
                sage: X = M2(SymmetricGroup(1), {0: [1]})
                sage: Y = M2(SymmetricGroup(1), {1: [1]})
                sage: C3(X*Y)
                {((1,2,3)(4,5,6),): ({1, 2, 3}, {4, 5, 6})}

            TESTS::

                sage: M0 = MolecularSpecies([])
                sage: M0.one()()
                1

                sage: M = MolecularSpecies("X")
                sage: M.one()()
                Traceback (most recent call last):
                ...
                ValueError: number of args must match arity of self

                sage: M.one()(2)
                Traceback (most recent call last):
                ...
                ValueError: all args must be molecular species

                sage: M2 = MolecularSpecies("X, Y")
                sage: X2 = M2(SymmetricGroup(1), {0: [1]})
                sage: Y2 = M2(SymmetricGroup(1), {1: [1]})
                sage: X = M(SymmetricGroup(1))
                sage: (X2*Y2)(X2, X)
                Traceback (most recent call last):
                ...
                ValueError: all args must have the same parent
            """
            if len(args) != self.parent()._arity:
                raise ValueError("number of args must match arity of self")
            if len(set(arg.parent() for arg in args)) > 1:
                raise ValueError("all args must have the same parent")
            if not all(isinstance(arg, MolecularSpecies.Element) for arg in args):
                raise ValueError("all args must be molecular species")

            if not args:
                # the parent has arity zero, so self is the unit
                return self

            # TODO: the case that G in F(G) has a constant part and F
            # is a polynomial species is not yet covered - see
            # section 4.3 of [ALL2002]_
            M = args[0].parent()

            atoms = defaultdict(ZZ)
            for A, e in self.dict().items():
                if sum(A._mc) > 1:
                    atoms[A(*args)] += e
                else:
                    for B, f in args[A._mc.index(1)].dict().items():
                        atoms[B] += e * f
            return M(atoms, check=False)

        def derivative(self, *args):
            r"""
            Return the derivative of ``self``.

            We use the molecular derivative formula from Proposition 10 of
            Section 2.6 in [BLL1998]_.

            Note that the result is a polynomial species rather than
            a molecular species. The arguments follow Sage's standard derivative
            syntax (see :func:`sage.misc.derivative.derivative_parse`). The sort
            generator may be omitted if the parent is unisort. It
            must be specified if the parent is Multisort.

            EXAMPLES::

                sage: from sage.rings.species import MolecularSpecies
                sage: M = MolecularSpecies("X")
                sage: X = M(SymmetricGroup(1))
                sage: E2 = M(SymmetricGroup(2))
                sage: (X*E2).derivative()
                E_2 + X^2
                sage: (X*E2).derivative().parent()
                Polynomial species in X over Integer Ring
                sage: (X*E2).derivative().is_molecular()
                False

            Partial derivatives of multisort species are obtained by specifying
            a sort generator::

                sage: M = MolecularSpecies("X, Y")
                sage: X = M(SymmetricGroup(1), {0: [1]})
                sage: Y = M(SymmetricGroup(1), {1: [1]})
                sage: G = PermutationGroup([[(1,2), (3,4)]])
                sage: F = M(G, {0: [1,2], 1: [3,4]})
                sage: F
                E_2(X*Y)
                sage: F.derivative(X)
                X*Y^2
                sage: F.derivative(Y)
                X^2*Y
                sage: X.derivative(Y)
                0
                sage: F.derivative(X, 2)
                Y^2
                sage: F.derivative(X, Y)
                2*X*Y
                sage: F.derivative([X, Y])
                2*X*Y
                sage: F.derivative(0) == F
                True

            TESTS::

                sage: F.derivative()
                Traceback (most recent call last):
                ...
                ValueError: the derivative variable must be specified for multisort species
                sage: F.derivative(X*Y)
                Traceback (most recent call last):
                ...
                ValueError: the derivative variable must be a sort generator of the parent
                sage: M = MolecularSpecies("X")
                sage: [sum(1 for m in M.subset(n) if m.derivative().is_molecular()) for n in range(1, 7)]
                [1, 1, 2, 5, 5, 16]
                sage: oeis(_) # optional - internet
                0: A002106: Number of transitive permutation groups of degree n.
            """
            return multi_derivative(self, args)

        def _derivative(self, variable=None):
            r"""
            Return the derivative of ``self`` with respect to one variable.

            TESTS::

                sage: from sage.rings.species import MolecularSpecies
                sage: M = MolecularSpecies("X")
                sage: X = M(SymmetricGroup(1))
                sage: (X^2)._derivative(X)
                2*X
            """
            M = self.parent()
            if variable is None:
                if M._arity != 1:
                    raise ValueError("the derivative variable must be specified for multisort species")
                sort = 0
            else:
                variables = tuple(M(_SymmetricGroup(1), {i: [1]}) for i in range(M._arity))
                if parent(variable) is not M or variable not in variables:
                    raise ValueError("the derivative variable must be a sort generator of the parent")
                sort = variables.index(variable)
            return self._derivative_with_respect_to_sort(sort)

        def _derivative_with_respect_to_sort(self, sort):
            r"""
            Return the derivative with respect to the sort indexed by ``sort``.

            This method assumes that ``sort`` is a valid zero-based sort index.

            TESTS::

                sage: from sage.rings.species import MolecularSpecies
                sage: M = MolecularSpecies("X, Y")
                sage: G = PermutationGroup([[(1,2), (3,4)]])
                sage: F = M(G, {0: [1,2], 1: [3,4]})
                sage: F._derivative_with_respect_to_sort(0)
                X*Y^2
                sage: F._derivative_with_respect_to_sort(1)
                X^2*Y
            """
            def delete_point_from_permutation(g, r, m):
                r"""
                Delete the fixed point `r` from a permutation of `\{1,\dots,m\}`.

                The permutation `g` is assumed to fix `r`. The remaining points are
                relabelled increasingly in `\{1,\dots,m-1\}`.
                """
                relabel = {i: i if i < r else i - 1 for i in range(1, m + 1) if i != r}
                cycles = []
                for cycle in g.cycle_tuples():
                    if r in cycle:
                        continue
                    new_cycle = tuple(relabel[i] for i in cycle)
                    if len(new_cycle) > 1:
                        cycles.append(new_cycle)
                return tuple(cycles)

            M = self.parent()
            P = PolynomialSpecies(ZZ, M._indices._names)
            m = sum(self.grade())
            if self.grade()[sort] == 0:
                return P.zero()
            if m == 1:
                return P.one()

            H, dompart = self.permutation_group()
            result = P.zero()
            for orbit in H.orbits():
                r = min(orbit)
                if r not in dompart[sort]:
                    continue
                H_r = libgap.Stabilizer(H.gap(), r)
                gens = []
                for g in H_r.GeneratorsOfGroup().sage():
                    cycles = delete_point_from_permutation(g, r, m)
                    if cycles:
                        gens.append(cycles)
                H_r_star = PermutationGroup(gens, domain=range(1, m))

                new_dompart = {i: [point if point < r else point - 1
                                   for point in block if point != r]
                               for i, block in enumerate(dompart)}
                result += P(M(H_r_star, new_dompart, check=False))
            return result

        def structures(self, *labels):
            r"""
            Iterate over the structures on the given set of labels.

            This yields a list of relabelled representatives of the
            cosets of corresponding groups.

            The relabelling is such that the first few labels
            correspond to the first factor in the atomic
            decomposition, etc.

            EXAMPLES::

                sage: from sage.rings.species import MolecularSpecies
                sage: M = MolecularSpecies("X,Y")
                sage: a = M(PermutationGroup([(3,4),(5,)]), {0:[1,3,4], 1:[2,5]})
                sage: a
                X*Y^2*E_2(X)
                sage: sorted(a.structures([1, 2, 3], ["a", "b"]))
                [((1,), ('a',), ('b',), (2, 3)),
                 ((1,), ('b',), ('a',), (2, 3)),
                 ((2,), ('a',), ('b',), (1, 3)),
                 ((2,), ('b',), ('a',), (1, 3)),
                 ((3,), ('a',), ('b',), (1, 2)),
                 ((3,), ('b',), ('a',), (1, 2))]

                sage: G = PermutationGroup([[(2,3),(4,5)]])
                sage: a = M(G, {0: [1, 2, 3], 1: [4, 5]})
                sage: a
                X*E_2(X*Y)
                sage: sorted(a.structures([1, 2, 3], ["a", "b"]))
                [((1,), (2, 3, 'a', 'b')),
                 ((1,), (2, 3, 'b', 'a')),
                 ((2,), (1, 3, 'a', 'b')),
                 ((2,), (1, 3, 'b', 'a')),
                 ((3,), (1, 2, 'a', 'b')),
                 ((3,), (1, 2, 'b', 'a'))]
            """
            k = self.parent()._arity
            labels = _label_sets(k, labels)
            atoms = [a for a, n in self._monomial.items() for _ in range(n)]
            sizes = [a._mc for a in atoms]
            try:
                # TODO: maybe OrderedSetPartitions should not raise
                # an error if the second argument is a composition,
                # but not of the right size
                dissections = [OrderedSetPartitions(l, [mc[i] for mc in sizes])
                               for i, l in enumerate(labels)]
            except ValueError:
                return
            for d in product(*dissections):
                yield from product(*[a.structures(*[l[i] for l in d])
                                     for i, a in enumerate(atoms)])


class PolynomialSpeciesElement(CombinatorialFreeModule.Element):
    r"""
    A (virtual) polynomial species.

    TESTS::

        sage: from sage.rings.species import PolynomialSpecies
        sage: P = PolynomialSpecies(ZZ, ["X"])
        sage: C3 = P(CyclicPermutationGroup(3))
        sage: X = P(SymmetricGroup(1))
        sage: E2 = P(SymmetricGroup(2))
        sage: (E2*X + C3).homogeneous_degree()
        3

        sage: TestSuite(E2*X + C3).run()
    """
    def is_constant(self) -> bool:
        """
        Return ``True`` if this is a constant polynomial species.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, ["X", "Y"])
            sage: X = P(SymmetricGroup(1), {0: [1]})
            sage: X.is_constant()
            False
            sage: (3*P.one()).is_constant()
            True
            sage: P(0).is_constant()
            True
            sage: (1 + X).is_constant()
            False
        """
        return self.is_zero() or not self.maximal_degree()

    def is_virtual(self) -> bool:
        r"""
        Return if ``self`` is a virtual species.

        TESTS::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, ["X", "Y"])
            sage: X = P(SymmetricGroup(1), {0: [1]})
            sage: Y = P(SymmetricGroup(1), {1: [1]})
            sage: V = 2 * X - 3 * Y; V
            2*X - 3*Y
            sage: V.is_virtual()
            True
            sage: (X * Y).is_virtual()
            False
        """
        return any(x < 0 for x in self.coefficients(sort=False))

    def is_molecular(self) -> bool:
        r"""
        Return if ``self`` is a molecular species.

        TESTS::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, ["X", "Y"])
            sage: X = P(SymmetricGroup(1), {0: [1]})
            sage: Y = P(SymmetricGroup(1), {1: [1]})
            sage: V = 2 * X - 3 * Y; V
            2*X - 3*Y
            sage: V.is_molecular()
            False
            sage: (2 * X).is_molecular()
            False
            sage: (X * Y).is_molecular()
            True
        """
        return len(self.coefficients(sort=False)) == 1 and self.coefficients(sort=False)[0] == 1

    def is_atomic(self) -> bool:
        r"""
        Return if ``self`` is an atomic species.

        TESTS::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, ["X", "Y"])
            sage: X = P(SymmetricGroup(1), {0: [1]})
            sage: Y = P(SymmetricGroup(1), {1: [1]})
            sage: V = 2 * X - 3 * Y; V
            2*X - 3*Y
            sage: V.is_atomic()
            False
            sage: (2 * X).is_atomic()
            False
            sage: (X * Y).is_atomic()
            False
            sage: Y.is_atomic()
            True
        """
        return self.is_molecular() and len(self.support()[0]) == 1

    def is_singleton(self) -> bool:
        r"""
        Return whether this is one of the singleton species of the parent.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(QQ, ["X", "Y"])
            sage: X, Y = P._first_ngens(P._arity)
            sage: Y.is_singleton()
            True
            sage: (X + Y).is_singleton()
            False
            sage: (2*X).is_singleton()
            False
        """
        P = self.parent()
        return self in P._first_ngens(P._arity)

    def tilde(self):
        r"""
        Return the tilde species of ``self``.

        The tilde species `\tilde F` of a species `F` has as
        structures the set of pairs `(s, a)`, consisting of an
        `F`-structure `s` and an automorphism `a` of `s`.

        We use https://mathoverflow.net/a/480852 to compute it.

        EXAMPLES::

            sage: from sage.rings.species import AtomicSpecies, MolecularSpecies, PolynomialSpecies
            sage: M = MolecularSpecies("X")
            sage: P = PolynomialSpecies(QQ, "X")
            sage: sortkey = lambda x: (len(x[1]), sum(x[1].coefficients()), str(x[0]))
            sage: n=4; table(sorted([(m, P.monomial(m).tilde()) for m in M.subset(n)], key=sortkey))
            X^4        X^4
            E_2(X^2)   2*E_2(X^2)
            X^2*E_2    2*X^2*E_2
            X*C_3      3*X*C_3
            C_4        4*C_4
            E_2^2      4*E_2^2
            Pb_4       4*Pb_4
            X*E_3      X*E_3 + X^2*E_2 + X*C_3
            Eo_4       Eo_4 + 2*X*C_3 + Pb_4
            E_2(E_2)   2*E_2(E_2) + E_2^2 + Pb_4 + C_4
            E_4        E_4 + E_2(E_2) + E_2^2 + X*C_3 + C_4

            sage: P.<X,Y> = PolynomialSpecies(QQ)
            sage: E2 = PolynomialSpecies(QQ, "X")(SymmetricGroup(2))
            sage: E2(X*Y).tilde()
            2*E_2(X*Y)
        """
        P = self.parent()
        P_one = P.one()
        result = P.zero()
        for m, c in self:
            result_m = P_one
            for a, e in m:
                G, pi = a.permutation_group()
                result_a = P.sum(P(G.centralizer(g), pi)
                                 for g in G.conjugacy_classes_representatives())
                result_m *= result_a ** e
            result += c * result_m
        return result

    def derivative(self, *args):
        r"""
        Return the derivative of ``self``.

        TESTS::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(QQ, ["X"])
            sage: X = P(SymmetricGroup(1))
            sage: E2 = P(SymmetricGroup(2))
            sage: (X^3).derivative()
            3*X^2
            sage: (E2^2 + X).derivative()
            1 + 2*X*E_2
            sage: E2(E2).derivative()
            X*E_2
            sage: (X^3).derivative(2)
            6*X

            sage: P.<X, Y> = PolynomialSpecies(QQ)
            sage: F = X^2 + 2*Y
            sage: F.derivative(X)
            2*X
            sage: F.derivative(Y)
            2
            sage: G = X^2*Y^2
            sage: G.derivative(X, 2)
            2*Y^2
            sage: G.derivative(X, Y)
            4*X*Y
            sage: G.derivative([X, Y])
            4*X*Y
            sage: G.derivative(0) == G
            True
        """
        return multi_derivative(self, args)

    def _derivative(self, variable=None):
        r"""
        Return the derivative of ``self`` with respect to one variable.

        TESTS::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(QQ, ["X"])
            sage: X = P(SymmetricGroup(1))
            sage: E2 = P(SymmetricGroup(2))
            sage: (X^3).derivative()
            3*X^2
            sage: (E2^2 + X).derivative()
            1 + 2*X*E_2
            sage: E2(E2).derivative()
            X*E_2
            sage: P.<X, Y> = PolynomialSpecies(QQ)
            sage: F = X^2 + 2*Y
            sage: F.derivative(X)
            2*X
            sage: F.derivative(Y)
            2
        """
        P = self.parent()
        if variable is None:
            if P._arity != 1:
                raise ValueError("the derivative variable must be specified for multisort species")
            sort = 0
        else:
            if parent(variable) is not P:
                variable = P(variable, check=True)
            variables = P._first_ngens(P._arity)
            try:
                sort = variables.index(variable)
            except ValueError:
                raise ValueError("the derivative variable must be a sort generator of the parent")
        return sum((c * P(M._derivative_with_respect_to_sort(sort))
                    for M, c in self.monomial_coefficients().items()),
                   P.zero())

    def hadamard_product(self, other):
        r"""
        Compute the hadamard product of ``self`` and ``other``.

        EXAMPLES:

        Exercise 2.1.9 from [BLL1998]_::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, ["X"])
            sage: C3 = P(CyclicPermutationGroup(3))
            sage: X = P(SymmetricGroup(1))
            sage: E2 = P(SymmetricGroup(2))
            sage: C3.hadamard_product(C3)
            2*C_3
            sage: (X^3).hadamard_product(C3)
            2*X^3
            sage: (X*E2).hadamard_product(X*E2)
            X*E_2 + X^3

            sage: C3.hadamard_product(E2^2)
            0

        We can create the table of marks for the symmetric group::

            sage: E3 = P(SymmetricGroup(3))
            sage: C = [X^3, X*E2, C3, E3]
            sage: table([(b, [(a.hadamard_product(b)).coefficient(b.support()[0]) for a in C]) for b in C])
              X^3     [6, 3, 2, 1]
              X*E_2   [0, 1, 0, 1]
              C_3     [0, 0, 2, 1]
              E_3     [0, 0, 0, 1]

        TESTS::

            sage: C3.hadamard_product(-C3)
            -2*C_3

            sage: Q = PolynomialSpecies(ZZ, ["Y"])
            sage: P.one().hadamard_product(Q.one())
            Traceback (most recent call last):
            ...
            ValueError: the factors of a Hadamard product must have the same parent

        A performance test::

            sage: from sage.rings.species import AtomicSpecies, PolynomialSpecies
            sage: A = AtomicSpecies("X")
            sage: P = PolynomialSpecies(QQ, "X")
            sage: l = [P(a._group, check=False) for a in A.subset(5)]
            sage: p = [a.hadamard_product(b) for a in l for b in l]
        """
        P = self.parent()
        if P is not other.parent():
            raise ValueError("the factors of a Hadamard product must have the same parent")

        result = P.zero()
        # we should first collect matching multicardinalities.
        for L, c in self:
            mc = L.grade()
            tc = sum(mc)
            S = _SymmetricGroup(tc).young_subgroup(mc)
            # conjugate L and R to match S
            G, dompart = L.permutation_group()
            conj_L = _perm_to_contiguous(dompart)
            G = libgap.ConjugateGroup(G, conj_L)
            pi = {i: range(x - mc[i] + 1, x + 1)
                  for i, x in enumerate(accumulate(mc))}
            for R, d in other:
                if mc != R.grade():
                    continue
                G_R, dompart_R = R.permutation_group()
                conj_R = _perm_to_contiguous(dompart_R)
                H = libgap.ConjugateGroup(G_R, conj_R)
                taus = libgap.DoubleCosetRepsAndSizes(S, G, H)
                # loop over representatives
                new = P.zero()
                for tau, _ in taus:
                    G_H = libgap.Intersection(libgap.ConjugateGroup(G, tau), H)
                    K = PermutationGroup(gap_group=G_H, domain=range(1, tc + 1))
                    F = P(K, pi, check=False)
                    new += F

                result += c * d * new

        return result

    def _compose_with_singletons(self, names, args):
        r"""
        Return the inner sum of Exercise 2.6.16 in [BLL1998]_,
        generalized to the case of arbitrary arity.

        The `k`-sort species ``self`` should be homogeneous.

        INPUT:

        - ``names`` -- the (flat) list of names of the result
        - ``args`` -- the sequence of `k` compositions, each of which sums to
          the corresponding degree of ``self``, where `k` is the arity of
          ``self``

        OUTPUT:

        - the polynomial species `self(X_1 + \cdots + X_{m_1}, Y_1
          + \cdots + Y_{m_2}, \ldots)`, where `m_i` is the number
          of parts of the `i`-th composition, restricted to the
          degrees given by ``args``.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, "X")
            sage: C4 = P(CyclicPermutationGroup(4))
            sage: C4._compose_with_singletons("X, Y", [[2, 2]])
            E_2(X*Y) + X^2*Y^2

            sage: P = PolynomialSpecies(ZZ, ["X", "Y"])
            sage: F = P(PermutationGroup([[(1,2,3), (4,5,6)]]), {0: [1,2,3], 1: [4,5,6]})
            sage: F
            {((1,2,3)(4,5,6),): ({1, 2, 3}, {4, 5, 6})}
            sage: F._compose_with_singletons("X1, X2, X3, Y1, Y2", [[1, 1, 1], [2, 1]])
            6*X1*X2*X3*Y1^2*Y2

        TESTS::

            sage: P = PolynomialSpecies(ZZ, "X")
            sage: O = P.one()
            sage: O._compose_with_singletons("X", [[]])
            1

            sage: F = P(SymmetricGroup(1)) * P(SymmetricGroup(2))
            sage: F._compose_with_singletons(["S", "T"], [[2, 1]])
            T*E_2(S) + S^2*T
            sage: F._compose_with_singletons(["S", "T"], [[1, 2]])
            S*E_2(T) + S*T^2
        """
        # TODO: possibly check that all args are compositions,
        # and that sums match cardinalities
        comp = list(chain.from_iterable(args))
        pi = {i: range(x - comp[i] + 1, x + 1)
              for i, x in enumerate(accumulate(comp))}
        S_down = _SymmetricGroup(sum(comp)).young_subgroup(comp)

        P = PolynomialSpecies(self.parent().base_ring(), names)
        result = P.zero()
        for M, c in self:
            # Create group of the composition
            # conjugate self.group() so that [1..k] is sort 1, [k+1,..] is sort 2, so on
            G, dompart = M.permutation_group()
            conj = _perm_to_contiguous(dompart)
            G = libgap.ConjugateGroup(G, conj)

            mc = M.grade()
            tc = sum(mc)
            S_up = _SymmetricGroup(tc).young_subgroup(mc)
            taus = libgap.DoubleCosetRepsAndSizes(S_up, S_down, G)

            # sum over double coset representatives.
            summand = P.zero()
            for tau, _ in taus:
                H = libgap.Intersection(libgap.ConjugateGroup(G, tau.Inverse()),
                                        S_down)
                K = PermutationGroup(gap_group=H, domain=range(1, tc + 1))
                summand += P(K, pi, check=False)
            result += c * summand
        return result

    def _compose_with_weighted_singletons(self, names, multiplicities, degrees):
        r"""
        Compute the composition with
        `(\sum_j m_{1,j} X_{1,j}, \sum_j m_{2,j} X_{2,j}, \ldots)`
        in the specified degrees.

        The `k`-sort species ``self`` should be homogeneous.

        The entries of ``multiplicities`` are elements of the base ring.  They
        are weights, not necessarily integer multiplicities.  The unweighted
        composition with the corresponding singleton species is computed first;
        the result is then combined by a Hadamard product with the exponential
        species

        .. MATH::

            \prod_i E\left(\sum_j m_{i,j} X_{i,j}\right).

        Thus the usual lambda-ring structure of the base ring is used.  In
        particular, if `q` has lambda degree one, then

        .. MATH::

            \psi_n(q) = q^n.

        Consequently, for example,

        .. MATH::

            E((1+q)X)
              = 1 + (1+q)X
                + (1+q^2)E_2
                + (q+q^2)XE_2
                + \cdots

        INPUT:

        - ``names`` -- the (flat) list of names of the result

        - ``multiplicities`` -- a (flat) list of elements of the base
          ring, of the same length as ``names``; these are the weights
          of the singleton species

        - ``degrees`` -- a `k`-tuple of compositions `c_1, \ldots,
          c_k`, such that the size of `c_i` is the degree of ``self``
          in sort `i`, and the total length of the compositions is
          the number of names

        .. TODO::

            Once this is thoroughly tested, there should be an
            optional keyword parameter to skip the checks.

        EXAMPLES:

        Equation (2.5.41) in [BLL1998]_::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(QQ, ["X"])
            sage: E2 = P(SymmetricGroup(2))
            sage: E2._compose_with_weighted_singletons(["X"], [-1], [[2]])
            -E_2 + X^2

            sage: C4 = P(CyclicPermutationGroup(4))
            sage: C4._compose_with_weighted_singletons(["X"], [-1], [[4]])
            -C_4 + E_2(X^2)

        Exercise (2.5.17) in [BLL1998]_::

            sage: C4._compose_with_weighted_singletons(["X", "Y"], [1, 1], [[2, 2]])
            E_2(X*Y) + X^2*Y^2
            sage: C4._compose_with_weighted_singletons(["X", "Y"], [1, 1], [[3, 1]])
            X^3*Y
            sage: C4._compose_with_weighted_singletons(["X", "Y"], [1, 1], [[4, 0]])
            C_4(X)

        Equation (4.60) in [ALL2002]_::

            sage: C4._compose_with_weighted_singletons(["X", "Y"], [1, -1], [[2, 2]])
            -E_2(X*Y) + 2*X^2*Y^2

        A bivariate example::

            sage: P.<X, Y> = PolynomialSpecies(QQ)
            sage: F = E2(X)*E2(Y) + X^2*Y^2
            sage: F._compose_with_weighted_singletons(["X0", "X1", "Y0"], [1, 1, 1], [[1, 1], [2]])
            X0*X1*E_2(Y0) + 2*X0*X1*Y0^2

        The weights may be indeterminates in the base ring::

            sage: R.<q> = QQ[]
            sage: P = PolynomialSpecies(R, ["X"])
            sage: E3 = P(SymmetricGroup(3))
            sage: E3._compose_with_weighted_singletons(["X"], [1+q], [[3]])
            (q^3+1)*E_3 + (q^2+q)*X*E_2

        This is the lambda-ring interpretation of the weight `1+q`,
        treating `q` as a degree one element.

        TESTS::

            sage: (C4+E2^2)._compose_with_weighted_singletons(["X"], [-1], [[4]])
            -C_4 + E_2^2 + E_2(X^2) - 2*X^2*E_2 + X^4

            sage: C4._compose_with_weighted_singletons(["X"], [-1, 0], [[4]])
            Traceback (most recent call last):
            ...
            ValueError: the number of names must match the number of multiplicities

            sage: C4._compose_with_weighted_singletons(["X"], [-1], [[2,2]])
            Traceback (most recent call last):
            ...
            ValueError: the total length of the compositions must match the number of names

            sage: C4._compose_with_weighted_singletons(["X"], [-1], [[4], []])
            Traceback (most recent call last):
            ...
            ValueError: the number of compositions should be the arity of self

            sage: C4._compose_with_weighted_singletons(["X"], [-1], [[3]])
            Traceback (most recent call last):
            ...
            ValueError: the size of the i-th composition should be the degree in sort i

            sage: P = PolynomialSpecies(QQ, "X")
            sage: P.zero()._compose_with_weighted_singletons(["X"], [-1], [[1]])
            Traceback (most recent call last):
            ...
            ValueError: the size of the i-th composition should be the degree in sort i, which is zero

            sage: P.zero()._compose_with_weighted_singletons(["X"], [-1], [[0]])
            0

            sage: P.<X, Y> = PolynomialSpecies(QQ)
            sage: (X^2*Y + X*Y^2)._compose_with_weighted_singletons(["X0", "X1"], [1, 1], [[2], [1]])
            Traceback (most recent call last):
            ...
            ValueError: self should be homogeneous with respect to all sorts
        """
        if len(names) != len(multiplicities):
            raise ValueError("the number of names must match the number of multiplicities")
        if sum(len(c) for c in degrees) != len(names):
            raise ValueError("the total length of the compositions must match the number of names")
        P = self.parent()
        if len(degrees) != P._arity:
            raise ValueError("the number of compositions should be the arity of self")
        mc_s = set(m.grade() for m in self.support())
        if len(mc_s) > 1:
            raise ValueError("self should be homogeneous with respect to all sorts")
        if not self.support():
            if any(sum(c) for c in degrees):
                raise ValueError("the size of the i-th composition should be the degree in sort i, which is zero")
            return P.zero()
        if not all(sum(c) == d for c, d in zip(degrees, list(mc_s)[0])):
            raise ValueError("the size of the i-th composition should be the degree in sort i")

        left = self._compose_with_singletons(names, degrees)
        P = left.parent()
        right = P._exponential(multiplicities,
                               list(chain.from_iterable(degrees)))
        return left.hadamard_product(right)

    def __call__(self, *args):
        r"""
        Substitute the arguments into ``self``.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(QQ, ["X"])
            sage: X = P(SymmetricGroup(1))
            sage: E2 = P(SymmetricGroup(2))
            sage: E2(-X)
            -E_2 + X^2
            sage: E2(X^2)
            E_2(X^2)

            sage: E2(X + X^2)
            E_2 + X^3 + E_2(X^2)

            sage: P2 = PolynomialSpecies(QQ, ["X", "Y"])
            sage: X = P2(SymmetricGroup(1), {0: [1]})
            sage: Y = P2(SymmetricGroup(1), {1: [1]})
            sage: E2(X + Y)
            E_2(X) + X*Y + E_2(Y)

            sage: E2(X*Y)(E2(X), E2(Y))
            E_2(E_2(X)*E_2(Y))

            sage: R.<q> = QQ[]
            sage: P = PolynomialSpecies(R, ["X"])
            sage: X = P(SymmetricGroup(1))
            sage: E2 = P(SymmetricGroup(2))
            sage: E2(q*X)
            q^2*E_2

        TESTS::

            sage: P = PolynomialSpecies(QQ, "X")
            sage: P.one()()
            Traceback (most recent call last):
            ...
            ValueError: number of args must match arity of self

            sage: P.one()(2)
            Traceback (most recent call last):
            ...
            ValueError: the args must be PolynomialSpecies

            sage: P = PolynomialSpecies(QQ, "X, Y")
            sage: Q.<X> = PolynomialSpecies(QQ)
            sage: R.<Y> = PolynomialSpecies(QQ)
            sage: P.one()(X, Y)
            Traceback (most recent call last):
            ...
            ValueError: all args must have the same parent

        Substitution reduces to relabelling the sorts if every
        argument is either zero or a singleton::

            sage: P.<X, Y> = PolynomialSpecies(QQ)
            sage: Q.<A, B, C> = PolynomialSpecies(QQ)
            sage: Z = Q.zero()
            sage: E2 = P(SymmetricGroup(2), {0: [1, 2]})
            sage: (X + Y + E2)(A, B)
            A + B + E_2(A)
            sage: (X + Y + E2)(A, A)
            2*A + E_2(A)
            sage: (X + Y + E2)(A, Z)
            A + E_2(A)
            sage: (X + Y + E2)(Z, A)
            A
            sage: (X + Y + E2)(Z, Z)
            0

            sage: P.zero()(X, X)
            0

        Check the case of arity zero::

            sage: P = PolynomialSpecies(QQ, [])
            sage: P.one()()
            1
            sage: (5*P.one())()
            5
        """
        P = self.parent()
        if len(args) != P._arity:
            raise ValueError("number of args must match arity of self")
        if len(set(arg.parent() for arg in args)) > 1:
            raise ValueError("all args must have the same parent")

        P0 = args[0].parent() if args else P
        if not isinstance(P0, PolynomialSpecies):
            raise ValueError("the args must be PolynomialSpecies")
        if not self.support():
            return P0.zero()

        # composition with zero and singleton species only relabels
        # the sorts.  Atomic species supported on a sort that is
        # substituted by zero vanish.
        if args and all(g.is_zero() or g.is_singleton() for g in args):
            target_singletons = P0._first_ngens(P0._arity)
            sorts = [None if g.is_zero() else target_singletons.index(g)
                     for g in args]
            M = P0._indices
            A = M._indices
            R = P0.base_ring()

            def relabel_atomic(a):
                pi = {}
                for s, block in zip(sorts, a._dompart):
                    if block:
                        if s is None:
                            return None
                        pi.setdefault(s, []).extend(block)
                return A(a._group, pi, check=False)

            result = {}
            for mol, c in self.monomial_coefficients().items():
                factors = {}
                for a, e in mol._monomial.items():
                    a_new = relabel_atomic(a)
                    if a_new is None:
                        factors = None
                        break
                    factors[a_new] = factors.get(a_new, ZZ.zero()) + e
                if factors is None:
                    continue
                mol_new = M(factors, check=False)
                result[mol_new] = result.get(mol_new, R.zero()) + c
            return P0._from_dict(result)

        args = [sorted(g, key=lambda x: x[0].grade()) for g in args]
        multiplicities = list(chain.from_iterable([[c for _, c in g] for g in args]))
        molecules = list(chain.from_iterable([[M for M, _ in g] for g in args]))
        F_degrees = sorted(set(M.grade() for M, _ in self))
        names = ["X%s" % i for i in range(sum(len(arg) for arg in args))]

        result = P0.zero()
        for mc in F_degrees:
            F = P.sum_of_terms((M, c) for M, c in self if M.grade() == mc)
            for degrees in cartesian_product([IntegerVectors(d, length=len(arg))
                                              for d, arg in zip(mc, args)]):
                # each degree is a weak composition of the degree of F in sort i
                FX = F._compose_with_weighted_singletons(names,
                                                         multiplicities,
                                                         degrees)
                FG = [(M(*molecules), c) for M, c in FX]
                result += P0.sum_of_terms(FG)
        return result

    def factor(self):
        r"""
        Return the factorization of this species.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, ["X"])
            sage: C3 = P(CyclicPermutationGroup(3))
            sage: X = P(SymmetricGroup(1))
            sage: E2 = P(SymmetricGroup(2))
            sage: f = (3*E2*X + C3)*(2*E2 + C3)
            sage: factor(f)
            (2*E_2 + C_3) * (3*X*E_2 + C_3)

        TESTS::

            sage: P(6).factor()
            2 * 3
        """
        # find the set of atoms and fix an order
        atoms = list(set(a for m in self.monomial_coefficients()
                         for a in m.support()))
        R = PolynomialRing(self.base_ring(), "x", len(atoms))
        var_dict = dict(zip(atoms, R.gens()))
        # create the polynomial
        poly = R.sum(c * R.prod(var_dict[a] ** e for a, e in m.dict().items())
                     for m, c in self)
        factors = poly.factor()
        unit = self.base_ring()(factors.unit())
        P = self.parent()
        M = P._indices

        def _from_etuple(e):
            return M.element_class(M, {a: i for a, i in zip(atoms, e) if i})

        factors = [(P.sum_of_terms((_from_etuple(mon), c)
                                   for mon, c in factor.monomial_coefficients().items()),
                    exponent)
                   for factor, exponent in factors]
        return Factorization(factors, unit=unit, sort=False)

    def structures(self, *labels):
        r"""
        Iterate over the structures on the given set of labels.

        This yields a list of pairs consisting of a molecular species
        and a relabelled representative of the cosets of
        corresponding groups.

        The relabelling is such that the first few labels correspond
        to the first factor in the atomic decomposition, etc.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, ["X"])
            sage: C3 = P(CyclicPermutationGroup(3))
            sage: X = P(SymmetricGroup(1))
            sage: E2 = P(SymmetricGroup(2))
            sage: f = 2*E2*X + E2^2
            sage: list(f.structures([1, 2, 3]))
            [(X*E_2, ((1, 3), (2,)), 0),
             (X*E_2, ((2, 3), (1,)), 0),
             (X*E_2, ((1, 2), (3,)), 0),
             (X*E_2, ((1, 3), (2,)), 1),
             (X*E_2, ((2, 3), (1,)), 1),
             (X*E_2, ((1, 2), (3,)), 1)]
        """
        labels = _label_sets(self.parent()._arity, labels)
        for M, c in self.monomial_coefficients().items():
            if c not in ZZ or c < 0:
                raise NotImplementedError("only implemented for proper non-virtual species")
            if c == 1:
                for s in M.structures(*labels):
                    yield M, s
            else:
                for e, s in cartesian_product([range(c), M.structures(*labels)]):
                    yield M, s, e


class PolynomialSpecies(CombinatorialFreeModule):
    r"""
    The ring of polynomial weighted virtual multisort species.

    INPUT:

    - ``base_ring`` -- a ring
    - ``names`` -- an iterable of strings for the sorts of the
      species

    EXAMPLES::

        sage: from sage.rings.species import PolynomialSpecies
        sage: P.<X,Y> = PolynomialSpecies(QQ)
        sage: G = SymmetricGroup(5).young_subgroup([2, 3])
        sage: P(G, ([1,2], [3,4,5]))
        E_2(X)*E_3(Y)
    """
    def __classcall__(cls, base_ring, names):
        r"""
        Normalize the arguments.

        TESTS::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P1 = PolynomialSpecies(ZZ, "X, Y")
            sage: P2 = PolynomialSpecies(ZZ, "X, Y")
            sage: P3 = PolynomialSpecies(ZZ, ["X", "Z"])
            sage: P1 is P2
            True
            sage: P1 == P3
            False
        """
        names = normalize_names(-1, names)
        return super().__classcall__(cls, base_ring, names)

    def __init__(self, base_ring, names) -> None:
        r"""
        Initialize the ring of polynomial species.

        TESTS::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, "X")
            sage: TestSuite(P).run()
            sage: P2 = PolynomialSpecies(ZZ, "X, Y")
            sage: TestSuite(P2).run()
        """
        # should we pass a category to basis_keys?
        category = GradedAlgebrasWithBasis(base_ring).Commutative()
        CombinatorialFreeModule.__init__(self, base_ring,
                                         basis_keys=MolecularSpecies(names),
                                         category=category,
                                         prefix='', bracket=False)
        self._arity = len(names)

    def _repr_(self):
        r"""
        Return a string representation of ``self``.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: PolynomialSpecies(ZZ, "X")
            Polynomial species in X over Integer Ring
            sage: PolynomialSpecies(ZZ, "X, Y")
            Polynomial species in X, Y over Integer Ring
        """
        names = self._indices._indices._names
        if len(names) == 1:
            return f"Polynomial species in {names[0]} over {self.base_ring()}"
        return f"Polynomial species in {', '.join(names)} over {self.base_ring()}"

    def _element_constructor_(self, G, pi=None, check=True):
        r"""
        Construct the polynomial species with the given data.

        INPUT:

        - ``G`` -- one of the following:

          - an element of ``self``, a ``MolecularSpecies`` or an
            ``AtomicSpecies`` (in these cases ``pi`` must be
            ``None``)
          - a permutation group
          - a triple ``(X, a, side)`` consisting of a finite set, an action
            and a string 'left' or 'right'; the side can be omitted, it is
            then assumed to be 'right'
          - a ``dict`` from ``MolecularSpecies`` to the base ring (in
            this case ``pi`` must be ``None``)

        - ``pi`` -- ``dict`` mapping sorts to iterables whose union
          is the domain of ``G`` (if ``G`` is a permutation group) or
          the domain of the acting symmetric group (if ``G`` is a
          pair ``(X, a)``); if `k=1` and ``G`` is a permutation
          group, ``pi`` can be omitted

        - ``check`` -- boolean (default: ``True``); skip input
          checking if ``False``

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, ["X", "Y"])
            sage: P(SymmetricGroup(4).young_subgroup([2, 2]), ([1,2], [3,4]))
            E_2(X)*E_2(Y)

            sage: X = SetPartitions(4, 2)
            sage: a = lambda g, x: SetPartition([[g(e) for e in b] for b in x])
            sage: P((X, a, 'left'), {0: [1,2], 1: [3,4]})
            E_2(X)*E_2(Y) + X^2*E_2(Y) + E_2(X*Y) + Y^2*E_2(X)

            sage: P = PolynomialSpecies(ZZ, ["X"])
            sage: X = SetPartitions(4, 2)
            sage: a = lambda g, x: SetPartition([[g(e) for e in b] for b in x])
            sage: P((X, a, 'left'), {0: [1,2,3,4]})
            X*E_3 + E_2(E_2)

        The species of permutation groups::

            sage: P = PolynomialSpecies(ZZ, ["X"])
            sage: n = 4
            sage: S = SymmetricGroup(n)
            sage: X = S.subgroups()
            sage: def act(G, pi):  # WARNING: returning H does not work because of equality problems
            ....:     H = S.subgroup(G.conjugate(pi).gens())
            ....:     return next(K for K in X if K == H)
            sage: P((X, act), {0: range(1, n+1)}, check=False)
            4*E_4 + 4*E_2(E_2) + E_2^2 + 2*X*E_3

        Create a multisort species given an action::

            sage: P = PolynomialSpecies(QQ, "X,Y")
            sage: G = PermutationGroup([(2,3)])
            sage: pi = {0: [1, 2, 3], 1: [4, 5]}
            sage: X = [(1, 2, 3, 4, 5), (1, 2, 3, 5, 4)]
            sage: def act(x, g):
            ....:     y = tuple(g(i) for i in x)
            ....:     return tuple(sorted(y[:3])) + y[3:]
            sage: P((X, act, 'right'), pi)
            Y^2*E_3(X)

        TESTS::

            sage: P = PolynomialSpecies(ZZ, "X, Y")
            sage: G = PermutationGroup([(1,2), (3,4)])
            sage: P(G)
            Traceback (most recent call last):
            ...
            ValueError: the assignment of sorts to the domain elements must be provided
            sage: f = P(G, {0: [1, 2], 1: [3, 4]})
            sage: P(f) is f
            True
            sage: P(f, {0: [1,2,3,4]})
            Traceback (most recent call last):
            ...
            ValueError: cannot reassign sorts to a polynomial species

        Elements of the base ring are coerced correctly::

            sage: P(2)
            2

            sage: P(1/2)
            Traceback (most recent call last):
            ...
            ValueError: 1/2 must be an element of the base ring, a permutation
             group or a pair (X, a) specifying a group action of the symmetric
             group on pi=None

        Atomic and molecular species are accepted as arguments::

            sage: from sage.rings.species import AtomicSpecies, MolecularSpecies
            sage: P = PolynomialSpecies(ZZ, "X, Y")
            sage: A = AtomicSpecies("X, Y")
            sage: P(A(SymmetricGroup(3), {1: [1,2,3]}))
            E_3(Y)

            sage: A = AtomicSpecies("Z")
            sage: P(A(SymmetricGroup(3)))
            Traceback (most recent call last):
            ...
            ValueError: all keys of the dict {E_3: 1} must be Atomic species in X, Y

            sage: M = MolecularSpecies("X, Y")
            sage: P(M(SymmetricGroup(3), {1: [1,2,3]}))
            E_3(Y)

            sage: M = MolecularSpecies("X, Z")
            sage: P(M(SymmetricGroup(3), {0: [1,2,3]}))
            Traceback (most recent call last):
            ...
            ValueError: E_3(X) must be a Molecular species in X, Y
        """
        if parent(G) is self:
            # pi cannot be None because of framework
            raise ValueError("cannot reassign sorts to a polynomial species")

        if isinstance(G, AtomicSpecies.Element):
            G = self._indices({G: ZZ.one()})

        if isinstance(G, MolecularSpecies.Element):
            if check and not G.parent() == self._indices:
                raise ValueError(f"{G} must be a {self._indices}")
            return self._from_dict({G: self.base_ring().one()})

        if isinstance(G, dict):
            if check:
                if not all(M.parent() == self._indices for M in G):
                    raise ValueError(f"all keys of the dict {G} must be {self._indices}")
                if not all(e in self.base_ring() for e in G.values()):
                    raise ValueError(f"all values of the dict {G} must be in {self.base_ring()}")
            return self._from_dict(G)

        if isinstance(G, tuple):
            if len(G) == 2:
                X, a = G
                side = 'right'
            else:
                X, a, side = G
                if side not in ['left', 'right']:
                    raise ValueError(f"the side must be 'right' or 'left', but is {side}")
            dompart = [sorted(pi.get(s, [])) for s in range(self._arity)]
            S = PermutationGroup([tuple(b) for b in dompart if len(b) > 2]
                                 + [(b[0], b[1]) for b in dompart if len(b) > 1],
                                 domain=list(chain(*dompart)))
            Hs = _stabilizer_subgroups(S, X, a, side=side, check=check)
            return self.sum_of_terms((self._indices(H, pi, check=check), ZZ.one())
                                     for H in Hs)

        if isinstance(G, PermutationGroup_generic):
            if pi is None:
                if self._arity == 1:
                    return self._from_dict({self._indices(G, check=check): ZZ.one()})
                raise ValueError("the assignment of sorts to the domain elements must be provided")
            elif not isinstance(pi, dict):
                pi = dict(enumerate(pi))
            return self._from_dict({self._indices(G, pi, check=check): ZZ.one()})

        raise ValueError(f"{G} must be an element of the base ring, a permutation group or a pair (X, a) specifying a group action of the symmetric group on pi={pi}")

    @cached_method
    def _first_ngens(self, n):
        r"""
        Used by the preparser for ``F.<x> = ...``.

        We do not use the generic implementation of
        :class:`sage.combinat.CombinatorialFreeModule`, because we do
        not want to implement `gens`.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P.<X, Y> = PolynomialSpecies(QQ)  # indirect doctest
            sage: X + 2*Y
            X + 2*Y

        Only the first ``n`` singletons are returned::

            sage: P = PolynomialSpecies(QQ, "X, Y")
            sage: P._first_ngens(1)
            (X,)
            sage: P._first_ngens(2)
            (X, Y)
        """
        B = self.basis()
        singletons = [B[i] for grade in IntegerVectors(1, length=self._arity)
                      for i in self._indices.graded_component(grade)]
        return tuple(singletons[:n])

    def change_ring(self, R):
        r"""
        Return the base change of ``self`` to `R`.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, ["X", "Y"])
            sage: P.change_ring(QQ)
            Polynomial species in X, Y over Rational Field

        TESTS::

            sage: P.change_ring(ZZ) is P
            True
        """
        if R is self.base_ring():
            return self
        return PolynomialSpecies(R, self._indices._indices._names)

    def degree_on_basis(self, m):
        r"""
        Return the degree of the molecular species indexed by ``m``.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, ["X", "Y"])
            sage: E4X = P(SymmetricGroup(4), {0: range(1, 5)}); E4X
            E_4(X)
            sage: E4Y = P(SymmetricGroup(4), {1: range(1, 5)}); E4Y
            E_4(Y)
            sage: P.degree_on_basis(E4X.support()[0])
            4
            sage: P.degree_on_basis(E4Y.support()[0])
            4
        """
        return sum(m.grade())

    @cached_method
    def one_basis(self):
        r"""
        Return ``SymmetricGroup(0)``, which indexes the one of this algebra,
        as per :meth:`AlgebrasWithBasis.ParentMethods.one_basis`.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, "X")
            sage: P.one_basis()
            1
            sage: P2 = PolynomialSpecies(ZZ, "X, Y")
            sage: P2.one_basis()
            1
        """
        return self._indices.one()

    def _an_element_(self):
        """
        Return an element of ``self``.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, "X")
            sage: P.an_element()
            1
            sage: P2 = PolynomialSpecies(ZZ, "X, Y")
            sage: P2.an_element()
            1
        """
        return self.one()

    def product_on_basis(self, H, K):
        r"""
        Return the product of the basis elements indexed by `H` and `K`.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, "X")
            sage: L1 = [P(H) for H in SymmetricGroup(3).conjugacy_classes_subgroups()]
            sage: L2 = [P(H) for H in SymmetricGroup(2).conjugacy_classes_subgroups()]
            sage: matrix([[F * G for F in L1] for G in L2])  # indirect doctest
            [    X^5 X^3*E_2 X^2*C_3 X^2*E_3]
            [X^3*E_2 X*E_2^2 E_2*C_3 E_2*E_3]

        TESTS::

            sage: P = PolynomialSpecies(ZZ, "X")
            sage: X = P(SymmetricGroup(1))
            sage: type(list(X^2)[0][1])
            <class 'sage.rings.integer.Integer'>
        """
        return self.element_class(self, {H * K: ZZ.one()})

    @cached_method
    def _powersum(self, s, n):
        r"""
        Return the combinatorial powersum species `P_n(X_s)`.

        The species `P_n(X)` is introduced in [Labelle2008]_ as the
        coefficient of `t^n/n` in `\log E(tX)`, where `E` is the
        species of sets.

        .. TODO::

           This is really a species of a single sort, so it might be
           better to have a fast way to turn a single sort species
           into a multisort species

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(ZZ, "X")
            sage: P._powersum(0, 4)
            4*E_4 - 4*X*E_3 - 2*E_2^2 + 4*X^2*E_2 - X^4

        TESTS::

            sage: P._powersum(0, 0)
            Traceback (most recent call last):
            ...
            ValueError: n must be a positive integer
        """
        if n not in ZZ or n <= 0:
            raise ValueError("n must be a positive integer")
        if n == 1:
            return self(_SymmetricGroup(1), {s: [1]}, check=False)
        return (ZZ(n) * self(_SymmetricGroup(n), {s: range(1, n+1)}, check=False)
                - sum(self(_SymmetricGroup(i), {s: range(1, i+1)}, check=False)
                      * self._powersum(s, n-i)
                      for i in range(1, n)))

    def _exponential(self, multiplicities, degrees):
        r"""
        Return `E(\sum_i m_i X_i)` in the specified degrees.

        .. TODO::

            Rethink the signature.

        EXAMPLES::

            sage: from sage.rings.species import PolynomialSpecies
            sage: P = PolynomialSpecies(QQ, ["X"])
            sage: P._exponential([3/2], [7])
            3/2*E_7 + 3/4*X*E_6 + 3/4*E_2*E_5 - 3/16*X^2*E_5 + 3/4*E_3*E_4
             - 3/8*X*E_2*E_4 + 3/32*X^3*E_4 - 3/16*X*E_3^2 - 3/16*E_2^2*E_3
             + 9/32*X^2*E_2*E_3 - 15/256*X^4*E_3 + 3/32*X*E_2^3
             - 15/128*X^3*E_2^2 + 21/512*X^5*E_2 - 9/2048*X^7

        We support weights::

            sage: R.<q> = QQ[]
            sage: P = PolynomialSpecies(R, ["X"])
            sage: P._exponential([1], [2])
            E_2

            sage: P._exponential([1+q], [3])
            (q^3+1)*E_3 + (q^2+q)*X*E_2

            sage: P._exponential([1-q], [2])
            (-q^2+1)*E_2 + (q^2-q)*X^2

            sage: P = PolynomialSpecies(R, ["X", "Y"])
            sage: P._exponential([1, q], [2, 2])
            q^2*E_2(X)*E_2(Y)

        TESTS::

            sage: L = LazyCombinatorialSpecies(QQ, "X")
            sage: E = L(lambda n: SymmetricGroup(n))
            sage: P = PolynomialSpecies(QQ, ["X"])

            sage: c = 3/2; all((E^c)[i] == P._exponential([c], [i]) for i in range(6))
            True

            sage: c = -5/3; all((E^c)[i] == P._exponential([c], [i]) for i in range(6))
            True

            sage: c = 0; all((E^c)[i] == P._exponential([c], [i]) for i in range(6))
            True

            sage: c = 1; all((E^c)[i] == P._exponential([c], [i]) for i in range(6))
            True

            sage: c = -1; all((E^c)[i] == P._exponential([c], [i]) for i in range(6))
            True

            sage: P = PolynomialSpecies(QQ, ["X"])
            sage: P._exponential([1], [0]).parent()
            Polynomial species in X over Rational Field
        """
        def stretch(c, k):
            r"""
            Substitute in ``c`` all variables appearing in the
            base ring with their ``k``-th power.
            """
            if callable(c):
                B = self.base_ring()
                return c(*[g ** k for g in B.gens() if g != B.one()])
            return c

        def factor(s, c, d):
            r"""
            Return `E(c X_s)_d`.

            We use Proposition 2 in [Labelle2008]_.
            """
            return self.sum(~ mu.centralizer_size()
                            * self.prod(stretch(c, k)
                                        * self._powersum(s, k) for k in mu)
                            for mu in Partitions(d))

        return self.prod(factor(s, multiplicities[s], degrees[s])
                         for s in range(self._arity))

    Element = PolynomialSpeciesElement


@cached_function
def _atomic_set_like_species(n, names):
    r"""
    Return a list of the atomic set like species of degree `n`,
    and provide their traditional names.

    INPUT:

    - ``n`` -- positive integer, the degree
    - ``names`` -- an iterable of strings for the sorts of the species

    EXAMPLES::

        sage: from sage.rings.species import _atomic_set_like_species
        sage: _atomic_set_like_species(6, "X")
        (E_2(E_3), E_2(X*E_2), E_2(X^3), E_3(E_2), E_3(X^2), E_6)

        sage: l = [len(_atomic_set_like_species(n, "X")) for n in range(12)]
        sage: l
        [0, 1, 1, 1, 3, 1, 6, 1, 10, 4, 12, 1]
        sage: oeis(l)                                                           # optional - internet
        0: A007650: Number of set-like atomic species of degree n.

        sage: _atomic_set_like_species(4, "U, V")
        (E_2(E_2(V)), E_2(E_2(U)), E_2(V^2), E_2(U*V), E_2(U^2), E_4(U), E_4(V))
    """
    if not n:
        return ()
    M1 = MolecularSpecies("X")
    A1 = AtomicSpecies("X")
    M = MolecularSpecies(names)
    A = AtomicSpecies(names)
    if n == 1:
        return tuple([M({A(_SymmetricGroup(1), {s: [1]}, check=False): ZZ.one()},
                        check=False)
                      for s in range(M._arity)])
    result = []
    for d in divisors(n):
        if d == 1:
            continue
        if d == n:
            result.extend(M({A(_SymmetricGroup(n), {s: range(1, n+1)}, check=False): ZZ.one()},
                            check=False)
                          for s in range(M._arity))
            continue
        E_d = M1({A1(_SymmetricGroup(d), check=False): ZZ.one()},
                 check=False)
        l = []
        w = []
        for degree in range(1, n // d + 1):
            a_degree = _atomic_set_like_species(degree, names)
            l.extend(a_degree)
            w.extend([degree]*len(a_degree))
        for a in WeightedIntegerVectors(n // d, w):
            G = prod(F ** e for F, e in zip(l, a))
            F = E_d(G)  # TODO: can we make this faster?
            F.support()[0].rename(f"E_{d}({G})")
            result.append(F)
    return tuple(result)
