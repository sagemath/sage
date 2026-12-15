r"""
Combinations

AUTHORS:

- Mike Hansen (2007): initial implementation

- Vincent Delecroix (2011): cleaning, bug corrections, doctests

- Antoine Genitrini (2020) : new implementation of the lexicographic unranking of combinations
"""
# ****************************************************************************
#       Copyright (C) 2007 Mike Hansen <mhansen@gmail.com>,
#
#  Distributed under the terms of the GNU General Public License (GPL)
#
#    This code is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
#    General Public License for more details.
#
#  The full text of the GPL is available at:
#
#                  https://www.gnu.org/licenses/
# ****************************************************************************
import itertools

from sage.arith.misc import binomial
from sage.categories.finite_enumerated_sets import FiniteEnumeratedSets
from sage.combinat.integer_vector import IntegerVectors
from sage.rings.integer import Integer
from sage.rings.integer_ring import ZZ
from sage.structure.parent import Parent


def Combinations(mset, k=None, *, as_tuples=False, replacement=False):
    """
    Return the combinations of the multiset ``mset``.

    A *combination* is an unordered selection of elements. By default,
    each element can be selected at most as many times as it occurs
    in ``mset``.

    INPUT:

    - ``mset`` -- a finite iterable or a nonnegative integer `n` representing
      ``range(n)``

    - ``k`` -- nonnegative integer (default: ``None``), the size of each
      combination. Without replacement, omitting ``k`` gives all sizes.

    - ``as_tuples`` -- boolean (default: ``False``). If ``True``, represent
      each combination as a tuple instead of a list.

    - ``replacement`` -- boolean (default: ``False``). If ``True``, each
      distinct element can be selected any number of times, regardless
      of its multiplicity in ``mset``. In this case, ``k`` must be specified.

    OUTPUT: the finite enumerated set of combinations of ``mset``

    EXAMPLES::

        sage: C = Combinations(range(4)); C
        Combinations of [0, 1, 2, 3]
        sage: C.list()
        [[],
         [0],
         [1],
         [2],
         [3],
         [0, 1],
         [0, 2],
         [0, 3],
         [1, 2],
         [1, 3],
         [2, 3],
         [0, 1, 2],
         [0, 1, 3],
         [0, 2, 3],
         [1, 2, 3],
         [0, 1, 2, 3]]
         sage: C.cardinality()
         16

    ::

        sage: C2 = Combinations(range(4),2); C2
        Combinations of [0, 1, 2, 3] of length 2
        sage: C2.list()
        [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]
        sage: C2.cardinality()
        6

    ::

        sage: C3 = Combinations(range(4),2,as_tuples=True)
        sage: C3
        Combinations of [0, 1, 2, 3] of length 2
        sage: C3.list()
        [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        sage: C3.cardinality()
        6

    ::

        sage: Combinations([1,2,2,3]).list()
        [[],
         [1],
         [2],
         [3],
         [1, 2],
         [1, 3],
         [2, 2],
         [2, 3],
         [1, 2, 2],
         [1, 2, 3],
         [2, 2, 3],
         [1, 2, 2, 3]]

    ::

        sage: Combinations([1,2,3], 2).list()
        [[1, 2], [1, 3], [2, 3]]

    ::

        sage: mset = [1,1,2,3,4,4,5]
        sage: Combinations(mset,2).list()
        [[1, 1],
         [1, 2],
         [1, 3],
         [1, 4],
         [1, 5],
         [2, 3],
         [2, 4],
         [2, 5],
         [3, 4],
         [3, 5],
         [4, 4],
         [4, 5]]

    ::

        sage: mset = ["d","a","v","i","d"]
        sage: Combinations(mset,3).list()
        [['d', 'd', 'a'],
         ['d', 'd', 'v'],
         ['d', 'd', 'i'],
         ['d', 'a', 'v'],
         ['d', 'a', 'i'],
         ['d', 'v', 'i'],
         ['a', 'v', 'i']]

    ::

        sage: X = Combinations([1,2,3,4,5],3)
        sage: [x for x in X]
        [[1, 2, 3],
         [1, 2, 4],
         [1, 2, 5],
         [1, 3, 4],
         [1, 3, 5],
         [1, 4, 5],
         [2, 3, 4],
         [2, 3, 5],
         [2, 4, 5],
         [3, 4, 5]]

    It is possible to take combinations of Sage objects::

        sage: Combinations([vector([1,1]), vector([2,2]), vector([3,3])], 2).list()     # needs sage.modules
        [[(1, 1), (2, 2)], [(1, 1), (3, 3)], [(2, 2), (3, 3)]]

    Combinations with replacement::

        sage: C = Combinations([1, 2, 3], 2, replacement=True)
        sage: C.cardinality()
        6
        sage: C.list()
        [[1, 1], [1, 2], [1, 3], [2, 2], [2, 3], [3, 3]]

    Repeated elements in the input are ignored when using replacement::

        sage: C = Combinations([1, 1, 2], 3, replacement=True)
        sage: C.cardinality()
        4
        sage: C.list()
        [[1, 1, 1], [1, 1, 2], [1, 2, 2], [2, 2, 2]]

    Combinations with replacement as tuples::

        sage: Combinations([1, 2], 2, replacement=True, as_tuples=True).list()
        [(1, 1), (1, 2), (2, 2)]

    TESTS:

    With replacement, ``k`` must be specified but may exceed the number
    of distinct elements::

        sage: Combinations([1, 2], replacement=True)
        Traceback (most recent call last):
        ...
        ValueError: k must be specified when replacement=True
        sage: Combinations(5, 8, replacement=True).cardinality()
        495

    Check the empty multiset::

        sage: Combinations([], 0, replacement=True).list()
        [[]]
        sage: Combinations([], 1, replacement=True).list()
        []

    Run the test suites::

        sage: C = Combinations([2,3])
        sage: TestSuite(C).run()
        sage: C = Combinations([2,3], 1)
        sage: TestSuite(C).run()
        sage: TestSuite(Combinations([2, 3], 3, replacement=True)).run()

    We check that the code works even for non mutable objects::

        sage: l = [vector((0,0)), vector((0,1))]                                        # needs sage.modules
        sage: Combinations(l).list()                                                    # needs sage.modules
        [[], [(0, 0)], [(0, 1)], [(0, 0), (0, 1)]]
    """
    if replacement and k is None:
        raise ValueError("k must be specified when replacement=True")

    # Check to see if everything in mset is unique
    is_unique = False
    if isinstance(mset, (int, Integer)):
        mset = list(range(mset))
        is_unique = True
    elif isinstance(mset, range):
        mset = list(mset)
        is_unique = True
    else:
        mset = list(mset)
        for i, e in enumerate(mset):
            if mset.index(e) != i:
                break
        else:
            is_unique = True

    if replacement:
        if not is_unique:
            mset = [x for i, x in enumerate(mset) if mset.index(x) == i]
        return Combinations_with_replacement(mset, k, as_tuples=as_tuples)

    if is_unique:
        if k is None:
            return Combinations_set(mset, as_tuples=as_tuples)
        return Combinations_setk(mset, k, as_tuples=as_tuples)
    if k is None:
        return Combinations_mset(mset, as_tuples=as_tuples)
    return Combinations_msetk(mset, k, as_tuples=as_tuples)


class Combinations_mset(Parent):
    def __init__(self, mset, as_tuples=False):
        """
        TESTS::

            sage: C = Combinations(range(4))
            sage: C == loads(dumps(C))
            True
        """
        self.mset = mset
        self.as_tuples = as_tuples
        Parent.__init__(self, category=FiniteEnumeratedSets())

    def __contains__(self, x) -> bool:
        """
        EXAMPLES::

            sage: c = Combinations(range(4))
            sage: all( i in c for i in c )
            True
            sage: [3,4] in c
            False
            sage: [0,0] in c
            False
        """
        try:
            x = list(x)
        except TypeError:
            return False

        return all(i in self.mset for i in x) and len(set(x)) == len(x)

    def __eq__(self, other) -> bool:
        """
        Test for equality.

        EXAMPLES::

            sage: c = Combinations([1,2,2,3])
            sage: c == Combinations((1,2,2,3))
            True
            sage: c == Combinations([3,4,4,6])
            False
        """
        return isinstance(other, Combinations_mset) and self.mset == other.mset

    def __ne__(self, other) -> bool:
        """
        Test for unequality.

        EXAMPLES::

            sage: c = Combinations([1,2,2])
            sage: c != Combinations([1,2,3,3])
            True
        """
        return not (self == other)

    def __repr__(self) -> str:
        """
        TESTS::

            sage: repr(Combinations(range(4)))
            'Combinations of [0, 1, 2, 3]'
        """
        return "Combinations of {}".format(self.mset)

    def __iter__(self):
        """
        TESTS::

            sage: Combinations(['a','a','b']).list() #indirect doctest
            [[], ['a'], ['b'], ['a', 'a'], ['a', 'b'], ['a', 'a', 'b']]
            sage: Combinations(['a','a','b'],as_tuples=True).list()
            [(), ('a',), ('b',), ('a', 'a'), ('a', 'b'), ('a', 'a', 'b')]
        """
        for k in range(len(self.mset) + 1):
            yield from Combinations_msetk(self.mset, k, as_tuples=self.as_tuples)

    def cardinality(self) -> Integer:
        """
        TESTS::

            sage: Combinations([1,2,3]).cardinality()
            8
            sage: Combinations(['a','a','b']).cardinality()                             # needs sage.libs.gap
            6
        """
        return ZZ.sum(Combinations_msetk(self.mset, k).cardinality()
                      for k in range(len(self.mset) + 1))


class Combinations_set(Combinations_mset):
    def __iter__(self):
        """
        EXAMPLES::

            sage: Combinations([1,2,3]).list() #indirect doctest
            [[], [1], [2], [3], [1, 2], [1, 3], [2, 3], [1, 2, 3]]
            sage: Combinations([1,2,3],as_tuples=True).list()
            [(), (1,), (2,), (3,), (1, 2), (1, 3), (2, 3), (1, 2, 3)]
        """
        for k in range(len(self.mset) + 1):
            yield from Combinations_setk(self.mset, k, as_tuples=self.as_tuples)

    def unrank(self, r):
        """
        EXAMPLES::

            sage: c = Combinations([1,2,3])
            sage: c.list() == list(map(c.unrank, range(c.cardinality())))
            True
        """
        k = 0
        n = len(self.mset)
        b = binomial(n, k)
        while r >= b:
            r -= b
            k += 1
            b = binomial(n, k)

        result = [self.mset[i] for i in from_rank(r, n, k)]
        return tuple(result) if self.as_tuples else result

    def rank(self, x):
        """
        EXAMPLES::

            sage: c = Combinations([1,2,3])
            sage: list(range(c.cardinality())) == list(map(c.rank, c))
            True
        """
        x = [self.mset.index(i) for i in x]
        r = 0
        n = len(self.mset)
        for i in range(len(x)):
            r += binomial(n, i)
        r += rank(x, n)
        return r

    def cardinality(self):
        """
        Return the size of Combinations(set).

        EXAMPLES::

            sage: Combinations(range(16000)).cardinality() == 2^16000
            True
        """
        return ZZ(2)**len(self.mset)


class Combinations_msetk(Parent):
    _replacement = False

    def __init__(self, mset, k, as_tuples=False):
        """
        TESTS::

            sage: C = Combinations([1,2,3],2)
            sage: C == loads(dumps(C))
            True
        """
        self.mset = mset
        self.k = k
        self.as_tuples = as_tuples
        Parent.__init__(self, category=FiniteEnumeratedSets())

    def __contains__(self, x) -> bool:
        """
        EXAMPLES::

            sage: c = Combinations(range(4),2)
            sage: all( i in c for i in c )
            True
            sage: [0,1] in c
            True
            sage: [0,1,2] in c
            False
            sage: [3,4] in c
            False
            sage: [0,0] in c
            False
        """
        try:
            x = list(x)
        except TypeError:
            return False
        return x in Combinations_mset(self.mset) and len(x) == self.k

    def __eq__(self, other) -> bool:
        """
        Test for equality.

        EXAMPLES::

            sage: c = Combinations([1,2,2,3],3)
            sage: c == Combinations((1,2,2,3), 3)
            True
            sage: c == Combinations([1,2,2,3], 2)
            False
            sage: C = Combinations([1, 2], 2, replacement=True)
            sage: C == Combinations([1, 2], 2)
            False
            sage: C == Combinations([1, 1, 2], 2, replacement=True)
            True
        """
        return (isinstance(other, Combinations_msetk) and
                self._replacement == other._replacement and
                self.mset == other.mset and self.k == other.k)

    def __ne__(self, other) -> bool:
        """
        Test for unequality.

        EXAMPLES::

            sage: c = Combinations([1,2,2,3],3)
            sage: c != Combinations((1,2,2,3), 2)
            True
        """
        return not (self == other)

    def __repr__(self) -> str:
        """
        TESTS::

            sage: repr(Combinations([1,2,2,3],2))
            'Combinations of [1, 2, 2, 3] of length 2'
        """
        return "Combinations of {} of length {}".format(self.mset, self.k)

    def __iter__(self):
        """
        EXAMPLES::

            sage: Combinations(['a','a','b'],2).list() # indirect doctest
            [['a', 'a'], ['a', 'b']]
        """
        items = [self.mset.index(x) for x in self.mset]
        indices = sorted(set(items))
        counts = [0] * len(indices)
        for i in items:
            counts[indices.index(i)] += 1
        for iv in IntegerVectors(self.k, len(indices), outer=counts):
            result = sum([[self.mset[indices[i]]] * iv[i]
                          for i in range(len(indices))], [])
            yield tuple(result) if self.as_tuples else result

    def cardinality(self) -> Integer:
        """
        Return the size of combinations(mset, k).

        IMPLEMENTATION: Wraps GAP's NrCombinations.

        EXAMPLES::

            sage: mset = [1,1,2,3,4,4,5]
            sage: Combinations(mset,2).cardinality()                                    # needs sage.libs.gap
            12
        """
        from sage.libs.gap.libgap import libgap
        items = [self.mset.index(i) for i in self.mset]
        nc = libgap.function_factory('NrCombinations')
        return ZZ(nc(items, ZZ(self.k)))


class Combinations_with_replacement(Combinations_msetk):
    """
    Combinations of a given length with replacement.
    """

    _replacement = True

    def __repr__(self) -> str:
        """
        Return a string representation of this class of combinations.

        EXAMPLES::

            sage: Combinations([1, 2], 2, replacement=True)
            Combinations of [1, 2] of length 2 with replacement
        """
        return super().__repr__() + " with replacement"

    def __contains__(self, x) -> bool:
        """
        Return whether ``x`` is a combination with replacement.

        EXAMPLES::

            sage: C = Combinations([1, 2], 2, replacement=True)
            sage: [1, 1] in C
            True
            sage: [1, 3] in C
            False
            sage: [1] in C
            False
        """
        try:
            x = list(x)
        except TypeError:
            return False
        return len(x) == self.k and all(item in self.mset for item in x)

    def __iter__(self):
        """
        Iterate over all combinations with replacement.

        EXAMPLES::

            sage: list(Combinations([2, 1], 2, replacement=True))
            [[2, 2], [2, 1], [1, 1]]
        """
        for combination in itertools.combinations_with_replacement(
                self.mset, self.k):
            yield combination if self.as_tuples else list(combination)

    def cardinality(self) -> Integer:
        """
        Return the number of combinations with replacement.

        EXAMPLES::

            sage: Combinations(3, 4, replacement=True).cardinality()
            15
            sage: Combinations([], 0, replacement=True).cardinality()
            1
            sage: Combinations([], 1, replacement=True).cardinality()
            0
        """
        return ZZ(binomial(len(self.mset) + self.k - 1, self.k))


class Combinations_setk(Combinations_msetk):
    def _iterator(self, items, n):
        """
        An iterator for all the n-combinations of items.

        EXAMPLES::

            sage: it = Combinations([1,2,3,4],3)._iterator([1,2,3,4],3)
            sage: list(it)
            [[1, 2, 3], [1, 2, 4], [1, 3, 4], [2, 3, 4]]
            sage: it = Combinations([1,2,3,4],3,as_tuples=True)._iterator([1,2,3,4],3)
            sage: list(it)
            [(1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)]
        """
        if self.as_tuples:
            yield from itertools.combinations(items, n)
        else:
            for combination in itertools.combinations(items, n):
                yield list(combination)

    def _iterator_zero(self):
        """
        An iterator which just returns the empty list or tuple.

        EXAMPLES::

            sage: it = Combinations([1,2,3,4,5],3)._iterator_zero()
            sage: list(it)
            [[]]
            sage: it = Combinations([1,2,3,4,5],3,as_tuples=True)._iterator_zero()
            sage: list(it)
            [()]
        """
        yield () if self.as_tuples else []

    def __iter__(self):
        r"""
        Uses Python's :func:`itertools.combinations` to iterate through all
        of the combinations.

        EXAMPLES::

            sage: Combinations([1,2,3,4,5],3).list() # indirect doctest
            [[1, 2, 3],
             [1, 2, 4],
             [1, 2, 5],
             [1, 3, 4],
             [1, 3, 5],
             [1, 4, 5],
             [2, 3, 4],
             [2, 3, 5],
             [2, 4, 5],
             [3, 4, 5]]
             sage: Combinations([1,2,3,4,5],3,as_tuples=True).list()
             [(1, 2, 3),
             (1, 2, 4),
             (1, 2, 5),
             (1, 3, 4),
             (1, 3, 5),
             (1, 4, 5),
             (2, 3, 4),
             (2, 3, 5),
             (2, 4, 5),
             (3, 4, 5)]
        """
        if self.k == 0:
            return self._iterator_zero()
        return self._iterator(self.mset, self.k)

    def list(self) -> list:
        """
        EXAMPLES::

            sage: Combinations([1,2,3,4,5],3).list()
            [[1, 2, 3],
             [1, 2, 4],
             [1, 2, 5],
             [1, 3, 4],
             [1, 3, 5],
             [1, 4, 5],
             [2, 3, 4],
             [2, 3, 5],
             [2, 4, 5],
             [3, 4, 5]]
        """
        return list(self)

    def unrank(self, r):
        """
        EXAMPLES::

            sage: c = Combinations([1,2,3], 2)
            sage: c.list() == list(map(c.unrank, range(c.cardinality())))
            True
        """
        result = [self.mset[i] for i in from_rank(r, len(self.mset), self.k)]
        return tuple(result) if self.as_tuples else result

    def rank(self, x):
        """
        EXAMPLES::

            sage: c = Combinations([1,2,3], 2)
            sage: list(range(c.cardinality())) == list(map(c.rank, c.list()))
            True
        """
        x = [self.mset.index(i) for i in x]
        return rank(x, len(self.mset))

    def cardinality(self) -> Integer:
        """
        Return the size of combinations(set, k).

        EXAMPLES::

            sage: Combinations(range(16000), 5).cardinality()
            8732673194560003200
        """
        return ZZ(binomial(len(self.mset), self.k))


def rank(comb, n, check=True):
    """
    Return the rank of ``comb`` in the subsets of ``range(n)`` of size ``k``
    where ``k`` is the length of ``comb``.

    The algorithm used is based on combinadics and James McCaffrey's
    MSDN article. See: :wikipedia:`Combinadic`.

    EXAMPLES::

        sage: import sage.combinat.combination as combination
        sage: combination.rank((), 3)
        0
        sage: combination.rank((0,), 3)
        0
        sage: combination.rank((1,), 3)
        1
        sage: combination.rank((2,), 3)
        2
        sage: combination.rank((0,1), 3)
        0
        sage: combination.rank((0,2), 3)
        1
        sage: combination.rank((1,2), 3)
        2
        sage: combination.rank((0,1,2), 3)
        0

        sage: combination.rank((0,1,2,3), 3)
        Traceback (most recent call last):
        ...
        ValueError: len(comb) must be <= n
        sage: combination.rank((0,0), 2)
        Traceback (most recent call last):
        ...
        ValueError: comb must be a subword of (0,1,...,n)

        sage: combination.rank([1,2], 3)
        2
        sage: combination.rank([0,1,2], 3)
        0
    """
    k = len(comb)
    if check:
        if k > n:
            raise ValueError("len(comb) must be <= n")
        comb = [int(i) for i in comb]
        for i in range(k - 1):
            if comb[i + 1] <= comb[i]:
                raise ValueError("comb must be a subword of (0,1,...,n)")

    # Generate the combinadic from the combination

    # w = [n-1-comb[i] for i in range(k)]

    # Calculate the integer that is the dual of
    # the lexicographic index of the combination
    r = k
    t = 0
    for i in range(k):
        t += binomial(n - 1 - comb[i], r)
        r -= 1

    return binomial(n, k) - t - 1


def from_rank(r, n, k):
    r"""
    Return the combination of rank ``r`` in the subsets of
    ``range(n)`` of size ``k`` when listed in lexicographic order.

    The algorithm used is based on factoradics and presented in [DGH2020]_.
    It is there compared to the other from the literature.

    EXAMPLES::

        sage: import sage.combinat.combination as combination
        sage: combination.from_rank(0,3,0)
        ()
        sage: combination.from_rank(0,3,1)
        (0,)
        sage: combination.from_rank(1,3,1)
        (1,)
        sage: combination.from_rank(2,3,1)
        (2,)
        sage: combination.from_rank(0,3,2)
        (0, 1)
        sage: combination.from_rank(1,3,2)
        (0, 2)
        sage: combination.from_rank(2,3,2)
        (1, 2)
        sage: combination.from_rank(0,3,3)
        (0, 1, 2)

    TESTS::

        sage: from sage.combinat.combination import from_rank
        sage: def _comb_largest(a, b, x):
        ....:     w = a - 1
        ....:     while binomial(w,b) > x:
        ....:         w -= 1
        ....:     return w
        sage: def from_rank_comb_largest(r, n, k):
        ....:     a = n
        ....:     b = k
        ....:     x = binomial(n, k) - 1 - r  # x is the 'dual' of m
        ....:     comb = [None] * k
        ....:     for i in range(k):
        ....:         comb[i] = _comb_largest(a, b, x)
        ....:         x = x - binomial(comb[i], b)
        ....:         a = comb[i]
        ....:         b = b - 1
        ....:     for i in range(k):
        ....:         comb[i] = (n - 1) - comb[i]
        ....:     return tuple(comb)
        sage: all(from_rank(r, n, k) == from_rank_comb_largest(r, n, k)                 # needs sage.symbolic
        ....:     for n in range(10) for k in range(n+1) for r in range(binomial(n,k)))
        True
    """
    if k < 0:
        raise ValueError("k must be > 0")
    if k > n:
        raise ValueError("k must be <= n")
    if n == 0 or k == 0:
        return ()
    if n < 0:
        raise ValueError("n must be >= 0")
    B = binomial(n, k)
    if r < 0 or r >= B:
        raise ValueError("r must satisfy  0 <= r < binomial(n, k)")
    if k == 1:
        return (r,)

    n0 = n
    D = [0] * k
    inverse = False
    if k < n0 / 2:
        inverse = True
        k = n - k
        r = B - 1 - r

    B = (B * k) // n0
    m = 0
    i = 0
    j = 0
    m2 = 0
    d = 0
    while d < k - 1:
        if B > r:
            if i < k - 2:
                if n0 - 1 - m == 0:
                    B = 1
                else:
                    B = (B * (k - 1 - i)) // (n0 - 1 - m)
            d += 1
            if inverse:
                for e in range(m2, m + i):
                    D[j] = e
                    j += 1
                m2 = m + i + 1
            else:
                D[i] = m + i
            i += 1
            n0 -= 1
        else:
            r -= B
            if n0 - 1 - m == 0:
                B = 1
            else:
                B = (B * (n0 - m - k + i)) // (n0 - 1 - m)
            m += 1
    if inverse:
        for e in range(m2, n0 + r + i - B):
            D[j] = e
            j += 1
        for e in range(n0 + r + i + 1 - B, n):
            D[j] = e
            j += 1
    else:
        D[k - 1] = n0 + r + k - 1 - B
    return tuple(D)
