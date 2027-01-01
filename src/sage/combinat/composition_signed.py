r"""
Signed compositions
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

from sage.rings.integer_ring import ZZ
from .composition import Compositions_n, Composition
from sage.rings.integer import Integer
from sage.arith.misc import binomial


class SignedCompositions(Compositions_n):
    """
    The class of signed compositions of `n`.

    EXAMPLES::

        sage: SC3 = SignedCompositions(3); SC3
        Signed compositions of 3
        sage: SC3.cardinality()
        18
        sage: len(SC3.list())
        18
        sage: SC3.first()
        [1, 1, 1]
        sage: SC3.last()
        [-3]
        sage: SC3.random_element() # random
        [1, -1, 1]
        sage: SC3.list()
        [[1, 1, 1],
         [1, 1, -1],
         [1, -1, 1],
         [1, -1, -1],
         [-1, 1, 1],
         [-1, 1, -1],
         [-1, -1, 1],
         [-1, -1, -1],
         [1, 2],
         [1, -2],
         [-1, 2],
         [-1, -2],
         [2, 1],
         [2, -1],
         [-2, 1],
         [-2, -1],
         [3],
         [-3]]

    TESTS::

        sage: SC = SignedCompositions(3)
        sage: TestSuite(SC).run()
        sage: TestSuite(SignedCompositions(0)).run()
    """

    def __repr__(self):
        """
        TESTS::

            sage: SignedCompositions(3)
            Signed compositions of 3
        """
        return "Signed compositions of %s" % self.n

    def __contains__(self, x):
        """
        TESTS::

            sage: [] in SignedCompositions(0)
            True
            sage: [0] in SignedCompositions(0)
            False
            sage: [2,1,3] in SignedCompositions(6)
            True
            sage: [-2, 1, -3] in SignedCompositions(6)
            True
        """
        if isinstance(x, list):
            for z in x:
                if (not isinstance(z, (int, Integer))) and z not in ZZ:
                    return False
                if z == 0:
                    return False
        elif not isinstance(x, Composition):
            return False
        return sum(abs(i) for i in x) == self.n

    def cardinality(self):
        r"""
        Return the number of elements in ``self``.

        The number of signed compositions of `n \geq 1` is equal to

        .. MATH::

            \sum_{i=1}^{n+1} \binom{n-1}{i-1} 2^i

        and the empty composition is the only signed composition of `0`.

        EXAMPLES::

            sage: SC4 = SignedCompositions(4)
            sage: SC4.cardinality() == len(SC4.list())
            True
            sage: SignedCompositions(3).cardinality()
            18

        TESTS::

            sage: SignedCompositions(0).cardinality()
            1
        """
        if self.n == 0:
            return ZZ.one()
        return ZZ.sum(binomial(self.n - 1, i - 1) * 2**i
                      for i in range(1, self.n + 1))

    def __iter__(self):
        """
        TESTS::

            sage: SignedCompositions(0).list()   #indirect doctest
            [[]]
            sage: SignedCompositions(1).list()   #indirect doctest
            [[1], [-1]]
            sage: SignedCompositions(2).list()   #indirect doctest
            [[1, 1], [1, -1], [-1, 1], [-1, -1], [2], [-2]]
        """
        for comp in Compositions_n.__iter__(self):
            l = len(comp)
            for sign in itertools.product([1, -1], repeat=l):
                yield [sign[i] * comp[i] for i in range(l)]

    def random_element(self):
        r"""
        Return a random signed composition of `n` with uniform probability.

        The first part gets a random sign. Then each of the `n - 1` gaps
        between the units either joins two units in one part, or starts a
        new part with a positive or a negative sign.

        EXAMPLES::

            sage: SignedCompositions(5).random_element()  # random
            [2, -1, -2]
            sage: SignedCompositions(0).random_element()
            []

        TESTS:

        Each sequence of choices gives a different signed composition, so
        all of them are equally likely::

            sage: from itertools import product
            sage: from unittest.mock import patch
            sage: SC = SignedCompositions(3)
            sage: def draw(seq):
            ....:     with patch('sage.misc.prandom.choice', side_effect=seq):
            ....:         return tuple(SC.random_element())
            sage: seqs = product((1, -1), (0, 1, -1), (0, 1, -1))
            sage: sorted(map(draw, seqs)) == sorted(map(tuple, SC))
            True
            sage: all(SignedCompositions(10).random_element() in SignedCompositions(10)
            ....:     for _ in range(20))
            True
        """
        from sage.misc.prandom import choice

        if self.n == 0:
            return []
        comp = [choice([1, -1])]
        for _ in range(self.n - 1):
            step = choice([0, 1, -1])
            if step:
                comp.append(step)
            elif comp[-1] > 0:
                comp[-1] += 1
            else:
                comp[-1] -= 1
        return comp


from sage.misc.persist import register_unpickle_override
register_unpickle_override('sage.combinat.composition_signed', 'SignedCompositions_n', SignedCompositions)
