r"""
Random variables and probability spaces

This introduces a class of random variables, with the focus on
discrete random variables (i.e. on a discrete probability space).
This avoids the problem of defining a measure space and measurable
functions.
"""

# ****************************************************************************
#       Copyright (C) 2007 David Kohel <kohel@maths.usyd.edu.au>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#
#                  https://www.gnu.org/licenses/
# ****************************************************************************

import sage.rings.abc
from sage.structure.parent import Parent
from sage.functions.log import log
from sage.misc.functional import sqrt
from sage.rings.rational_field import RationalField
from sage.sets.set import Set
from pprint import pformat


# We could inherit from a functions class here but use Parent


class RandomVariable_generic(Parent):
    """
    A random variable.
    """
    def __init__(self, X, RR):
        r"""
        Initialize a random variable.

        INPUT:

        - ``X`` -- a probability space
        - ``RR`` -- the codomain ring of the random variable

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: F = DiscreteRandomVariable(X, {1: 10, 2: 20})
            sage: F.probability_space() is X
            True

        The first argument must be a probability space::

            sage: from sage.probability.random_variable import RandomVariable_generic
            sage: RandomVariable_generic(42, QQ)
            Traceback (most recent call last):
            ...
            TypeError: argument X (= 42) must be a probability space
        """
        if not isinstance(X, ProbabilitySpace_generic):
            raise TypeError("argument X (= %s) must be a probability space" % X)
        Parent.__init__(self, X)
        self._codomain = RR

    def probability_space(self):
        r"""
        Return the probability space on which this random variable is defined.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: F = DiscreteRandomVariable(X, {1: 10, 2: 20})
            sage: F.probability_space() is X
            True
        """
        return self.base()

    def domain(self):
        r"""
        Return the domain of this random variable.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: F = DiscreteRandomVariable(X, {1: 10, 2: 20})
            sage: F.domain() is X
            True
        """
        return self.base()

    def codomain(self):
        r"""
        Return the codomain of this random variable.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: F = DiscreteRandomVariable(X, {1: 10, 2: 20}, codomain=QQ)
            sage: F.codomain()
            Rational Field
        """
        return self._codomain

    def field(self):
        r"""
        Return the field of this random variable.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: F = DiscreteRandomVariable(X, {1: 10, 2: 20}, codomain=QQ)
            sage: F.field()
            Rational Field
        """
        return self._codomain


class DiscreteRandomVariable(RandomVariable_generic):
    """
    A random variable on a discrete probability space.
    """
    def __init__(self, X, f, codomain=None, check=False):
        r"""
        Create a discrete random variable on the discrete probability
        space ``X`` with values given by the dictionary ``f``.

        INPUT:

        - ``X`` -- a discrete probability space
        - ``f`` -- dictionary such that ``X[x] = value`` for ``x`` in ``X``
          is the discrete function on ``X``
        - ``codomain`` -- (default: the real field) the codomain of the
          random variable
        - ``check`` -- boolean (default: ``False``); if ``True``, verify
          that the values of ``f`` sum to one

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: F = DiscreteRandomVariable(X, {1: 1, 2: 2})
            sage: F.function()
            {1: 1, 2: 2}

        With ``check=True``, the values of ``f`` must sum to one::

            sage: F = DiscreteRandomVariable(X, {1: 1/2, 2: 1/2}, check=True)
            sage: F.function()
            {1: 1/2, 2: 1/2}

            sage: DiscreteRandomVariable(X, {1: 1, 2: 2}, check=True)
            Traceback (most recent call last):
            ...
            TypeError: argument P (= {1: 1, 2: 2}) does not define a probability function
        """
        if not isinstance(X, DiscreteProbabilitySpace):
            raise TypeError("Argument X (= %s) must be a discrete probability space" % X)
        if codomain is None:
            from sage.rings.real_mpfr import RealField
            RR = RealField()
        else:
            RR = codomain
        if check:
            one = sum(f.values())
            if isinstance(RR, RationalField):
                if one != 1:
                    raise TypeError("argument P (= %s) does not define a probability function" % f)
            elif not abs(one - 1) < 2 ** (-RR.precision() + 1):
                raise TypeError("argument P (= %s) does not define a probability function" % f)
        RandomVariable_generic.__init__(self, X, RR)
        self._function = f

    def __call__(self, x):
        r"""
        Return the value of the random variable at ``x``.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2, 3], {1: 1/3, 2: 1/3, 3: 1/3},
            ....:                              codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {1: 10, 2: 20}, codomain=QQ)
            sage: F(1)
            10
            sage: F(2)
            20

        For an element not in the function's dictionary, the value is zero::

            sage: F(3)
            0
        """
        RR = self.field()
        try:
            return RR(self._function[x])
        except KeyError:
            # Need some condition for x being a valid domain element:
            #    raise IndexError("Argument x (= %s) is not a valid domain element." % x)
            return RR(0)

    def __repr__(self):
        r"""
        Return a string representation of this discrete random variable.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: F = DiscreteRandomVariable(X, {1: 5, 2: 7})
            sage: F
            Discrete random variable defined by {1: 5, 2: 7}
        """
        F = pformat(self._function)
        return "Discrete random variable defined by %s" % F

    def function(self):
        r"""
        Return the function defining this random variable.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: F = DiscreteRandomVariable(X, {1: 10, 2: 20})
            sage: F.function()
            {1: 10, 2: 20}
        """
        return self._function

    def expectation(self):
        r"""
        The expectation of the discrete random variable, namely
        `\sum_{x \in S} p(x) X[x]`, where `X` = ``self`` and
        `S` is the probability space of `X`.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1,2,3,4,5,6],
            ....:     {i: 1/6 for i in [1..6]}, codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {i: i for i in [1..6]}, codomain=QQ)
            sage: F.expectation()
            7/2

        An empty function has zero expectation::

            sage: H = DiscreteRandomVariable(X, {}, codomain=QQ)
            sage: H.expectation()
            0
        """
        E = 0
        Omega = self.probability_space()
        for x in self._function:
            E += Omega(x) * self(x)
        return E

    def translation_expectation(self, map):
        r"""
        The expectation of the translated discrete random variable
        `X \circ e`, where `X` = ``self`` and `e` = ``map``, namely
        `\sum_{x \in S} p(x) X[e(x)]`, where `S` is the probability
        space of `X`.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2, 3],
            ....:     {1: 1/3, 2: 1/3, 3: 1/3}, codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {1: 1, 2: 2, 3: 3}, codomain=QQ)
            sage: F.translation_expectation(lambda x: x)
            2

        A constant map collapses the random variable to a constant::

            sage: F.translation_expectation(lambda x: 1)
            1
        """
        E = 0
        Omega = self.probability_space()
        for x in self._function:
            E += Omega(x) * self(map(x))
        return E

    def variance(self):
        r"""
        The variance of the discrete random variable.

        Let `S` be the probability space of `X` = self,
        with probability function `p`, and `E(X)` be the
        expectation of `X`. Then the variance of `X` is:

        .. MATH::

           \mathrm{var}(X) = E((X-E(X))^2) = \sum_{x \in S} p(x) (X(x) - E(X))^2

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1,2,3,4,5,6],
            ....:     {i: 1/6 for i in [1..6]}, codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {i: i for i in [1..6]}, codomain=QQ)
            sage: F.variance()
            35/12

        A constant random variable has zero variance::

            sage: G = DiscreteRandomVariable(X, {i: 7 for i in [1..6]}, codomain=QQ)
            sage: G.variance()
            0
        """
        Omega = self.probability_space()
        mu = self.expectation()
        var = 0
        for x in self._function:
            var += Omega(x) * (self(x) - mu)**2
        return var

    def translation_variance(self, map):
        r"""
        The variance of the discrete random variable `X \circ e`,
        where `X` = self, and `e` = map.

        Let `S` be the probability space of `X` = self,
        with probability function `p`, and `E(X)` be the
        expectation of `X`. Then the variance of `X` is:

        .. MATH::

           \mathrm{var}(X) = E((X-E(X))^2) = \sum_{x \in S} p(x) (X(x) - E(X))^2

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2, 3],
            ....:     {1: 1/3, 2: 1/3, 3: 1/3}, codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {1: 1, 2: 2, 3: 3}, codomain=QQ)
            sage: F.translation_variance(lambda x: x)
            2/3

        A constant map yields zero variance::

            sage: F.translation_variance(lambda x: 1)
            0

        The identity map agrees with the untranslated variance, even
        when the random variable's support is a strict subset of the
        probability space's support::

            sage: X4 = DiscreteProbabilitySpace([1, 2, 3, 4],
            ....:     {i: 1/4 for i in [1..4]}, codomain=QQ)
            sage: F4 = DiscreteRandomVariable(X4, {1: 10, 2: 20}, codomain=QQ)
            sage: F4.translation_variance(lambda x: x) == F4.variance()
            True
        """
        Omega = self.probability_space()
        mu = self.translation_expectation(map)
        var = 0
        for x in self._function:
            var += Omega(x) * (self(map(x)) - mu)**2
        return var

    def covariance(self, other):
        r"""
        The covariance of the discrete random variable X = ``self`` with Y =
        ``other``.

        Let `S` be the probability space of `X` = self,
        with probability function `p`, and `E(X)` be the
        expectation of `X`. Then the covariance of `X` and `Y` is:

        .. MATH::

           \text{cov}(X,Y) = E((X-E(X))(Y-E(Y))) = \sum_{x \in S} p(x) (X(x) - E(X))(Y(x) - E(Y))

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1,2,3,4,5,6],
            ....:     {i: 1/6 for i in [1..6]}, codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {i: i for i in [1..6]}, codomain=QQ)
            sage: F.covariance(F)
            35/12

        A constant random variable has zero covariance with anything::

            sage: C = DiscreteRandomVariable(X, {i: 7 for i in [1..6]}, codomain=QQ)
            sage: F.covariance(C)
            0

        The two random variables must share a probability space::

            sage: Y = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2}, codomain=QQ)
            sage: H = DiscreteRandomVariable(Y, {1: 1, 2: 2}, codomain=QQ)
            sage: F.covariance(H)
            Traceback (most recent call last):
            ...
            ValueError: Argument other (= Discrete random variable defined by {1: 1, 2: 2}) must be defined on the same probability space.
        """
        Omega = self.probability_space()
        if Omega != other.probability_space():
            raise ValueError("Argument other (= %s) must be defined on the same probability space." % other)
        muX = self.expectation()
        muY = other.expectation()
        cov = 0
        for x in self._function:
            cov += Omega(x)*(self(x) - muX)*(other(x) - muY)
        return cov

    def translation_covariance(self, other, map):
        r"""
        The covariance of the discrete random variable X = ``self`` with
        the image of Y = ``other`` under the given ``map``.

        Let `S` be the probability space of `X` = self,
        with probability function `p`, and `E(X)` be the
        expectation of `X`. Then the covariance of `X` and `Y \circ e`
        is:

        .. MATH::

           \text{cov}(X, Y\circ e) = E((X-E(X))((Y\circ e)-E(Y\circ e))) = \sum_{x \in S} p(x) (X(x) - E(X))((Y\circ e)(x) - E(Y\circ e))

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2, 3],
            ....:     {1: 1/3, 2: 1/3, 3: 1/3}, codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {1: 1, 2: 2, 3: 3}, codomain=QQ)
            sage: G = DiscreteRandomVariable(X, {1: 1, 2: 4, 3: 9}, codomain=QQ)
            sage: F.translation_covariance(G, lambda x: x)
            8/3

        A constant map gives zero covariance::

            sage: F.translation_covariance(G, lambda x: 1)
            0

        The identity map agrees with the untranslated covariance, even
        when the random variable's support is a strict subset of the
        probability space's support::

            sage: X4 = DiscreteProbabilitySpace([1, 2, 3, 4],
            ....:     {i: 1/4 for i in [1..4]}, codomain=QQ)
            sage: F4 = DiscreteRandomVariable(X4, {1: 10, 2: 20}, codomain=QQ)
            sage: G4 = DiscreteRandomVariable(X4, {1: 100, 2: 400}, codomain=QQ)
            sage: F4.translation_covariance(G4, lambda x: x) == F4.covariance(G4)
            True
        """
        Omega = self.probability_space()
        if Omega != other.probability_space():
            raise ValueError("Argument other (= %s) must be defined on the same probability space." % other)
        muX = self.expectation()
        muY = other.translation_expectation(map)
        cov = 0
        for x in self._function:
            cov += Omega(x)*(self(x) - muX)*(other(map(x)) - muY)
        return cov

    def standard_deviation(self):
        r"""
        The standard deviation of the discrete random variable.

        Let `S` be the probability space of `X` = self,
        with probability function `p`, and `E(X)` be the
        expectation of `X`. Then the standard deviation of
        `X` is defined to be

        .. MATH::

           \sigma(X) = \sqrt{ \sum_{x \in S} p(x) (X(x) - E(X))^2}

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1,2,3,4,5,6],
            ....:     {i: 1/6 for i in [1..6]}, codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {i: i for i in [1..6]}, codomain=QQ)
            sage: F.standard_deviation()
            1/2*sqrt(35/3)

        A constant random variable has zero standard deviation::

            sage: G = DiscreteRandomVariable(X, {i: 7 for i in [1..6]}, codomain=QQ)
            sage: G.standard_deviation()
            0
        """
        return sqrt(self.variance())

    def translation_standard_deviation(self, map):
        r"""
        The standard deviation of the translated discrete random variable
        `X \circ e`, where `X` = ``self`` and `e` = ``map``.

        Let `S` be the probability space of `X` = ``self``,
        with probability function `p`, and `E(X)` be the
        expectation of `X`. Then the standard deviation of
        `X` is defined to be

        .. MATH::

           \sigma(X) = \sqrt{ \sum_{x \in S} p(x) (X(x) - E(X))^2}

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2, 3],
            ....:     {1: 1/3, 2: 1/3, 3: 1/3}, codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {1: 1, 2: 2, 3: 3}, codomain=QQ)
            sage: F.translation_standard_deviation(lambda x: x)
            sqrt(2/3)

        A constant map gives zero standard deviation::

            sage: F.translation_standard_deviation(lambda x: 1)
            0
        """
        return sqrt(self.translation_variance(map))

    def correlation(self, other):
        r"""
        The correlation of the discrete random variable X = ``self`` with Y = ``other``.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1,2,3,4,5,6],
            ....:     {i: 1/6 for i in [1..6]}, codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {i: i for i in [1..6]}, codomain=QQ)
            sage: F.correlation(F)
            1

        A constant random variable has zero standard deviation, so the
        correlation is undefined::

            sage: C = DiscreteRandomVariable(X, {i: 7 for i in [1..6]}, codomain=QQ)
            sage: F.correlation(C)
            Traceback (most recent call last):
            ...
            ValueError: Correlation not defined if standard deviations are not both nonzero.
        """
        cov = self.covariance(other)
        sigX = self.standard_deviation()
        sigY = other.standard_deviation()
        if sigX == 0 or sigY == 0:
            raise ValueError("Correlation not defined if standard deviations are not both nonzero.")
        return cov/(sigX*sigY)

    def translation_correlation(self, other, map):
        r"""
        The correlation of the discrete random variable X = ``self`` with
        the image of Y = ``other`` under ``map``.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2, 3],
            ....:     {1: 1/3, 2: 1/3, 3: 1/3}, codomain=QQ)
            sage: F = DiscreteRandomVariable(X, {1: 1, 2: 2, 3: 3}, codomain=QQ)
            sage: G = DiscreteRandomVariable(X, {1: 1, 2: 4, 3: 9}, codomain=QQ)
            sage: F.translation_correlation(G, lambda x: x)
            6/7*sqrt(2)*sqrt(2/3)

        A constant map gives zero standard deviation, so the correlation
        is undefined::

            sage: F.translation_correlation(G, lambda x: 1)
            Traceback (most recent call last):
            ...
            ValueError: Correlation not defined if standard deviations are not both nonzero.
        """
        cov = self.translation_covariance(other, map)
        sigX = self.standard_deviation()
        sigY = other.translation_standard_deviation(map)
        if sigX == 0 or sigY == 0:
            raise ValueError("Correlation not defined if standard deviations are not both nonzero.")
        return cov/(sigX*sigY)

################################################################################
################################################################################


class ProbabilitySpace_generic(RandomVariable_generic):
    r"""
    A probability space.
    """
    def __init__(self, domain, RR):
        """
        A generic probability space on given domain space and codomain
        ring.

        EXAMPLES::

            sage: P = {1: 1/6, 2: 1/6, 3: 1/6, 4: 1/6, 5: 1/6, 6: 1/6}
            sage: X = DiscreteProbabilitySpace(P.keys(), P)
            sage: X.domain()
            (1, 2, 3, 4, 5, 6)

        This also works with a generator::

            sage: X = DiscreteProbabilitySpace((i for i in [1, 2]), P)
            sage: X.domain()
            (1, 2)
        """
        if not isinstance(domain, tuple):
            try:
                domain = tuple(domain)
            except TypeError:
                raise TypeError("argument domain (= %s) must be a list, tuple, set, or other iterable" % domain)
        self._domain = domain
        RandomVariable_generic.__init__(self, self, RR)

    def domain(self):
        r"""
        Return the domain of this probability space.

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: X.domain()
            (1, 2)
        """
        return self._domain


class DiscreteProbabilitySpace(ProbabilitySpace_generic,DiscreteRandomVariable):
    r"""
    The discrete probability space
    """
    def __init__(self, X, P, codomain=None, check=False):
        r"""
        Create the discrete probability space with probabilities on the
        space X given by the dictionary P with values in the field
        real_field.

        EXAMPLES::

            sage: S = [ i for i in range(16) ]
            sage: P = {}
            sage: for i in range(15): P[i] = 2^(-i-1)
            sage: P[15] = 2^-15
            sage: X = DiscreteProbabilitySpace(S,P)
            sage: sum(X.function().values())
            1
            sage: X.domain()
            (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15)
            sage: X.set()
            {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}
            sage: X.entropy().n()
            1.99993896484375

        A probability space can be defined on any list of elements::

            sage: AZ = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
            sage: S = [ AZ[i] for i in range(26) ]
            sage: P = { 'A':1/2, 'B':1/4, 'C':1/4 }
            sage: X = DiscreteProbabilitySpace(S,P)
            sage: X
            Discrete probability space defined by {'A': 1/2, 'B': 1/4, 'C': 1/4}
            sage: X.entropy().n()
            1.50000000000000

        With ``check=True``, the probabilities must sum to one::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2}, check=True)
            sage: X.domain()
            (1, 2)

        Invalid probabilities raise an error::

            sage: DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/4}, check=True)
            Traceback (most recent call last):
            ...
            TypeError: argument P (= {1: 1/2, 2: 1/4}) does not define a probability function

        The check is exact when the codomain is the rationals::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2}, codomain=QQ, check=True)
            sage: X.domain()
            (1, 2)

            sage: DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/4}, codomain=QQ, check=True)
            Traceback (most recent call last):
            ...
            TypeError: argument P (= {1: 1/2, 2: 1/4}) does not define a probability function

        An invalid codomain raises an error::

            sage: DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2}, codomain=ZZ)
            Traceback (most recent call last):
            ...
            TypeError: Argument codomain (= Integer Ring) must be the reals or rationals
        """
        if codomain is None:
            from sage.rings.real_mpfr import RealField
            codomain = RealField()
        if not isinstance(codomain, sage.rings.abc.RealField) and not isinstance(codomain, RationalField):
            raise TypeError("Argument codomain (= %s) must be the reals or rationals" % codomain)
        ProbabilitySpace_generic.__init__(self, X, codomain)
        DiscreteRandomVariable.__init__(self, self, P, codomain, check)

    def __repr__(self):
        """
        TESTS::

            sage: S = list(range(4))
            sage: P = {i: 2^(-i-1) for i in range(3)}
            sage: P[4] = 2^-3
            sage: DiscreteProbabilitySpace(S,P)
            Discrete probability space defined by {0: 1/2, 1: 1/4, 2: 1/8, 4: 1/8}
        """
        F = pformat(self.function())
        return "Discrete probability space defined by %s" % F

    def set(self):
        r"""
        The set of values of the probability space taking possibly nonzero
        probability (a subset of the domain).

        EXAMPLES::

            sage: X = DiscreteProbabilitySpace([1, 2, 3], {1: 1/2, 2: 1/4, 3: 1/4})
            sage: X.set()
            {1, 2, 3}

        The set is determined by the keys of the probability function,
        not by the domain::

            sage: X = DiscreteProbabilitySpace([1, 2, 3, 4], {1: 1/2, 2: 1/2})
            sage: X.set()
            {1, 2}
        """
        return Set(self.function())

    def entropy(self):
        r"""
        The entropy of the probability space.

        EXAMPLES:

        A fair coin has an entropy of 1::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: X.entropy()
            1

        Four equally likely outcomes have an entropy of 2::

            sage: X = DiscreteProbabilitySpace([1, 2, 3, 4],
            ....:     {1: 1/4, 2: 1/4, 3: 1/4, 4: 1/4})
            sage: X.entropy()
            2

        A non-uniform distribution has less entropy::

            sage: X = DiscreteProbabilitySpace([1, 2, 3], {1: 1/2, 2: 1/4, 3: 1/4})
            sage: X.entropy()
            3/2

        An outcome with zero probability contributes nothing to the
        entropy::

            sage: X = DiscreteProbabilitySpace([1, 2], {1: 1/2, 2: 1/2})
            sage: X.entropy()
            1
            sage: Xz = DiscreteProbabilitySpace([1, 2, 3],
            ....:     {1: 1/2, 2: 1/2, 3: 0})
            sage: Xz.entropy()
            1
        """
        def neg_xlog2x(p):
            if p == 0:
                return 0
            return -p*log(p,2)
        p = self.function()
        return sum([neg_xlog2x(p[x]) for x in p])
