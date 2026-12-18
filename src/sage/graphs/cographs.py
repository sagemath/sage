r"""
Cographs

A cograph is a `P_4`-free graph, that is a graph without induced path of order
4. Any cograph may be constructed, starting from the single vertex graph, by a
sequence of join and disjoint union operations. See the :wikipedia:`Cograph` for
more details on this graph class, and :oeis:`A000084` to know the number of
cographs of order `n \geq 1`.

This module implements the following methods concerning cographs:

.. csv-table::
    :class: contentstable
    :widths: 30, 70
    :delim: |

    :meth:`cographs` | Return an iterator over the cographs of order `n`.
    :meth:`RandomCograph` | Return a uniform random cograph with `n` vertices.

Methods
-------
"""
# ****************************************************************************
#       Copyright (C) 2017-2024 Marianna Spyrakou
#                          2024 David Coudert <david.coudert@inria.fr>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#                  https://www.gnu.org/licenses/
# ****************************************************************************
import math
import sys

from sage.combinat.partitions import AccelAsc_next
from sage.misc.randstate import set_random_seed
from sage.misc.prandom import random
from sage.misc.prandom import shuffle


class CoTree:
    r"""
    Generic cotree node.

    This data structure is used for the generation of cographs in
    :meth:`cographs`.
    """
    def __init__(self, name='root'):
        r"""
        Initialize a cotree.

        INPUT:

        - ``name`` -- either an operation ('U' or 'J') or the size of the
          subtree rooted at this node

        EXAMPLES::

            sage: from sage.graphs.cographs import CoTree
            sage: CoTree(1)
            ( 1 )
            sage: CoTree()
            ( root )
        """
        self.name = name
        self.children = []
        self.info = None
        self.parent = None

    def __str__(self):
        r"""
        Return a string representation of ``self``.

        The subtree of a node is inside brackets and starts with the operation
        to perform between the children ('J' for join or 'U' for disjoint
        union).

        EXAMPLES::

            sage: from sage.graphs.cographs import CoTree
            sage: CoTree(1)
            ( 1 )
            sage: CoTree('J')
            [ J ]
            sage: next(graphs.cographs(4, as_graph=False))  # indirect doctest
            [ J ( 0 ) ( 1 ) ( 2 ) ( 3 ) ]
        """
        first = '[' if self.name in ['J', 'U'] else '('
        last = ' ]' if self.name in ['J', 'U'] else ' )'
        s = f"{first} {self.name}"
        for child in self.children:
            s += f' {child}'
        s += last
        return s

    __repr__ = __str__

    def add_child(self, node):
        r"""
        Add cotree ``node`` in the list of children of ``self``.

        INPUT:

        - ``node`` -- a CoTree

        EXAMPLES::

            sage: from sage.graphs.cographs import CoTree
            sage: T = CoTree('J')
            sage: T.add_child(CoTree(1))
            sage: T
            [ J ( 1 ) ]
        """
        assert isinstance(node, CoTree)
        self.children.append(node)
        node.parent = self

    def copy_tree(self, T):
        r"""
        Make `T` a copy of ``self``.

        INPUT:

        - ``T`` -- a CoTree

        EXAMPLES::

            sage: from sage.graphs.cographs import CoTree
            sage: T = CoTree('J')
            sage: T.add_child(CoTree(1))
            sage: T.add_child(CoTree(2))
            sage: T
            [ J ( 1 ) ( 2 ) ]
            sage: B =  CoTree('U')
            sage: T.copy_tree(B)
            sage: B
            [ U ( 1 ) ( 2 ) ]
        """
        for i, child in enumerate(self.children):
            T.add_child(CoTree(child.name))
            child.copy_tree(T.children[i])

    def reset_info(self):
        r"""
        Reset parameter ``info`` from all nodes of ``self``.

        EXAMPLES::

            sage: from sage.graphs.cographs import CoTree
            sage: T = CoTree(1)
            sage: B = CoTree(2)
            sage: T.add_child(B)
            sage: C = CoTree(3)
            sage: B.add_child(C)
            sage: C.info = 'info'
            sage: T.reset_info()
            sage: C.info is None
            True
        """
        for child in self.children:
            child.reset_info()
        self.info = None


def rebuild_node(u, P):
    r"""
    Replace the subtree rooted at `u` by a subtree induced by partition `P`.

    This is a helper method to method :meth:`cographs`.

    INPUT:

    - ``u`` -- a ``CoTree``

    - ``P`` -- a partition encoding the new structure of the children of `u`

    EXAMPLES::

        sage: next(graphs.cographs(3, as_graph=True)).vertices()  # indirect doctest
        [0, 1, 2]
    """
    if P is None:
        print('P is None')
    u.children = []  # delete the subtree rooted at u
    for value in P:
        this_child = CoTree(value)
        u.add_child(this_child)
        if value > 1:
            for j in range(value):
                this_child.add_child(CoTree(1))


def find_pivot(T):
    r"""
    Search for a pivot node in `T`.

    This is a helper method to method :meth:`cographs`.

    A node in `T` is a ``pivot`` if it is not a leaf, it does not induce a
    maximum partition and it is the first such node in the inverse postorder
    traversal.

    INPUT:

    - ``T`` -- a ``CoTree``

    EXAMPLES::

        sage: next(graphs.cographs(3, as_graph=True)).vertices()  # indirect doctest
        [0, 1, 2]
    """
    for child in reversed(T.children):
        pivot = find_pivot(child)
        if pivot is not None:
            return pivot

    # Check if T is a pivot
    i = T.name
    if (i != 1 and ((i//2 != T.children[0].name) or
                    (i//2 + i % 2 != T.children[1].name))):
        T.info = 'p'  # pivot mark
        return T
    return None


def next_tree(T):
    r"""
    Check if there is another tree after `T`.

    This is a helper method to method :meth:`cographs`.

    This methods returns ``True`` if there is a tree after `T`, and if so it
    modifies the input tree `T` that becomes the next tree.

    INPUT:

    - ``T`` -- a ``CoTree``

    EXAMPLES::

        sage: next(graphs.cographs(3, as_graph=True)).vertices()  # indirect doctest
        [0, 1, 2]
    """
    pivot = find_pivot(T)
    if pivot is None:
        return False

    # Find the next partition induced by the subtree pivot.
    # Partitions are represented in ascending order (i.e., `P_i \leq P_{i+1}`)
    # and we search for the next partition in lexicographic order.
    partition = [c.name for c in pivot.children]
    P = AccelAsc_next(partition)
    # and rebuild the subtree of pivot accordingly
    rebuild_node(pivot, P)

    x = pivot
    while x.parent is not None:
        ancestor = x.parent
        # Modify the bigger siblings of x (i.e., the siblings placed after
        # x in the list of children of ancestor)
        is_bigger_sibling = False
        for y, this_child in enumerate(ancestor.children):
            if this_child.info == 'p':
                is_bigger_sibling = True
            elif is_bigger_sibling:  # true only for bigger siblings of x
                if x.name == this_child.name:
                    temp = CoTree(x.name)
                    x.copy_tree(temp)
                    ancestor.children[y] = temp  # copy subtree T(x) in T(y)
                    temp.parent = ancestor
                else:
                    P = [1] * ancestor.children[y].name
                    rebuild_node(ancestor.children[y], P)

        # Make the parent of x (if any) the new pivot
        x.info = None  # reset the pivot mark
        ancestor.info = 'p'  # parent gets the pivot mark
        x = ancestor

    return True


def cographs(n, as_graph=True, immutable=False):
    r"""
    Return an iterator over the cographs of order `n`.

    A cograph is a `P_4`-free graph, that is a graph without induced path of
    order 4. Any cograph may be constructed, starting from the single vertex
    graph, by a sequence of :meth:`sage.graphs.graph.Graph.join` and
    :meth:`sage.graphs.generic_graph.GenericGraph.disjoint_union` operations.
    See the :wikipedia:`Cograph` for more details.

    This method implements the generator of all cographs of order `n` proposed
    in [JPD2018]_. The algorithm generates one by one every cotree with `n`
    nodes, and each cotree is generated by using its previous cotree. The time
    to construct the first cotree is `O(n)` and the time spent between two
    consecutive outputs is `O(n)`. Hence, the overall complexity of the
    algorithm is `O(n*M_n)`, where `n` is the number of nodes and `M_n` is the
    total number of cographs with `n` nodes (see :oeis:`A000084`).

    INPUT:

    - ``n`` -- integer larger or equal to 1

    - ``as_graph`` -- boolean (default: ``True``); whether to return graphs or
      the tree data structure encoding the graph

    - ``immutable`` -- boolean (default: ``False``); whether to return an
      immutable or a mutable graph. This parameter is used only when ``as_graph
      is True``.

    EXAMPLES:

    The output can be either cotrees or graphs::

        sage: for t in graphs.cographs(3, as_graph=False):
        ....:     print(t)
        [ J ( 0 ) ( 1 ) ( 2 ) ]
        [ J [ U ( 0 ) ( 1 ) ( 2 ) ] ]
        [ J ( 0 ) [ U ( 1 ) ( 2 ) ] ]
        [ J [ U ( 0 ) [ J ( 1 ) ( 2 ) ] ] ]
        sage: for g in graphs.cographs(3, as_graph=True):
        ....:     print(g.edges(labels=False, sort=True))
        [(0, 1), (0, 2), (1, 2)]
        []
        [(0, 1), (0, 2)]
        [(1, 2)]

    Check that we agree with :oeis:`A000084`::

        sage: [sum(1 for _ in graphs.cographs(n, as_graph=False))
        ....:  for n in range(1, 8)]
        [1, 2, 4, 10, 24, 66, 180]

    TESTS::

        sage: g = next(graphs.cographs(2, as_graph=True, immutable=False))
        sage: g.is_immutable()
        False
        sage: g = next(graphs.cographs(2, as_graph=True, immutable=True))
        sage: g.is_immutable()
        True
        sage: next(graphs.cographs(0))
        Traceback (most recent call last):
        ...
        ValueError: parameter n must be at least >= 1
    """
    if n < 1:
        raise ValueError('parameter n must be at least >= 1')
    if as_graph:
        def func(T):
            return tree_to_graph(T, immutable=immutable)
    else:
        def func(T):
            return T

    if n == 1:
        T = CoTree('J')
        B = CoTree('U')
        B.add_child(CoTree(0))
        T.add_child(B)
        yield func(T)
        return

    # Construct the minimum tree
    T = CoTree(n)
    for j in range(n):
        T.add_child(CoTree(1))

    while True:
        # T corresponds to 2 cotrees: one with 'U' root and one with 'J' root
        tree_J = CoTree(T.name)
        T.copy_tree(tree_J)
        tree_U = CoTree(T.name)
        T.copy_tree(tree_U)
        # tree_J has root 'J'
        change_label(tree_J, True, [0])
        # tree 0 has root 'U'
        change_label(tree_U, False, [0])
        tree_UU = CoTree('J')
        tree_UU.add_child(tree_U)
        yield func(tree_J)
        yield func(tree_UU)
        if not next_tree(T):
            break


def change_label(tree, status, counter):
    r"""
    Set the names of the nodes of ``tree``.

    This is a helper method to method :meth:`cographs`.

    The input ``tree`` is such that each node has as label its number of
    children.  This method changes the label of each node so that a parallel
    node is labeled 'U', a series node is labeled 'J' and a leaf node gets a
    unique number.

    INPUT:

    - ``tree`` -- the tree to relabel

    - ``status`` -- boolean; used to detect series (``True``) and parallel
      (``False``) internal nodes

    - ``counter`` -- list; the first integer of the list is used to assign a
      unique number to the leaves of the tree

    EXAMPLES::

        sage: next(graphs.cographs(4, as_graph=True)).vertices()  # indirect doctest
        [0, 1, 2, 3]
    """
    if tree.name != 1:
        tree.name = 'J' if status else 'U'
    else:
        tree.name = counter[0]
        counter[0] += 1
    for child in tree.children:
        if child is not None:
            change_label(child, not status, counter)


def tree_to_graph(tree, immutable=False):
    r"""
    Return the cograph represented by ``tree``.

    This is a helper method to method :meth:`cographs`.

    EXAMPLES::

        sage: for t in graphs.cographs(3, as_graph=True):  # indirect doctest
        ....:     print(t.edges(labels=False, sort=True))
        [(0, 1), (0, 2), (1, 2)]
        []
        [(0, 1), (0, 2)]
        [(1, 2)]
    """
    from sage.graphs.graph import Graph
    g = Graph()
    _tree_to_graph_rec(tree, g)
    return g.copy(immutable=True) if immutable else g


def _tree_to_graph_rec(tree, g):
    r"""
    Add recursively one by one the vertices and edges of ``tree`` to ``g``.

    This is a helper method to method :meth:`tree_to_graph`.

    EXAMPLES::

        sage: for t in graphs.cographs(3, as_graph=True):  # indirect doctest
        ....:     print(t.edges(labels=False, sort=True))
        [(0, 1), (0, 2), (1, 2)]
        []
        [(0, 1), (0, 2)]
        [(1, 2)]
    """
    for child in tree.children:
        _tree_to_graph_rec(child, g)
    if tree.name not in ['J', 'U']:
        tree.info = 'v'
        g.add_vertex(tree.name)
        _find_neighbors(tree, g)
        tree.reset_info()


def _find_neighbors(tree, g):
    r"""
    Identify the neighbors of node ``tree`` in ``g`` and add needed edges.

    This is a helper method to method :meth:`tree_to_graph`.

    EXAMPLES::

        sage: for t in graphs.cographs(3, as_graph=True):  # indirect doctest
        ....:     print(t.edges(labels=False, sort=True))
        [(0, 1), (0, 2), (1, 2)]
        []
        [(0, 1), (0, 2)]
        [(1, 2)]
    """
    ancestor = tree.parent
    ancestor.info = 'v'
    while ancestor is not None:
        if ancestor.name == 'J':
            for sibling in ancestor.children:
                if sibling != tree and sibling.info != 'v':
                    _add_edge(tree, sibling, g)
        elif ancestor.name == 'U':
            ancestor.info = 'v'
        ancestor = ancestor.parent


def _add_edge(u, v, g):
    r"""
    Add an edge in `g` between the nodes associated to the cotrees `u` and `v`.

    This is a helper method to method :meth:`tree_to_graph`.

    If `v` is not a leaf, then the method add edges between `u` and all leaves
    of the subtree rooted at `v`.

    The method assumes that `u` is a leaf (not tested).

    EXAMPLES::

        sage: for t in graphs.cographs(3, as_graph=True):  # indirect doctest
        ....:     print(t.edges(labels=False, sort=True))
        [(0, 1), (0, 2), (1, 2)]
        []
        [(0, 1), (0, 2)]
        [(1, 2)]
    """
    if v.name in ['J', 'U']:
        for child in v.children:
            _add_edge(u, child, g)
    else:
        g.add_edge(u.name, v.name)


# -----------------------------------------------------------------------------
# Uniform generation of cographs
#
# Implements the methods from [Stu2021]_
# -----------------------------------------------------------------------------

class _Abort(Exception):
    r"""
    Exception raised by the unlabelled sampler as soon as the tree under
    construction is known to have more leaves than requested.

    It is caught by
    :func:`~sage.graphs.cographs.random_unlabelled_cotree_shape`, which
    then starts a new attempt (rejection sampling with early abort).
    """

# -------------
# Small helpers
# -------------

def _poisson_at_least(lam, k0):
    r"""
    Return a sample of a Poisson random variable of mean ``lam`` conditioned
    on being at least ``k0``.

    The sample is obtained by inversion of the cumulative distribution
    function, which is efficient because every mean used in this module is
    smaller than `1`.

    INPUT:

    - ``lam`` -- positive real number; the mean of the Poisson law

    - ``k0`` -- integer in `\{0, 1, 2\}`; the lower bound of the conditioning

    OUTPUT: integer at least ``k0``

    EXAMPLES::

        sage: from sage.graphs.cographs import _poisson_at_least
        sage: from sage.misc.randstate import set_random_seed
        sage: set_random_seed(1)
        sage: all(_poisson_at_least(0.5, 2) >= 2 for _ in range(1000))
        True

    The empirical mean of the zero-truncated Poisson law of mean `1/2` is
    close to `\lambda / (1 - e^{-\lambda}) \approx 1.2707`::

        sage: set_random_seed(2)
        sage: m = sum(_poisson_at_least(0.5, 1) for _ in range(10**5)) / 10**5
        sage: abs(m - 0.5 / (1 - math.exp(-0.5))) < 0.01
        True

    TESTS:

    Very small means, as used for long cycles in the Pólya sampler, are
    handled without numerical trouble::

        sage: set_random_seed(0)
        sage: _poisson_at_least(1e-20, 1)
        1
        sage: set_random_seed(0)
        sage: _poisson_at_least(1e-20, 0)
        0
    """
    # Compute the probability ``tail`` = P(X >= k0) and, at the same time,
    # ``p`` = P(X = k0). The cases k0 = 1, 2 use expm1 to avoid the
    # cancellation 1 - exp(-lam) when lam is tiny.
    p = math.exp(-lam)
    for j in range(k0):
        p *= lam / (j + 1)
    if k0 == 0:
        tail = 1.0
    elif k0 == 1:
        tail = -math.expm1(-lam)
    else:
        tail = -math.expm1(-lam) - lam * math.exp(-lam)
    # Walk along the conditioned distribution until the uniform variable is
    # exhausted.
    u = random() * tail
    k = k0
    while u > p:
        u -= p
        k += 1
        p *= lam / k
        if p == 0.0:  # numerical safety: the remaining mass is negligible
            break
    return k


def to_cotree(tree, root_sign, labels=None):
    r"""
    Return the :class:`~sage.graphs.cographs.CoTree` corresponding to a tree
    shape.

    The internal nodes are labelled ``'J'`` (join, i.e. sign ``'+'``) or
    ``'U'`` (disjoint union, i.e. sign ``'-'``), alternating with the depth,
    and the leaves are labelled by the vertices, as in the cotrees produced
    by :func:`~sage.graphs.cographs.cographs`. Shared sub-tuples of ``tree``
    become distinct :class:`~sage.graphs.cographs.CoTree` nodes.

    INPUT:

    - ``tree`` -- nested tuples

    - ``root_sign`` -- ``'+'`` or ``'-'``; the sign of the root

    - ``labels`` -- list or ``None`` (default); ``labels[i]`` is the vertex
      associated with the `i`-th leaf in depth-first order, as in
      :func:`~sage.graphs.cographs.tree_to_graph`. If ``None``, the leaves
      are labelled `0, 1, \ldots, n-1`.

    OUTPUT: a :class:`~sage.graphs.cographs.CoTree`

    A single leaf is wrapped below a ``'J'`` root with one child, as
    :func:`~sage.graphs.cographs.cographs` does for its cotrees; a join with a
    single child adds no edge.

    EXAMPLES:

    The cotree of `K_1 + (K_1 \cup K_1)`, which is the third cotree listed by
    ``graphs.cographs(3, as_graph=False)``::

        sage: from sage.graphs.cographs import to_cotree
        sage: to_cotree(((), ((), ())), '+')
        [ J ( 0 ) [ U ( 1 ) ( 2 ) ] ]
        sage: to_cotree(((), ((), ())), '-')
        [ U ( 0 ) [ J ( 1 ) ( 2 ) ] ]

    Shared subtrees are expanded::

        sage: s = ((), ())
        sage: to_cotree((s, s), '-')
        [ U [ J ( 0 ) ( 1 ) ] [ J ( 2 ) ( 3 ) ] ]

    Custom labels::

        sage: to_cotree(((), ()), '+', labels=['a', 'b'])
        [ J ( a ) ( b ) ]

    TESTS::

        sage: to_cotree((), '+')
        [ J ( 0 ) ]
        sage: to_cotree(((), ()), '*')
        Traceback (most recent call last):
        ...
        ValueError: root_sign must be '+' or '-'
    """
    if root_sign not in ('+', '-'):
        raise ValueError("root_sign must be '+' or '-'")
    root_plus = (root_sign == '+')
    counter = 0

    if labels is None:
        def leaf():
            nonlocal counter
            v = counter
            counter += 1
            return CoTree(v)

    else:
        def leaf():
            nonlocal counter
            v = labels[counter]
            counter += 1
            return CoTree(v)

    if not tree:
        root = CoTree('J')
        root.add_child(leaf())
        return root

    root = CoTree('J' if root_plus else 'U')
    # Iterative depth-first traversal. Children are pushed in reverse order,
    # so they are attached to their parent, and the leaves numbered, from
    # left to right, exactly as in cotree_to_graph.
    stack = [(child, 1, root) for child in reversed(tree)]
    while stack:
        node, depth, parent = stack.pop()
        if not node:
            parent.add_child(leaf())
            continue
        plus = root_plus if depth % 2 == 0 else not root_plus
        T = CoTree('J' if plus else 'U')
        parent.add_child(T)
        stack.extend((child, depth + 1, T) for child in reversed(node))
    return root

# ---------------------------------------------------------------------------
# Labelled case (Lemma 5.1 of [Stu2021])
# ---------------------------------------------------------------------------

_LN2 = math.log(2.0)
# The exponential generating series of the trees satisfies
# T(z) = z + exp(T(z)) - 1 - T(z) (Equation (5.1)). The critical Boltzmann
# Galton--Watson tree has tau = T(rho) = ln 2 (from exp(tau) - 1 = 1) and
# offspring law P(eta = 0) = rho / tau = 2 - 1/ln 2 and
# P(eta = k) = (ln 2)^(k-1) / k! for k >= 2. Since this is 2 / ln 2 times the
# Poisson(ln 2) weights, eta conditioned on eta >= 2 is Poisson(ln 2)
# conditioned on being >= 2.
_P_LEAF_LABELLED = 2.0 - 1.0 / _LN2


def random_labelled_cotree_shape(n, seed=None):
    r"""
    Return a Galton--Watson tree with `n` leaves, following Lemma 5.1 of
    [Stu2021]_.

    The offspring distribution `\eta` is the critical law

    .. MATH::

        P(\eta = 0) = 2 - \frac{1}{\ln 2}, \qquad
        P(\eta = 1) = 0, \qquad
        P(\eta = k) = \frac{(\ln 2)^{k-1}}{k!} \quad (k \geq 2),

    and the tree is conditioned on having exactly `n` leaves. Once its
    leaves are labelled uniformly at random, it is a uniform random labelled
    rooted tree with `n` leaves whose internal nodes have outdegree at least
    `2`.

    INPUT:

    - ``n`` -- positive integer; the number of leaves

    - ``seed`` -- integer (default: ``None``); seed of the random number
      generator, for reproducibility

    OUTPUT: a tree shape as nested tuples (see the module documentation)

    ALGORITHM:

    Rejection sampling: grow independent Galton--Watson trees and keep the
    first one with exactly `n` leaves. Each pending vertex eventually
    contributes at least one leaf, so an attempt is aborted as soon as the
    number of leaves plus the number of pending vertices exceeds `n`. The
    acceptance probability is of order `n^{-3/2}` and the expected running
    time is roughly quadratic in `n`.

    EXAMPLES::

        sage: from sage.graphs.cographs import random_labelled_cotree_shape, _leaves
        sage: t = random_labelled_cotree_shape(8)
        sage: _leaves(t)
        8

    All internal nodes have at least two children::

        sage: from sage.graphs.cographs import _min_outdegree
        sage: _min_outdegree(random_labelled_cotree_shape(50))
        2

    TESTS::

        sage: random_labelled_cotree_shape(1)
        ()
        sage: random_labelled_cotree_shape(2)
        ((), ())
        sage: random_labelled_cotree_shape(0)
        Traceback (most recent call last):
        ...
        ValueError: n must be a positive integer
    """
    if n < 1:
        raise ValueError("n must be a positive integer")
    if n == 1:
        return ()
    if seed is not None:
        set_random_seed(seed)

    while True:
        # Grow the tree top-down. ``children[v]`` is () for a leaf, the list
        # of the ids of its children for an internal node, and None while v
        # is pending. Children always get larger ids than their parent.
        children = [None]
        frontier = [0]
        leaves = 0
        ok = True
        while frontier:
            # early abort: every pending vertex yields at least one leaf
            if leaves + len(frontier) > n:
                ok = False
                break
            v = frontier.pop()
            if random() < _P_LEAF_LABELLED:
                children[v] = ()
                leaves += 1
            else:
                k = _poisson_at_least(_LN2, 2)
                ids = list(range(len(children), len(children) + k))
                children.extend([None] * k)
                children[v] = ids
                frontier.extend(ids)
        if not ok or leaves != n:
            continue
        # Convert into nested tuples, from the largest id down to the root,
        # so that the children of a vertex are built before the vertex.
        built = [None] * len(children)
        for v in range(len(children) - 1, -1, -1):
            c = children[v]
            built[v] = () if c == () else tuple(built[w] for w in c)
        return built[0]


def random_labelled_cograph(n, seed=None, return_cotree=False,
                            immutable=False):
    r"""
    Return a uniform random cograph with vertex set `\{0, \ldots, n-1\}`.

    Every labelled cograph on `n` vertices is returned with the same
    probability. The number of such graphs is `1, 2, 8, 52, 472, \ldots`
    (twice OEIS :oeis:`A000311` for `n \geq 2`).

    INPUT:

    - ``n`` -- positive integer; the number of vertices

    - ``seed`` -- integer or ``None`` (default); seed of the random number
      generator, for reproducibility

    - ``return_cotree`` -- boolean (default: ``False``); whether to return the
      cotree or the graph (default)

    - ``immutable`` -- boolean (default: ``False``); whether to return an
      immutable graph. This parameter is ignored when ``return_cotree`` is
      ``True``.

    OUTPUT: a :class:`~sage.graphs.graph.Graph` or a
    :class:`~sage.graphs.cographs.CoTree`

    ALGORITHM:

    Lemma 5.1 of [Stu2021]_:

    1. draw the tree with
       :func:`~sage/graphs.cographs.random_labelled_cotree_shape`, and label
       its leaves by a uniform random permutation of `\{0, \ldots, n-1\}`;

    2. choose the sign of the root by a fair coin flip, the other signs
       alternating with the depth;

    3. apply the cotree-to-cograph bijection, with
       :func:`~sage.graphs.cographs.tree_to_graph` or
       :func:`~sage.graphs.cographs.to_cotree`

    EXAMPLES::

        sage: from sage.graphs.cographs import random_labelled_cograph
        sage: G = random_labelled_cograph(20, seed=42)
        sage: sorted(G) == list(range(20))
        True
        sage: G.is_cograph()
        True

    The cotree can be returned as well::

        sage: from sage.graphs.cographs import tree_to_graph
        sage: C = random_labelled_cograph(20, seed=42, return_cotree=True)
        sage: H = tree_to_graph(C)
        sage: G == H
        True

    TESTS::

        sage: random_labelled_cograph(0)
        Traceback (most recent call last):
        ...
        ValueError: n must be a positive integer
        sage: random_labelled_cograph(1)
        Graph on 1 vertex
        sage: random_labelled_cograph(1, immutable=True).is_immutable()
        True
        sage: random_labelled_cograph(1, return_cotree=True)
        [ J ( 0 ) ]

    .. NOTE::

        Tests for checking that the generator produces labelled cographs
        uniformly at random are in method
        ``sage.graphs.generators.generators_test.test_random_cograph``.
    """
    if seed is not None:
        set_random_seed(seed)

    tree = random_labelled_cotree_shape(n)
    labels = list(range(n))
    shuffle(labels)  # uniform labelling of the leaves
    sign = '+' if random() < 0.5 else '-'
    T = to_cotree(tree, sign, labels)
    return T if return_cotree else tree_to_graph(T, immutable=immutable)

# ---------------------------------------------------------------------------
# Unlabelled case (Section 6 of [Stu2021])
# ---------------------------------------------------------------------------

def series_reduced_tree_counts(N):
    r"""
    Return the list `[a_1, \ldots, a_N]` where `a_n` is the number of
    unlabelled rooted trees with `n` leaves whose internal nodes have
    outdegree at least `2` (OEIS :oeis:`A000669`).

    INPUT:

    - ``N`` -- positive integer

    OUTPUT: list of `N` integers

    ALGORITHM:

    The ordinary generating series `A(z) = \sum_n a_n z^n` satisfies
    Equation (6.1) of [Stu2021]_:

    .. MATH::

        A(z) = z + \mathrm{MSet}(A)(z) - 1 - A(z),
        \qquad
        \mathrm{MSet}(A)(z) = \exp\Big(\sum_{i \geq 1} A(z^i)/i\Big).

    The coefficients `b_n` of `\mathrm{MSet}(A)` satisfy the Euler transform
    recurrence `n b_n = \sum_{k=1}^n c_k b_{n-k}` with
    `c_k = \sum_{d \mid k} d a_d`. The term `k = n` contains `n a_n`, which
    contributes `a_n` to `b_n`; since `b_n = 2 a_n` for `n \geq 2`, the value
    of `b_n` computed with `a_n` temporarily set to `0` is exactly `a_n`.

    EXAMPLES::

        sage: from sage.graphs.cographs import series_reduced_tree_counts
        sage: series_reduced_tree_counts(12)
        [1, 1, 2, 5, 12, 33, 90, 261, 766, 2312, 7068, 21965]
        sage: oeis("A000669").first_terms(12)  # optional - internet                 # needs sage.modules
        (1, 1, 2, 5, 12, 33, 90, 261, 766, 2312, 7068, 21965)

    The number of unlabelled cographs with `n \geq 2` vertices is `2 a_n`::

        sage: [2 * a for a in series_reduced_tree_counts(8)[1:]]
        [2, 4, 10, 24, 66, 180, 522]

    TESTS::

        sage: series_reduced_tree_counts(1)
        [1]
    """
    a = [0] * (N + 1)  # a[n]: trees with n leaves
    b = [0] * (N + 1)  # b[n]: coefficients of MSet(A)
    c = [0] * (N + 1)  # c[k] = sum_{d | k} d * a[d]
    b[0] = 1
    a[1] = 1
    if N >= 1:
        c[1] = 1
        b[1] = 1
    for n in range(2, N + 1):
        # c[n] without the contribution n * a[n], which is still unknown
        c[n] = sum(d * a[d] for d in range(1, n) if n % d == 0)
        rest = sum(c[k] * b[n - k] for k in range(1, n + 1))
        assert rest % n == 0
        a[n] = rest // n
        c[n] += n * a[n]
        b[n] = 2 * a[n]
    return a[1:]


# Coefficients used to evaluate A(y) for small y (y <= rho^2 ~ 0.079): the
# terms a_n y^n decay like (y / rho)^n <= 0.28^n, so 120 terms are plenty.
_NCOEF = 120
_COEFS = series_reduced_tree_counts(_NCOEF)


def _A_series(y):
    r"""
    Return `A(y)` computed from its power series.

    This is accurate to machine precision for `0 \leq y \leq \rho^2`; it must
    not be used for `y` close to `\rho`, where the series converges slowly.

    EXAMPLES::

        sage: from sage.graphs.cographs import _A_series, RHO
        sage: _A_series(0.0) == 0.0
        True
        sage: abs(_A_series(0.01) - (0.01 + 0.01**2 + 2 * 0.01**3)) < 1e-7
        True
    """
    s = 0.0
    p = y
    for a in _COEFS:
        s += a * p
        p *= y
        if p < 1e-300:
            break
    return s


def _log_C(x):
    r"""
    Return `\sum_{i \geq 2} A(x^i)/i`, the logarithm of the factor
    `\exp(\sum_{i \geq 2} A(z^i)/i)` in Equation (6.2) of [Stu2021]_.

    Terms with `x^i < 10^{-22}` are neglected.

    EXAMPLES::

        sage: from sage.graphs.cographs import _log_C, RHO
        sage: round(_log_C(RHO), 10)
        0.0527308471
    """
    s = 0.0
    i = 2
    y = x * x
    while True:
        if y < 1e-22:
            return s
        s += _A_series(y) / i
        i += 1
        y *= x


def _solve_rho():
    r"""
    Return the radius of convergence `\rho` of `A(z)`.

    By Proposition 6.1 of [Stu2021]_, `\rho` is characterised by
    `E_y(\rho, A(\rho)) = 1`, i.e. `\exp(A(\rho)) C(\rho) = 2` with
    `C(\rho) = \exp(\sum_{i \geq 2} A(\rho^i)/i)`. Plugging this into
    Equation (6.1) gives `A(\rho) = (1 + \rho)/2`, hence `\rho` is the root of

    .. MATH::

        \frac{1 + \rho}{2} = \ln 2 - \sum_{i \geq 2} \frac{A(\rho^i)}{i},

    which only involves `A` at points `\rho^i \leq \rho^2` where its series
    converges fast. The root is found by bisection.

    EXAMPLES::

        sage: from sage.graphs.cographs import _solve_rho
        sage: round(1 / _solve_rho(), 10)  # growth constant of A000669
        3.5608393095
    """
    def f(r):
        return (1.0 + r) / 2.0 - (_LN2 - _log_C(r))

    lo, hi = 0.2, 0.35  # f(lo) < 0 < f(hi)
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


# The radius of convergence of `A(z)`, approximately `0.2808326669842`.
RHO = _solve_rho()
# The value `A(\rho) = (1 + \rho)/2`, approximately `0.6404163334921`.
A_RHO = (1.0 + RHO) / 2.0

# Table _A_POW[m] = A(rho^m) for m = 1, ..., _MMAX, beyond which A(rho^m) is
# replaced by its leading term rho^m (the error is below 10^-44).
_TRUNC = 1e-22
_A_POW = [None, A_RHO]
while RHO ** len(_A_POW) >= _TRUNC:
    _A_POW.append(_A_series(RHO ** len(_A_POW)))
_MMAX = len(_A_POW) - 1


def _A_of(m):
    r"""
    Return `A(\rho^m)` for a positive integer `m`.

    EXAMPLES::

        sage: from sage.graphs.cographs import _A_of, A_RHO, RHO
        sage: _A_of(1) == A_RHO
        True
        sage: _A_of(100) == RHO**100
        True
    """
    return _A_POW[m] if m <= _MMAX else RHO ** m


def _gamma_A(m, budget):
    r"""
    Return a random tree drawn by the Boltzmann sampler `\Gamma A(\rho^m)`
    for the class `A = Z + \mathrm{MSet}_{\geq 2}(A)`.

    A tree `T` is returned with probability `x^{\ell(T)} / A(x)`, where
    `x = \rho^m` and `\ell(T)` is the number of leaves of `T`
    (Equation 6.15 of [Stu2021]_).

    INPUT:

    - ``m`` -- positive integer; the sampler works at `x = \rho^m`

    - ``budget`` -- list ``[produced, n]``; ``produced`` is incremented by the
      number of leaves created. The exception :class:`_Abort` is raised as
      soon as it exceeds ``n``.

    OUTPUT: a tree shape as nested tuples, whose identical copies of a
    subtree are shared

    ALGORITHM:

    With probability `x / A(x)` return a leaf. Otherwise draw a multiset of
    at least two trees using the Pólya--Boltzmann rule of [BFKV2011]_: for
    each cycle length `i \geq 1`, draw `k_i \sim \mathrm{Poisson}(A(x^i)/i)`
    and, for each of these `k_i` cycles, draw one tree with
    `\Gamma A(x^i)` and take it `i` times; the multiset has
    `\sum_i i k_i` elements. This is the same as drawing the random
    permutation `\gamma` of step 2 of the proof of Lemma 6.2.

    The conditioning on `\sum_i i k_i \geq 2` is done exactly, without
    rejection: either some `k_i` with `i \geq 2` is positive (and then `k_1`
    is unconstrained), or all of them vanish and `k_1 \geq 2`. In the first
    case, the smallest `j \geq 2` with `k_j > 0` is drawn first. This keeps
    the cost bounded even at points `x = \rho^m` with `m` large, where a
    naive rejection would almost always fail.

    Cycle lengths `i` with `x^i < 10^{-22}` are ignored, so the law is
    exact up to an error of this order.

    EXAMPLES::

        sage: from sage.graphs.cographs import _gamma_A, _leaves, _Abort, RHO
        sage: while True:
        ....:     budget = [0, 1000]
        ....:     try:
        ....:         t = _gamma_A(1, budget)
        ....:         break
        ....:     except _Abort:
        ....:         pass
        sage: _leaves(t) == budget[0]
        True

    At `x = \rho`, the root is a leaf with probability
    `\rho / A(\rho) = 2\rho / (1 + \rho) \approx 0.4385`. Otherwise the tree
    has at least two leaves, so with a budget of one leaf the sampler aborts
    exactly when the root is not a leaf::

        sage: # long time
        sage: N = 20000
        sage: leaf = 0
        sage: for _ in range(N):
        ....:     try:
        ....:         _ = _gamma_A(1, [0, 1])
        ....:         leaf += 1
        ....:     except _Abort:
        ....:         pass
        sage: abs(leaf / N - 2 * RHO / (1 + RHO)) < 0.015
        True

    TESTS:

    The budget is enforced::

        sage: set_random_seed(0)
        sage: aborted = 0
        sage: for _ in range(200):
        ....:     try:
        ....:         _ = _gamma_A(1, [0, 1])
        ....:     except _Abort:
        ....:         aborted += 1
        sage: 0 < aborted < 200
        True
    """
    Ax = _A_of(m)
    x = RHO ** m
    # The "Z" alternative of the specification: a single leaf.
    if random() * Ax < x:
        budget[0] += 1
        if budget[0] > budget[1]:
            raise _Abort
        return ()
    # The "MSet_{>=2}(A)" alternative. lams[i-1] = A(x^i) / i is the mean of
    # the number of cycles of length i.
    lams = []
    i = 1
    while True:
        if m * i > _MMAX and RHO ** (m * i) < _TRUNC:
            break
        lams.append(_A_of(m * i) / i)
        i += 1
    lam1 = lams[0]
    rest = lams[1:]
    s_rest = sum(rest)
    # Weights of the two disjoint cases making up {sum_i i k_i >= 2}:
    #   w1 = P(some k_i > 0 for i >= 2),
    #   w2 = P(k_i = 0 for all i >= 2) * P(k_1 >= 2).
    w1 = -math.expm1(-s_rest)
    w2 = math.exp(-s_rest) * (-math.expm1(-lam1) - lam1 * math.exp(-lam1))
    ks = [0] * len(lams)
    if random() * (w1 + w2) < w1:
        # Case 1. The smallest j >= 2 with k_j > 0 has probability
        # proportional to exp(-sum_{2 <= i < j} lam_i) * (1 - exp(-lam_j)).
        u = random() * w1
        acc_log = 0.0
        j = len(rest) - 1
        for t, lam in enumerate(rest):
            p = math.exp(-acc_log) * (-math.expm1(-lam))
            if u < p:
                j = t
                break
            u -= p
            acc_log += lam
        ks[j + 1] = _poisson_at_least(rest[j], 1)
        # later cycle lengths and fixed points are unconstrained
        for t in range(j + 1, len(rest)):
            ks[t + 1] = _poisson_at_least(rest[t], 0)
        ks[0] = _poisson_at_least(lam1, 0)
    else:
        # Case 2: only fixed points, at least two of them.
        ks[0] = _poisson_at_least(lam1, 2)
    children = []
    for idx, k in enumerate(ks):
        cyc = idx + 1
        for _ in range(k):
            # One tree drawn at x^cyc, repeated cyc times (a cycle of length
            # cyc of the permutation gamma). The recursive call has counted
            # its leaves once; account for the cyc - 1 other copies.
            before = budget[0]
            sub = _gamma_A(m * cyc, budget)
            budget[0] += (budget[0] - before) * (cyc - 1)
            if budget[0] > budget[1]:
                raise _Abort
            children.extend([sub] * cyc)
    # The order of the children is irrelevant for the unlabelled tree; it is
    # shuffled so that the drawing of the cograph does not depend on it.
    shuffle(children)
    return tuple(children)


def random_unlabelled_cotree_shape(n, seed=None):
    r"""
    Return a uniform random unlabelled rooted tree with `n` leaves whose
    internal nodes have outdegree at least `2`.

    This is the random Pólya tree `A_n` of Section 6 of [Stu2021]_: each of
    the `a_n` (OEIS :oeis:`A000669`) isomorphism classes of such trees is
    returned with the same probability.

    INPUT:

    - ``n`` -- positive integer; the number of leaves

    - ``seed`` -- integer or ``None`` (default); seed of the random number
      generator, for reproducibility

    OUTPUT: a tree shape as nested tuples (see the module documentation)

    ALGORITHM:

    Run the critical Boltzmann sampler `\Gamma A(\rho)` (see
    :func:`_gamma_A`) until it produces a tree with exactly `n` leaves.
    Since the Boltzmann distribution is uniform on trees with a given number
    of leaves, the output is uniform. An attempt is aborted as soon as it
    exceeds `n` leaves. The acceptance probability is of order `n^{-3/2}`.

    EXAMPLES::

        sage: from sage.graphs.cographs import random_unlabelled_cotree_shape, _leaves
        sage: t = random_unlabelled_cotree_shape(15)
        sage: _leaves(t)
        15

    TESTS::

        sage: random_unlabelled_cotree_shape(1)
        ()
        sage: random_unlabelled_cotree_shape(-1)
        Traceback (most recent call last):
        ...
        ValueError: n must be a positive integer

    .. NOTE::

        Tests for checking this method produces unlabelled cotrees
        uniformly at random are in method
        ``sage.graphs.generators.generators_test.test_random_cograph``.
    """
    if n < 1:
        raise ValueError("n must be a positive integer")
    if seed is not None:
        set_random_seed(seed)

    # The recursion depth of _gamma_A is the height of the tree, which is of
    # order sqrt(n) for accepted trees but can be larger in aborted attempts.
    old = sys.getrecursionlimit()
    sys.setrecursionlimit(max(old, 20000 + 50 * n))
    try:
        while True:
            budget = [0, n]
            try:
                t = _gamma_A(1, budget)
            except _Abort:
                continue
            if budget[0] == n:
                return t
    finally:
        sys.setrecursionlimit(old)


def random_unlabelled_cograph(n, seed=None, return_cotree=False,
                              immutable=False):
    r"""
    Return a uniform random unlabelled cograph with `n` vertices.

    Each isomorphism class of cographs with `n` vertices is obtained with the
    same probability. The number of such classes is
    `1, 2, 4, 10, 24, 66, \ldots` (twice OEIS :oeis:`A000669` for
    `n \geq 2`). The returned graph has vertex set `\{0, \ldots, n-1\}`, but
    only its isomorphism class is meaningful.

    INPUT:

    - ``n`` -- positive integer; the number of vertices

    - ``seed`` -- integer or ``None`` (default); seed of the random number
      generator, for reproducibility

    - ``return_cotree`` -- boolean (default: ``False``); whether to also
      return the cotree

    - ``immutable`` -- boolean (default: ``False``); whether to return an
      immutable graph

    OUTPUT: a :class:`~sage.graphs.graph.Graph` or a
    :class:`~sage.graphs.cographs.CoTree`

    ALGORITHM:

    Section 6.2 of [Stu2021]_: draw the tree `A_n` with
    :func:`~sage.graphs.cographs.random_unlabelled_cotree_shape`, choose the
    sign of the root by a fair coin flip, and apply the cotree-to-cograph
    bijection (:func:`~sage.graphs.cographs.cotree_to_graph`).
    Unlabelled cographs with `n \geq 2` vertices are in `2 : 1` correspondence
    with unlabelled trees with `n` leaves, so the result is uniform.

    EXAMPLES::

        sage: from sage.graphs.cographs import random_unlabelled_cograph
        sage: G = random_unlabelled_cograph(12)
        sage: G.order()
        12

    The cotree can be returned as well::

        sage: from sage.graphs.cographs import tree_to_graph
        sage: C = random_unlabelled_cograph(25, return_cotree=True)
        sage: H = tree_to_graph(C)
        sage: H.order(), H.is_cograph()
        (25, True)

    TESTS::

        sage: random_unlabelled_cograph(0)
        Traceback (most recent call last):
        ...
        ValueError: n must be a positive integer
        sage: random_unlabelled_cograph(1)
        Graph on 1 vertex
        sage: random_unlabelled_cograph(1, immutable=True).is_immutable()
        True
        sage: random_unlabelled_cograph(1, return_cotree=True)
        [ J ( 0 ) ]

    .. NOTE::

        Tests for checking that the generator produces unlabelled cographs
        uniformly at random are in method
        ``sage.graphs.generators.generators_test.test_random_cograph``.
    """
    if seed is not None:
        set_random_seed(seed)

    tree = random_unlabelled_cotree_shape(n)
    sign = '+' if random() < 0.5 else '-'
    T = to_cotree(tree, sign, None)
    return T if return_cotree else tree_to_graph(T, immutable=immutable)


def RandomCograph(n, labelled=True, seed=None, return_cotree=False,
                  immutable=False):
    r"""
    Return a uniform random cograph with `n` vertices.

    This is a front end to
    :func:`~sage.graphs.cographs.random_labelled_cograph` and
    :func:`~sage.graphs.cographs.random_unlabelled_cograph`.

    When ``labelled`` is ``True``, every labelled cograph on `n` vertices is
    returned with the same probability. The number of such graphs is
    `1, 2, 8, 52, 472, \ldots` (twice OEIS :oeis:`A000311` for `n \geq 2`).

    When ``labelled`` is ``False``, each isomorphism class of cographs with `n`
    vertices is obtained with the same probability. The number of such classes
    is `1, 2, 4, 10, 24, 66, \ldots` (twice OEIS :oeis:`A000669` for
    `n \geq 2`). The returned graph has vertex set `\{0, \ldots, n-1\}`, but
    only its isomorphism class is meaningful.

    INPUT:

    - ``n`` -- positive integer; the number of vertices

    - ``labelled`` -- boolean (default: ``True``); if ``True``, the graph is
      uniform among the cographs on the vertex set `\{0, \ldots, n-1\}`;
      otherwise its isomorphism class is uniform among the unlabelled
      cographs with `n` vertices

    - ``seed`` -- integer or ``None`` (default); seed of the random number
      generator. If ``None``, Sage's global random state is used.

    - ``return_cotree`` -- boolean (default: ``False``); whether to return the
      cotree or the graph (default)

    - ``immutable`` -- boolean (default: ``False``); whether to return an
      immutable graph. This parameter is ignored when ``return_cotree`` is
      ``True``.

    OUTPUT: a :class:`~sage.graphs.graph.Graph` or a
    :class:`~sage.graphs.cographs.CoTree`

    The two models differ: for instance, the uniform labelled cograph on `3`
    vertices is the path `P_3` with probability `3/8`, while the uniform
    unlabelled one is `P_3` with probability `1/4`.

    EXAMPLES::

        sage: from sage.graphs.cographs import RandomCograph
        sage: G = RandomCograph(30)
        sage: G.order(), G.is_cograph()
        (30, True)
        sage: G = RandomCograph(30, labelled=False, immutable=True)
        sage: G.is_immutable(), G.is_cograph()
        (True, True)

    Reproducibility::

        sage: seed = randint(1, 2**32)
        sage: RandomCograph(15, seed=seed) == RandomCograph(15, seed=seed)
        True
        sage: G = RandomCograph(15, labelled=False, seed=seed)
        sage: H = RandomCograph(15, labelled=False, seed=seed)
        sage: G == H
        True

    TESTS::

        sage: RandomCograph(0)
        Traceback (most recent call last):
        ...
        ValueError: n must be a positive integer
        sage: RandomCograph(1)
        Graph on 1 vertex
        sage: RandomCograph(1, immutable=True).is_immutable()
        True
        sage: RandomCograph(1, return_cotree=True)
        [ J ( 0 ) ]

    .. NOTE::

        Tests for checking that the generator produces (un)labelled cographs
        uniformly at random are in method
        ``sage.graphs.generators.generators_test.test_random_cograph``.
    """
    sampler = random_labelled_cograph if labelled else random_unlabelled_cograph
    return sampler(n, seed=seed, return_cotree=return_cotree, immutable=immutable)

# ---------------------------------------------------------------------------
# Helpers for tests
# ---------------------------------------------------------------------------

def _leaves(tree):
    r"""
    Return the number of leaves of a tree shape.

    EXAMPLES::

        sage: from sage.graphs.cographs import _leaves
        sage: _leaves(())
        1
        sage: _leaves(((), ((), ()), ()))
        4
    """
    count, stack = 0, [tree]
    while stack:
        t = stack.pop()
        if t:
            stack.extend(t)
        else:
            count += 1
    return count


def _min_outdegree(tree):
    r"""
    Return the minimum outdegree of the internal nodes of a tree shape, or
    ``None`` if the tree is a single leaf.

    EXAMPLES::

        sage: from sage.graphs.cographs import _min_outdegree
        sage: _min_outdegree(((), ((), (), ())))
        2
        sage: _min_outdegree(()) is None
        True
    """
    best, stack = None, [tree]
    while stack:
        t = stack.pop()
        if t:
            best = len(t) if best is None else min(best, len(t))
            stack.extend(t)
    return best


def _canonical(tree):
    r"""
    Return a canonical form of a tree shape, viewed as an unordered tree.

    Two tree shapes are isomorphic as rooted unordered trees if and only if
    their canonical forms are equal.

    EXAMPLES::

        sage: from sage.graphs.cographs import _canonical
        sage: _canonical(((), ((), ()))) == _canonical((((), ()), ()))
        True
        sage: _canonical(((), (), ())) == _canonical(((), ((), ())))
        False
    """
    return tuple(sorted(_canonical(c) for c in tree))
