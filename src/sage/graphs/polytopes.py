r"""
Polytopes associated with graphs

This file gathers various ways to associate a polyhedron with a graph.

The first implemented function is the quantum Clebsch-Gordan polytope,
associated with trivalent graphs, possibly with vertices colored by
`\{-1,+1\}`.

REFERENCES:

- [BGM2026]_

@misc{BGM2026,
      title={Can one hear the shape of a lattice random walk?},
      author={Pieter Belmans and Sergey Galkin and Swarnava Mukhopadhyay},
      year={2026},
      eprint={2610.08348},
      archivePrefix={arXiv},
      primaryClass={math.PR},
      url={https://arxiv.org/abs/2610.08348},
}
"""


def quantum_clebsch_gordan_polytope(self, coloring=None):
    r"""
    Return the quantum Clebsch-Gordan polytope of the graph.

    The input graph must be trivalent.

    INPUT:

    - ``coloring`` -- optional, either a list of colors `\{-1,+1\}`
      in the same order as vertices or a dictionary {vertex: color}

    OUTPUT:

    a polyhedron, with center at zero

    REFERENCES:

    - [BGM2026]_

    EXAMPLES::

        sage: G = graphs.CompleteGraph(4)
        sage: Q = G.quantum_clebsch_gordan_polytope(); Q
        A 6-dimensional polyhedron in ZZ^6 defined as the convex hull
        of 16 vertices
        sage: Q.center()
        (0, 0, 0, 0, 0, 0)

    The same with a coloring::

        sage: Q = G.quantum_clebsch_gordan_polytope([-1,1,1,-1]); Q
        A 6-dimensional polyhedron in ZZ^6 defined as the convex hull
        of 16 vertices
        sage: Q = G.quantum_clebsch_gordan_polytope({0:1,1:-1,2:1,3:-1}); Q
        A 6-dimensional polyhedron in ZZ^6 defined as the convex hull
        of 16 vertices

    An example with multiple edges::

        sage: G = Graph([(0,1,'a'),(0,1,'b'),(0,1,'c')], multiedges=True)
        sage: G.quantum_clebsch_gordan_polytope()
        A 3-dimensional polyhedron in ZZ^3 defined as the convex hull
        of 4 vertices

    TESTS::

        sage: G = graphs.CycleGraph(4)
        sage: G.quantum_clebsch_gordan_polytope()
        Traceback (most recent call last):
        ...
        ValueError: input must be trivalent
    """
    from sage.geometry.polyhedron.constructor import Polyhedron
    from sage.modules.free_module import FreeModule
    from sage.rings.integer_ring import ZZ

    if not self.is_regular(3):
        raise ValueError("input must be trivalent")
    use_labels = self.has_multiple_edges()

    if coloring is None:
        colors = dict.fromkeys(self, 0)
    elif isinstance(coloring, dict):
        colors = {v: 0 if c == 1 else 1 for v, c in coloring.items()}
    else:  # list or tuple of colors
        colors = {v: 0 if c == 1 else 1 for v, c in zip(self, coloring)}

    signs = [[(u, v, u * v) for u in (-1, 1) for v in (-1, 1)],
              [(u, v, - u * v) for u in (-1, 1) for v in (-1, 1)]]
    edges = {ed: i for i, ed in enumerate(self.edges(labels=use_labels))}
    table = ((vertex,
              [edges[ab]
               for ab in self.edges_incident(vertex, labels=use_labels)])
             for vertex in self)
    space = FreeModule(ZZ, len(edges))
    points = [space.sum_of_terms(zip(triplet, sigma))
              for v, triplet in table for sigma in signs[colors[v]]]
    return Polyhedron(points)
