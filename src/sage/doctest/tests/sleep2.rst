Test raising slow doctest warning (cputime instead of walltime is checked so we need busy loop)::

    sage: t = cputime()
    sage: while cputime(t) < 2: pass
