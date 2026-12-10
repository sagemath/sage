r"""
Solution of polynomial systems using msolve

`msolve <https://msolve.lip6.fr/>`_ is a multivariate polynomial system solver
based on Gröbner bases.

This module provide implementations of some operations on polynomial ideals
based on msolve.

It additionally provides a function for computing sample points
per connected components of semi-algebraic sets defined by a single inequality
or inequation. Note that it does not guarantee uniqueness; in particular, there
can be multiple points in the output belonging to the same connected component.
See [BGS2026]_ for a detailed explanation of the algorithm.

Note that the :ref:`optional package msolve <spkg_msolve>` must be installed.

.. SEEALSO::

    - ``sage.features.msolve``
    - :mod:`sage.rings.polynomial.multi_polynomial_ideal`

AUTHORS:

- Marc Mezzarobba (2022) -- initial version
- Edern Gillot (2026) -- sample points per connected components of semi-algebraic sets
"""

# ****************************************************************************
#       Copyright (C) 2022 Marc Mezzarobba
#                     2026 Edern Gillot
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#                  https://www.gnu.org/licenses/
# ****************************************************************************

import os
import re
import sys
import codecs
import tempfile
import subprocess

import sage.structure.proof.proof

from sage.features.msolve import msolve
from sage.misc.converting_dict import KeyConvertingDict
from sage.misc.sage_eval import sage_eval
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.rings.finite_rings.finite_field_base import FiniteField
from sage.rings.infinity import Infinity
from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ
from sage.rings.real_arb import RealBallField
from sage.rings.real_double import RealDoubleField_class
from sage.rings.real_mpfr import RealField_class
from sage.rings.real_mpfi import RealIntervalField_class, RealIntervalField
from sage.structure.sequence import Sequence
from sage.modules.free_module_element import vector
from sage.matrix.constructor import matrix
from sage.rings.polynomial.polydict import ETuple
from sage.rings.polynomial.multi_polynomial_ring_base import MPolynomialRing_base


def _run_msolve(ideal, options):
    r"""
    Internal utility function
    """

    base = ideal.base_ring()
    if not (base is QQ or isinstance(base, FiniteField) and
            base.is_prime_field() and base.characteristic() < 2**31):
        raise NotImplementedError(f"unsupported base field: {base}")

    # Run msolve

    drlpolring = ideal.ring().change_ring(order='degrevlex')
    polys = ideal.change_ring(drlpolring).gens()
    with tempfile.NamedTemporaryFile(mode='w',
                                     encoding='ascii',
                                     delete_on_close=False) as msolve_in:
        print(",".join(drlpolring.variable_names()), file=msolve_in)
        print(base.characteristic(), file=msolve_in)
        print(*(pol._repr_().replace(" ", "") for pol in polys),
                sep=',\n', file=msolve_in)
        msolve_in.close()
        command = [msolve().absolute_filename(), "-f", msolve_in.name] + options
        msolve_out = subprocess.run(command, capture_output=True, text=True,
                                    check=False)
        msolve_out.check_returncode()

    return msolve_out.stdout


def groebner_basis_degrevlex(ideal, proof=True):
    r"""
    Compute a degrevlex Gröbner basis using msolve

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import groebner_basis_degrevlex

        sage: R.<a,b,c> = PolynomialRing(GF(101), 3, order='lex')
        sage: I = sage.rings.ideal.Katsura(R,3)
        sage: gb = groebner_basis_degrevlex(I); gb # optional - msolve
        [a + 2*b + 2*c - 1, b*c - 19*c^2 + 10*b + 40*c,
        b^2 - 41*c^2 + 20*b - 20*c, c^3 + 28*c^2 - 37*b + 13*c]
        sage: gb.universe() is R # optional - msolve
        False
        sage: gb.universe().term_order() # optional - msolve
        Degree reverse lexicographic term order
        sage: ideal(gb).transformed_basis(other_ring=R) # optional - msolve
        [c^4 + 38*c^3 - 6*c^2 - 6*c, 30*c^3 + 32*c^2 + b - 14*c,
        a + 2*b + 2*c - 1]

    Gröbner bases over the rationals require `proof=False`::

        sage: R.<x, y> = PolynomialRing(QQ, 2)
        sage: I = Ideal([ x*y - 1, (x-2)^2 + (y-1)^2 - 1])
        sage: I.groebner_basis(algorithm='msolve') # optional - msolve
        Traceback (most recent call last):
        ...
        ValueError: msolve relies on heuristics; please use proof=False
        sage: I.groebner_basis(algorithm='msolve', proof=False) # optional - msolve
        [x*y - 1, x^2 + y^2 - 4*x - 2*y + 4, y^3 - 2*y^2 + x + 4*y - 4]

    TESTS::

        sage: R.<foo, bar> = PolynomialRing(GF(536870909), 2)
        sage: I = Ideal([ foo^2 - 1, bar^2 - 1 ])
        sage: I.groebner_basis(algorithm='msolve') # optional - msolve
        [bar^2 - 1, foo^2 - 1]
    """

    if ideal.base_ring() is QQ and sage.structure.proof.proof.get_flag(proof, "polynomial"):
        raise ValueError("msolve relies on heuristics; please use proof=False")

    drlpolring = ideal.ring().change_ring(order='degrevlex')
    msolve_out = _run_msolve(ideal, ["-g", "2"])
    gbasis = sage_eval(msolve_out[:-2], locals=drlpolring.gens_dict())
    return Sequence(gbasis)


def variety(ideal, ring, *, proof=True):
    r"""
    Compute the variety of a zero-dimensional ideal using msolve.

    Part of the initial implementation was loosely based on the example
    interfaces available as part of msolve, with the authors' permission.

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import variety
        sage: p = 536870909
        sage: R.<x, y> = PolynomialRing(GF(p), 2, order='lex')
        sage: I = Ideal([ x*y - 1, (x-2)^2 + (y-1)^2 - 1])
        sage: sorted(variety(I, GF(p^2), proof=False), key=lambda d: str(sorted(d.items()))) # optional - msolve
        [{y: 1, x: 1},
         {y: 232449571*z2 + 402714189, x: 254228855*z2 + 114981228},
         {y: 304421338*z2 + 197081624, x: 282642054*z2 + 154363985},
         {y: 473946006, x: 267525699}]

    TESTS::

        sage: p = 536870909
        sage: R.<x, y> = PolynomialRing(GF(p), 2, order='lex')
        sage: I = Ideal([ x*y - 1, (x-2)^2 + (y-1)^2 - 1])

        sage: sorted(I.variety(algorithm='msolve', proof=False), key=lambda d: str(sorted(d.items()))) # optional - msolve
        [{y: 1, x: 1}, {y: 473946006, x: 267525699}]

        sage: K.<a> = GF(p^2)
        sage: sorted(I.variety(K, algorithm='msolve', proof=False), key=lambda d: str(sorted(d.items()))) # optional - msolve
        [{y: 1, x: 1},
         {y: 26575196*a + 44750050, x: 418120060*a + 75297182},
         {y: 473946006, x: 267525699},
         {y: 510295713*a + 18174854, x: 118750849*a + 194048031}]

        sage: R.<x, y> = PolynomialRing(GF(2147483659), 2, order='lex')
        sage: ideal([x, y]).variety(algorithm='msolve', proof=False)
        Traceback (most recent call last):
        ...
        NotImplementedError: unsupported base field: Finite Field of size 2147483659

        sage: R.<x, y> = PolynomialRing(QQ, 2, order='lex')
        sage: I = Ideal([ x*y - 1, (x-2)^2 + (y-1)^2 - 1])

        sage: I.variety(algorithm='msolve', proof=False) # optional - msolve
        [{y: 1, x: 1}]
        sage: I.variety(RealField(100), algorithm='msolve', proof=False) # optional - msolve
        [{y: 0.36110308052864737763464656216, x: 2.7692923542386314152404094643},
         {y: 1.0000000000000000000000000000, x: 1.0000000000000000000000000000}]
        sage: I.variety(RealIntervalField(100), algorithm='msolve', proof=False) # optional - msolve
        [{y: 0.361103080528647377634646562159?, x: 2.76929235423863141524040946434?},
         {y: 1, x: 1}]
        sage: I.variety(RBF, algorithm='msolve', proof=False) # optional - msolve
        [{y: [0.361103080528647 +/- 4.53e-16], x: [2.76929235423863 +/- 2.08e-15]},
         {y: 1.000000000000000, x: 1.000000000000000}]
        sage: I.variety(RDF, algorithm='msolve', proof=False) # optional - msolve
        [{y: 0.36110308052864737, x: 2.7692923542386314}, {y: 1.0, x: 1.0}]
        sage: I.variety(AA, algorithm='msolve', proof=False) # optional - msolve
        [{y: 0.3611030805286474?, x: 2.769292354238632?},
         {y: 1.000000000000000?, x: 1.000000000000000?}]
        sage: I.variety(QQbar, algorithm='msolve', proof=False) # optional - msolve
        [{y: 0.3611030805286474?, x: 2.769292354238632?},
         {y: 1, x: 1},
         {y: 0.3194484597356763? - 1.633170240915238?*I, x: 0.11535382288068429? + 0.5897428050222055?*I},
         {y: 0.3194484597356763? + 1.633170240915238?*I, x: 0.11535382288068429? - 0.5897428050222055?*I}]
        sage: I.variety(ComplexField(100))
        [{y: 1.0000000000000000000000000000, x: 1.0000000000000000000000000000},
         {y: 0.36110308052864737763464656216, x: 2.7692923542386314152404094643},
         {y: 0.31944845973567631118267671892 - 1.6331702409152376561188467320*I, x: 0.11535382288068429237979526783 + 0.58974280502220550164728074602*I},
         {y: 0.31944845973567631118267671892 + 1.6331702409152376561188467320*I, x: 0.11535382288068429237979526783 - 0.58974280502220550164728074602*I}]

        sage: Ideal(x^2 + y^2 - 1, x - y).variety(RBF, algorithm='msolve', proof=False) # optional - msolve
        [{y: [-0.707106781186547 +/- 6.29e-16], x: [-0.707106781186547 +/- 6.29e-16]},
         {y: [0.707106781186547 +/- 6.29e-16], x: [0.707106781186547 +/- 6.29e-16]}]
        sage: sorted(Ideal(x^2 - 1, y^2 - 1).variety(QQ, algorithm='msolve', proof=False), key=lambda d: str(sorted(d.items()))) # optional - msolve
        [{y: -1, x: -1}, {y: -1, x: 1}, {y: 1, x: -1}, {y: 1, x: 1}]
        sage: Ideal(x^2-1, y^2-2).variety(CC, algorithm='msolve', proof=False) # optional - msolve
        [{y: 1.41421356237310, x: 1.00000000000000},
         {y: 1.41421356237309, x: -1.00000000000000},
         {y: -1.41421356237309, x: 1.00000000000000},
         {y: -1.41421356237310, x: -1.00000000000000}]

        sage: Ideal([x, y, x + y]).variety(algorithm='msolve', proof=False) # optional - msolve
        [{y: 0, x: 0}]

        sage: Ideal([x, y, x + y - 1]).variety(algorithm='msolve', proof=False) # optional - msolve
        []
        sage: Ideal([x, y, x + y - 1]).variety(RR, algorithm='msolve', proof=False) # optional - msolve
        []

        sage: Ideal([x*y - 1]).variety(QQbar, algorithm='msolve', proof=False) # optional - msolve
        Traceback (most recent call last):
        ...
        ValueError: positive-dimensional ideal

        sage: R.<x, y> = PolynomialRing(RR, 2, order='lex')
        sage: Ideal(x, y).variety(algorithm='msolve', proof=False)
        Traceback (most recent call last):
        ...
        NotImplementedError: unsupported base field: Real Field with 53 bits of precision

        sage: R.<x, y> = PolynomialRing(QQ, 2, order='lex')
        sage: Ideal(x, y).variety(ZZ, algorithm='msolve', proof=False)
        Traceback (most recent call last):
        ...
        ValueError: no coercion from base field Rational Field to output ring Integer Ring
    """

    proof = sage.structure.proof.proof.get_flag(proof, "polynomial")
    if proof:
        raise ValueError("msolve relies on heuristics; please use proof=False")

    base = ideal.base_ring()
    if ring is None:
        ring = base
    if not ring.has_coerce_map_from(base):
        raise ValueError(
            f"no coercion from base field {base} to output ring {ring}")

    if isinstance(ring, (RealIntervalField_class, RealBallField,
                         RealField_class, RealDoubleField_class)):
        parameterization = False
        options = ["-p", str(ring.precision())]
    else:
        parameterization = True
        options = ["-P", "1"]

    msolve_out = _run_msolve(ideal, options)

    # Interpret output

    try:
        data = sage_eval(msolve_out[:-2])
    except SyntaxError:
        raise NotImplementedError(f"unsupported msolve output format: {data}")

    dim = data[0]
    if dim == -1:
        return []
    if dim > 0:
        raise ValueError("positive-dimensional ideal")
    else:
        assert dim.is_zero()

    out_ring = ideal.ring().change_ring(ring)

    if parameterization:

        def to_poly(p, d=1, *, upol=PolynomialRing(base, 't')):
            assert len(p[1]) == p[0] + 1 or p == [-1, [0]]
            return upol(p[1])/d

        try:
            char, nvars, deg, vars, _, [one, [elim, den, param]] = data[1]
        except (IndexError, ValueError):
            raise NotImplementedError(
                f"unsupported msolve output format: {data}")
        assert char == ideal.base_ring().characteristic()
        assert one.is_one()
        assert len(vars) == nvars
        ringvars = out_ring.variable_names()
        assert sorted(vars[:len(ringvars)]) == sorted(ringvars)
        vars = [out_ring(name) for name in vars[:len(ringvars)]]
        elim = to_poly(elim)
        # Criterion suggested by Mohab Safey El Din to avoid cases where there
        # is no rational parameterization or where the one returned by msolve
        # has a significant probability of being incorrect.
        if deg >= char > 0 or 0 < char <= 2**17 and deg != elim.degree():
            raise NotImplementedError(f"characteristic {char} too small")
        den = to_poly(den)
        # As of msolve 0.4.4, param is of the form [pol, denom] in char 0, but
        # [pol] in char p > 0. My understanding is that both cases will
        # eventually use the same format, so let's not be too picky.
        param = [to_poly(*f) for f in param]
        elim_roots = elim.roots(ring, multiplicities=False)
        variety = []
        for rt in elim_roots:
            den_of_rt = den(rt)
            point = [-p(rt) / den_of_rt for p in param]
            if len(param) != len(vars):
                point.append(rt)
            assert len(point) == len(vars)
            variety.append(point)

    else:

        if len(data[1]) < 2 or len(data[1]) != data[1][0] + 1:
            raise NotImplementedError(
                f"unsupported msolve output format: {data}")
        if isinstance(ring, (RealIntervalField_class, RealBallField)):
            to_out_ring = ring
        else:
            assert isinstance(ring, (RealField_class, RealDoubleField_class))
            myRIF = RealIntervalField(ring.precision())
            to_out_ring = lambda iv: ring.coerce(myRIF(iv).center())
        vars = out_ring.gens()
        variety = [[to_out_ring(iv) for iv in point]
                   for l in data[1][1:]
                   for point in l]

    return [KeyConvertingDict(out_ring, zip(vars, point)) for point in variety]


def _run_msolve_logged(ideal, options, log=None):
    r"""
    Internal utility function

    Run msolve as :func:`_run_msolve` does, but stream its messages (e.g. with
    the option ``-v 2``) to ``log`` instead of discarding them.

    The messages are passed on as soon as msolve writes them, partial lines
    included: msolve writes the progress marks ``{1}{2}{4}...`` of its
    multi-modular steps on a single line, flushing after each mark, and ends
    that line only when the steps are over.

    INPUT:

    - ``ideal`` -- ideal of a multivariate polynomial ring over the rationals,
      or over a prime field of characteristic less than `2^{31}`

    - ``options`` -- list of strings; command line options of msolve, other
      than ``-f`` and ``-o``

    - ``log`` -- writable object (default: standard output); receives the
      messages of msolve

    OUTPUT:

    - string; the result of msolve, without the messages

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _run_msolve_logged
        sage: R.<x,y> = QQ[]
        sage: out = _run_msolve_logged(R.ideal([x^2 - 2, y - x]), ['-P', '0', '-v', '0'])  # optional - msolve
        sage: out.startswith('[0, [1,')  # optional - msolve
        True

    The messages are never mixed with the result::

        sage: from io import StringIO
        sage: log = StringIO()
        sage: out = _run_msolve_logged(R.ideal([x^2 - 2, y - x]), ['-P', '0', '-v', '2'], log=log)  # optional - msolve
        sage: out.startswith('[0, [1,'), 'INPUT DATA' in log.getvalue()  # optional - msolve
        (True, True)
    """

    base = ideal.base_ring()
    if not (base is QQ or isinstance(base, FiniteField) and
            base.is_prime_field() and base.characteristic() < 2**31):
        raise NotImplementedError(f"unsupported base field: {base}")
    if log is None:
        log = sys.stdout

    drlpolring = ideal.ring().change_ring(order='degrevlex')
    polys = ideal.change_ring(drlpolring).gens()
    with tempfile.TemporaryDirectory() as tmpdir:
        in_name = os.path.join(tmpdir, "in.ms")
        out_name = os.path.join(tmpdir, "out.ms")
        with open(in_name, 'w', encoding='ascii') as msolve_in:
            print(",".join(drlpolring.variable_names()), file=msolve_in)
            print(base.characteristic(), file=msolve_in)
            print(*(pol._repr_().replace(" ", "") for pol in polys),
                  sep=',\n', file=msolve_in)
        # The result is written to a file (option -o), so that it is never
        # mixed with the messages: msolve writes them on standard output up
        # to version 0.9.5, and on standard error since version 0.10.0.
        command = [msolve().absolute_filename(), "-f", in_name, "-o", out_name] + options
        with subprocess.Popen(command, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT) as proc:
            try:
                decoder = codecs.getincrementaldecoder("utf-8")(errors="replace")
                fd = proc.stdout.fileno()
                while True:
                    chunk = os.read(fd, 65536)
                    text = decoder.decode(chunk, final=not chunk)
                    if text:
                        log.write(text)
                        if hasattr(log, "flush"):
                            log.flush()
                    if not chunk:
                        break
            except BaseException:
                # e.g. a keyboard interrupt: do not leave msolve running
                proc.kill()
                raise
        if proc.returncode != 0:
            raise subprocess.CalledProcessError(proc.returncode, command)
        with open(out_name, encoding='ascii') as msolve_out:
            return msolve_out.read()


def _format_output_msolve_grobner(ms_output):
    r"""
    Internal utility function

    Extract the leading monomials from the output of msolve for the flag
    ``-g 1``.

    INPUT:

    - ``ms_output`` -- string; output of msolve for the flag ``-g 1``

    OUTPUT:

    - list of strings; the leading monomials of the Groebner basis, as written
      by msolve (``['1']`` if and only if the system has no complex solution)

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _format_output_msolve_grobner
        sage: _format_output_msolve_grobner("#Leading ideal data\n#---\n[1]:\n")
        ['1']
        sage: gb = _format_output_msolve_grobner("#Leading ideal data\n#---\n[y, \nx^2]:\n")
        sage: [m.strip() for m in gb]
        ['y', 'x^2']
    """

    sols = []
    is_sol_reached = False
    for l2 in ms_output.splitlines():
        if l2 == '#Leading ideal data':
            is_sol_reached = True
        if is_sol_reached and l2 != '' and l2[0] == '-':
            is_sol_reached = False
        if not is_sol_reached:
            continue
        l = ''
        for c in l2:
            if c not in ['[', ']', '\n', ',', ':']:
                l += c
        if l == '' or l[0] == "#":
            continue
        sols.append(l)
    return sols


def _format_output_msolve_intervals(ms_output):
    r"""
    Internal utility function

    Convert the output of msolve for the flag ``-P 0`` into a list.

    INPUT:

    - ``ms_output`` -- string; output of msolve for the flag ``-P 0``

    OUTPUT:

    - list; ``[0, [1, boxes]]`` if there are finitely many complex solutions,
      where ``boxes`` contains, for each real solution, the list of the
      isolating intervals ``[lo, hi]`` of its coordinates; ``[-1]`` if there is
      no complex solution; a list starting with ``1`` if there are infinitely
      many

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _format_output_msolve_intervals
        sage: _format_output_msolve_intervals("[0, [1,\n[[[1 / 2^1, 3 / 2^2], [5, 5]]]\n]]:\n")
        [0, [1, [[[1/2, 3/4], [5, 5]]]]]
        sage: _format_output_msolve_intervals("[-1]:\n")
        [-1]
    """

    sols = ""
    is_sol_reached = False
    for l2 in ms_output.splitlines():
        if l2.startswith('[0,') or l2.startswith('[1,') or l2.startswith('[-1'):
            is_sol_reached = True
        if is_sol_reached and l2 != '' and l2[0] == '-':
            is_sol_reached = False
        if not is_sol_reached:
            continue
        sols += l2
    sols = sols.replace("\n", "").replace(":", "")
    return sage_eval(sols)


def _is_smooth(poly, threads, msolve_verbose):
    r"""
    Internal Function

    Function that checks for the smoothness of V(poly) where poly has
    rational coefficients, i.e. whether poly and its partial derivatives have
    no common complex zero.

    INPUT:

    - ``poly`` -- polynomial with rational coefficients, in a multivariate
      polynomial ring (possibly with a single variable)

    - ``threads`` -- integer; number of threads to be used by msolve in
      computation

    - ``msolve_verbose`` -- 0, 1 or 2; msolve parameter for explicit
      description of computations, ranging from 0 (no desc) to 2 (full desc)

    OUTPUT:

    - boolean; answer to the question "Is V(poly) smooth?"

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _is_smooth
        sage: R.<x,y> = QQ[]
        sage: f = x^2 + y^2
        sage: _is_smooth(f,1,0) # optional - msolve
        False

    ::

        sage: from sage.rings.polynomial.msolve import _is_smooth
        sage: R.<x,y,z> = QQ[]
        sage: f = x^2 + y^2 + z^2 - 1
        sage: _is_smooth(f,1,0) # optional - msolve
        True
    """

    R = poly.parent()
    variables = list(R.gens())
    input_list = [poly.derivative(variables[i]) for i in range(len(variables))]
    input_list.append(poly)
    ms_out = _run_msolve_logged(R.ideal(input_list), ['-g','1','-v',f"{msolve_verbose}",'-t',f"{threads}"])
    gb = _format_output_msolve_grobner(ms_out)
    if gb == ['1']:
        return True
    return False


def _is_smooth_projective(phi, threads, msolve_verbose):
    r"""
    Internal Function

    Function that checks whether a homogeneous polynomial defines a smooth
    projective hypersurface, i.e. whether its partial derivatives have no
    common complex zero other than the origin.

    msolve computes the leading monomials of a degrevlex Gröbner basis of the
    partial derivatives modulo a prime (flag ``-g 1``); the common zeros are
    reduced to the origin if and only if this basis contains a pure power of
    each variable. The answer ``True`` is certain: the resultant of the partial
    derivatives is then non-zero modulo the prime, hence non-zero. The answer
    ``False`` is wrong only if the prime is unlucky.

    INPUT:

    - ``phi`` -- non-zero homogeneous polynomial with rational coefficients,
      in a multivariate polynomial ring with at least two variables

    - ``threads`` -- integer; number of threads to be used by msolve in
      computation

    - ``msolve_verbose`` -- 0, 1 or 2; msolve parameter for explicit
      description of computations, ranging from 0 (no desc) to 2 (full desc)

    OUTPUT:

    - boolean; answer to the question "Is the projective hypersurface V(phi)
      smooth?"

    EXAMPLES:

    Three distinct points of the projective line, then a double point::

        sage: from sage.rings.polynomial.msolve import _is_smooth_projective
        sage: R.<y1,y2> = QQ[]
        sage: _is_smooth_projective(y1^3 + y2^3, 1, 0) # optional - msolve
        True
        sage: _is_smooth_projective(y1^2*y2, 1, 0) # optional - msolve
        False

    A smooth conic, then a cone (singular at its vertex `(0:0:1)`)::

        sage: R.<y1,y2,y3> = QQ[]
        sage: _is_smooth_projective(y1^2 + y2^2 + y3^2, 1, 0) # optional - msolve
        True
        sage: _is_smooth_projective(y1^2 + y2^2, 1, 0)
        False
    """

    if phi.degree() <= 1:
        # a non-zero linear form: a hyperplane
        return True
    R = phi.parent()
    derivatives = [phi.derivative(v) for v in R.gens()]
    if any(p == 0 for p in derivatives):
        # phi does not depend on some variable y_j: V(phi) is a cone, singular
        # at its vertex (the point of the y_j-axis)
        return False
    ms_out = _run_msolve_logged(R.ideal(derivatives), ['-g', '1', '-v', f"{msolve_verbose}", '-t', f"{threads}"])
    gb = _format_output_msolve_grobner(ms_out)
    if gb == ['1']:
        return True
    leading = [sage_eval(m, locals=R.gens_dict()) for m in gb]
    pure_powers = {m.variables()[0] for m in leading if len(m.variables()) == 1}
    return len(pure_powers) == R.ngens()


def _check_at_infinity(f, list_of_matrices, threads, msolve_verbose):
    r"""
    Internal Function

    Sufficient condition for the change of variables `x = A y` to behave at
    infinity as a proper projection, at every step; it is checked before any
    computation of critical points.

    With `f^A(y) = f(A y)`, the fibres of the projection on the `y_k`-axis at
    step `k` are the hypersurfaces
    `f^A(\sigma_0, \ldots, \sigma_{k-1}, c, y_{k+1}, \ldots, y_{n-1}) = 0`.
    Their homogeneous component of top degree in `y_{k+1}, \ldots, y_{n-1}` is
    `\varphi_{k+1}(y_{k+1}, \ldots, y_{n-1}) = f_d(A (0, \ldots, 0, y_{k+1},
    \ldots, y_{n-1}))`, where `f_d` is the homogeneous component of top degree
    of `f`: it depends neither on `\sigma` nor on `c`, unless it is zero. In
    that case the degree drops on the fibres and their leading coefficient
    depends on `c`: this is an asymptote, as for `f = (x - 1) y - 1` and the
    identity, where the fibre `x = 1` misses the hyperbola.

    The condition is: for `0 \leq k \leq n - 2`, `\varphi_{k+1}` is non-zero
    and defines a smooth projective hypersurface (for `k = n - 2`, this is
    `a y_{n-1}^d` with `a \neq 0`). Then the projective closures of all the
    fibres of step `k` meet the hyperplane at infinity transversally, in the
    same smooth set `V(\varphi_{k+1})`. By Thom's isotopy lemma, `V(f^A)` and
    its complement are then trivially fibred by `y_k` near infinity, over every
    value of `y_k`: no connected component of `\{f \neq 0\}` in the fibre of
    step `k` can approach a finite value of `y_k` only at infinity.

    The condition is sufficient, not necessary (it fails for the paraboloid
    `z - x^2 - y^2` and the projection on the `x`-axis, which is harmless).
    It only depends on `A` and on `f_d`. A random `A` meets it with high
    probability when the projective hypersurface `V(f_d)` has at most isolated
    singular points, and no `A` meets it otherwise (e.g. when `f_d` is a
    power, as for `x^3 + y + z^2 - 2`).

    Cost: no computation for `n \leq 2`; otherwise at most `n - 2` calls to
    msolve (flag ``-g 1``, modulo a prime), on `m` homogeneous polynomials of
    degree `d - 1` in `m` variables, `2 \leq m \leq n - 1`.

    INPUT:

    - ``f`` -- polynomial with rational coefficients, in a multivariate
      polynomial ring (possibly with a single variable)

    - ``list_of_matrices`` -- list of matrices; change of variables matrix A
      and its B_k's, formatted as in the output of :func:`_grp_random_matrix`
      (only A is used)

    - ``threads`` -- integer; number of threads to be used by msolve in
      computation

    - ``msolve_verbose`` -- 0, 1 or 2; msolve parameter for explicit
      description of computations, ranging from 0 (no desc) to 2 (full desc)

    OUTPUT:

    - ``None`` if the condition holds; otherwise a string, which says at which
      step and why it fails

    EXAMPLES:

    The vertical asymptote `x = 1` of the hyperbola `(x - 1) y = 1`; it is
    not vertical after the change of variables `x = y_0 + y_1`, `y = y_1`::

        sage: from sage.rings.polynomial.msolve import _check_at_infinity, _grp_random_matrix
        sage: R.<x,y> = QQ[]
        sage: f = (x - 1)*y - 1
        sage: _check_at_infinity(f, _grp_random_matrix(2, False), 1, 0)
        'the fibres of step 0 have an asymptotic direction (the leading form of f vanishes on them)'
        sage: A = matrix(QQ, [[1, 1], [0, 1]])
        sage: _check_at_infinity(f, [A, A.inverse(), matrix(QQ, [[1]])], 1, 0) is None
        True

    In three variables, with the identity::

        sage: R.<x,y,z> = QQ[]
        sage: L = _grp_random_matrix(3, False)
        sage: _check_at_infinity(x^2 + y^2 + z^2 - 1, L, 1, 0) is None # optional - msolve
        True
        sage: _check_at_infinity(x + y^2*z, L, 1, 0) # optional - msolve
        'the fibres of step 0 are singular at infinity (the leading form of f on them defines a singular projective hypersurface)'
    """

    R = f.parent()
    n = R.ngens()
    d = f.degree()
    if n < 2 or d <= 1:
        return None
    fd = f.homogeneous_components()[d]
    A = list_of_matrices[0]
    S = PolynomialRing(QQ, [f"y{j}" for j in range(1, n)], n - 1)
    ys = S.gens()
    # phi_1 = f_d(A (0, y_1, ..., y_{n-1}))
    phi = fd(*[sum(A[i, j] * ys[j - 1] for j in range(1, n)) for i in range(n)])
    for k in range(n - 1):
        if k > 0:
            # phi_{k+1} = phi_k with y_k = 0: the monomials without y_k
            phi = S({e: c for e, c in phi.monomial_coefficients().items() if e[k - 1] == 0})
        if phi == 0:
            return ("the fibres of step %d have an asymptotic direction "
                    "(the leading form of f vanishes on them)" % k)
        if k < n - 2:
            # phi_{k+1}, in the n - 1 - k >= 2 variables y_{k+1}, ..., y_{n-1}
            phik = phi if k == 0 else _remove_absent_variable(phi, list(ys[:k]))
            if not _is_smooth_projective(phik, threads, msolve_verbose):
                return ("the fibres of step %d are singular at infinity (the leading "
                        "form of f on them defines a singular projective hypersurface)" % k)
    return None


def _random_nonzero_integer(random_size):
    r"""
    Internal Function

    Integer drawn uniformly among the non-zero integers of
    `[-\mathrm{random\_size}, \mathrm{random\_size}]`.

    INPUT:

    - ``random_size`` -- positive integer

    OUTPUT:

    - integer

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _random_nonzero_integer
        sage: L = [_random_nonzero_integer(2) for _ in range(200)]
        sage: sorted(set(L))
        [-2, -1, 1, 2]
    """
    a = ZZ.random_element(1, random_size + 1, "uniform")
    return a if ZZ.random_element(0, 2, "uniform") else -a


def _grp_random_matrix(n, changevar=True, random_size=32):
    r"""
    Internal Function

    Function that generates a random (n x n) change of variables matrix A, with
    entries drawn uniformly among the non-zero integers of
    [-random_size, random_size], such that all partial inverses B_k exist,
    for 0 <= k < n, where B_k denotes the inverse of the bottom-right
    (n-k) x (n-k) block of A.
    In the notation of [BGS2026]_, the matrix satisfies hypothesis (A2).

    INPUT:

    - ``n`` -- integer; number of variables

    - ``changevar`` -- boolean (default ``True``); uses A = Identity if
      set to ``False``

    - ``random_size`` -- positive integer (default 32); bound on the absolute
      values of the entries of A

    OUTPUT:

    - list of n+1 matrices; format [A, B_0 (= A^{-1}), B_1, ..., B_{n-1}]

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _grp_random_matrix
        sage: _grp_random_matrix(3, False)
        [
        [1 0 0]  [1 0 0]
        [0 1 0]  [0 1 0]  [1 0]
        [0 0 1], [0 0 1], [0 1], [1]
        ]

        sage: len(_grp_random_matrix(3))
        4
        sage: all(0 < abs(a) <= 2 for a in _grp_random_matrix(4, random_size=2)[0].list())
        True
    """

    while True:
        try:
            if changevar:
                A = matrix([[_random_nonzero_integer(random_size) for j in range(n)] for i in range(n)])
            else:
                A = matrix.identity(n)
            list_of_matrices = [A] + [A[list(range(k,n)), list(range(k,n))].inverse() for k in range(n)]
            return list_of_matrices
        except ZeroDivisionError:
            pass


def _derivative_order(poly):
    r"""
    Internal Function

    Function that re-labels the variables of the input polynomial such that its
    partial derivatives have non-decreasing degree.

    INPUT:

    - ``poly`` -- polynomial with rational coefficients, in a multivariate
      polynomial ring

    OUTPUT:

    - list of integers ``order``; the relabelled variable `j` is the original
      variable ``order[j]`` (use :func:`_undo_derivative_order` to map
      points back)

    - polynomial; re-labeled polynomial, in the same ring, with partial
      derivatives of non-decreasing degree

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _derivative_order
        sage: R.<x,y,z> = QQ[]
        sage: f = x^3 + y + z
        sage: _derivative_order(f)
        ([1, 2, 0], z^3 + x + y)

    ::

        sage: from sage.rings.polynomial.msolve import _derivative_order
        sage: R.<x,y,z> = QQ[]
        sage: f = x + y + z^5
        sage: _derivative_order(f)
        ([0, 1, 2], z^5 + x + y)

    A 3-cycle::

        sage: from sage.rings.polynomial.msolve import _derivative_order, _undo_derivative_order
        sage: R.<x,y,z> = QQ[]
        sage: f = x^3 + y + z^2
        sage: order, g = _derivative_order(f); order, g
        ([1, 2, 0], z^3 + y^2 + x)
        sage: p = [1, 2, 3]
        sage: g(*p) == f(*_undo_derivative_order(p, order))
        True
    """

    R = poly.parent()
    variables = list(R.gens())
    n = len(variables)
    degrees = [poly.derivative(v).degree() for v in variables]
    order = sorted(range(n), key=lambda i: (degrees[i], i))
    relabelled = R({ETuple([e[order[j]] for j in range(n)]): c
                    for e, c in poly.monomial_coefficients().items()})
    return order, relabelled


def _undo_derivative_order(point, order):
    r"""
    Internal Function

    Map a point from the relabelled variables of :func:`_derivative_order`
    back to the original ones.

    INPUT:

    - ``point`` -- list; coordinates in the relabelled variables

    - ``order`` -- list of integers; first output of :func:`_derivative_order`

    OUTPUT:

    - list; coordinates of the same point in the original variables

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _undo_derivative_order
        sage: _undo_derivative_order([10, 20, 30], [1, 2, 0])
        [30, 10, 20]
    """
    original = [None] * len(order)
    for j, i in enumerate(order):
        original[i] = point[j]
    return original


def _remove_absent_variable(P, x):
    r"""
    Internal Function

    Function that efficiently changes the parent ring of a polynomial to one
    with fewer variables.

    INPUT:

    - ``P`` -- multivariate polynomial with rational coefficients;
      not tested for univariate polynomials.

    - ``x`` -- variable, or tuple or list of variables; each of them is a
      variable of P.parent() which does not appear in P itself.

    OUTPUT:

    - polynomial; P, in the polynomial ring without the variables x.

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _remove_absent_variable
        sage: R.<x,y,z> = QQ[]
        sage: f = x^2 + y^2
        sage: g = _remove_absent_variable(f, [z])
        sage: g.parent()
        Multivariate Polynomial Ring in x, y over Rational Field

    ::

        sage: from sage.rings.polynomial.msolve import _remove_absent_variable
        sage: R.<a,b,c,d,e> = QQ[]
        sage: f = a*b^3 + c^2*a + b
        sage: g = _remove_absent_variable(f, [d,e])
        sage: g.parent()
        Multivariate Polynomial Ring in a, b, c over Rational Field
    """

    # if x is just a variable, or is a list, make it a tuple
    if isinstance(x, list):
        x = tuple(x)
    if not isinstance(x, tuple):
        x = (x,)

    # parent ring and ring with variables removed
    pring = P.parent()
    ring = pring.remove_var(*x)

    # get positions of variables to keep
    var_idx = []
    y = pring.gens()
    for i in range(pring.ngens()):
        yi = y[i]
        if yi not in x:
            var_idx.append(i)

    # retrieve dictionary {monomial : coeff}
    Pdic = P.monomial_coefficients()

    # remove variables
    Qdic = {ETuple([et[i] for i in var_idx]) : coeff for et, coeff in Pdic.items()}
    Q = ring(Qdic)

    return Q


def _critical_system(f, k, n, list_of_matrices, sigma, variables, der_list):
    r"""
    Internal Function

    The polynomial system whose solutions are the critical points of step
    `k`, for `0 \leq k < n` (see :func:`_critical_points`), in the variables
    `x_k, \ldots, x_{n-1}`.

    INPUT:

    - ``f``, ``k``, ``n``, ``list_of_matrices``, ``sigma``, ``variables``,
      ``der_list`` -- as in :func:`_critical_points`

    OUTPUT:

    - list of non-zero polynomials with rational coefficients, in a
      polynomial ring in the variables `x_k, \ldots, x_{n-1}`

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _critical_system
        sage: R.<x,y> = QQ[]
        sage: f = 2*x^2 - 7*x*y + 5*y^2 - 3*x + y - 2
        sage: L = [matrix.identity(2), matrix.identity(2), matrix.identity(1)]
        sage: der_list = [f.derivative(x), f.derivative(y)]
        sage: _critical_system(f, 0, 2, L, [1], [x, y], der_list)
        [2*x^2 - 7*x*y + 5*y^2 - 3*x + y - 2, -7*x + 10*y + 1]
        sage: _critical_system(f, 1, 2, L, [1], [x, y], der_list)
        [5*y^2 - 6*y - 3]
    """

    # Computing the actual values to substitute into x_0, ..., x_{k-1}
    if k == 0:
        substitution = []
    else:
        inv_left = list_of_matrices[1][list(range(k)), list(range(k))].inverse()
        right = list_of_matrices[1][list(range(k)), list(range(k,n))]
        sigma_k = matrix(sigma[:k]).transpose()
        vars_k = matrix(variables[k:]).transpose()
        # .list(), not .coefficients(), which drops the zero entries
        substitution = (inv_left * (sigma_k - (right * vars_k))).list()

    # Computing the system equivalent to f^A, df^A/dX_{k+1}, ..., df^A/dX_n.
    if k == n-1:
        der_system = []
    else:
        left = matrix(der_list[k+1:])
        top_right = (list_of_matrices[0])[list(range(k+1)), list(range(k+1,n))]
        inv_right = list_of_matrices[k+2]
        der_system = (left + (matrix(der_list[:k+1]) * top_right * inv_right)).list()
    input_system = [f] + der_system

    # Substituting the former in the latter, with the right parent ring.
    input_system = [p.subs({variables[i] : substitution[i] for i in range(k)}) for p in input_system]
    if k == n-1:
        Rk = PolynomialRing(QQ, variables[k:], n-k)
        input_system = [Rk(p) for p in input_system]
    else:
        input_system = [_remove_absent_variable(p,variables[:k]) for p in input_system]
    # Leaving out the zero polynomials
    input_system = [p for p in input_system if p != 0]

    return input_system


def _critical_points(f, threads, msolve_verbose, precision, k, n, list_of_matrices, sigma, variables, der_list):
    r"""
    Internal Function

    Function computing the critical points of step k, for 0 <= k < n. With
    f^A(y) = f(Ay), these are the points x = Ay such that y_0 = sigma[0], ...,
    y_{k-1} = sigma[k-1], and f^A and its partial derivatives with respect to
    y_{k+1}, ..., y_{n-1} vanish at y: the critical points of the projection on
    the y_k-axis, restricted to the part of V(f^A) where the first k
    coordinates are fixed.

    The coordinates x_0, ..., x_{k-1} of these points are affine functions of
    x_k, ..., x_{n-1}, which msolve computes.

    INPUT:

    - ``f`` -- polynomial with rational coefficients

    - ``threads`` -- integer; number of threads to be used by msolve in
      computation

    - ``msolve_verbose`` -- 0, 1 or 2; msolve parameter for explicit
      description of computations, ranging from 0 (no desc) to 2 (full desc)

    - ``precision`` -- integer; number of bits of precision used by msolve
      for real root approximation

    - ``k`` -- integer; integer satisfying 0 <= k < n

    - ``n`` -- integer; total number of variables

    - ``list_of_matrices`` -- list of matrices; change of variables
      matrix A and its B_k's, formatted as in the output of
      :func:`_grp_random_matrix`

    - ``sigma`` -- list of n-1 rational numbers; only the first k are used

    - ``variables`` -- list; list of all variables of the parent ring of f

    - ``der_list`` -- list of polynomials; list of partial derivatives of f
      with respect to every element in ``variables``

    OUTPUT:

    - a :class:`_CriticalPoints` object; its attribute ``status`` tells whether
      there are finitely many critical points, and ``boxes`` contains the
      isolating boxes of the coordinates x_k, ..., x_{n-1} of the real ones.
      These boxes can be refined by :func:`_refine_boxes`.

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _critical_points
        sage: R.<x,y> = QQ[]
        sage: f = 2*x^2 - 7*x*y + 5*y^2 - 3*x + y - 2
        sage: list_of_matrices = [matrix.identity(2), matrix.identity(2), matrix.identity(1)]
        sage: der_list = [f.derivative(x), f.derivative(y)]
        sage: crit = _critical_points(f, 1, 0, 64, 0, 2, list_of_matrices, [1], [x,y], der_list) # optional - msolve
        sage: crit.status, len(crit.boxes) # optional - msolve
        (0, 2)

    At the last step, these are the points of V(f) on the line x = 1::

        sage: crit = _critical_points(f, 1, 0, 64, 1, 2, list_of_matrices, [1], [x,y], der_list) # optional - msolve
        sage: crit.status, len(crit.boxes) # optional - msolve
        (0, 2)
        sage: all(abs(f(1, (a + b)/2)) < 2^-30 for [[a, b]] in crit.boxes) # optional - msolve
        True
    """

    input_system = _critical_system(f, k, n, list_of_matrices, sigma, variables, der_list)

    # Calling msolve to solve the above system.
    ring = input_system[0].parent()
    ms_out = _run_msolve_logged(ring.ideal(input_system), ['-P', '1', '-v', f"{msolve_verbose}", '-t', f"{threads}", '-p', f"{precision}"])
    return _CriticalPoints(ms_out, list(ring.variable_names()))


def _polar_degree(system, threads, msolve_verbose):
    r"""
    Internal Function

    Number of complex solutions of a polynomial system, counted with
    multiplicities, modulo a prime: msolve computes the leading monomials of
    a degrevlex Gröbner basis modulo its first prime (flag ``-g 1``), and the
    number is the dimension of the quotient by these monomials (no change of
    order is needed).

    INPUT:

    - ``system`` -- list of polynomials with rational coefficients, in a
      multivariate polynomial ring

    - ``threads`` -- integer; number of threads to be used by msolve in
      computation

    - ``msolve_verbose`` -- 0, 1 or 2; msolve parameter for explicit
      description of computations, ranging from 0 (no desc) to 2 (full desc)

    OUTPUT:

    - integer, or ``+Infinity`` if there are infinitely many solutions

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _polar_degree
        sage: R.<x,y> = QQ[]
        sage: _polar_degree([x^2 - 2, y - x], 1, 0) # optional - msolve
        2
        sage: _polar_degree([x^2, y^3], 1, 0) # optional - msolve
        6
        sage: _polar_degree([x*y - 1, x - 1, y], 1, 0) # optional - msolve
        0
        sage: _polar_degree([x*y], 1, 0) # optional - msolve
        +Infinity
    """
    if not system:
        return Infinity
    R = system[0].parent()
    ms_out = _run_msolve_logged(R.ideal(system), ['-g', '1', '-v', f"{msolve_verbose}", '-t', f"{threads}"])
    gb = _format_output_msolve_grobner(ms_out)
    if gb == ['1']:
        return ZZ(0)
    leading = [sage_eval(m, locals=R.gens_dict()) for m in gb]
    return R.ideal(leading).vector_space_dimension()


def _compare_polar_degrees(f, threads, msolve_verbose, random_size=32):
    r"""
    Internal Function

    Degree test for the identity change of variables: for each step
    `0 \leq k \leq n - 2`, the number of complex critical points of step `k`
    (counted with multiplicities) for the identity and ``sigma = [1, ..., 1]``
    is compared with the number for a random change of variables and a random
    ``sigma``, both modulo a prime (see :func:`_polar_degree`).

    In the family of these systems parametrized by `(A, \sigma)`, the number
    of solutions counted with multiplicities is the same for all generic
    parameters; at a special parameter, it is lower exactly by the number of
    solutions that go to infinity when the parameter tends to it. A lower
    number for the identity thus means that critical points of the nearby
    projections escape to infinity, which is what asymptotes do (for
    `f = (x - 1) y - 1`, the identity has no critical point at step 0, a
    random projection has two).

    This is not a certificate. The test works over the complex numbers: it
    also fails when the escaping critical points are not real, or escape while
    the projection tends to infinity, which loses no connected component; and
    equal numbers are not known to exclude a missed connected component in
    general. The last step (lines) is not tested: there, missing points at
    infinity lose no connected component.

    A random choice that is not generic would give a lower number: when the
    identity has more critical points than the random choice at some step, or
    the random choice infinitely many, new random choices are made (at most
    twice), and the largest numbers are kept.

    Cost: `n - 1` Gröbner bases modulo a prime for the identity, as many for
    each random choice.

    INPUT:

    - ``f`` -- polynomial with rational coefficients, in a multivariate
      polynomial ring (possibly with a single variable)

    - ``threads`` -- integer; number of threads to be used by msolve in
      computation

    - ``msolve_verbose`` -- 0, 1 or 2; msolve parameter for explicit
      description of computations, ranging from 0 (no desc) to 2 (full desc)

    - ``random_size`` -- positive integer (default 32); as in
      :func:`_grp_random_matrix`

    OUTPUT:

    - ``None`` if the numbers agree at every step; otherwise a string, which
      says at which step and how they differ

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _compare_polar_degrees
        sage: R.<x,y> = QQ[]
        sage: _compare_polar_degrees((x - 1)*y - 1, 1, 0) # optional - msolve
        'at step 0, the identity has 0 critical points against 2 for a random change of variables (counted with multiplicities): some go to infinity'

    The homogeneous component of top degree is a cube, so the identity fails
    :func:`_check_at_infinity`, but no critical point escapes::

        sage: R.<x,y,z> = QQ[]
        sage: _compare_polar_degrees(x + y^2 + z^3 + 5, 1, 0) is None # optional - msolve
        True
    """
    R = f.parent()
    variables = list(R.gens())
    n = len(variables)
    if n < 2:
        return None
    der_list = [f.derivative(v) for v in variables]
    identity = _grp_random_matrix(n, False)
    ones = [1] * (n - 1)
    ident = [_polar_degree(_critical_system(f, k, n, identity, ones, variables, der_list), threads, msolve_verbose)
             for k in range(n - 1)]
    generic = [None] * (n - 1)
    for attempt in range(3):
        L = _grp_random_matrix(n, True, random_size)
        sigma = [_random_nonzero_integer(random_size) for i in range(n - 1)]
        for k in range(n - 1):
            if ident[k] == Infinity:
                continue
            dk = _polar_degree(_critical_system(f, k, n, L, sigma, variables, der_list), threads, msolve_verbose)
            if dk != Infinity and (generic[k] is None or dk > generic[k]):
                generic[k] = dk
        if all(ident[k] == Infinity or (generic[k] is not None and ident[k] <= generic[k])
               for k in range(n - 1)):
            break
    for k in range(n - 1):
        if ident[k] == Infinity:
            return "at step %d, the identity has infinitely many critical points" % k
        if generic[k] is not None and ident[k] < generic[k]:
            return ("at step %d, the identity has %d critical points against %d for a random "
                    "change of variables (counted with multiplicities): some go to infinity"
                    % (k, ident[k], generic[k]))
    return None


# Parsing of msolve's -P 1 output, and refinement of the boxes of the critical
# points from msolve's parametrization.

_MSOLVE_TOKEN = re.compile(r"\[|\]|-?\d+(?:\s*/\s*\d+(?:\^\d+)?)?")


def _msolve_number(tok):
    r"""
    Internal utility function

    Convert a number of msolve's output into a rational number.

    INPUT:

    - ``tok`` -- string; an integer, ``a/b`` or ``a/2^e``

    OUTPUT:

    - rational number

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _msolve_number
        sage: _msolve_number("-3"), _msolve_number("5 / 2^3"), _msolve_number("7/9")
        (-3, 5/8, 7/9)
    """
    if '/' not in tok:
        return QQ(ZZ(tok))
    a, b = tok.split('/')
    b = b.strip()
    den = ZZ(2) ** int(b[2:]) if b.startswith('2^') else ZZ(b)
    return QQ(ZZ(a.strip())) / den


def _msolve_parse(text):
    r"""
    Internal utility function

    Convert msolve's output, or a part of it, into nested lists of rational
    numbers. Much faster than ``sage_eval`` on large outputs.

    INPUT:

    - ``text`` -- string; a list in msolve's output format

    OUTPUT:

    - nested lists of rational numbers; the variable names and the comments
      are dropped

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _msolve_parse
        sage: _msolve_parse("[0, [1, [[[1, 3/2^1], [-2, -1]]]]]:")
        [0, [1, [[[1, 3/2], [-2, -1]]]]]
    """
    body = "\n".join(l for l in text.splitlines() if not l.startswith('#'))
    body = re.sub(r"'[^']*'", "", body)
    stack, cur = [], None
    for tok in _MSOLVE_TOKEN.findall(body):
        if tok == '[':
            stack.append([])
        elif tok == ']':
            cur = stack.pop()
            if stack:
                stack[-1].append(cur)
        elif stack:
            stack[-1].append(_msolve_number(tok))
    return cur


def _msolve_top_level(body):
    r"""
    Internal utility function

    Split the outermost list of msolve's output, or of a part of it (only
    brackets and commas are scanned, not the digits).

    INPUT:

    - ``body`` -- string; a list in msolve's output format, without comments

    OUTPUT:

    - list of strings; the elements of the outermost list

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _msolve_top_level
        sage: _msolve_top_level("[0, [1, 2], [3]]:")
        ['0', ' [1, 2]', ' [3]']
    """
    depth, start, parts = 0, None, []
    for m in re.finditer(r"[\[\],]", body):
        c = m.group()
        if c == '[':
            depth += 1
            if depth == 1:
                start = m.end()
        elif c == ']':
            depth -= 1
            if depth == 0:
                parts.append(body[start:m.start()])
                break
        elif depth == 1:
            parts.append(body[start:m.start()])
            start = m.end()
    return parts


class _NoParametrization(Exception):
    r"""
    Internal exception: the parametrization cannot be used to refine the boxes,
    the system must be solved again with more precision.
    """


class _CriticalPoints():
    r"""
    Internal class

    msolve's answer for the critical points of a step, for the flag ``-P 1``.
    The rational parametrization is parsed only if a refinement is needed, see
    :meth:`parametrization`.

    INPUT:

    - ``text`` -- string; output of msolve for the flag ``-P 1``

    - ``names`` -- list of strings; names of the variables of the system

    ATTRIBUTES:

    - ``names`` -- list of strings; as in the input

    - ``status`` -- integer; 0 if there are finitely many complex solutions,
      -1 if there are none, 1 if there are infinitely many

    - ``boxes`` -- list; for each real solution, the list of the isolating
      intervals ``[lo, hi]`` of its coordinates, in the order of ``names``
      (empty list if ``status`` is not 0)

    - ``ncomplex`` -- integer; number of complex solutions, counted with
      multiplicities (0 if ``status`` is not 0); for information only

    With ``-P 1``, msolve gives the boxes in the order of the variables of its
    parametrization: it may permute the variables, so that the last one
    separates the solutions (a variable it adds has no coordinate). The boxes
    are put back in the order of ``names``.

    EXAMPLES:

    The last variable ``y`` takes the same value at both solutions, so msolve
    puts ``x`` last; the boxes are still given in the order ``x, y``::

        sage: from sage.rings.polynomial.msolve import _CriticalPoints, _run_msolve
        sage: R.<x,y> = QQ[]
        sage: out = _run_msolve(R.ideal([x^2 - 2, y - 3]), ['-P', '1', '-p', '32'])  # optional - msolve
        sage: crit = _CriticalPoints(out, ['x', 'y'])  # optional - msolve
        sage: crit.status, crit.ncomplex  # optional - msolve
        (0, 2)
        sage: [[float((a + b) / 2) for a, b in box] for box in crit.boxes]  # optional - msolve
        [[-1.414213562..., 3.0], [1.414213562..., 3.0]]
    """

    def __init__(self, text, names):
        body = "\n".join(l for l in text.splitlines() if not l.startswith('#'))
        parts = _msolve_top_level(body)
        self.names = list(names)
        self.status = int(parts[0])
        self.boxes, self.ncomplex, self._param_text, self._param = [], 0, None, None
        if self.status != 0:
            return
        self._param_text = parts[1]
        self.ncomplex = int(_msolve_top_level(parts[1])[2])
        reals = _msolve_parse(parts[2])
        self.boxes = [[list(iv) for iv in b] for b in reals[1]]
        if self.boxes:
            m = re.search(r"\[\s*('[^']*'(?:\s*,\s*'[^']*')*)\s*\]", self._param_text)
            order = [v for v in re.findall(r"'([^']*)'", m.group(1)) if v in self.names]
            if sorted(order) != sorted(self.names):
                raise ValueError(f"msolve's variables {order} do not match {self.names}")
            if order != self.names:
                pos = [order.index(v) for v in self.names]
                self.boxes = [[b[i] for i in pos] for b in self.boxes]

    def parametrization(self):
        r"""
        Return the rational parametrization of the solutions computed by
        msolve (only if ``status`` is 0).

        The solutions are given by `x_i = -v_i(t) / (c_i w'(t))`, where `t`
        runs over the roots of `w`. The last variable of msolve, which is
        either a variable of the system or a variable added by msolve, is `t`
        itself.

        OUTPUT: tuple ``(pnames, lin, w, dw, coords)``, where polynomials are
        lists of integer coefficients, lowest degree first

        - ``pnames`` -- list of strings; names of the variables, in the order
          used by msolve

        - ``lin`` -- list of rational numbers; coefficients of msolve's linear
          form

        - ``w``, ``dw`` -- the polynomial `w` and its derivative

        - ``coords`` -- list of the pairs `(v_i, c_i)`, for all the variables
          of ``pnames`` but the last one

        EXAMPLES::

            sage: from sage.rings.polynomial.msolve import _CriticalPoints, _run_msolve
            sage: R.<x,y> = QQ[]
            sage: out = _run_msolve(R.ideal([x^2 - 2, y - x]), ['-P', '1'])  # optional - msolve
            sage: crit = _CriticalPoints(out, ['x', 'y'])  # optional - msolve
            sage: pnames, lin, w, dw, coords = crit.parametrization()  # optional - msolve
            sage: pnames, w, dw, coords  # optional - msolve
            (['x', 'y'], [-2, 0, 1], [0, 2], [([-4, 0], 1)])
        """
        if self._param is None:
            text = self._param_text
            m = re.search(r"\[\s*('[^']*'(?:\s*,\s*'[^']*')*)\s*\]", text)
            names = re.findall(r"'([^']*)'", m.group(1))
            data = _msolve_parse(text)
            lin, (_one, (w, dw, coords)) = data[4], data[5]
            self._param = (names, [QQ(a) for a in lin], [ZZ(c) for c in w[1]],
                           [ZZ(c) for c in dw[1]],
                           [([ZZ(c) for c in v[1]], ZZ(cf)) for v, cf in coords])
        return self._param


def _mean_value(P, dP, lo, hi, RBF):
    r"""
    Internal Function

    Enclosure of the values of a univariate polynomial on an interval by the
    mean value form `P(m) + P'([lo, hi]) [lo - m, hi - m]`, where `m` is the
    middle of `[lo, hi]`. On small intervals, it is much tighter than plain
    interval evaluation.

    INPUT:

    - ``P``, ``dP`` -- univariate polynomials over ``RBF``; the polynomial and
      its derivative

    - ``lo``, ``hi`` -- rational numbers; ends of the interval

    - ``RBF`` -- real ball field

    OUTPUT:

    - element of ``RBF``; a ball containing `P([lo, hi])`

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _mean_value
        sage: RBF = RealBallField(64); P = RBF['t']([-2, 0, 1])
        sage: _mean_value(P, P.derivative(), 1, 2, RBF).contains_zero()
        True
    """
    m = (lo + hi) / 2
    return P(RBF(m)) + dP(RBF(lo).union(RBF(hi))) * RBF(lo - m).union(RBF(hi - m))


def _refine_boxes(crit, bits, max_working=1 << 22):
    r"""
    Internal Function

    Refine the boxes of the real critical points from msolve's
    parametrization, without solving again.

    Each root `t` of `w` is taken in the interval given by msolve's box and
    contracted by the interval Newton operator on `w`; this is certified:
    `w'` does not vanish on the interval, so the interval holds exactly one
    root, which stays in the contracted interval. The coordinates follow as
    `x_i = -v_i(t) / (c_i w'(t))`.

    INPUT:

    - ``crit`` -- a :class:`_CriticalPoints` object whose ``status`` is 0 (it
      is not modified)

    - ``bits`` -- integer; the refined intervals have width at most
      `2^{-bits}`, relatively to the maximum of 1 and the absolute value of the
      coordinate

    - ``max_working`` -- integer (default `2^{22}`); maximal working precision,
      in bits

    OUTPUT:

    - list; the refined boxes, in the same order and format as ``crit.boxes``

    Raises ``_NoParametrization`` when the parametrization cannot be used
    (the caller then solves again with more precision).

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _CriticalPoints, _run_msolve, _refine_boxes
        sage: R.<x,y> = QQ[]
        sage: out = _run_msolve(R.ideal([x^2 - 2, y - x^3]), ['-P', '1', '-p', '16'])  # optional - msolve
        sage: crit = _CriticalPoints(out, ['x', 'y'])  # optional - msolve
        sage: boxes = _refine_boxes(crit, 200)  # optional - msolve
        sage: all(b - a <= 2^-198 for box in boxes for a, b in box)  # optional - msolve
        True
        sage: [all(a <= c <= b for (a, b), c in zip(box, pt)) for box, pt in zip(boxes, [[-sqrt(2), -2*sqrt(2)], [sqrt(2), 2*sqrt(2)]])]  # optional - msolve
        [True, True]
    """
    names = crit.names
    pnames, lin, w, dw, coords = crit.parametrization()
    N = len(pnames)
    last = pnames[-1]
    if any(v not in names for v in pnames[:-1]) or (last not in names and lin[-1] == 0):
        raise _NoParametrization("unexpected variables in the parametrization")
    coef_bits = max(abs(c).nbits() for c in w + dw + [a for v, c in coords for a in v])
    target = QQ(2) ** -int(bits)
    cache = {}
    out = []
    for box in crit.boxes:
        bx = dict(zip(names, box))
        # the interval of the parameter t
        if last in names:
            a, b = bx[last]
        else:
            terms = [[-lin[i] / lin[-1] * lo, -lin[i] / lin[-1] * hi]
                     for i, (lo, hi) in ((i, bx[pnames[i]]) for i in range(N - 1))]
            a = sum(min(u) for u in terms)
            b = sum(max(u) for u in terms)
        W = coef_bits + 2 * int(bits) + 128
        extra = 16
        while True:
            if W > max_working:
                raise _NoParametrization("working precision too large")
            if W not in cache:
                RBF = RealBallField(W)
                Pr = RBF['t']
                Pdw = Pr(dw)
                cache[W] = (RBF, Pr(w), Pdw, Pdw.derivative(),
                            [(Pr(v), Pr(v).derivative(), cf) for v, cf in coords])
            RBF, Pw, Pdw, Pd2w, Pcoords = cache[W]
            ok = True
            # interval Newton: [a, b] -> [a, b] ∩ (m - w(m) / w'([a, b]))
            goal = target / QQ(2) ** extra * max(QQ(1), abs(a), abs(b))
            for _ in range(200):
                if b - a <= goal:
                    break
                dX = _mean_value(Pdw, Pd2w, a, b, RBF)
                if dX.contains_zero():
                    ok = False
                    break
                m = (a + b) / 2
                Nt = RBF(m) - Pw(RBF(m)) / dX
                lo, hi = Nt.lower().exact_rational(), Nt.upper().exact_rational()
                na, nb = max(a, lo), min(b, hi)
                if na > nb:
                    raise _NoParametrization("Newton contraction is empty")
                if nb - na > (b - a) / 2:      # not contracting: more precision
                    if na == a and nb == b:
                        ok = False
                        break
                a, b = na, nb
            if not ok:
                W *= 2
                continue
            # the coordinates on [a, b]
            dW = _mean_value(Pdw, Pd2w, a, b, RBF)
            new = {}
            for i, (Pv, dPv, cf) in enumerate(Pcoords):
                val = -_mean_value(Pv, dPv, a, b, RBF) / (RBF(cf) * dW)
                new[pnames[i]] = [val.lower().exact_rational(), val.upper().exact_rational()]
            if last in names:
                new[last] = [a, b]
            wide = [v for v, (lo, hi) in new.items()
                    if hi - lo > target * max(QQ(1), abs(lo), abs(hi))]
            if not wide:
                break
            extra += int(bits) // 2 + 16      # shrink t further
            if extra > 64 * int(bits):
                W *= 2
        # both boxes contain the solution: intersect them
        refined = []
        for v in names:
            lo, hi = new[v]
            olo, ohi = bx[v]
            if lo > ohi or hi < olo:
                raise _NoParametrization("refined box outside msolve's box")
            refined.append([max(lo, olo), min(hi, ohi)])
        out.append(refined)
    return out


def _rough_eval(point,poly,precision):
    r"""
    Internal Function

    Function computing an approximation of the interval of the values that a
    polynomial takes on a box. Uses MPFI with precision management to obtain a
    sufficiently precise result.

    INPUT:

    - ``point`` -- list of lists; the box, as a list of intervals ``[lo, hi]``
      with rational ends, one for each variable of the parent ring of ``poly``

    - ``poly`` -- polynomial with rational coefficients, in a multivariate
      polynomial ring

    - ``precision`` -- integer; number of bits of precision, multiplied by the
      degree of ``poly`` to obtain the working precision

    OUTPUT:

    - two rational numbers; approximations of a lower and an upper bound for
      the values of ``poly`` on the box. Their signs are exactly the signs of
      these bounds: if both are positive (resp. negative), then ``poly`` is
      positive (resp. negative) on the box. The numbers themselves are rounded
      (conversion of floating-point numbers to simple rational numbers), so
      they are not guaranteed bounds.

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _rough_eval
        sage: R.<x,y> = QQ[]
        sage: point = [[1/2^32,2/2^32],[1/2^64,2/2^64]]
        sage: poly = 3*x^2 - 7*x*y + 2*y^2 - x - y + 2
        sage: _rough_eval(point,poly,64)
        (121413115499237538561/60706557763753116197, 103560668486545358013/51780334249300703267)

    ::

        sage: from sage.rings.polynomial.msolve import _rough_eval
        sage: R.<x,y> = QQ[]
        sage: point = [[-1347862638603866387463337666665404373823/340282366920938463463374607431768211456, -336965659650966596865834416666351093455/85070591730234615865843651857942052864], [-977532083714800317570673827408959882821/340282366920938463463374607431768211456, -1955064167429600635141347654817919765641/680564733841876926926749214863536422912]]
        sage: poly = 4*x - 7*y - 3
        sage: _rough_eval(point,poly,128)
        (5686176089679557472/4495316905044313921, 77611246570388580208/61357077801839888641)
    """

    varss = poly.parent().gens()
    if len(poly.variables()) == 0:
        return QQ(poly), QQ(poly)

    d = poly.degree()
    RIF64 = RealIntervalField(prec=64)
    mag_upper = abs(poly.subs({varss[i]: RIF64(point[i][0], point[i][1]) for i in range(len(varss))})).upper()

    if mag_upper == 0:
        mag_bits = precision
    else:
        mag_bits = max(0, int(mag_upper).bit_length())

    prec = min(d * precision + mag_bits + 2,(d + 64) * precision + 2)
    RIF = RealIntervalField(prec=prec)
    val = poly.subs({varss[i]: RIF(point[i][0], point[i][1]) for i in range(len(varss))})
    return QQ(val.lower()), QQ(val.upper())


def _interval_affine(mat, box, shift=None):
    r"""
    Internal Function

    Smallest box containing the image of a box by the affine map
    ``x -> mat * x + shift``, computed exactly.

    INPUT:

    - ``mat`` -- matrix with rational entries

    - ``box`` -- list of intervals ``[lo, hi]`` with rational ends, one for
      each column of ``mat``

    - ``shift`` -- list or vector of rational numbers, one for each row of
      ``mat`` (default: zero)

    OUTPUT:

    - list of intervals ``[lo, hi]`` with rational ends, one for each row of
      ``mat``

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _interval_affine
        sage: _interval_affine(matrix(QQ, [[1, -2], [3, 0]]), [[0, 1], [1, 2]], [1, 0])
        [[-3, 0], [0, 3]]
    """
    image = []
    for i in range(mat.nrows()):
        lo = hi = QQ(0) if shift is None else QQ(shift[i])
        for j in range(mat.ncols()):
            m = mat[i, j]
            if m >= 0:
                lo += m * box[j][0]
                hi += m * box[j][1]
            else:
                lo += m * box[j][1]
                hi += m * box[j][0]
        image.append([lo, hi])
    return image


def _fibre_box(point, k, list_of_matrices, sigma):
    r"""
    Internal Function

    Box of the coordinates `y_k, \ldots, y_{n-1}` (where `x = A y`) of a
    critical point of step `k`, given a box of its coordinates
    `x_k, \ldots, x_{n-1}`: on the fibre
    `y_0 = \sigma_0, \ldots, y_{k-1} = \sigma_{k-1}`, the map is exactly
    `y_{k..} = B_k (x_{k..} - A[k.., ..k] \sigma)`.

    INPUT:

    - ``point`` -- list of intervals; box of `x_k, \ldots, x_{n-1}` (an element
      of the attribute ``boxes`` of the output of :func:`_critical_points`)

    - ``k``, ``list_of_matrices``, ``sigma`` -- as in :func:`_critical_points`

    OUTPUT:

    - list of intervals ``[lo, hi]`` with rational ends; the smallest box
      containing the image of ``point`` by this map

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _fibre_box
        sage: A = matrix(QQ, [[2, 1], [1, 1]])
        sage: L = [A, A.inverse(), matrix(QQ, [[1]])]
        sage: _fibre_box([[3, 4]], 1, L, [1])
        [[2, 3]]
    """
    n = list_of_matrices[0].nrows()
    A = list_of_matrices[0]
    Bk = list_of_matrices[k + 1]
    if k == 0:
        shift = None
    else:
        shift = -Bk * (A[list(range(k, n)), list(range(k))] * vector(QQ, sigma[:k]))
    return _interval_affine(Bk, [list(iv) for iv in point], shift)


def _simplest_rational(lo, hi, open_interval=False):
    r"""
    Internal Function

    The rational number of smallest denominator in an interval, computed
    exactly. If the interval contains integers, it is the one of smallest
    absolute value.

    INPUT:

    - ``lo``, ``hi`` -- rational numbers; ends of the interval, in any order

    - ``open_interval`` -- boolean (default ``False``); whether the ends are
      excluded

    OUTPUT:

    - rational number

    Raises a ``ValueError`` if the interval is open and ``lo == hi``.

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _simplest_rational
        sage: _simplest_rational(1/3 - 1/100, 1/3 + 1/100)
        1/3
        sage: _simplest_rational(-5/7, -2/3), _simplest_rational(0, 1, True)
        (-2/3, 1/2)
    """
    def positive(lo, hi, lo_open, hi_open):
        # 0 <= lo < hi: continued fraction recursion
        fl = lo.floor()
        c = fl if (fl == lo and not lo_open) else fl + 1
        if c < hi or (c == hi and not hi_open):
            return QQ(c)
        a, b = hi - fl, lo - fl
        if b == 0:
            ra = 1 / a
            return fl + 1 / QQ(ra.floor() + 1 if hi_open else ra.ceil())
        return fl + 1 / positive(1 / a, 1 / b, hi_open, lo_open)

    lo, hi = QQ(lo), QQ(hi)
    if lo > hi:
        lo, hi = hi, lo
    if lo == hi:
        if open_interval:
            raise ValueError("empty open interval")
        return lo
    if lo < 0 < hi or (not open_interval and (lo == 0 or hi == 0)):
        return QQ(0)
    if hi <= 0:
        return -positive(-hi, -lo, open_interval, open_interval)
    return positive(lo, hi, open_interval, open_interval)


class _PrecisionError(ArithmeticError):
    r"""
    Internal exception: a certificate failed, the step must be redone with
    more precision.
    """


def _slab_certificate(f, dir_der, list_of_matrices, sigma, k, ybox, precision):
    r"""
    Internal Function

    Certified thin slab around a critical point of step `k`.

    In the coordinates `y` (`x = A y`), on the fibre `y_0 = \sigma_0, \ldots,
    y_{k-1} = \sigma_{k-1}`, the slab is `[l, h] \times B'`, where `[l, h]`
    extends the box of `y_k` and `B'` contains the box of `y_{k+1}, \ldots,
    y_{n-1}`. Interval arithmetic proves that `\partial f^A / \partial y_k`
    (``dir_der``, written in the coordinates `x`) does not vanish on the slab
    and that `f` has opposite signs on its two faces `y_k = l` and `y_k = h`.
    Then every line parallel to the `y_k` axis through `B'` meets `V(f)`
    exactly once in the slab, and the two halves of the slab are connected
    subsets of `\{f \neq 0\}` whose closures contain the critical point.

    INPUT:

    - ``f`` -- polynomial; the relabelled polynomial

    - ``dir_der`` -- polynomial; `\sum_i A_{i,k} \partial f / \partial x_i`

    - ``list_of_matrices``, ``sigma``, ``k`` -- as in :func:`_critical_points`

    - ``ybox`` -- list of intervals; box of `y_k, \ldots, y_{n-1}`
      (output of :func:`_fibre_box`)

    - ``precision`` -- integer; current precision (msolve's boxes have
      about ``2*precision`` bits)

    OUTPUT:

    - ``l``, ``h`` -- rational numbers; the two faces

    - ``yprime`` -- list of rational numbers; a point of `B'`

    - ``sl``, ``sh`` -- 1 or -1; the (opposite) signs of `f` on the faces
      `y_k = l` and `y_k = h`

    Raises ``_PrecisionError`` if the certificate fails.

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _slab_certificate
        sage: R.<x,y> = QQ[]
        sage: f = x^2 + y^2 - 1
        sage: I = matrix.identity(QQ, 2)
        sage: L = [I, I, matrix.identity(QQ, 1)]
        sage: box = [[-1, -1], [0, 0]]       # the critical point (-1, 0)
        sage: l, h, yp, sl, sh = _slab_certificate(f, f.derivative(x), L, [], 0, box, 32)
        sage: l < -1 < h, yp, sl, sh
        (True, [0], 1, -1)
    """
    A = list_of_matrices[0]
    lo, hi = ybox[0]
    scale = max(QQ(1), abs(lo), abs(hi))
    fixed = [[s, s] for s in sigma[:k]]
    # [l, h] extends the box of y_k by about delta on each side; B' widens
    # the box of the other coordinates by a margin much smaller than delta,
    # so that the faces, where |f| is about delta |df^A/dy_k|, stay far from
    # the interval overestimation, while the chosen rational points have
    # smaller heights than msolve's boxes
    for e in (precision // 2, precision, (3 * precision) // 2):
        delta = scale / QQ(2) ** e
        l = _simplest_rational(lo - 2 * delta, lo - delta, True)
        h = _simplest_rational(hi + delta, hi + 2 * delta, True)
        Bp = []
        for a, b in ybox[1:]:
            w = max(QQ(1), abs(a), abs(b)) / QQ(2) ** (e + precision // 2)
            Bp.append([a - w, b + w])
        slab = _interval_affine(A, fixed + [[l, h]] + Bp)
        low, up = _rough_eval(slab, dir_der, precision)
        if low <= 0 <= up:
            continue
        signs = []
        for face in (l, h):
            low, up = _rough_eval(_interval_affine(A, fixed + [[face, face]] + Bp), f, precision)
            signs.append(1 if low > 0 else (-1 if up < 0 else 0))
        if 0 not in signs and signs[0] != signs[1]:
            yprime = [_simplest_rational(a, b) for a, b in Bp]
            return l, h, yprime, signs[0], signs[1]
    raise _PrecisionError("slab certificate failed")


def _transverse_intersection(f, list_of_matrices, sigma, k, ybox, l, h, yprime, threads, precision):
    r"""
    Internal Function

    The paper's two points `\xi' \pm \lambda a` around a critical point of
    step `k`, where `a = A e_k` is the `k`-th column of `A`, `\xi'` a rational
    point of the certified slab of :func:`_slab_certificate` on the fibre,
    and `0 < \lambda < 1`. The polynomial `u \mapsto f(\xi' + u a)` has exactly
    one real root in the slab; `\lambda` is larger than the absolute value of
    this root, and smaller than those of all the other real roots.

    The real roots are isolated by msolve, with one or a few univariate calls.
    These calls are always run without messages, which would drown those of the
    computation of the critical points.

    INPUT:

    - ``f`` -- polynomial; the relabelled polynomial

    - ``list_of_matrices``, ``sigma``, ``k`` -- as in :func:`_critical_points`

    - ``ybox`` -- list of intervals; box of `y_k, \ldots, y_{n-1}`
      (output of :func:`_fibre_box`)

    - ``l``, ``h``, ``yprime`` -- the two faces of the slab and the point of
      `B'`; first outputs of :func:`_slab_certificate`

    - ``threads`` -- integer; number of threads to be used by msolve in
      computation

    - ``precision`` -- integer; current precision (the roots are isolated with
      ``2*precision`` bits, or more if needed)

    OUTPUT:

    - two lists of rational numbers; the points `\xi' - \lambda a` and
      `\xi' + \lambda a`, in the relabelled variables. They lie in the same
      connected components of `\{f \neq 0\}` as the halves of the slab
      containing the faces `y_k = l` and `y_k = h` respectively.

    Raises ``_PrecisionError`` if the precision is not sufficient.

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _transverse_intersection
        sage: R.<x,y> = QQ[]
        sage: f = x^2 + y^2 - 1
        sage: I = matrix.identity(QQ, 2)
        sage: L = [I, I, matrix.identity(QQ, 1)]
        sage: box = [[-1, -1], [0, 0]]
        sage: _transverse_intersection(f, L, [], 0, box, -9/8, -7/8, [0], 1, 32) # optional - msolve
        ([-3/2, 0], [-1/2, 0])
    """
    A = list_of_matrices[0]
    n = A.nrows()
    lo, hi = ybox[0]
    yk = _simplest_rational(lo, hi)
    xa = list(A * vector(QQ, list(sigma[:k]) + [yk] + list(yprime)))
    a = [A[i, k] for i in range(n)]
    UnivarRing = PolynomialRing(QQ, "ttttt")
    MultivarRing = PolynomialRing(QQ, 1, UnivarRing.variable_name())
    t = UnivarRing.gen()
    variables = f.parent().gens()
    transverse_poly = MultivarRing(f.subs({variables[i]: xa[i] + a[i] * t for i in range(n)}))
    if transverse_poly.degree() <= 0:
        raise _PrecisionError("constant polynomial on the transverse line")
    uL, uH = l - yk, h - yk          # the slab, in the parameter of the line
    prec = 2 * precision
    for _ in range(4):
        ms_out = _run_msolve(MultivarRing.ideal(transverse_poly), ['-P', '0', '-v', '0', '-t', f"{threads}", '-p', f"{prec}"])
        inter = _format_output_msolve_intervals(ms_out)
        roots = [] if inter[0] == -1 else [r[0] for r in inter[1][1]]
        inside = [r for r in roots if uL < r[0] and r[1] < uH]
        outside = [r for r in roots if r[1] < uL or r[0] > uH]
        if len(inside) + len(outside) == len(roots):
            break
        prec *= 2
    else:
        raise _PrecisionError("roots on the transverse line straddle the slab")
    if len(inside) != 1:
        raise _PrecisionError("%d roots in the slab" % len(inside))
    r_in = max(abs(inside[0][0]), abs(inside[0][1]))
    r_out = min([min(abs(r[0]), abs(r[1])) for r in outside] + [QQ(1)])
    if r_out <= r_in:
        raise _PrecisionError("no room for the translation")
    lambd = _simplest_rational(r_in, r_out, True)
    left_pt = [xa[i] - lambd * a[i] for i in range(n)]
    right_pt = [xa[i] + lambd * a[i] for i in range(n)]
    return left_pt, right_pt


def _smooth_points_per_component(poly, threads, msolve_verbose, precision, inequation, isempty, changevar=True, _retry=0, translation="line", max_precision=None, check_infinity=False, random_size=32, _reason=None):
    r"""
    Internal Function

    Main function computing the points per connected components, when V(poly)
    is smooth (this is not checked).

    INPUT:

    - ``poly`` -- polynomial with rational coefficients, in a multivariate
      polynomial ring (possibly with a single variable)

    - ``threads`` -- integer; number of threads to be used by msolve in
      computation

    - ``msolve_verbose`` -- 0, 1 or 2; msolve parameter for explicit
      description of computations, ranging from 0 (no desc) to 2 (full desc)

    - ``precision`` -- integer; initial precision (critical points are isolated
      with ``2*precision`` bits); doubled when a certificate fails

    - ``inequation`` -- boolean; computes points per
      connected components of {x in R^n : f(x) =/= 0} if set to ``True``, and
      of {x in R^n : f(x) > 0} if set to ``False``

    - ``isempty`` -- boolean; if set to ``True``,
      computation stops as soon as a point in the set is computed

    - ``changevar`` -- boolean (default ``True``); uses A = Identity and
      sigma = [1,...,1] if set to ``False``

    - ``_retry`` -- integer (default 0); inner variable counting how many
      attempts have been made at trying to obtain generic random choices
      (main function gives up after 3 attempts)

    - ``translation`` -- ``"line"`` (default) or ``"tube"``; see
      :func:`points_per_components_single_inequality`

    - ``max_precision`` -- integer (default ``4*precision``); maximal
      precision reached when certificates fail, after which new random
      choices are made

    - ``check_infinity`` -- boolean (default ``False``); only with
      ``changevar=False``: if set to ``True``, before any critical point is
      computed, the identity must pass the sufficient condition at infinity
      of :func:`_check_at_infinity` or, failing that, the degree test of
      :func:`_compare_polar_degrees`; otherwise an error is raised

    - ``random_size`` -- positive integer (default 32); the entries of A and
      of sigma are drawn uniformly among the non-zero integers of
      [-random_size, random_size] (only used for the degree test if
      ``changevar`` is ``False``)

    - ``_reason`` -- string or ``None`` (default); inner variable giving the
      reason of the last restart

    OUTPUT:

    - list of lists; each sublist corresponds to the coordinates of a
      rational point, in the variables of ``poly``. If ``isempty`` is ``True``,
      the list contains at most one point.

    Raises a ``RuntimeError`` if no generic choice is found after 3 attempts
    (the message gives the reason of the last failure) or, if ``changevar`` is
    ``False``, if the identity is not generic or fails both checks at
    infinity.
    Raises a ``ValueError`` if ``check_infinity`` is ``True`` and ``changevar``
    is ``True``.

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import _smooth_points_per_component
        sage: R.<x,y> = QQ[]
        sage: f = x^2 + y^2 - 1
        sage: pts = _smooth_points_per_component(f, 1, 0, 64, True, False) # optional - msolve
        sage: sorted(set(sign(f(*p)) for p in pts)) # optional - msolve
        [-1, 1]

    The line x = 1 is tangent to the circle::

        sage: _smooth_points_per_component(f, 1, 0, 64, True, False, changevar=False) # optional - msolve
        Traceback (most recent call last):
        ...
        RuntimeError: The identity change of variables (changevar=False) is not generic for this polynomial: ...
    """

    if check_infinity and changevar:
        raise ValueError("check_infinity=True is only available with changevar=False")
    if _retry > 2:
        raise RuntimeError("Failed to find a valid change of variables after 3 attempts."
                           + ("" if _reason is None else " Last failure: " + _reason))
    if max_precision is None:
        max_precision = 4 * precision
    # Setting up correct parent rings and variables
    R = poly.parent()
    variables = list(R.gens())
    n = len(variables)

    # Re-naming variables to have the increasing partial derivatives degree
    original_poly = poly
    order, f = _derivative_order(poly)

    # Generating the change of variable matrix A, with its partial inverses
    list_of_matrices = _grp_random_matrix(n, changevar, random_size)
    A = list_of_matrices[0]

    # Generating the specialisation point sigma
    if changevar:
        sigma = [_random_nonzero_integer(random_size) for i in range(n-1)]
    else:
        sigma = [1 for i in range(n-1)]

    # Pre-computing partial derivatives of f to avoid unnecessary computations
    der_list = [f.derivative(variables[i]) for i in range(n)]

    # Note that f^A = f(A x), which is dense in general, is never computed.

    # Restart with new random choices when they are not generic.
    def restart(reason):
        if not changevar:
            raise RuntimeError("The identity change of variables (changevar=False) "
                               "is not generic for this polynomial: " + reason)
        return _smooth_points_per_component(original_poly, threads, msolve_verbose, precision, inequation, isempty, changevar, _retry+1, translation, max_precision, check_infinity, random_size, reason)

    # Checks at infinity for the identity, before any critical point is
    # computed: the sufficient condition on the top degree component of f,
    # then, if it fails, the degree test. No random change of variables is
    # launched automatically.
    if check_infinity:
        reason = _check_at_infinity(f, list_of_matrices, threads, msolve_verbose)
        if reason is not None:
            reason_degree = _compare_polar_degrees(f, threads, msolve_verbose, random_size)
            if reason_degree is not None:
                raise RuntimeError("The identity projection is most likely not generic enough "
                                   "for this polynomial (check_infinity failed: " + reason + "; "
                                   + reason_degree + "); a random change of variables "
                                   "(changevar=True) is advised.")

    # Initialising final solutions list
    Sols = []

    # Main for loop
    for k in range(n):
        # df^A/dy_k, written in the coordinates x
        dir_der = sum(A[i, k] * der_list[i] for i in range(n))
        prec = precision
        # Obtaining approximations to critical points
        crit = _critical_points(f, threads, msolve_verbose, 2*prec, k, n, list_of_matrices, sigma, variables, der_list)

        # In case we have infinitely many of them
        if crit.status > 0:
            return restart("infinitely many critical points at step %d" % k)

        boxes = crit.boxes
        while True:
            # When a certificate fails, the step is redone with more precision.
            try:
                Solsk = []
                for point in boxes:
                    ybox = _fibre_box(point, k, list_of_matrices, sigma)
                    l, h, yprime, sl, sh = _slab_certificate(f, dir_der, list_of_matrices, sigma, k, ybox, prec)
                    if translation == "line":
                        left, right = _transverse_intersection(f, list_of_matrices, sigma, k, ybox, l, h, yprime, threads, prec)
                    else:
                        left = list(A * vector(QQ, list(sigma[:k]) + [l] + yprime))
                        right = list(A * vector(QQ, list(sigma[:k]) + [h] + yprime))
                    # exact check of the signs
                    for pt, s in ((left, sl), (right, sh)):
                        value = f(*pt)
                        if value == 0 or (value > 0) != (s > 0):
                            raise _PrecisionError("exact sign check failed")
                        Solsk.append((pt, s))
                break
            except _PrecisionError as err:
                if 2 * prec > max_precision:
                    return restart("%s at step %d with precision %d" % (err, k, prec))
                prec *= 2
                # the boxes are refined from the parametrization (no new
                # Groebner basis); msolve is called again only if the
                # parametrization cannot be used
                try:
                    boxes = _refine_boxes(crit, 2 * prec)
                except _NoParametrization:
                    crit = _critical_points(f, threads, msolve_verbose, 2*prec, k, n, list_of_matrices, sigma, variables, der_list)
                    if crit.status > 0:
                        return restart("infinitely many critical points at step %d" % k)
                    boxes = crit.boxes

        # Back to the original variables
        for pt, s in Solsk:
            if inequation or s > 0:
                pt = _undo_derivative_order(pt, order)
                if isempty:
                    return [pt]
                Sols.append(pt)

    # The final point is dropped if it lies on V(f): the points of the last
    # step then cover its line.
    final_point = list(list_of_matrices[0]*vector(QQ, sigma + [0]))
    value = f(*final_point)
    if value != 0 and (inequation or value > 0):
        final_point = _undo_derivative_order(final_point, order)
        if isempty:
            return [final_point]
        Sols.append(final_point)
    return Sols


def points_per_components_single_inequality(poly, threads, msolve_verbose, precision=128, inequation=True, isempty=False, changevar=True, proof=False, translation="line", max_precision=None, check_infinity=False, random_size=32):
    r"""
    Function computing points per connected component of a semi-algebraic set
    defined by a single polynomial inequation or inequality.

    INPUT:

    - ``poly`` -- univariate or multivariate polynomial with rational
      coefficients, defining a smooth hypersurface

    - ``threads`` -- integer; number of threads to be used by msolve in
      computation

    - ``msolve_verbose`` -- 0, 1 or 2; msolve parameter for explicit
      description of computations, ranging from 0 (no desc) to 2 (full desc);
      msolve's messages are printed

    - ``precision`` -- integer; number of bits of precision used by msolve
      for real root approximation (critical points are isolated with
      ``2*precision`` bits); doubled automatically when a certificate fails

    - ``inequation`` -- boolean (default ``True``); computes points per
      connected components of {x in R^n : f(x) =/= 0} if set to ``True``, and
      of {x in R^n : f(x) > 0} if set to ``False``

    - ``isempty`` -- boolean (default ``False``); if set to ``True``,
      computation stops as soon as a point in the set is computed

    - ``changevar`` -- boolean (default ``True``); uses A = Identity and
      sigma = [1,...,1] if set to ``False``. These choices may not be generic,
      in which case an error is raised.

    - ``proof`` -- boolean (default ``False``); inner sagemath variable to
      recall that the algorithm is based on msolve, which relies on
      heuristics. Raises an appropriate error if set to ``True``

    - ``translation`` -- ``"line"`` (default) or ``"tube"``; how the two
      points around each critical point are chosen: ``"line"``, as in
      [BGS2026]_, on a line through (a rational approximation of) the critical
      point, along a column of the change of variables matrix (one or a few
      univariate msolve calls per critical point); ``"tube"``, on the two faces
      of the certified slab around the critical point (no msolve call). Both
      give points in the same connected components.

    - ``max_precision`` -- integer (default ``4*precision``); maximal
      precision reached when certificates fail, after which new random
      choices are made

    - ``check_infinity`` -- boolean (default ``False``); only available with
      ``changevar=False`` (``ValueError`` otherwise). The identity can miss
      connected components without any error, because of asymptotes (see the
      examples). If set to ``True``, two tests are made before any critical
      point is computed:

      - a sufficient condition for the identity to behave at infinity as a
        proper projection at every step: the homogeneous component of top
        degree of the polynomial, restricted to the directions of the fibres
        of each step, is non-zero and defines a smooth projective hypersurface
        (see :func:`_check_at_infinity`). Cost: at most `n - 2` calls to msolve
        modulo a prime, on homogeneous systems of degree `\deg f - 1` with at
        most `n - 1` variables (none for `n \leq 2`). It fails, although the
        identity may be suitable, when the projective hypersurface defined by
        this component is singular along a curve or more (e.g. when the
        component is a power);

      - only if the first one fails, a degree test: at each step but the last,
        the number of complex critical points (counted with multiplicities)
        must be the same for the identity as for a random change of
        variables; a lower number means that critical points escape to
        infinity (see :func:`_compare_polar_degrees`). Cost: about `2(n-1)`
        Gröbner bases modulo a prime, on systems of the size of those of the
        computation.

      If both tests fail, a ``RuntimeError`` is raised, advising a random
      change of variables (``changevar=True``), which is not launched
      automatically; otherwise the computation goes on as usual. The first
      test only certifies the behaviour at infinity, the second one is a
      heuristic, and both work over the complex numbers (see the examples).

    - ``random_size`` -- positive integer (default 32); the entries of the
      random change of variables matrix and the coordinates of the random
      specialisation point are drawn uniformly among the non-zero integers of
      ``[-random_size, random_size]`` (with ``changevar=False``, only used by
      the degree test of ``check_infinity``)

    OUTPUT:

    - list of lists; each sublist corresponds to the coordinates of a
      rational point. There is at least one point in each connected component,
      possibly several. If ``isempty`` is ``True``, the list contains a single
      point, or is empty if the set is empty.

    EXAMPLES::

        sage: from sage.rings.polynomial.msolve import points_per_components_single_inequality
        sage: R.<x,y> = QQ[]
        sage: f = 2*x^2 - 7*x*y + 5*y^2 - 3*x + y - 2
        sage: pts = points_per_components_single_inequality(f, 1, 0, 32, True, False, False) # optional - msolve
        sage: len(pts) # optional - msolve
        9
        sage: sorted(set((sign(f(*p)), f(*p) < 0 and p[0] - p[1] + 2/3 > 0) for p in pts)) # optional - msolve
        [(-1, False), (-1, True), (1, False)]

    The three connected components of the complement of this hyperbola are
    reached: the region `f > 0` between its branches (it contains the centre
    `(-23/9, -17/9)`, where `f = 8/9`), and the two regions `f < 0` inside the
    branches, separated by the asymptote `x - y + 2/3 = 0`.

    With a random change of variables, and a relabelling of the variables by
    a 3-cycle::

        sage: R.<x,y,z> = QQ[]
        sage: f = x^3 + y + z^2 - 2
        sage: set_random_seed(1)
        sage: pts = points_per_components_single_inequality(f, 1, 0) # optional - msolve
        sage: sorted(set(sign(f(*p)) for p in pts)) # optional - msolve
        [-1, 1]
        sage: set_random_seed(1)
        sage: pts = points_per_components_single_inequality(f, 1, 0, translation="tube") # optional - msolve
        sage: sorted(set(sign(f(*p)) for p in pts)) # optional - msolve
        [-1, 1]

    Points with `f > 0` only, and a single point::

        sage: pts = points_per_components_single_inequality(f, 1, 0, inequation=False) # optional - msolve
        sage: all(f(*p) > 0 for p in pts) # optional - msolve
        True
        sage: len(points_per_components_single_inequality(f, 1, 0, isempty=True)) # optional - msolve
        1

    Two concentric spheres (three connected components)::

        sage: r2 = x^2 + y^2 + z^2
        sage: f = (r2 - 1) * (r2 - 4)
        sage: pts = points_per_components_single_inequality(f, 1, 0) # optional - msolve
        sage: sorted(set((r2(*p) > 1) + (r2(*p) > 4) for p in pts)) # optional - msolve
        [0, 1, 2]

    A vertical asymptote: with the identity change of variables, the
    projection on the `x`-axis is not proper on the hyperbola `(x - 1) y = 1`,
    and the fibre `x = 1` misses it. No error is raised, but only one of the
    three connected components of the complement is reached::

        sage: R.<x,y> = QQ[]
        sage: f = (x - 1)*y - 1
        sage: points_per_components_single_inequality(f, 1, 0, changevar=False) # optional - msolve
        [[1, 0]]

    The checks at infinity detect it, before any critical point is computed:
    the leading form `xy` vanishes on the vertical direction, and the
    identity has no critical point at step 0 where a random projection has
    two::

        sage: points_per_components_single_inequality(f, 1, 0, changevar=False, check_infinity=True) # optional - msolve
        Traceback (most recent call last):
        ...
        RuntimeError: The identity projection is most likely not generic enough for this polynomial (check_infinity failed: the fibres of step 0 have an asymptotic direction (the leading form of f vanishes on them); at step 0, the identity has 0 critical points against 2 for a random change of variables (counted with multiplicities): some go to infinity); a random change of variables (changevar=True) is advised.

    As advised, a random change of variables reaches the three connected
    components (the check is not available then)::

        sage: set_random_seed(1)
        sage: pts = points_per_components_single_inequality(f, 1, 0) # optional - msolve
        sage: sorted(set((sign(f(*p)), sign(p[0] - 1) if f(*p) > 0 else 0) for p in pts)) # optional - msolve
        [(-1, 0), (1, -1), (1, 1)]
        sage: points_per_components_single_inequality(f, 1, 0, check_infinity=True)
        Traceback (most recent call last):
        ...
        ValueError: check_infinity=True is only available with changevar=False

    Smaller random coefficients (non-zero integers between -3 and 3)::

        sage: g = x^2 + y^2 - 1
        sage: pts = points_per_components_single_inequality(g, 1, 0, random_size=3) # optional - msolve
        sage: sorted(set(sign(g(*p)) for p in pts)) # optional - msolve
        [-1, 1]
        sage: points_per_components_single_inequality(g, 1, 0, random_size=0)
        Traceback (most recent call last):
        ...
        ValueError: random_size must be a positive integer

    Here the homogeneous component of top degree is the cube `x^3`, so the
    first test fails whatever the coordinates; but no critical point escapes
    to infinity, so the degree test passes and the computation goes on::

        sage: R.<x,y,z> = QQ[]
        sage: g = x^3 + y + z^2 + 5
        sage: from sage.rings.polynomial.msolve import _check_at_infinity, _derivative_order, _grp_random_matrix
        sage: _check_at_infinity(_derivative_order(g)[1], _grp_random_matrix(3, False), 1, 0) # optional - msolve
        'the fibres of step 0 are singular at infinity (...)'
        sage: pts = points_per_components_single_inequality(g, 1, 0, changevar=False, check_infinity=True) # optional - msolve
        sage: sorted(set(sign(g(*p)) for p in pts)) # optional - msolve
        [-1, 1]

    Both tests work over the complex numbers. The asymptotes of the curve
    `(x^2 + 1) y = 1` are the lines `x = \pm i`: critical points escape to
    them, so both tests fail, although they are not real and the identity is
    suitable here::

        sage: R.<x,y> = QQ[]
        sage: f = (x^2 + 1)*y - 1
        sage: pts = points_per_components_single_inequality(f, 1, 0, changevar=False) # optional - msolve
        sage: sorted(set(sign(f(*p)) for p in pts)) # optional - msolve
        [-1, 1]
        sage: points_per_components_single_inequality(f, 1, 0, changevar=False, check_infinity=True) # optional - msolve
        Traceback (most recent call last):
        ...
        RuntimeError: The identity projection is most likely not generic enough for this polynomial (check_infinity failed: the fibres of step 0 have an asymptotic direction (...); at step 0, the identity has 0 critical points against 4 for a random change of variables (...); a random change of variables (changevar=True) is advised.

    ::

        sage: from sage.rings.polynomial.msolve import points_per_components_single_inequality
        sage: R.<x,y> = QQ[]
        sage: f = x^2 + y^2
        sage: points_per_components_single_inequality(f, 1, 0, 128, True, False, False) # optional - msolve
        Traceback (most recent call last):
        ...
        ValueError: Input polynomial does not define a smooth hypersurface, this case is not yet implemented.
    """

    if sage.structure.proof.proof.get_flag(proof, "polynomial"):
        raise ValueError("msolve relies on heuristics; please use proof=False.")

    R = poly.parent()
    if R.base_ring() is not QQ:
        raise NotImplementedError(f"unsupported base ring: {R.base_ring()}")
    if not isinstance(R, MPolynomialRing_base):
        poly = PolynomialRing(QQ, 1, R.variable_name())(poly)
    if translation not in ("line", "tube"):
        raise ValueError("translation must be 'line' or 'tube'")
    if check_infinity and changevar:
        raise ValueError("check_infinity=True is only available with changevar=False")
    if random_size not in ZZ or random_size < 1:
        raise ValueError("random_size must be a positive integer")

    if not _is_smooth(poly, threads, msolve_verbose):
        raise ValueError("Input polynomial does not define a smooth hypersurface, this case is not yet implemented.")
    return _smooth_points_per_component(poly, threads, msolve_verbose, precision, inequation, isempty, changevar, 0, translation, max_precision, check_infinity, ZZ(random_size))
