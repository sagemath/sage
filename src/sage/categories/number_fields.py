r"""
Number fields
"""
# ****************************************************************************
#  Copyright (C) 2005      David Kohel <kohel@maths.usyd.edu>
#                          William Stein <wstein@math.ucsd.edu>
#                2008      Teresa Gomez-Diaz (CNRS) <Teresa.Gomez-Diaz@univ-mlv.fr>
#                2008-2009 Nicolas M. Thiery <nthiery at users.sf.net>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#                  https://www.gnu.org/licenses/
# *****************************************************************************

from sage.categories.category_singleton import Category_singleton
from sage.categories.fields import Fields


class NumberFields(Category_singleton):
    r"""
    The category of number fields.

    EXAMPLES:

    We create the category of number fields::

        sage: C = NumberFields()
        sage: C
        Category of number fields

    By definition, it is infinite::

        sage: NumberFields().Infinite() is NumberFields()
        True

    Notice that the rational numbers `\QQ` *are* considered as
    an object in this category::

        sage: RationalField() in C
        True

    However, we can define a degree 1 extension of `\QQ`, which is of
    course also in this category::

        sage: x = PolynomialRing(RationalField(), 'x').gen()
        sage: K = NumberField(x - 1, 'a'); K                                            # needs sage.rings.number_field
        Number Field in a with defining polynomial x - 1
        sage: K in C                                                                    # needs sage.rings.number_field
        True

    Number fields all lie in this category, regardless of the name
    of the variable::

        sage: K = NumberField(x^2 + 1, 'a')                                             # needs sage.rings.number_field
        sage: K in C                                                                    # needs sage.rings.number_field
        True

    TESTS::

        sage: TestSuite(NumberFields()).run()
    """

    def super_categories(self):
        """
        EXAMPLES::

            sage: NumberFields().super_categories()
            [Category of infinite fields]
        """
        return [Fields().Infinite()]

    def __contains__(self, x) -> bool:
        r"""
        Return ``True`` if ``x`` is a number field.

        EXAMPLES::

            sage: x = polygen(QQ, 'x')
            sage: NumberField(x^2 + 1, 'a') in NumberFields()                           # needs sage.rings.number_field
            True
            sage: QuadraticField(-97, 'theta') in NumberFields()                        # needs sage.rings.number_field
            True
            sage: CyclotomicField(97) in NumberFields()                                 # needs sage.rings.number_field
            True

        Note that the rational numbers QQ are a number field::

            sage: QQ in NumberFields()
            True
            sage: ZZ in NumberFields()
            False
        """
        from sage.rings.number_field.number_field_base import NumberField
        return isinstance(x, NumberField)

    def _call_(self, x):
        r"""
        Construct an object in this category from the data in ``x``,
        or raise a :exc:`TypeError`.

        EXAMPLES::

            sage: C = NumberFields()
            sage: x = polygen(QQ, 'x')

            sage: C(QQ)
            Rational Field

            sage: C(NumberField(x^2 + 1, 'a'))                                          # needs sage.rings.number_field
            Number Field in a with defining polynomial x^2 + 1

            sage: C(UnitGroup(NumberField(x^2 + 1, 'a')))  # indirect doctest           # needs sage.rings.number_field
            Number Field in a with defining polynomial x^2 + 1

            sage: C(ZZ)
            Traceback (most recent call last):
            ...
            TypeError: unable to canonically associate a number field to Integer Ring
        """
        try:
            return x.number_field()
        except AttributeError:
            raise TypeError("unable to canonically associate a number field to %s" % x)

    class ParentMethods:
        def zeta_function(self, prec=53,
                          max_imaginary_part=0,
                          algorithm='pari'):
            r"""
            Return the Dedekind zeta function of this number field.

            Actually, this returns an interface for computing with the
            Dedekind zeta function `\zeta_F(s)` of the number field `F`.

            INPUT:

            - ``prec`` -- integer (default: 53); bits of precision

            - ``max_imaginary_part`` -- real (default: 0)

            - ``algorithm`` -- ignored

            OUTPUT: the zeta function of this number field

            This returns an interface to Pari's
            own general implementation of `L`-functions.

            EXAMPLES::

                sage: K.<a> = NumberField(ZZ['x'].0^2 + ZZ['x'].0 - 1)                  # needs sage.rings.number_field
                sage: Z = K.zeta_function(); Z                                          # needs sage.rings.number_field sage.symbolic
                PARI zeta function associated to Number Field in a
                 with defining polynomial x^2 + x - 1
                sage: Z(-1)                                                             # needs sage.rings.number_field sage.symbolic
                0.0333333333333333

                sage: x = polygen(QQ, 'x')
                sage: L.<a, b, c> = NumberField([x^2 - 5, x^2 + 3, x^2 + 1])            # needs sage.rings.number_field
                sage: Z = L.zeta_function()                                             # needs sage.rings.number_field sage.symbolic
                sage: Z(5)                                                              # needs sage.rings.number_field sage.symbolic
                1.00199015670185

            TESTS::

                sage: QQ.zeta_function()                                                # needs sage.symbolic
                PARI zeta function associated to Rational Field
            """
            from sage.lfunctions.pari import LFunction, lfun_number_field
            Z = LFunction(lfun_number_field(self), prec=prec,
                          max_im=max_imaginary_part)
            Z.rename(f'PARI zeta function associated to {self}')
            return Z

        def complex_embeddings(self, prec=53):
            r"""
            Return all homomorphisms of this number field into the approximate
            complex field with precision ``prec``.

            This always embeds into an MPFR based complex field.  If you
            want embeddings into the 53-bit double precision, which is
            faster, use ``self.embeddings(CDF)``.

            EXAMPLES::

                sage: # needs sage.rings.number_field
                sage: x = polygen(QQ, 'x')
                sage: k.<a> = NumberField(x^5 + x + 17)
                sage: v = k.complex_embeddings()
                sage: ls = [phi(k.0^2) for phi in v]; ls  # random order
                [2.97572074038...,
                 -2.40889943716 + 1.90254105304*I,
                 -2.40889943716 - 1.90254105304*I,
                 0.921039066973 + 3.07553311885*I,
                 0.921039066973 - 3.07553311885*I]
                sage: K.<a> = NumberField(x^3 + 2)
                sage: ls = K.complex_embeddings(); ls  # random order
                [
                Ring morphism:
                  From: Number Field in a with defining polynomial x^3 + 2
                  To:   Complex Double Field
                  Defn: a |--> -1.25992104989...,
                Ring morphism:
                  From: Number Field in a with defining polynomial x^3 + 2
                  To:   Complex Double Field
                  Defn: a |--> 0.629960524947 - 1.09112363597*I,
                Ring morphism:
                  From: Number Field in a with defining polynomial x^3 + 2
                  To:   Complex Double Field
                  Defn: a |--> 0.629960524947 + 1.09112363597*I
                ]

            Cyclotomic fields::

                sage: CyclotomicField(5).complex_embeddings()                           # needs sage.rings.number_field
                [Ring morphism:
                   From: Cyclotomic Field of order 5 and degree 4
                   To:   Complex Field with 53 bits of precision
                   Defn: zeta5 |--> 0.309016994374947 + 0.951056516295154*I,
                 Ring morphism:
                   From: Cyclotomic Field of order 5 and degree 4
                   To:   Complex Field with 53 bits of precision
                   Defn: zeta5 |--> -0.809016994374947 + 0.587785252292473*I,
                 Ring morphism:
                   From: Cyclotomic Field of order 5 and degree 4
                   To:   Complex Field with 53 bits of precision
                   Defn: zeta5 |--> -0.809016994374947 - 0.587785252292473*I,
                 Ring morphism:
                   From: Cyclotomic Field of order 5 and degree 4
                   To:   Complex Field with 53 bits of precision
                   Defn: zeta5 |--> 0.309016994374947 - 0.951056516295154*I]

            The rational field::

                sage: [phi.codomain() for phi in QQ.complex_embeddings(100)]            # needs sage.rings.real_mpfr
                [Complex Field with 100 bits of precision]
            """
            from sage.rings.complex_mpfr import ComplexField
            return self.embeddings(ComplexField(prec))

        def real_embeddings(self, prec=53):
            r"""
            Return all homomorphisms of this number field into the approximate
            real field with precision ``prec``.

            This always embeds into an MPFR based real field.  If you
            want embeddings into the 53-bit double precision, which is
            faster, use ``self.embeddings(RDF)``.

            .. NOTE::

                This function uses finite precision real numbers.
                In functions that should output proven results, one
                could use ``self.embeddings(AA)`` instead.

            EXAMPLES::

                sage: # needs sage.rings.number_field
                sage: x = polygen(QQ, 'x')
                sage: K.<a> = NumberField(x^3 + 2)
                sage: K.real_embeddings()
                [Ring morphism:
                   From: Number Field in a with defining polynomial x^3 + 2
                   To:   Real Field with 53 bits of precision
                   Defn: a |--> -1.25992104989487]
                sage: K.real_embeddings(16)
                [Ring morphism:
                   From: Number Field in a with defining polynomial x^3 + 2
                   To:   Real Field with 16 bits of precision
                   Defn: a |--> -1.260]
                sage: K.real_embeddings(100)
                [Ring morphism:
                   From: Number Field in a with defining polynomial x^3 + 2
                   To:   Real Field with 100 bits of precision
                   Defn: a |--> -1.2599210498948731647672106073]

            As this is a numerical function, the number of embeddings
            may be incorrect if the precision is too low::

                sage: # needs sage.rings.number_field
                sage: K = NumberField(x^2 + 2*10^1000*x + 10^2000 + 1, 'a')
                sage: len(K.real_embeddings())
                2
                sage: len(K.real_embeddings(100))
                2
                sage: len(K.real_embeddings(10000))
                0
                sage: len(K.embeddings(AA))
                0

            Mostly, of course, there are no such embeddings for cyclotomic
            fields::

                sage: # needs sage.rings.number_field
                sage: len(CyclotomicField(4).real_embeddings())
                0
                sage: CyclotomicField(2).real_embeddings()
                [Ring morphism:
                   From: Cyclotomic Field of order 2 and degree 1
                   To:   Real Field with 53 bits of precision
                   Defn: -1 |--> -1.00000000000000]

            The rational field::

                sage: # needs sage.rings.real_mpfr
                sage: QQ.real_embeddings()
                [Generic map:
                   From: Rational Field
                   To:   Real Field with 53 bits of precision]
                sage: QQ.real_embeddings(100)
                [Generic map:
                   From: Rational Field
                   To:   Real Field with 100 bits of precision]

            TESTS:

            The precision of a real embedding of `\QQ` can be increased
            (:issue:`43362`)::

                sage: # needs sage.rings.number_field
                sage: from sage.rings.number_field.number_field import refine_embedding
                sage: refine_embedding(QQ.places()[0]).codomain()
                Real Field with 106 bits of precision
            """
            from sage.rings.real_mpfr import RealField
            return self.embeddings(RealField(prec))

        def _test_absolute_disc(self, **options):
            r"""
            Run basic tests for the method :meth:`absolute_discriminant` of ``self``.

            See the documentation for :class:`TestSuite` for information on
            further options.

            INPUT:

            - ``options`` -- any keyword arguments accepted by :meth:`_tester`

            EXAMPLES::

                sage: x = polygen(ZZ, 'x')
                sage: S = NumberField(x**3 - x - 1, 'a')                                # needs sage.rings.number_field
                sage: S._test_absolute_disc()                                           # needs sage.rings.number_field
            """
            from sage.rings.integer import Integer
            tester = self._tester(**options)
            tester.assertIsInstance(self.absolute_discriminant(), Integer)

    class ElementMethods:
        pass
