"""
MathML output support

In order to support MathML formatting, an object should define a special
method _mathml_(self) that returns its MathML representation.
"""

# *****************************************************************************
#
#   Sage: Open Source Mathematical Software
#
#       Copyright (C) 2005 William Stein <wstein@gmail.com>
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
#                  http://www.gnu.org/licenses/
# *****************************************************************************

from __future__ import annotations

from typing import Any


def list_function(x: list) -> str:
    """
    Return the MathML version of the list ``x``.

    EXAMPLES::

        sage: from sage.misc.mathml import list_function
        sage: list_function([1, 2])
        'MATHML version of the list [1, 2]'
    """
    return 'MATHML version of the list %s' % (x,)


def tuple_function(x: tuple) -> str:
    """
    Return the MathML version of the tuple ``x``.

    EXAMPLES::

        sage: from sage.misc.mathml import tuple_function
        sage: tuple_function((1, 2))
        'MATHML version of the tuple (1, 2)'
    """
    return 'MATHML version of the tuple %s' % (x,)


def bool_function(x: bool) -> str:
    """
    Return the MathML version of the boolean ``x``.

    EXAMPLES::

        sage: from sage.misc.mathml import bool_function
        sage: bool_function(True)
        'MATHML version of True'
    """
    return 'MATHML version of %s' % (x,)


def str_function(x: str) -> str:
    """
    Return the MathML version of the string ``x``.

    EXAMPLES::

        sage: from sage.misc.mathml import str_function
        sage: str_function('abc')
        'MATHML version of the string abc'
    """
    return 'MATHML version of the string %s' % (x,)


# One can add to the latex_table in order to install latexing
# functionality for other types.

mathml_table = {
    list: list_function,
    tuple: tuple_function,
    bool: bool_function,
    str: str_function,
    float: str,
    int: str
}


class MathML(str):
    def __repr__(self) -> str:
        """
        Return the string itself, so that it is printed without quotes.

        EXAMPLES::

            sage: from sage.misc.mathml import MathML
            sage: MathML('abc')
            abc
        """
        return str(self)


def mathml(x: Any) -> MathML:
    """
    Output x formatted for inclusion in a MathML document.

    EXAMPLES::

        sage: from sage.misc.mathml import mathml
        sage: mathml([1, 2])
        MATHML version of the list [1, 2]
        sage: mathml((1, 2))
        MATHML version of the tuple (1, 2)
        sage: mathml(None)
        MATHML version of 'None'
    """
    try:
        return MathML(x._mathml_())
    except (AttributeError, TypeError):
        for k, f in mathml_table.items():
            if isinstance(x, k):
                return MathML(f(x))

        if x is None:
            return MathML("MATHML version of 'None'")

        return MathML(str_function(str(x)))
        
