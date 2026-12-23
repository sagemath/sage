pari_seadata: PARI data package needed by ellap for large primes (full version)
===============================================================================

Description
-----------

Needed by ellap for large primes. These polynomials were extracted from
the ECHIDNA databases and computed by David R. Kohel. This covers finite
fields of cardinality q up to 750 bits. PARI/GP 2.9 contains fallback
code to go on when all modular polynomials in the database have been
exhausted and can handle larger fields (with an important slowdown).

License
-------

GNU General Public License (GPL version 2 or any later version).


Upstream Contact
----------------

http://pari.math.u-bordeaux.fr/

Dependencies
------------

-  Installation: None
-  Runtime: PARI/GP

Python distribution
-------------------

This package is provided by the platform-independent ``cypari2-seadata``
wheel. Its files are installed below ``cypari2_data/pari`` in the active
Python environment. The Sage package name is retained for compatibility.

Set ``GP_DATA_DIR`` to override the directory used by Sage and PARI/GP.

The full-data wheel contains only the additional files and depends on
``cypari2-seadata-small``; the two wheels do not overwrite each other.
