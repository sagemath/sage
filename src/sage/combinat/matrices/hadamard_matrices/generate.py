# nodoctest
"""
Regenerate the compressed Hadamard matrices from their published seeds.

From a Sage source checkout, run::

    ./sage -python src/sage/combinat/matrices/hadamard_matrices/generate.py

Pass one or more orders as arguments to regenerate just those files.
"""
#nodoctest
import lzma
import pickle
import sys
from pathlib import Path


def write_matrix(path, H):
    """Write the subdivisions and sign rows of ``H`` as a compressed pickle."""
    from sage.misc.temporary_file import atomic_write

    subdivisions = tuple([int(cut) for cut in side] for side in H.get_subdivisions())
    signs = {1: '0', -1: '1'}
    previous = 0
    differences = []
    for i in range(H.nrows()):
        row = int(''.join(signs[x] for x in reversed(H.row(i))), 2)
        differences.append(row ^ previous)
        previous = row
    with atomic_write(path, binary=True) as output, lzma.open(output, 'wb', preset=6) as stream:
        pickle.dump((subdivisions, differences), stream, protocol=4)


if __name__ == '__main__':
    import sage.all  # noqa: F401  -- initialize the Sage session
    from sage.combinat.matrices.hadamard_matrix import (
        _STORED_BORDERED,
        _STORED_COOPER_WALLIS,
        _STORED_MIYAMOTO_BLOCKS,
        _STORED_SDS,
        _STORED_YAMADA_KIYASU,
        _construct_bordered_goethals_seidel,
        _construct_cooper_wallis_smallcase,
        _construct_hadamard_from_sds,
    )

    from sage.combinat.matrices.hadamard_matrix_gsi import (
        _kumar_miyamoto,
        _kumar_yamada_kiyasu,
    )

    constructors = {
        **dict.fromkeys(_STORED_YAMADA_KIYASU, _kumar_yamada_kiyasu),
        **dict.fromkeys(_STORED_MIYAMOTO_BLOCKS, _kumar_miyamoto),
        **dict.fromkeys(_STORED_BORDERED, _construct_bordered_goethals_seidel),
        **dict.fromkeys(_STORED_COOPER_WALLIS, _construct_cooper_wallis_smallcase),
        **dict.fromkeys(_STORED_SDS, _construct_hadamard_from_sds),
    }
    orders = map(int, sys.argv[1:]) if sys.argv[1:] else sorted(constructors)
    for n in orders:
        path = Path(__file__).with_name(f'{n}.pickle.xz')
        write_matrix(path, constructors[n](n, check=False))
