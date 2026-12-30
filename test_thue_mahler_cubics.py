"""Run with sage -python test_thue_mahler_cubics.py from this checkout."""

from pathlib import Path
from runpy import run_path

from sage.all import ZZ, polygen

solve = run_path(str(Path(__file__).parent / "src/sage/rings/number_field/thue_mahler.py"))["solve_thue_mahler"]
t = polygen(ZZ)


def compare(f, primes, rows):
    """Each row gives a positive multiplier, last exponent and orbit seed."""
    assert f.is_irreducible()
    expected = {}
    for m, e, x, y in rows:
        for _ in range(3):
            value = sum(f[i] * x**i * y**(3-i) for i in range(4))
            assert abs(value) == m * primes[-1]**e
            for sign in (-1, 1):
                s = sign * value.sign()
                key = sign * m
                vector = (0,) * (len(primes)-1) + (e,)
                expected.setdefault(key, set()).add((s*x, s*y, vector))
            x, y = y, -x-y

    for m, wanted in expected.items():
        result = solve(f, primes, m)
        assert result == sorted(wanted), (m, wanted - set(result), set(result) - wanted)
    print(f, primes, len(expected), "equations,", sum(map(len, expected.values())), "solutions")


if __name__ == "__main__":
    # Tzanakis and de Weger, Theorem A, Table 1. Fix the powers of 17
    # and 19, leaving the exponent of 3 unrestricted.
    # https://users.math.uoc.gr/~tzanakis/Papers/SpecificThueMahler.pdf
    compare(t**3 - 3*t - 1, [3], [
        (1, 0, 1, 0), (1, 0, 2, 1), (1, 1, 1, 1),
        (17, 0, 3, 1), (17, 0, 3, 2), (17, 0, 15, 8), (17, 1, 4, 1),
        (19, 0, 1, 2), (19, 1, 7, 4), (19, 1, 13, 7), (19, 1, 5, 2),
        (19**2, 0, 4, 5), (17**2, 1, 4, 7),
        (17*19, 0, 1, 6), (17*19, 0, 3, 5), (17*19, 0, 28, 15),
        (17*19, 1, 10, 1), (17**2*19, 0, 59, 31),
        (17**2*19, 0, 31, 15), (17**2*19, 0, 18, 13),
        (17**2*19**2, 0, 206, 109), (17**2*19**2, 1, 712, 379),
        (17**2*19**5, 0, 896, 37), (17**3*19, 0, 97, 54),
        (17*19**2, 1, 29, 20), (17*19**3, 1, 73, 13),
    ])

    # The same table with only the power of 17 or 19 unrestricted.
    # These calls exercise the cyclic cubic reduction for both signs.
    units = [(1, 0, 1, 0), (1, 0, 2, 1)]
    compare(t**3 - 3*t - 1, [17], units + [
        (1, 1, 3, 1), (1, 1, 3, 2), (1, 1, 15, 8),
    ])
    compare(t**3 - 3*t - 1, [19], units + [
        (1, 1, 1, 2), (1, 2, 4, 5),
    ])

    # Kim, Table 8.13. Fix the power of 5, retain 2 and 13.
    # Include the point at infinity and both signs for primitive pairs.
    # https://www.math.snu.ac.kr/~dohyeongkim/2017-ThueMahler.pdf
    compare(t**3 - t**2 - 4*t - 1, [2, 13], [
        (1, 0, 1, 0), (1, 1, 5, 2),
        (5, 0, 1, 1), (5, 0, 2, 1), (5, 0, 3, 1), (5, 0, 8, 3),
        (5, 1, 114, 43), (5, 1, 1, 3), (25, 0, 1, 2),
        (125, 0, 7, 2), (125, 1, 14, 3), (625, 0, 13, 4),
    ])
