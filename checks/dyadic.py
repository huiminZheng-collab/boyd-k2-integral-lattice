"""Exact dyadic tests and arithmetic checks of the two special lattices."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def check(ok):
    if not ok:
        raise ArithmeticError("verification failed")


def split(x):
    """2-adic order and odd part mod 8 of a nonzero rational."""
    x = Q(x)
    if x == 0:
        raise ValueError("nonzero input required")
    i = (x.numerator & -x.numerator).bit_length() - 1
    j = (x.denominator & -x.denominator).bit_length() - 1
    return i-j, ((x.numerator >> i) * pow(x.denominator >> j, -1, 8)) % 8


def hilbert(x, y):
    i, v = split(x)
    j, w = split(y)
    return (-1)**((((v-1)//2)*((w-1)//2)
                    + i*((w*w-1)//8) + j*((v*v-1)//8)) % 2)


for a, sample in [(12, [7, 15]), (2, [3, 7])]:
    for s in sample:
        U = 4*s+a
        R2 = Q(a*s+4, s*U)
        L = 1+s*R2
        check(split(R2) == (0, 1))
        # Every 2-adic root congruent to 1 mod 4 is covered by this list.
        roots = [r for r in range(1, 256, 4)
                 if (r*r*R2.denominator-R2.numerator) % 256 == 0]
        check(bool(roots))
        results = set()
        for R in roots:
            if a == 12:
                h = -4
                t = Q(2, h*(1+R))
                slot = (hilbert(t, s), hilbert(L, R), hilbert(h, -1))
                check(split(t)[0] == -2)
                check((R % 8, split(L)[0], *slot) ==
                      {7: (5, 4, 1, 1, -1), 15: (1, 5, -1, 1, -1)}[s])
            else:
                slot = (hilbert(6, -s),)
            th = (hilbert(-1, s), hilbert(-1, U))
            results.add((prod(slot), *th))
        expected = {(12, 7): (-1, -1, 1), (12, 15): (1, -1, 1),
                    (2, 3): (-1, -1, -1), (2, 7): (1, -1, -1)}
        check(results == {expected[a, s]})
        print("a=%d s=%d R^2=%s signs=%s" % (a, s, R2, expected[a, s]))

for m, n in product(range(32), repeat=2):
    for r, coeff, den in [(4, 5*m+3*n, 16), (11, 6*m+5*n, 16)]:
        # Units of the answer are A/8 at 8 and C at 16.
        z = Q(m+n, 32)*r + Q(m-n, 32)
        if r == 4:
            z *= 2
        check(z == Q(coeff, den))
        check((z.denominator == 1) == (coeff % den == 0))
print("PASS dyadic signs and both lattice congruences.")
