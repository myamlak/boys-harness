"""Exact check of the inequality behind the factor kappa_L.

Keep in the Legendre polynomial P_L only the powers below 2n-L (L/2 < n <= L). On [0, 1] the size of
this truncated polynomial is at most the size of its own highest coefficient. This holds for every L. The
program checks it for every n and every L from 2 to LMAX in rational arithmetic: top - S and top + S are written in the
Bernstein basis, whose coefficients enclose the values, and [0, 1] is halved until all are >= 0.
usage: truncated_legendre.py [LMAX]"""
import sys
from fractions import Fraction
from math import comb


def nonnegative(b, depth=0):
    """True if the polynomial with Bernstein coefficients b is >= 0 on its interval."""
    if min(b) >= 0:
        return True
    if b[0] < 0 or b[-1] < 0 or depth > 40:
        return False
    left, right, row = [b[0]], [b[-1]], b
    while len(row) > 1:                                    # de Casteljau at the midpoint
        row = [(p + q) / 2 for p, q in zip(row, row[1:])]
        left.append(row[0])
        right.append(row[-1])
    return nonnegative(left, depth + 1) and nonnegative(right[::-1], depth + 1)


def bernstein(a):
    d = len(a) - 1
    return [sum(Fraction(comb(i, k), comb(d, k)) * a[k] for k in range(i + 1)) for i in range(d + 1)]


LMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 32
cases, closest = 0, 0
for L in range(2, LMAX + 1):
    low = (L + 1) // 2
    # P_L(z) = sum_j (-1)^(L-j) size_j z^(2j-L). With t = z^2 the powers are t^(j-low), times z for odd L.
    size = {j: Fraction(comb(L, L - j) * comb(2 * j, L), 2 ** L) for j in range(low, L + 1)}
    for n in range(low + 1, L + 1):
        s = [(-1) ** (n - 1 - j) * size[j] for j in range(low, n)]
        top = size[n - 1]
        for sign in (1, -1):
            p = [-sign * v for v in s]
            p[0] += top
            assert nonnegative(bernstein(p)), (L, n, sign)
        cases += 1
        if n > low + 1:
            closest = max(closest, abs(sum(s)) / top)
print("proved for L = 2 ... %d: %d truncated polynomials" % (LMAX, cases))
