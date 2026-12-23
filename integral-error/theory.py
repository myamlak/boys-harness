"""Factors of the bound E_L <= B eps + lambda delta: the largest B_L and the largest lambda_L / kappa_L.
usage: theory.py L     (91 directions, 1000 arguments up to 10 L)

The Boys function comes from mpmath. The sums are formed in double precision, which is enough here
because at most six of the sixteen digits cancel for L <= 16."""
import sys
import numpy as np
from mpmath import mp, mpf, gammainc, factorial, fac2

mp.dps = 25
L = int(sys.argv[1])
low = (L + 1) // 2
cosines = np.cos(np.linspace(0, np.pi / 2, 91))
factor = {m: float(factorial(L) / (factorial(L - m) * factorial(2 * m - L) * mpf(2) ** (L - m)) * (-2) ** m)
          for m in range(low, L + 1)}
odd = [float(fac2(2 * m - 1)) for m in range(L + 1)]          # (2m-1)!!
B = ratio = (0, 0)
for i in range(1, 1001):
    x = 10 * L * (i / 1000) ** 2
    F = [float(gammainc(n + mpf(1) / 2, 0, mpf(x)) / (2 * mpf(x) ** (n + mpf(1) / 2))) for n in range(L + 1)]
    c = {m: factor[m] * (np.sqrt(x) * cosines) ** (2 * m - L) for m in factor}
    D = np.abs(sum(c[m] * F[m] for m in c)).max()
    kappa = sum(np.abs(c[m]) * F[m] for m in c).max()
    lam = sum(np.abs(sum(c[m] * (2 * x) ** (n - 1 - m) * odd[m] / odd[n] for m in range(low, n))) * (2 * n - 1) * F[n - 1]
              for n in range(low + 1, L + 1)).max()
    B = max(B, (odd[L] ** -1 * float(factorial(L)) * (2 * np.sqrt(x)) ** L * F[L] / D, x))
    ratio = max(ratio, (lam / kappa, x))
print("L %d  largest B %.3f at x = %.2f   1 - largest lambda/kappa %.2e at x = %.5f" % (L, *B, 1 - ratio[0], ratio[1]))
