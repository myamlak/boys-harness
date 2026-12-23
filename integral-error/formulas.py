"""Checks of the formulas and the numbers of the paper that do not depend on any code.
usage: formulas.py identity | kappa | upward | exponential      (mpmath, about a minute at most)"""
import math
import random
import sys
import numpy as np
from mpmath import mp, mpf, cos, exp, fac2, factorial, gamma, gammainc, laguerre, legendre, sqrt

mp.dps = 40
Z = np.cos(np.linspace(0, np.pi / 2, 361))


def F(n, x):
    return gammainc(n + mpf(1) / 2, 0, x) / (2 * x ** (n + mpf(1) / 2))


def G(n, x):
    return gamma(n + mpf(1) / 2) / (2 * x ** (n + mpf(1) / 2))


def coefficient(L, n, x):
    """c_n at theta = 0; the angle enters as cos(theta)^(2n-L)"""
    return factorial(L) * mpf(-2) ** n / (factorial(L - n) * factorial(2 * n - L) * mpf(2) ** (L - n)) * sqrt(x) ** (2 * n - L)


def truncated(L, n, z):
    """the terms of P_L with powers below 2n-L"""
    return sum((-1) ** (L - j) * factorial(2 * j) / (2 ** L * factorial(L - j) * factorial(j) * factorial(2 * j - L)) * z ** (2 * j - L)
               for j in range((L + 1) // 2, n))


def factors(L, x):
    """kappa_L, B_L, A_L and the error E_L without the exponential, all at x"""
    x = mpf(x)
    low = (L + 1) // 2
    term = {n: float(coefficient(L, n, x) * F(n, x)) for n in range(low, L + 1)}
    miss = {n: float(coefficient(L, n, x) * (G(n, x) - F(n, x))) for n in term}
    D = np.abs(sum(term[n] * Z ** (2 * n - L) for n in term)).max()
    E = np.abs(sum(miss[n] * Z ** (2 * n - L) for n in term)).max()
    B = float(factorial(L) * (2 * sqrt(x)) ** L * F(L, x) / fac2(2 * L - 1)) / D
    A = float(factorial(L) * F(0, x) / x ** (mpf(L) / 2)) / D
    return sum(map(abs, term.values())) / D, B, A, E / D


def smallest(L, tolerance):
    a, b = 5.0, 140.0
    for _ in range(25):
        m = (a + b) / 2
        a, b = (m, b) if factors(L, m)[3] > tolerance else (a, m)
    return b


def identity():
    random.seed(1)
    for L in (3, 6, 12, 16):
        x, z, low = mpf("7.3"), mpf("0.61"), (L + 1) // 2
        e = [mpf(random.random()) for _ in range(L + 1)]
        m = {n: 2 * x * e[n] - (2 * n - 1) * e[n - 1] for n in range(low + 1, L + 1)}
        left = sum(coefficient(L, n, x) * z ** (2 * n - L) * e[n] for n in range(low, L + 1))
        front = (-1) ** L * factorial(L) / sqrt(x) ** L
        right = front * ((2 * x) ** L * e[L] / fac2(2 * L - 1) * legendre(L, z)
                         - sum((2 * x) ** (n - 1) * m[n] / fac2(2 * n - 1) * truncated(L, n, z) for n in m))
        exact = sum(coefficient(L, n, x) * z ** (2 * n - L) * F(n, x) for n in range(low, L + 1))
        q = lambda j: -factorial(L) * (2 * (L - 2 * j) + 1) * mpf(-2) ** (j - 1) / (j * fac2(2 * L - 2 * j + 1)) \
            * (-2 * sqrt(x)) ** (L - 2 * j) * laguerre(j - 1, L - 2 * j + mpf(1) / 2, x)
        form = factorial(L) / fac2(2 * L - 1) * (-2 * sqrt(x)) ** L * F(L, x) * legendre(L, z) \
            + exp(-x) * sum(q(j) * legendre(L - 2 * j, z) for j in range(1, L // 2 + 1))
        print("L %2d  identity %s  Legendre form %s" % (L, mp.nstr((left - right) / left, 2), mp.nstr((exact - form) / exact, 2)))


def kappa():
    for L in range(2, 17, 2):
        k, x = max((factors(L, v)[0], v) for v in np.arange(1.7 * L - 1.6, 2.2 * L, 0.1))
        a, b = 1.0, 1.0
        for n in range(1, L):
            a, b = b, ((2 * n + 1) * b + n * a) / (n + 1)                 # |P_L(i)|
        print("L %2d  largest kappa %.4g at x = %.1f  limit %.4g" % (L, k, x, b))


def upward():
    for L in range(3, 33):
        k, B, A, _ = factors(L, L / 3)
        print("L %2d  at x = L/3: A %.2f  kappa %.3g  B %.2g" % (L, A, k, B))


def exponential():
    x = mpf("28.989337738820740")
    print("x = 28.98934: largest absolute error of orders 0..32 %.3e" % max(float(G(n, x) - F(n, x)) for n in range(33)))
    print("              E_L", *("%d: %.2e" % (L, factors(L, x)[3]) for L in (6, 8, 10, 12, 15, 16)))
    for x in (mpf(28), mpf(13)):                                          # switching points for the orders 0..8 in 10.1007/s10910-016-0668-x
        print("x = %d: largest absolute error of orders 0..8 %.2e, E_L" % (x, max(float(G(n, x) - F(n, x)) for n in range(9))),
              *("%d: %.2e" % (L, factors(L, x)[3]) for L in (4, 6, 8)))
    x = mpf(36)                                                           # the switching point of LibintX for the orders 0..8
    unit = mpf(2) ** (mp.floor(mp.log(F(8, x), 2)) - 52)
    print("x = 36: relative error of order 8 %.2e, in units in the last place %.3e, largest of the lower orders %.2e" % (
        G(8, x) / F(8, x) - 1, (G(8, x) - F(8, x)) / unit, max(G(n, x) / F(n, x) - 1 for n in range(8))))
    print("        E_L", *("%d: %.2e" % (L, factors(L, x)[3]) for L in (4, 8)))
    for tolerance, a, b in ((1e-7, 17, 2.6), (1e-10, 25, 2.7), (1e-15, 38, 2.8)):
        print("%.0e  rule %d + %.1f L: largest E_L for L = 1..32 %.2e" % (tolerance, a, b, max(factors(L, a + b * L)[3] for L in range(1, 33))))
    for L in range(4, 33, 4):
        print("L %2d  smallest x for 1e-7, 1e-10, 1e-13, 1e-15:" % L, *("%.1f" % smallest(L, t) for t in (1e-7, 1e-10, 1e-13, 1e-15)))


{"identity": identity, "kappa": kappa, "upward": upward, "exponential": exponential}[sys.argv[1]]()
