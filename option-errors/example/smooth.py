"""Computed example of the theorem for smooth options: the result is p * exp(q), with two integrals p and q.
Options: q by the trapezoidal rule with n intervals, exp by linear interpolation in a table with spacing 1/n, p by the trapezoidal rule.
usage: python3 smooth.py"""
import itertools
import mpmath as mp
mp.mp.dps = 30
f = lambda x: mp.exp(x) / 2; h = lambda x: 1 / (1 + x) ** 2        # q and p are the integrals of f and h from 0 to 1
trap = lambda u, n: (u(mp.mpf(0)) / 2 + u(mp.mpf(1)) / 2 + sum(u(mp.mpf(j) / n) for j in range(1, n))) / n
q, p = mp.quad(f, [0, 1]), mp.quad(h, [0, 1])
for n in (4, 8, 16, 32, 64):
    d1, d3 = trap(f, n) - q, trap(h, n) - p; j = mp.floor(q * n)
    assert mp.floor((q + d1) * n) == j                              # the argument stays in one interval of the table, so g is smooth
    a, b = j / n, (j + 1) / n; chord = (mp.exp(b) - mp.exp(a)) * n
    g = lambda y: mp.exp(a) + (y - a) * chord - mp.exp(y); dg = lambda y: chord - mp.exp(y)
    R = lambda t: (p + t[2] * d3) * (mp.exp(q + t[0] * d1) + t[1] * g(q + t[0] * d1))
    e = {t: R(t) - R((0, 0, 0)) for t in itertools.product((0, 1), repeat=3)}
    s = [abs(e[tuple(int(i == k) for i in range(3))]) for k in range(3)]
    L = max(abs(dg(q)), abs(dg(q + d1))); top = mp.exp(q + d1) + L   # dg is monotone; top bounds the derivative of the second factor
    G = max(abs(g(q)), abs(g(q + d1)))                               # g has one maximum in the interval, checked next
    G = max([G] + [abs(g(q + d1 * i / 50)) for i in range(51)])
    K12, K13, K23 = (p + d3) * d1 * L, d3 * d1 * top, d3 * G
    x = max(abs(e[t]) - sum(v for v, u in zip(s, t) if u) for t in e)
    print("n=%3d  sum %s  error %s  largest excess %s  K12+K13+K23 %s" % (n, *(mp.nstr(v, 3) for v in (sum(s), abs(e[1, 1, 1]), x, K12 + K13 + K23))))
