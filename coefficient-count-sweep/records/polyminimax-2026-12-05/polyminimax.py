#!/usr/bin/env python3
"""Matched coefficient counts: rational, Chebyshev interpolation and polynomial minimax.

For each of the paper's 45 range-and-requirement cases, find the smallest degree
of a minimax polynomial on [x0, x0+W] that meets the requirement on the test
grid. The polynomial count is degree + 1. The Chebyshev interpolation and
rational counts are the paper's already deposited values.

Solver: Remez exchange in the Chebyshev basis on a 4001-point grid, with the
reference function evaluated at 60 decimal digits. The published case is a
built-in check: absolute 5e-14 on [x0, x1] must return the proved polynomial
minimum of 18.

Run: python -I polyminimax.py
Output: polyminimax.csv and a summary on stdout.
"""
import csv
import numpy as np
import mpmath as mp

X0 = 11.899848152108484
X1 = 28.989337738820740
REQS = [('rel13', 1e-13, True), ('abs', 5e-14, False), ('rel14', 1e-14, True)]
# rel13_cheb, rel13_rat, abs_cheb, abs_rat, rel14_cheb, rel14_rat
KNOWN = {
    '2^-7': (5, 4, 5, 4, 5, 4), '2^-6': (5, 4, 5, 4, 5, 4),
    '2^-5': (5, 4, 5, 4, 5, 4), '2^-4': (5, 4, 5, 4, 5, 5),
    '2^-3': (5, 5, 5, 5, 6, 5), '2^-2': (6, 5, 6, 5, 6, 5),
    '2^-1': (7, 6, 7, 6, 7, 6), '2^0': (8, 6, 8, 6, 9, 6),
    '2^1': (9, 7, 9, 7, 10, 9), '2^2': (11, 9, 11, 9, 12, 10),
    '2^3': (14, 11, 14, 10, 15, 11), '2^4': (18, 12, 18, 12, 20, 14),
    '2^5': (25, 15, 24, 14, 26, 18), 'ship': (20, 13, 19, 12, 21, 15),
    'paper': (19, 12, 19, 12, 20, 14),
}


def f0(x):
    x = mp.mpf(x)
    if x == 0:
        return mp.mpf(1)
    return mp.sqrt(mp.pi) / (2 * mp.sqrt(x)) * mp.erf(mp.sqrt(x))


def make_case(width, rel, ngrid=4001):
    mp.mp.dps = 60
    x = np.linspace(X0, X0 + width, ngrid)
    t = (2 * x - 2 * X0 - width) / width
    f = np.array([float(f0(float(v))) for v in x])
    w = f.copy() if rel else np.ones_like(f)

    def ref(tt):
        xx = X0 + (np.asarray(tt) + 1) * width / 2
        vals = np.array([float(f0(float(v))) for v in xx])
        return vals, (vals if rel else np.ones(len(vals)))

    return t, f, w, ref


def remez(t, f, w, ref, degree, max_iter=200):
    r = np.cos(np.pi * np.arange(degree + 2) / (degree + 1))[::-1]
    coeff = None
    err = None
    for _ in range(max_iter):
        fr, wr = ref(r)
        vand = np.polynomial.chebyshev.chebvander(r, degree)
        signs = (-1.0) ** np.arange(degree + 2)
        try:
            sol = np.linalg.solve(np.column_stack([vand, signs * wr]), fr)
        except np.linalg.LinAlgError:
            return coeff, None, False
        coeff, err = sol[:-1], sol[-1]
        e = (np.polynomial.chebyshev.chebval(t, coeff) - f) / w
        j = int(np.argmax(np.abs(e)))
        star = t[j]
        if np.min(np.abs(r - star)) < 1e-13:
            return coeff, err, True
        er, _ = ref(r)
        eref = (np.polynomial.chebyshev.chebval(r, coeff) - er) / wr
        same = np.where(np.sign(eref) == np.sign(e[j]))[0]
        if len(same) == 0:
            return coeff, err, False
        k = same[np.argmin(np.abs(r[same] - star))]
        r = np.sort(np.concatenate([np.delete(r, k), [star]]))
    return coeff, err, False


def smallest_count(width, req, rel, cheb):
    t, f, w, ref = make_case(width, rel)
    for d in range(max(1, cheb - 10), cheb + 2):
        coeff, err, _ = remez(t, f, w, ref, d)
        if coeff is None:
            continue
        p = np.polynomial.chebyshev.chebval(t, coeff)
        grid = (p - f) / w if rel else np.abs(p - f)
        if err is not None and abs(err) <= req and np.max(grid) <= req:
            return d + 1, err
    return cheb, None


def main():
    widths = [(f'2^{k}', 2.0 ** k) for k in range(-7, 6)]
    widths += [('ship', 31 - X0), ('paper', X1 - X0)]
    rows = []
    for name, width in widths:
        for reqname, req, rel in REQS:
            idx = {'rel13': 0, 'abs': 2, 'rel14': 4}[reqname]
            cheb, rat = KNOWN[name][idx], KNOWN[name][idx + 1]
            poly, err = smallest_count(width, req, rel, cheb)
            rows.append([name, width, reqname, req, cheb, rat, poly, err])
            print(f'{name:6s} {reqname:5s} cheb {cheb:2d} rational {rat:2d} '
                  f'polynomial {poly:2d} err {err}', flush=True)
    with open('polyminimax.csv', 'w', newline='', encoding='utf-8') as fh:
        out = csv.writer(fh)
        out.writerow(['range', 'width', 'requirement', 'value',
                      'chebyshev', 'rational', 'polynomial', 'remez_error'])
        out.writerows(rows)
    smaller = sum(1 for r in rows if r[5] < r[6])
    equal = sum(1 for r in rows if r[5] == r[6])
    larger = sum(1 for r in rows if r[5] > r[6])
    print(f'summary: rational smaller {smaller}, equal {equal}, larger {larger}')
    # Published-case check: absolute 5e-14 must return the proved minimum 18.
    poly, _ = smallest_count(X1 - X0, 5e-14, False, 19)
    print('published-case polynomial minimum:', poly)
    if poly != 18:
        raise SystemExit('published-case check failed: expected 18')


if __name__ == '__main__':
    main()
