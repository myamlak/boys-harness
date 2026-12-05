#!/usr/bin/env python3
"""Check the grid-to-uniform Markov bridge at the prior-work cell.

The paper's polynomial certificate is a continuum lower bound at degree 16.
To carry it to the count acceptance rule, a degree-16 fit that met the target
at the 2,001 uniform nodes is shown to have a uniform error below the
certificate.  The bridge has three constants:

  * the second-difference bound  4*eps/h^2,
  * the uniform error of the degree-14 Chebyshev interpolant of F0'',
  * the Markov factor that carries pointwise bounds to the whole interval.

This script recomputes them from exact series and a Chebyshev coefficient
tail.  It is a numerical check, not a formal proof: the series is exact
alternating, the interpolation bound uses the coefficient tail with the
Lebesgue factor, and the Markov step is elementary.

Run:  python -I markov_bridge_check.py
"""

import json
import math
import os

from mpmath import mp, mpf, cos, pi, sqrt

mp.dps = 60

A = mpf('11.899848152108484')
W = mpf('17.089489586712256')
TARGET = mpf('5e-14')
NODES = 2001
H = mpf(2) / (NODES - 1)          # uniform spacing in t
DEG = 14                          # p'' has degree at most 14
CERTIFICATE = mpf('2.2125700393662003e-13')


def x_of_t(t):
    return A + W * (t + 1) / 2


def f0_second(x):
    """F0''(x) = sum_j (-1)^j x^j / (j! (2j+5)), the exact alternating series."""
    term = mpf(1) / 5
    total = term
    j = 0
    while True:
        j += 1
        term = term * (-x) / j * (2 * j + 3) / (2 * j + 5)
        total += term
        if abs(term) < mpf(10) ** (-70):
            return total


def g(t):
    # The interpolation and Markov steps are in t.  With x = A + W*(t+1)/2,
    # d^2 F0/dt^2 = (W/2)^2 * F0''(x).
    return (W / 2) ** 2 * f0_second(x_of_t(t))


def chebyshev_coefficients(n_quad=256, n_coef=40):
    """Chebyshev coefficients of g by Clenshaw-Curtis at 60 digits."""
    values = [g(cos(pi * k / n_quad)) for k in range(n_quad + 1)]
    out = []
    for j in range(n_coef + 1):
        total = mpf(0)
        for k in range(n_quad + 1):
            weight = mpf(1) / 2 if k in (0, n_quad) else mpf(1)
            total += weight * values[k] * cos(pi * j * k / n_quad)
        c = 2 * total / n_quad
        if j in (0, n_quad):
            c /= 2
        out.append(c)
    return out


def main():
    coef = chebyshev_coefficients()
    # The absolute coefficient tail is itself a bound on the aliasing term;
    # no geometric extrapolation of the last coefficient is used.
    tail = sum(abs(coef[j]) for j in range(DEG + 1, len(coef)))
    # Lebesgue constant of Chebyshev-Lobatto interpolation, degree DEG.
    leb = 2 / pi * mp.log(DEG) + 1
    e_interp = (1 + leb) * tail

    # Sampled interpolant error, a cross-check on the tail bound.
    nodes = [cos(pi * k / DEG) for k in range(DEG + 1)]
    vals = [g(t) for t in nodes]
    sampled = mpf(0)
    m = 4001
    for i in range(m + 1):
        t = mpf(-1) + 2 * mpf(i) / m
        sampled = max(sampled, abs(g(t) - cheb_interp(t, nodes, vals)))

    eta = 4 * TARGET / H ** 2
    # On a grid that includes both endpoints, the farthest point lies 2h from
    # an interior node at the ends; the same 2h enters the Markov factor.
    markov = 1 / (1 - 2 * H * DEG ** 2)
    bound_poly = markov * (eta + e_interp)
    e2 = e_interp + bound_poly
    excursion = H ** 2 / 8 * e2
    uniform = TARGET + excursion
    ratio = uniform / CERTIFICATE

    result = {
        'schema': 'markov-bridge-1',
        'cell': {
            'a': str(A),
            'W': str(W),
            'interval': '[x0, x1]',
            'target': '5e-14 absolute',
            'nodes': NODES,
            'h_t': str(H),
        },
        'degree_14_interpolant': {
            'chebyshev_tail': float(tail),
            'lebesgue_factor': float(1 + leb),
            'interpolation_error_bound': float(e_interp),
            'sampled_error_crosscheck': float(sampled),
        },
        'bridge': {
            'second_difference_bound': float(eta),
            'markov_factor': float(markov),
            'second_derivative_bound': float(e2),
            'between_node_excursion': float(excursion),
            'uniform_error_bound': float(uniform),
        },
        'certificate_degree_16': float(CERTIFICATE),
        'ratio_uniform_to_certificate': float(ratio),
        'certificate_over_uniform': float(CERTIFICATE / uniform),
        'conclusion': (
            'a degree-16 fit meeting 5e-14 on the 2,001 nodes has uniform '
            'error below the degree-16 certificate'
            if uniform < CERTIFICATE else
            'the bridge does not clear the certificate'
        ),
        'meets': bool(uniform < CERTIFICATE),
    }
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, 'markov_bridge.json'), 'w', encoding='utf-8') as fh:
        json.dump(result, fh, indent=2)
        fh.write('\n')
    print(json.dumps(result, indent=2))
    return 0 if result['meets'] else 1


def cheb_interp(t, nodes, vals):
    """Barycentric interpolation at Chebyshev-Lobatto nodes."""
    total = mpf(0)
    denom = mpf(0)
    n = len(nodes) - 1
    for k, xk in enumerate(nodes):
        w = (-1) ** k * (mpf(1) / 2 if k in (0, n) else mpf(1))
        diff = t - xk
        if abs(diff) < mpf(10) ** -50:
            return vals[k]
        total += w / diff * vals[k]
        denom += w / diff
    return total / denom


if __name__ == '__main__':
    raise SystemExit(main())
