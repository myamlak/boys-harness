#!/usr/bin/env python3
"""Arb at the gate grid's extreme arguments and orders."""
import sys

sys.path.insert(0, r"C:\Users\myaml\dev\_mpfr-crosscheck\arbenv")

from flint import arb, ctx, fmpq

ctx.prec = 400


def routes(n, xtext):
    x = arb(xtext)
    if n == 0:
        f0 = arb.const_sqrt_pi() * x.sqrt().erf() / (2 * x.sqrt())
    else:
        f0 = None
    a = arb(fmpq(2 * n + 1, 2))
    g = x.gamma_lower(a) / (2 * x ** arb(fmpq(2 * n + 1, 2)))
    b = arb(fmpq(2 * n + 3, 2))
    f = (-x).hypgeom_1f1(a, b) / (2 * n + 1)
    return g, f, f0


for n in (0, 1, 32):
    for xtext in ("5e-324", "1e-300", "1e-12", "1e-8", "0.001", "0.1",
                  "11.899848152108484", "28.98933773882074", "300",
                  "1e3", "1e6", "3.4028234663852886e38"):
        try:
            g, f, f0 = routes(n, xtext)
            print(f"n={n:2d} x={xtext:>24}  gamma_rad_bits={arb.rel_accuracy_bits(g)}"
                  f"  1f1_rad_bits={arb.rel_accuracy_bits(f)}")
            print(f"{'':29}  g={g}")
            print(f"{'':29}  f={f}")
        except Exception as exc:  # noqa: BLE001
            print(f"n={n} x={xtext} FAILED: {type(exc).__name__}: {exc}")
