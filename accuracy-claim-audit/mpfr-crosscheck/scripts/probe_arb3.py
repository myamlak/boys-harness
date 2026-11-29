#!/usr/bin/env python3
"""Corrected Arb route probe: self is the argument z."""
import sys

sys.path.insert(0, r"C:\Users\myaml\dev\_mpfr-crosscheck\arbenv")

from flint import arb, ctx, fmpq

ctx.prec = 400


def lower_gamma_route(n, xtext):
    x = arb(xtext)
    a = arb(fmpq(2 * n + 1, 2))
    return x.gamma_lower(a) / (2 * x ** arb(fmpq(2 * n + 1, 2)))


def f1f1_route(n, xtext):
    x = arb(xtext)
    a = arb(fmpq(2 * n + 1, 2))
    b = arb(fmpq(2 * n + 3, 2))
    return (-x).hypgeom_1f1(a, b) / (2 * n + 1)


def erf_route(xtext):
    x = arb(xtext)
    return arb.const_sqrt_pi() * (x.sqrt().erf()) / (2 * x.sqrt())


for n, xtext in [(0, "2"), (0, "0.5"), (1, "2"), (32, "2"),
                 (0, "11.9"), (32, "11.9"), (0, "30"), (32, "30"),
                 (0, "1e3"), (32, "1e3"), (0, "1e6"), (32, "1e6"),
                 (0, "3.4028234663852886e38")]:
    try:
        lg = lower_gamma_route(n, xtext)
        hf = f1f1_route(n, xtext)
        print(f"n={n:2d} x={xtext:>24}  lower_gamma={lg}")
        print(f"{'':29}  1f1        ={hf}")
        if n == 0:
            print(f"{'':29}  erf        ={erf_route(xtext)}")
    except Exception as exc:  # noqa: BLE001
        print(f"n={n} x={xtext} FAILED: {type(exc).__name__}: {exc}")
