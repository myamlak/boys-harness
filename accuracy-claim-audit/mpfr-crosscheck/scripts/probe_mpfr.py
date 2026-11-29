#!/usr/bin/env python3
"""Probe MPFR special functions available through gmpy2."""
import gmpy2

print("python gmpy2:", gmpy2.version(), "MPFR:", gmpy2.mpfr_version(), "MPC:", gmpy2.mpc_version())
print("default context precision:", gmpy2.get_context().precision)

with gmpy2.local_context(gmpy2.context(precision=333)):
    x = gmpy2.mpfr(2)
    a = gmpy2.mpfr("0.5")
    lower_via_gamma = gmpy2.gamma(a) - gmpy2.gamma_inc(a, x)
    erf_form = gmpy2.sqrt(gmpy2.const_pi()) * gmpy2.erf(gmpy2.sqrt(x))
    print("gamma(1/2,x) upper:", gmpy2.gamma_inc(a, x))
    print("lower gamma      :", lower_via_gamma)
    print("sqrt(pi) erf(sqrt x):", erf_form)
    print("relative diff:", abs(lower_via_gamma - erf_form) / erf_form)
    print("erf(2):", gmpy2.erf(x))
