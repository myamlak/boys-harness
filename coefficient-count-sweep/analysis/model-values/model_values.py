#!/usr/bin/env python3
"""The width-model values Paper C quotes, computed from the model's own equations.

The model is analytic and reads no measurement: kappa(W) and the condenser
rate mu(kappa) fix the two leading-order counts, and their least-squares
log-log slopes over the thirteen scaling widths give the per-octave
exponents.  The script computes, for each of the three requirements, the
Chebyshev slope over the measured C_c band, the off-diagonal even-count slope,
the real-valued and odd admissible diagonal slopes, and the two gaps; the
Chebyshev secant between the narrowest and widest widths, the last-three-width
slopes of the Chebyshev and real-valued rational counts, and the movement of
the Chebyshev slope across the band.  The odd-count slope does not depend on
C_c and is repeated beside each C_c entry so the records stay uniform.

Run: python model_values.py > model_values.json
"""

import json
import math

import mpmath as mp
import numpy as np

mp.mp.dps = 40

X0 = mp.mpf("11.899848152108484")
CR = 4.0
WIDTHS = [mp.mpf(2) ** j for j in range(-7, 6)]
CC_CENTRE = 0.025
CC_BAND = (0.021, 0.032)
REQUIREMENTS = [
    ("rel13", "rel", mp.mpf(10) ** -13),
    ("abs", "abs", mp.mpf("5e-14")),
    ("rel14", "rel", mp.mpf(10) ** -14),
]


def kappa(w):
    s = mp.sqrt(X0 + w)
    return (s - mp.sqrt(X0)) / (s + mp.sqrt(X0))


def mu(k):
    return (mp.pi / 2) * mp.ellipk(1 - k**2) / mp.ellipk(k**2)


def f0(x):
    return mp.sqrt(mp.pi) / (2 * mp.sqrt(x)) * mp.erf(mp.sqrt(x))


def ls_slope(counts, widths=WIDTHS):
    lw = np.array([math.log2(float(w)) for w in widths])
    y = np.log2(np.array([float(c) for c in counts]))
    return float(np.polyfit(lw, y, 1)[0])


def model_counts(L, cc):
    cheb = []
    even = []
    real = []
    for w in WIDTHS:
        k = kappa(w)
        ell = -mp.log(k)
        m = mu(k)
        cheb.append(1 + (float(L) + math.log(cc)) / float(ell))
        even.append(2 * math.ceil((float(L) + math.log(CR)) / (2 * float(m))))
        real.append(1 + (float(L) + math.log(CR)) / float(m))
    return cheb, even, real


def odd_counts(real):
    """The real-valued diagonal counts rounded up to the next odd integer."""
    return [2 * math.ceil((n - 1) / 2) + 1 for n in real]


def secant_slope(counts):
    """The secant slope between the narrowest and widest widths."""
    span = math.log2(float(WIDTHS[-1])) - math.log2(float(WIDTHS[0]))
    return (math.log2(float(counts[-1])) - math.log2(float(counts[0]))) / span


def main():
    out = {"x0": mp.nstr(X0, 17), "Cr": CR, "widths": ["2^%d" % j for j in range(-7, 6)],
           "Cc_centre": CC_CENTRE, "Cc_band": list(CC_BAND), "requirements": {}}
    f0x0 = f0(X0)
    for name, kind, eps in REQUIREMENTS:
        L = mp.log(1 / eps) if kind == "rel" else mp.log(f0x0 / eps)
        # The real-valued diagonal counts do not depend on C_c.
        real_counts = model_counts(L, CC_CENTRE)[2]
        odd_slope = round(ls_slope(odd_counts(real_counts)), 4)
        rec = {"kind": kind, "eps": mp.nstr(eps, 6), "L": float(L), "by_Cc": {}}
        for cc in (CC_BAND[0], CC_CENTRE, CC_BAND[1]):
            cheb, even, real = model_counts(L, cc)
            rec["by_Cc"][repr(cc)] = {
                "cheb_slope": round(ls_slope(cheb), 4),
                "even_slope": round(ls_slope(even), 4),
                "real_slope": round(ls_slope(real), 4),
                "gap_even": round(ls_slope(cheb) - ls_slope(even), 4),
                "gap_real": round(ls_slope(cheb) - ls_slope(real), 4),
                "odd_slope": odd_slope,
                "cheb_secant": round(secant_slope(cheb), 4),
                "cheb_slope_3pt": round(ls_slope(cheb[-3:], WIDTHS[-3:]), 4),
                "real_slope_3pt": round(ls_slope(real[-3:], WIDTHS[-3:]), 4),
            }
        out["requirements"][name] = rec

    # Ranges over the three requirements at the centre, and the Chebyshev
    # slope's movement across the band within each requirement.
    centre = [out["requirements"][n]["by_Cc"][repr(CC_CENTRE)] for n, _, _ in REQUIREMENTS]
    out["range_gap_even_centre"] = [min(r["gap_even"] for r in centre),
                                    max(r["gap_even"] for r in centre)]
    out["range_gap_real_centre"] = [min(r["gap_real"] for r in centre),
                                    max(r["gap_real"] for r in centre)]
    out["range_cheb_slope_centre"] = [min(r["cheb_slope"] for r in centre),
                                      max(r["cheb_slope"] for r in centre)]
    movements = []
    for n, _, _ in REQUIREMENTS:
        by = out["requirements"][n]["by_Cc"]
        movements.append(abs(by[repr(CC_BAND[1])]["cheb_slope"] -
                             by[repr(CC_BAND[0])]["cheb_slope"]))
    out["cheb_slope_max_movement_across_band"] = round(max(movements), 4)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
