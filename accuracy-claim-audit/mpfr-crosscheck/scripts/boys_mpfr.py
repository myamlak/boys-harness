#!/usr/bin/env python3
"""Independent MPFR reference for the Boys function.

    F_n(x) = integral_0^1 t^(2n) exp(-x t^2) dt,   n >= 0, x >= 0.

This is a check of the reference route behind Papers A and C, not a new
accuracy claim.  It shares no code with the deposited mpmath generators.  The
arithmetic is MPFR 4.2.2 through gmpy2 2.3.1; the arguments are the exact
binary64 values the deposited records were evaluated at.

Two mathematical routes are used:

  series   the entire Taylor series, with the (-x)^k/k! factor shared across
           all orders:
               F_n(x) = sum_{k>=0} (-x)^k / (k! (2n + 2k + 1)).
           The alternating series is summed at a working precision raised by
           the measured cancellation, so the final value carries the requested
           number of significant digits.  Used for 0 <= x <= 300.

  leading  the leading term of the large-x asymptotic,
               F_n(x) = (2n-1)!! sqrt(pi) / (2^(n+1) x^(n+1/2))
                        * (1 + O(e^-x (2x)^n / (2n-1)!!)).
           The omitted relative term is bounded by e^-x (2x)^n/(2n-1)!! for
           x > n, which at x = 300 and n = 32 is below 1e-77.  Used for
           x > 300.

A third MPFR route exists only for validation and cross-checking: the lower
incomplete gamma form F_n(x) = gamma(n+1/2, x) / (2 x^(n+1/2)), and for n = 0
the elementary sqrt(pi) erf(sqrt x) / (2 sqrt x).  It is not used for any
deposited comparison.

The module is single-threaded; gmpy2's thread context precision is set for the
duration of each evaluation and restored on exit.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from contextlib import contextmanager
from pathlib import Path

import gmpy2

LOG2_10 = math.log2(10.0)
LOG10_E = math.log10(math.e)
SERIES_MAX_X = 300.0
DEFAULT_TARGET_DPS = 60
GUARD_DPS = 20
BITS_GUARD = 32


def bits_for(dps: int) -> int:
    """Binary precision bits for a decimal working precision."""
    return int(math.ceil(dps * LOG2_10)) + BITS_GUARD


@contextmanager
def workdps(dps: int):
    """Run inside a fresh MPFR context at ``dps`` decimal digits."""
    with gmpy2.context(precision=bits_for(dps)):
        yield


def arg_from_text(text: str) -> gmpy2.mpfr:
    """The exact binary64 the deposited reference was evaluated at.

    Every deposited grid writes a round-tripping decimal spelling of a double
    and evaluates the reference at that double (the 45-digit grid says so in
    ``write_reference``; the gate and the 60-digit grids write the float and
    pass it through ``mpf(float)``).  ``float(text)`` is that double and
    ``mpfr(double)`` is exact.
    """
    return gmpy2.mpfr(float(text))


def _series_once(x: gmpy2.mpfr, orders: tuple[int, ...], dps: int):
    """One Taylor-series pass at ``dps``; returns values and diagnostics."""
    with gmpy2.context(precision=bits_for(dps)):
        xx = gmpy2.mpfr(x)
        totals = {n: gmpy2.mpfr(0) for n in orders}
        factor = gmpy2.mpfr(1)
        max_term = gmpy2.mpfr(0)
        cutoff = gmpy2.mpfr(10) ** (-(dps + 5))
        k = 0
        max_iter = 60 * dps + 1000
        while True:
            for n in orders:
                totals[n] += factor / (2 * n + 2 * k + 1)
            term0 = abs(factor) / (2 * k + 1)
            if term0 > max_term:
                max_term = term0
            k += 1
            factor = -factor * xx / k
            next_term0 = abs(factor) / (2 * k + 1)
            if next_term0 < cutoff:
                break
            if k > max_iter:
                raise RuntimeError(f"series did not converge at x={float(xx)!r}")
        lost = {}
        for n in orders:
            value = abs(totals[n])
            if value == 0:
                lost[n] = 0
            else:
                lost[n] = float(gmpy2.log10(max_term / value))
        return totals, max_term, k, lost


def series_orders(x: gmpy2.mpfr, orders, target_dps: int = DEFAULT_TARGET_DPS):
    """F_n(x) for every n in ``orders`` by the shared-factor Taylor series.

    The working precision starts at ``target + x log10(e) + 40`` and is raised
    until the measured cancellation (largest term over each result) leaves at
    least ``target`` digits.  Returns ``(values, meta)``.
    """
    orders = tuple(sorted(set(int(n) for n in orders)))
    xf = float(x)
    dps = target_dps + int(math.ceil(xf * LOG10_E)) + 40
    for _attempt in range(6):
        values, max_term, terms, lost = _series_once(x, orders, dps)
        need = target_dps
        for n in orders:
            need = max(need, target_dps + int(math.ceil(lost[n])) + 20
                       + int(math.ceil(math.log10(max(terms, 2)))))
        if need <= dps:
            meta = {
                "route": "series",
                "dps": dps,
                "terms": terms,
                "max_term_log10": float(gmpy2.log10(max_term)),
                "lost_digits": {str(n): lost[n] for n in orders},
            }
            return values, meta
        dps = need + 10
    raise RuntimeError(f"series precision did not settle at x={xf!r}")


def correction_bound_log10(x: float, n: int) -> float:
    """log10 of the proven relative correction bound e^-x (2x)^n/(2n-1)!!."""
    if x <= 0:
        return 0.0
    log10_bound = -x / math.log(10.0) + n * math.log10(2.0 * x)
    log10_df = math.lgamma(2 * n + 1.0) / math.log(10.0) - math.lgamma(n + 1.0) / math.log(10.0) - n * math.log10(2.0)
    # log10((2n-1)!!) = log10((2n)!/ (2^n n!))
    return log10_bound - log10_df


def leading_orders(x: gmpy2.mpfr, orders, dps: int = 140):
    """Leading large-x asymptotic for every n in ``orders``."""
    orders = tuple(sorted(set(int(n) for n in orders)))
    nmax = max(orders)
    with gmpy2.context(precision=bits_for(dps)):
        xx = gmpy2.mpfr(x)
        sqrt_x = gmpy2.sqrt(xx)
        f0 = gmpy2.sqrt(gmpy2.const_pi()) / (2 * sqrt_x)
        values = {}
        value = f0
        for n in range(nmax + 1):
            if n in orders:
                values[n] = value
            if n < nmax:
                value = value * (2 * n + 1) / (2 * xx)
    meta = {
        "route": "leading",
        "dps": dps,
        "worst_correction_log10": min(correction_bound_log10(float(xx), n) for n in orders),
    }
    return values, meta


def gamma_orders(x: gmpy2.mpfr, orders, dps: int = 140):
    """Lower-incomplete-gamma route (validation only)."""
    orders = tuple(sorted(set(int(n) for n in orders)))
    with gmpy2.context(precision=bits_for(dps)):
        xx = gmpy2.mpfr(x)
        if xx == 0:
            return {n: gmpy2.mpfr(1) / (2 * n + 1) for n in orders}, {"route": "gamma", "dps": dps}
        values = {}
        for n in orders:
            a = gmpy2.mpfr(2 * n + 1) / 2
            lower = gmpy2.gamma(a) - gmpy2.gamma_inc(a, xx)
            values[n] = lower / (2 * gmpy2.sqrt(xx) * xx ** n)
    return values, {"route": "gamma", "dps": dps}


def erf0(x: gmpy2.mpfr, dps: int = 140) -> gmpy2.mpfr:
    """F_0 from the elementary closed form (validation only)."""
    with gmpy2.context(precision=bits_for(dps)):
        xx = gmpy2.mpfr(x)
        if xx == 0:
            return gmpy2.mpfr(1)
        sqrt_x = gmpy2.sqrt(xx)
        return gmpy2.sqrt(gmpy2.const_pi()) / (2 * sqrt_x) * gmpy2.erf(sqrt_x)


def evaluate_orders(x: gmpy2.mpfr, orders, target_dps: int = DEFAULT_TARGET_DPS):
    """The MPFR reference values for this x, by the auto-selected route."""
    xf = float(x)
    if xf <= SERIES_MAX_X:
        return series_orders(x, orders, target_dps)
    return leading_orders(x, orders)


def relative_difference(a: gmpy2.mpfr, b: gmpy2.mpfr, dps: int = 160) -> float:
    """|a-b|/|b| as a double, computed at ``dps``."""
    with gmpy2.context(precision=bits_for(dps)):
        aa = gmpy2.mpfr(a)
        bb = gmpy2.mpfr(b)
        if bb == 0:
            return float("inf")
        return float(abs(aa - bb) / abs(bb))


def digits_agree(a: gmpy2.mpfr, b: gmpy2.mpfr, dps: int = 160) -> float:
    rel = relative_difference(a, b, dps)
    if rel == 0:
        return 999.0
    return -math.log10(rel)


def fmt(value: gmpy2.mpfr, digits: int) -> str:
    return format(value, f".{digits}g")


# ---------------------------------------------------------------------------
# self-validation


def validate(out_path: Path | None = None) -> dict:
    """Validate the series and leading routes against independent witnesses."""
    started = time.perf_counter()
    record = {
        "definition": "F_n(x) = integral_0^1 t^(2n) exp(-x t^2) dt",
        "mpfr": {
            "gmpy2": gmpy2.version(),
            "mpfr": gmpy2.mpfr_version(),
            "mpc": gmpy2.mpc_version(),
            "python": sys.version.split()[0],
        },
        "samples": {},
        "worst": {},
    }

    x_texts = ["5e-324", "1e-300", "1e-12", "1e-8", "1e-4", "0.001", "0.01",
               "0.1", "0.5", "1", "2", "5", "11.899848152108484",
               "28.98933773882074", "50", "100", "200", "300"]
    orders = [0, 1, 2, 5, 10, 20, 32]

    # 1. x = 0 is exact: F_n(0) = 1/(2n+1).
    with workdps(80):
        zero = gmpy2.mpfr(0)
        exact = {n: gmpy2.mpfr(1) / (2 * n + 1) for n in range(33)}
        vals, _meta = series_orders(zero, range(33), 60)
        worst_zero = 0.0
        for n in range(33):
            worst_zero = max(worst_zero, relative_difference(vals[n], exact[n]))
        record["samples"]["x=0"] = {"cells": 33, "max_rel": worst_zero,
                                     "digits": 999.0 if worst_zero == 0 else -math.log10(worst_zero)}

    # 2. n=0 against the elementary erf form, across the whole range.
    n0 = {}
    for text in x_texts:
        with workdps(200):
            x = arg_from_text(text)
            v_series, _ = series_orders(x, [0], 60) if float(x) <= SERIES_MAX_X else leading_orders(x, [0], 160)
            v_erf = erf0(x, 160)
            rel = relative_difference(v_series[0], v_erf, 180)
        n0[text] = {"rel": rel, "digits": 999.0 if rel == 0 else -math.log10(rel)}
        print(f"  n=0 x={text:>22}  series-vs-erf rel={rel:.3e}  digits={n0[text]['digits']:.1f}", flush=True)
    record["samples"]["n0_vs_erf"] = n0
    record["worst"]["n0_vs_erf"] = max(v["rel"] for v in n0.values())

    # 3. Gamma route against the series, where the gamma route's own
    #    cancellation leaves at least 60 digits (x >= 1 here).
    gam = {}
    worst_gam = 0.0
    for text in ["1", "2", "5", "11.899848152108484", "20", "30"]:
        with workdps(220):
            x = arg_from_text(text)
            v_series, _ = series_orders(x, orders, 60)
            v_gamma, _ = gamma_orders(x, orders, 200)
            for n in orders:
                rel = relative_difference(v_series[n], v_gamma[n], 200)
                gam[f"{n},{text}"] = {"rel": rel, "digits": 999.0 if rel == 0 else -math.log10(rel)}
                worst_gam = max(worst_gam, rel)
        print(f"  gamma-vs-series x={text:>22}  worst rel={max(v['rel'] for k,v in gam.items() if k.endswith(','+text)):.3e}", flush=True)
    record["samples"]["gamma_vs_series"] = gam
    record["worst"]["gamma_vs_series"] = worst_gam

    # 4. Leading asymptotic against the series just above the threshold.
    lead = {}
    worst_lead = 0.0
    for text in ["300.5", "400"]:
        x = arg_from_text(text)
        v_series, _ = series_orders(x, orders, 60)
        v_lead, _meta = leading_orders(x, orders, 180)
        for n in orders:
            rel = relative_difference(v_series[n], v_lead[n], 220)
            bound = correction_bound_log10(float(x), n)
            lead[f"{n},{text}"] = {
                "rel": rel,
                "digits": 999.0 if rel == 0 else -math.log10(rel),
                "proven_bound_log10": bound,
            }
            worst_lead = max(worst_lead, rel)
        print(f"  leading-vs-series x={text:>10}  worst rel={max(v['rel'] for k,v in lead.items() if k.endswith(','+text)):.3e}", flush=True)
    record["samples"]["leading_vs_series"] = lead
    record["worst"]["leading_vs_series"] = worst_lead

    # 5. Three-term identity across all orders at representative x.
    ident = {}
    worst_ident = 0.0
    for text in ["0.001", "0.1", "1", "5", "11.899848152108484", "50", "100", "300"]:
        with workdps(max(200, int(float(text) * LOG10_E) + 140)):
            x = arg_from_text(text)
            vals, _ = series_orders(x, range(33), 60)
            ex = gmpy2.exp(-x)
            worst = 0.0
            at = None
            for n in range(32):
                lhs = (2 * n + 1) * vals[n] - 2 * x * vals[n + 1]
                rel = relative_difference(lhs, ex, 180)
                if rel > worst:
                    worst, at = rel, n
            ident[text] = {"max_rel": worst, "at_n": at}
            worst_ident = max(worst_ident, worst)
        print(f"  identity x={text:>22}  max rel={worst:.3e} at n={at}", flush=True)
    record["samples"]["identity"] = ident
    record["worst"]["identity"] = worst_ident

    record["verdict"] = {
        "worst_n0_vs_erf_rel": record["worst"]["n0_vs_erf"],
        "worst_gamma_vs_series_rel": record["worst"]["gamma_vs_series"],
        "worst_leading_vs_series_rel": record["worst"]["leading_vs_series"],
        "worst_identity_rel": record["worst"]["identity"],
        "all_witnesses_above_60_digits": all(
            v == 0 or -math.log10(v) >= 60 for v in (
                record["worst"]["n0_vs_erf"],
                record["worst"]["gamma_vs_series"],
                record["worst"]["leading_vs_series"],
            )
        ),
    }
    record["runtime_s"] = time.perf_counter() - started
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        print(f"wrote {out_path}", flush=True)
    print(json.dumps(record["verdict"], indent=2), flush=True)
    return record


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--validate", action="store_true")
    parser.add_argument("--out", default="")
    args = parser.parse_args(argv)
    if args.validate:
        validate(Path(args.out) if args.out else None)
        return 0
    parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
