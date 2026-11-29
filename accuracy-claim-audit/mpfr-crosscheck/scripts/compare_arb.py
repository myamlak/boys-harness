#!/usr/bin/env python3
"""Repeat a cross-domain subset with Arb (python-flint) ball arithmetic.

Two Arb routes are used:

  gamma   F_n(x) = gamma(n+1/2, x) / (2 x^(n+1/2)), via arb.gamma_lower;
  1f1     F_n(x) = 1F1(n+1/2; n+3/2; -x) / (2n+1), via arb.hypgeom_1f1.

Both are Arb/FLINT implementations, not MPFR calls.  The MPFR reference is the
series route (x <= 300) or the leading asymptotic (x > 300) from boys_mpfr.py.
For x > 300 the leading route is less accurate than Arb by design; the
comparison there measures the omitted exponential correction against its
proven bound instead of demanding 120-digit agreement.

Arb is built on MPFR for its scalar arithmetic, so the two routes are not
fully independent at the arithmetic layer.  They are independent at the
algorithm layer: this check's Taylor/asymptotic code and MPFR elementary
functions on one side, FLINT's incomplete gamma and 1F1 on the other.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import gmpy2

SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS))
import boys_mpfr as B  # noqa: E402

ARBENV = Path(r"C:\Users\myaml\dev\_mpfr-crosscheck\arbenv")
sys.path.insert(0, str(ARBENV))
from flint import arb, ctx, fmpq  # noqa: E402

ARB_PREC_BITS = 500
MPFR_TARGET_DPS = 120
STR_DIGITS = 140
COMPARE_DPS = 170

X_TEXTS = [
    "0", "5e-324", "1e-300", "1e-12", "1e-8", "1e-4", "0.001", "0.01",
    "0.1", "0.5", "1", "1.0855252345349333", "2", "5",
    "11.899848152108484", "20", "28.98933773882074", "50", "100", "200",
    "300", "300.5", "1e3", "1e6", "3.4028234663852886e38",
]
ORDERS = [0, 1, 2, 5, 10, 20, 32]
DENSE_X = ["0", "2", "11.899848152108484", "300"]


def arb_gamma(x: arb, n: int):
    if x == 0:
        return None
    a = arb(fmpq(2 * n + 1, 2))
    return x.gamma_lower(a) / (2 * x ** arb(fmpq(2 * n + 1, 2)))


def arb_1f1(x: arb, n: int):
    a = arb(fmpq(2 * n + 1, 2))
    b = arb(fmpq(2 * n + 3, 2))
    return (-x).hypgeom_1f1(a, b) / (2 * n + 1)


def rel_from_arb(a: arb, b: arb) -> float:
    """Relative difference of two Arb midpoints, via 140-digit strings."""
    if b == 0:
        return float("inf")
    sa = a.mid().str(STR_DIGITS, False)
    sb = b.mid().str(STR_DIGITS, False)
    with B.workdps(COMPARE_DPS):
        aa = gmpy2.mpfr(sa)
        bb = gmpy2.mpfr(sb)
        return float(abs(aa - bb) / abs(bb))


def arb_vs_mpfr(value: gmpy2.mpfr, ball: arb) -> float:
    sv = format(value, f".{STR_DIGITS}g")
    sb = ball.mid().str(STR_DIGITS, False)
    with B.workdps(COMPARE_DPS):
        a = gmpy2.mpfr(sv)
        b = gmpy2.mpfr(sb)
        return float(abs(a - b) / abs(b))


def arb_digits(ball: arb) -> float:
    return float(arb.rel_accuracy_bits(ball)) * math.log10(2.0)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--summary", default="")
    args = parser.parse_args(argv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ctx.prec = ARB_PREC_BITS
    started = time.perf_counter()

    pairs = [(x, n) for x in X_TEXTS for n in ORDERS]
    pairs += [(x, n) for x in DENSE_X for n in range(33)]
    pairs = list(dict.fromkeys(pairs))

    rows = []
    worst = {
        "mpfr_vs_gamma": (-1.0, None),
        "mpfr_vs_1f1": (-1.0, None),
        "gamma_vs_1f1": (-1.0, None),
        "bound_ratio": (-float("inf"), None),
    }
    worst_by_route = {
        "series": {"mpfr_gamma": (-1.0, None), "mpfr_1f1": (-1.0, None)},
        "leading": {"mpfr_gamma": (-1.0, None), "mpfr_1f1": (-1.0, None)},
    }
    min_arb_digits = 10**9
    over_bound = 0
    testable_cells = 0
    series_cells = leading_cells = 0

    for x_text, n in pairs:
        x_double = float(x_text)
        xg = B.arg_from_text(x_text)
        values, meta = B.evaluate_orders(xg, [n], MPFR_TARGET_DPS)
        value = values[n]
        xa = arb(x_double)
        try:
            gamma = arb_gamma(xa, n)
        except Exception:  # noqa: BLE001
            gamma = None
        onef1 = arb_1f1(xa, n)
        d_gamma = arb_digits(gamma) if gamma is not None else None
        d_1f1 = arb_digits(onef1)
        if d_gamma is not None:
            min_arb_digits = min(min_arb_digits, d_gamma)
        min_arb_digits = min(min_arb_digits, d_1f1)

        rel_mg = arb_vs_mpfr(value, gamma) if gamma is not None else None
        rel_m1 = arb_vs_mpfr(value, onef1)
        rel_g1 = rel_from_arb(gamma, onef1) if gamma is not None else None
        entry = {
            "x": x_text,
            "n": n,
            "route": meta["route"],
            "dps": meta["dps"],
            "mpfr": format(value, f".{MPFR_TARGET_DPS}g"),
            "arb_gamma": gamma.mid().str(STR_DIGITS, False) if gamma is not None else "",
            "arb_1f1": onef1.mid().str(STR_DIGITS, False),
            "rel_mpfr_gamma": rel_mg,
            "rel_mpfr_1f1": rel_m1,
            "rel_gamma_1f1": rel_g1,
            "arb_gamma_digits": d_gamma,
            "arb_1f1_digits": d_1f1,
        }
        if meta["route"] == "series":
            series_cells += 1
        else:
            leading_cells += 1
            bound_log10 = B.correction_bound_log10(x_double, n)
            entry["correction_bound_log10"] = bound_log10
            # The comparison floor is ~1e-115 (Arb's own relative accuracy
            # near this domain).  A bound below it cannot be resolved by the
            # comparison; only bounds above it test the asymptotic.
            if bound_log10 > -110.0 and rel_mg and rel_mg > 0:
                testable_cells += 1
                ratio = math.log10(rel_mg) - bound_log10
                entry["rel_over_bound_log10"] = ratio
                if ratio > worst["bound_ratio"][0]:
                    worst["bound_ratio"] = (ratio, entry)
                if ratio > 0:
                    over_bound += 1
            else:
                entry["bound_test"] = "below comparison floor"
        for key, rel in (("mpfr_vs_gamma", rel_mg), ("mpfr_vs_1f1", rel_m1),
                         ("gamma_vs_1f1", rel_g1)):
            if rel is not None and rel > worst[key][0]:
                worst[key] = (rel, entry)
        if rel_mg is not None and rel_mg > worst_by_route[meta["route"]]["mpfr_gamma"][0]:
            worst_by_route[meta["route"]]["mpfr_gamma"] = (rel_mg, entry)
        if rel_m1 > worst_by_route[meta["route"]]["mpfr_1f1"][0]:
            worst_by_route[meta["route"]]["mpfr_1f1"] = (rel_m1, entry)
        rows.append(entry)

    out_csv = outdir / "arb_comparisons.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["x", "n", "route", "dps", "mpfr", "arb_gamma", "arb_1f1",
                         "rel_mpfr_gamma", "rel_mpfr_1f1", "rel_gamma_1f1",
                         "arb_gamma_digits", "arb_1f1_digits",
                         "correction_bound_log10", "rel_over_bound_log10"])
        for entry in rows:
            writer.writerow([
                entry["x"], entry["n"], entry["route"], entry["dps"],
                entry["mpfr"], entry["arb_gamma"], entry["arb_1f1"],
                "" if entry["rel_mpfr_gamma"] is None else f"{entry['rel_mpfr_gamma']:.6e}",
                f"{entry['rel_mpfr_1f1']:.6e}",
                "" if entry["rel_gamma_1f1"] is None else f"{entry['rel_gamma_1f1']:.6e}",
                "" if entry["arb_gamma_digits"] is None else f"{entry['arb_gamma_digits']:.2f}",
                f"{entry['arb_1f1_digits']:.2f}",
                f"{entry.get('correction_bound_log10', ''):.2f}" if "correction_bound_log10" in entry else "",
                f"{entry.get('rel_over_bound_log10', ''):.2f}" if "rel_over_bound_log10" in entry else "",
            ])

    summary = {
        "cells": len(rows),
        "series_cells": series_cells,
        "leading_cells": leading_cells,
        "mpfr_target_dps": MPFR_TARGET_DPS,
        "arb_prec_bits": ARB_PREC_BITS,
        "arb_prec_decimal_digits": ARB_PREC_BITS * math.log10(2.0),
        "min_arb_relative_digits": min_arb_digits,
        "max_rel_mpfr_vs_gamma": worst["mpfr_vs_gamma"][0],
        "max_cell_mpfr_vs_gamma": worst["mpfr_vs_gamma"][1],
        "max_rel_mpfr_vs_1f1": worst["mpfr_vs_1f1"][0],
        "max_cell_mpfr_vs_1f1": worst["mpfr_vs_1f1"][1],
        "max_rel_gamma_vs_1f1": worst["gamma_vs_1f1"][0],
        "max_cell_gamma_vs_1f1": worst["gamma_vs_1f1"][1],
        "max_rel_mpfr_vs_gamma_series": worst_by_route["series"]["mpfr_gamma"][0],
        "max_rel_mpfr_vs_gamma_leading": worst_by_route["leading"]["mpfr_gamma"][0],
        "max_cell_mpfr_vs_gamma_series": worst_by_route["series"]["mpfr_gamma"][1],
        "max_cell_mpfr_vs_gamma_leading": worst_by_route["leading"]["mpfr_gamma"][1],
        "leading_cells_testable": testable_cells,
        "leading_cells_over_proven_bound": over_bound,
        "max_log10_rel_over_bound": (worst["bound_ratio"][0]
                                     if worst["bound_ratio"][1] is not None else None),
        "max_cell_over_bound": worst["bound_ratio"][1],
        "runtime_s": time.perf_counter() - started,
        "comparison_csv": str(out_csv),
        "independence": ("Arb is built on MPFR for scalar arithmetic; the routes "
                         "are independent at the algorithm layer (our Taylor/"
                         "asymptotic code vs FLINT gamma_lower and hypgeom_1f1), "
                         "not fully independent at the arithmetic layer."),
    }
    summary_path = Path(args.summary) if args.summary else outdir / "arb_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items()
                      if k not in ("max_cell_mpfr_vs_gamma", "max_cell_mpfr_vs_1f1",
                                   "max_cell_gamma_vs_1f1", "max_cell_over_bound")},
                     indent=2), flush=True)
    print(f"wrote {summary_path} and {out_csv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
