#!/usr/bin/env python3
"""Reproduce Paper C review M2: numerator re-fits at the nominal pair.

For each of the four cells the paper counts at the solver's returned array,
hold the nominal denominator q1..qk of the deposited witness fixed, re-fit the
m+1 numerator coefficients for the minimax weighted error on the 2,001-point
certifying grid, then score the binary64-rounded result exactly as the paper
scores every fit: monomial Horner, separate and fused routes, on the 2,001- and
4,001-point grids, against the harness reference.

The fit and evaluation code is the harness's (count_sweep.py and the library
generator gen_boys_coefficients_v5.0.0.py); only the linear program is new.
Inputs are read-only. No file outside this scratch directory is written.

Usage: python -I refit_m2.py [--out result.json]
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HARNESS = Path(r"C:\Users\myaml\dev\_harness-v1045\coefficient-count-sweep")
GENERATOR = HARNESS / "records/chebyshev_recount/generators/gen_boys_coefficients_v5.0.0.py"
CORRECTED = HARNESS / "results-corrected/corrected-counts.json"
STABILITY = HARNESS / "records/stability/pass_2026-10-22.json"
SCRATCH = Path(__file__).resolve().parent

# The four cells the review calls M2, in its order. "paper" is W_prior.
CASES = [
    {"key": "case1", "target": "rel:1e-13", "width_name": "p5",
     "label": "W = 2^5, rel 1e-13", "paper_count": 21, "cheb_count": 25,
     "review_worst": "5.86e-14"},
    {"key": "case2", "target": "rel:1e-14", "width_name": "p4",
     "label": "W = 2^4, rel 1e-14", "paper_count": 21, "cheb_count": 20,
     "review_worst": "7.56e-15"},
    {"key": "case3", "target": "rel:1e-14", "width_name": "paper",
     "label": "W = W_prior, rel 1e-14", "paper_count": 21, "cheb_count": 20,
     "review_worst": "7.35e-15"},
    {"key": "case4", "target": "rel:1e-14", "width_name": "p5",
     "label": "W = 2^5, rel 1e-14 (running example)", "paper_count": 29,
     "cheb_count": 26, "review_worst": "6.63e-15"},
]

# Review Appendix B.3, used only as a cross-check of case 4.
B3_P = [
    0.16778147996216047, 0.2406679352786545, 0.10643221996807588,
    0.01062811525180084, -0.0008001582981161091, 0.00014401481753280437,
    -3.558669738135855e-05, 1.036015272940315e-05, -3.3077964991526176e-06,
    1.1085406383448532e-06, -3.7711198557538066e-07, 1.2649889756197867e-07,
    -3.993679740954086e-08, 1.0265694743911431e-08, -1.466570464292799e-09,
]
B3_Q = [1.721152907456809, 1.0045437948119458, 0.1980578002359939]
B3_ERRORS = {"separate": "6.63e-15", "fused_2001": "5.62e-15",
             "fused_4001": "5.99e-15"}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def cheb_values(t, m):
    """T_0(t)..T_m(t) at one mpf t, by recurrence."""
    values = [t * 0 + 1]
    if m >= 1:
        values.append(t)
    for _ in range(2, m + 1):
        values.append(2 * t * values[-1] - values[-2])
    return values


def cheb_to_mono(coeffs):
    """Chebyshev coefficients T_0..T_m to ascending monomial coefficients.

    Exact in mpmath arithmetic: the recurrence's only constants are 2 and 1.
    """
    mpf = coeffs[0].__class__
    zero = coeffs[0] * 0
    one = zero + 1
    deg = len(coeffs) - 1
    basis = [[one]]
    if deg >= 1:
        basis.append([zero, one])
    for _ in range(2, deg + 1):
        prev = [zero] + [2 * v for v in basis[-1]]
        cur = [zero] * max(len(prev), len(basis[-2]))
        for i, v in enumerate(prev):
            cur[i] += v
        for i, v in enumerate(basis[-2]):
            cur[i] -= v
        basis.append(cur)
    width = max(len(v) for v in basis)
    out = [zero] * width
    for c, poly in zip(coeffs, basis):
        if c == 0:
            continue
        for i, v in enumerate(poly):
            out[i] += c * v
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def horner(p, t):
    acc = p[-1] * 0
    for c in reversed(p):
        acc = acc * t + c
    return acc


def q_value(q, t):
    """Q(t) = 1 + q1 t + ... + qk t^k for q = [q1..qk].

    The harness evaluator spells this as 1 + t*horner(q, t); the same order
    here, so the fixed denominator the LP sees is the one the scorer sees.
    """
    acc = q[-1]
    for c in reversed(q[:-1]):
        acc = acc * t + c
    return acc * t + 1


def residual(p, q, ts, fs):
    """Signed relative residual r_i = (f_i - P/Q)/f_i."""
    out = []
    for t, f in zip(ts, fs):
        out.append((f - horner(p, t) / q_value(q, t)) / f)
    return out


def lp_correction(g, ts, fs, q, p, m):
    """One LP pass: minimax correction to P with Q fixed.

    Variables u_0..u_m and s; the correction is deltaP = scale * sum u_j T_j,
    so the normalised residual r/scale and the variables are O(1) and the
    double-precision LP is accurate at the fit's own error scale, as the
    review's Appendix B.2 describes.
    """
    mpf = g.mpf
    r = residual(p, q, ts, fs)
    scale = max(abs(v) for v in r)
    if scale == 0:
        return p, {"scale": g.mp.nstr(scale, 17), "lp_s": "0",
                   "lp_status": "zero residual"}
    qv = [q_value(q, t) for t in ts]
    fq = [f * qq for f, qq in zip(fs, qv)]
    trows = np.empty((len(ts), m + 1))
    for i, t in enumerate(ts):
        vals = cheb_values(t, m)
        trows[i] = [float(v) for v in vals]
    rn = np.array([float(v / scale) for v in r])
    fq_np = np.array([float(v) for v in fq])
    acoef = trows / fq_np[:, None]

    npts = len(ts)
    a_ub = np.zeros((2 * npts, m + 2))
    b_ub = np.zeros(2 * npts)
    a_ub[:npts, :m + 1] = -acoef
    a_ub[:npts, m + 1] = -1.0
    b_ub[:npts] = -rn
    a_ub[npts:, :m + 1] = acoef
    a_ub[npts:, m + 1] = -1.0
    b_ub[npts:] = rn
    objective = np.zeros(m + 2)
    objective[m + 1] = 1.0
    bounds = [(None, None)] * (m + 1) + [(0, None)]
    res = linprog(objective, A_ub=a_ub, b_ub=b_ub, bounds=bounds,
                  method="highs")
    if not res.success:
        raise RuntimeError(f"LP failed: {res.message}")
    coeffs = [scale * mpf(float(u)) for u in res.x[:m + 1]]
    delta = cheb_to_mono(coeffs)
    new_p = list(p)
    if len(delta) > len(new_p):
        new_p.extend([mpf(0)] * (len(delta) - len(new_p)))
    for i, v in enumerate(delta):
        new_p[i] += v
    while len(new_p) > 1 and new_p[-1] == 0:
        new_p.pop()
    return new_p, {
        "scale": g.mp.nstr(scale, 17),
        "lp_s": g.mp.nstr(scale * abs(mpf(float(res.x[m + 1]))), 17),
        "lp_status": res.message,
        "lp_iterations": int(getattr(res, "nit", 0)),
    }


def refit(g, cell, q_override=None, passes=4):
    m, k = cell["pair"]
    a = g.mpf(cell["x0"])
    b = a + g.mpf(cell["width"])
    p = [g.mpf(s) for s in cell["witness_P"][:m + 1]]
    p_start = list(p)
    if q_override is None:
        q = [g.mpf(s) for s in cell["witness_Q"][1:k + 1]]
    else:
        q = [g.mpf(s) for s in q_override]
    ts, xs = cs.make_nodes(g, a, b, 2000)
    fs = cs.reference(g, xs)
    history = []
    best = None
    for _ in range(passes):
        p, diag = lp_correction(g, ts, fs, q, p, m)
        r = residual(p, q, ts, fs)
        worst = max(abs(v) for v in r)
        diag["minimax_rel"] = g.mp.nstr(worst, 17)
        history.append(diag)
        if best is None or worst < best[0]:
            best = (worst, list(p))
        else:
            break
    return best[1], q, a, b, history, p_start, best[0]


def score(g, p, q, a, b):
    """Score as the paper does: harness rat_errors per grid, both routes."""
    out = {}
    for n in (2000, 4000):
        ts, xs = cs.make_nodes(g, a, b, n)
        ref = cs.reference(g, xs)
        err = cs.rat_errors(g, p, q, a, b, xs, ref)
        if err is None:
            out[n] = None
            continue
        wr, wa, at_rel, at_abs = err
        out[n] = {
            "worst_rel": g.mp.nstr(wr, 10),
            "worst_abs": g.mp.nstr(wa, 10),
            "at_x_rel": g.mp.nstr(at_rel, 17),
            "at_x_abs": g.mp.nstr(at_abs, 17),
        }
    # Denominator guard on both grids: min|Q| / max|Q|.
    guards = {}
    for n in (2000, 4000):
        ts, _ = cs.make_nodes(g, a, b, n)
        qs = [abs(q_value(q, t)) for t in ts]
        guards[n] = g.mp.nstr(min(qs) / max(qs), 10)
    return out, guards


def high_precision_score(g, p, q, a, b):
    """The fit's own residual at 60 digits on both grids, Q fixed."""
    out = {}
    for n in (2000, 4000):
        ts, xs = cs.make_nodes(g, a, b, n)
        fs = cs.reference(g, xs)
        worst = g.mpf(0)
        for t, f in zip(ts, fs):
            value = horner(p, t) / q_value(q, t)
            err = abs(value - f) / f
            if err > worst:
                worst = err
        out[n] = g.mp.nstr(worst, 10)
    return out


def witness_validation(g, cell, a, b):
    """Score the full deposited witness to confirm the scorer's convention.

    The record's own delivered_2001 / delivered_4001 and guard are reproduced
    from the same interval and the same q1..qk convention.
    """
    p = [g.mpf(s) for s in cell["witness_P"]]
    q = [g.mpf(s) for s in cell["witness_Q"][1:]]
    scores, guards = score(g, p, q, a, b)
    return {
        "record_delivered_2001": cell["delivered_2001"],
        "record_delivered_4001": cell["delivered_4001"],
        "record_guard": cell["guard"],
        "scored_2001": scores[2000],
        "scored_4001": scores[4000],
        "scored_guard": {"2001": guards[2000], "4001": guards[4000]},
        "reproduces_record": (
            abs(float(scores[2000]["worst_rel"])
                - cell["delivered_2001"]) < 5e-16
            and abs(float(scores[4000]["worst_rel"])
                    - cell["delivered_4001"]) < 5e-16),
    }


def cross_check_counts(cases):
    """Check the review's reported and Chebyshev counts against the records.

    The reported-counts record lives in an assembled harness copy; the
    60-digit record carries the Chebyshev counts. Both are read-only. If a
    record is absent, the constants from the review table stand and the check
    says so.
    """
    roots = [
        HARNESS,
        Path(r"C:\Users\myaml\dev\_final2-assembly\harness\coefficient-count-sweep"),
    ]
    expected_60dig = (
        "18a41a42798f0cd1fead4a143309ded3112d1bba94727b093bf27df02e3256e7")
    out = {"records_found": False, "cells": [], "status": "not found"}
    for root in roots:
        reported_path = root / "results-corrected/reported-counts.json"
        sixty_path = root / "results-corrected/corrected-counts-60dig.json"
        if not (reported_path.exists() or sixty_path.exists()):
            continue
        reported = (json.loads(reported_path.read_text(encoding="utf-8"))
                    if reported_path.exists() else None)
        sixty = (json.loads(sixty_path.read_text(encoding="utf-8"))
                 if sixty_path.exists() else None)
        rep_by = ({(c["target"], c["width_name"]): c
                   for c in reported["cells"]} if reported else {})
        six_by = ({(c["target"], c["width_name"]): c
                   for c in sixty["cells"]} if sixty else {})
        status = "matched"
        for spec in cases:
            key = (spec["target"], spec["width_name"])
            rep = rep_by.get(key)
            six = six_by.get(key)
            row = {"key": spec["key"], "target": spec["target"],
                   "width_name": spec["width_name"]}
            if rep is not None:
                row["reported_count"] = rep["reported_count"]
                row["reported_matches"] = (
                    rep["reported_count"] == spec["paper_count"])
            if six is not None:
                row["chebyshev_count"] = six["measurements"]["chebyshev"][
                    "count_new"]
                row["chebyshev_matches"] = (
                    row["chebyshev_count"] == spec["cheb_count"])
                row["nominal_count"] = six["nominal_count"]
                row["recorded_pair"] = six["recorded_pair"]
            if not all(v for k, v in row.items() if k.endswith("_matches")):
                status = "mismatch"
            out["cells"].append(row)
        if sixty_path.exists():
            out["corrected_counts_60dig_sha256"] = sha256(sixty_path)
            out["sixty_digest_matches"] = (
                out["corrected_counts_60dig_sha256"] == expected_60dig)
            if not out["sixty_digest_matches"]:
                status = "digest mismatch"
        out["root"] = str(root)
        out["records_found"] = True
        out["status"] = status
        break
    return out


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(SCRATCH / "m2_refit_result.json"))
    args = ap.parse_args(argv)

    started = time.time()
    g = load_module("boys_gen", GENERATOR)
    g.mp.dps = g.RAT_DPS
    global cs
    cs = load_module("count_sweep", HARNESS / "count_sweep.py")

    corrected = json.loads(CORRECTED.read_text(encoding="utf-8"))
    by_key = {(c["target"], c["width_name"]): c for c in corrected["cells"]}
    stability = json.loads(STABILITY.read_text(encoding="utf-8"))

    report = {
        "schema": "paper-c-m2-refit-1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "method": {
            "review": ("C:/Users/myaml/dev/bladawiec/.claude/agent-protocol/"
                       "T1/consults-2026-11-29/C/answer.md, M2"),
            "numerator": "minimax LP, Chebyshev basis, 2,001-point grid",
            "denominator": "deposited witness Q truncated to q1..qk, fixed",
            "lp": "scipy.optimize.linprog HiGHS; variable u = deltaP/scale, "
                  "residual rescaled to unit size; up to 4 passes, best kept",
            "scoring": "harness count_sweep.rat_errors: binary64 Horner, "
                       "separate and fused (Dekker fma), 2,001 and 4,001 "
                       "points, harness 60-digit reference",
            "target": "rel kind: max |fhat-f|/f <= value",
            "reference_note": (
                "The harness reference is 60-digit; the review used 40-digit. "
                "The two differ by about 1e-40 relative, twenty-five orders "
                "below the 1e-14/1e-13 errors being judged, so the verdict "
                "cannot depend on the reference precision."),
        },
        "provenance": {
            "harness": str(HARNESS),
            "generator": str(GENERATOR),
            "generator_sha256": sha256(GENERATOR),
            "corrected_counts": str(CORRECTED),
            "corrected_counts_sha256": sha256(CORRECTED),
            "stability": str(STABILITY),
            "stability_sha256": sha256(STABILITY),
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "mpmath": __import__("mpmath").__version__,
        },
        "cases": [],
    }

    all_meet = True
    for spec in CASES:
        cell = dict(by_key[(spec["target"], spec["width_name"])])
        cell["x0"] = corrected["problem"]["x0"]
        target = {"kind": "rel", "value": float(spec["target"].split(":")[1]),
                  "spec": spec["target"]}
        m, k = cell["pair"]
        p, q, a, b, history, p_start, best_worst = refit(g, cell)
        scores, guards = score(g, p, q, a, b)
        hp = high_precision_score(g, p, q, a, b)
        worst = max(float(s["worst_rel"]) for s in scores.values())
        worst60 = max(float(v) for v in hp.values())
        meets64 = all(float(s["worst_rel"]) <= target["value"]
                      for s in scores.values())
        meets60 = all(float(v) <= target["value"] for v in hp.values())
        meets = meets64 and meets60
        all_meet = all_meet and meets
        nominal = (m + 1) + k
        p_out = [float(v) for v in p] + [0.0] * (m + 1 - len(p))
        move_l2 = g.mp.sqrt(sum((p[i] - p_start[i]) ** 2
                                for i in range(len(p_start)))
                            / sum(v ** 2 for v in p_start))
        move_max = max(abs(p[i] - p_start[i]) for i in range(len(p_start)))
        case = {
            "key": spec["key"],
            "label": spec["label"],
            "target": spec["target"],
            "width_name": spec["width_name"],
            "width": cell["width"],
            "x0": cell["x0"],
            "pair": [m, k],
            "nominal_count": nominal,
            "paper_reported_count": spec["paper_count"],
            "chebyshev_count": spec["cheb_count"],
            "witness_lengths": [len(cell["witness_P"]),
                                len(cell["witness_Q"])],
            "reported_full_count": len(cell["witness_P"])
            + len(cell["witness_Q"]) - 1,
            "refit": {
                "P_binary64": p_out,
                "Q_binary64": [1.0] + [float(v) for v in q],
                "P_60digit": [g.mp.nstr(v, 60) for v in p],
                "Q_60digit": ["1.0"] + [g.mp.nstr(v, 60) for v in q],
                "P_degree": m,
                "Q_degree": k,
                "passes": history,
                "initial_truncated_worst_rel": (history[0]["scale"]
                                                if history else None),
                "minimax_rel_60dig": g.mp.nstr(best_worst, 17),
                "move_from_truncated_witness": {
                    "l2_relative": g.mp.nstr(move_l2, 10),
                    "max_abs_change": g.mp.nstr(move_max, 10),
                },
            },
            "scores": {str(n): v for n, v in scores.items()},
            "scores_60digit": {str(n): v for n, v in hp.items()},
            "denominator_guard_min_over_max": {str(n): v
                                               for n, v in guards.items()},
            "worst_binary64_rel": f"{worst:.6e}",
            "worst_binary64_abs": f"{max(float(s['worst_abs']) for s in scores.values()):.6e}",
            "worst_60digit_rel": f"{worst60:.6e}",
            "requirement": target["value"],
            "margin": f"{target['value'] / worst:.3f}",
            "review_reported_worst": spec["review_worst"],
            "meets_binary64": meets64,
            "meets_60digit": meets60,
            "meets": meets,
            "count_change": {
                "paper_to_nominal": nominal - spec["paper_count"],
                "D_S_paper": spec["cheb_count"] - spec["paper_count"],
                "D_S_corrected": spec["cheb_count"] - nominal,
                "was_reversal": spec["paper_count"] > spec["cheb_count"],
                "reversal_removed": (spec["paper_count"] > spec["cheb_count"]
                                     and meets),
            },
            "witness_validation": witness_validation(g, cell, a, b),
        }
        if spec["key"] == "case4":
            b3p = [g.mpf(v) for v in B3_P]
            ts_b3, _ = cs.make_nodes(g, a, b, 2000)
            pmax = max(abs(horner(b3p, t)) for t in ts_b3)
            pdiff = max(abs(horner(
                [p[i] - b3p[i] for i in range(min(len(p), len(b3p)))], t))
                for t in ts_b3)
            b3q = [g.mpf(v) for v in B3_Q]
            vdiff = g.mpf(0)
            for t in ts_b3:
                v1 = horner(p, t) / q_value(q, t)
                v2 = horner(b3p, t) / q_value(b3q, t)
                vdiff = max(vdiff, abs(v1 - v2) / abs(v2))
            b3_scores, _ = score(g, b3p, b3q, a, b)
            b3_worst = max(float(s["worst_rel"])
                           for s in b3_scores.values())
            case["cross_check_b3"] = {
                "source": "review Appendix B.3",
                "max_polynomial_difference_over_max_P": g.mp.nstr(
                    pdiff / pmax, 10),
                "max_relative_value_difference_on_grid": g.mp.nstr(
                    vdiff, 10),
                "review_reported_errors": B3_ERRORS,
                "harness_scored_B3": {
                    "worst_binary64_rel": f"{b3_worst:.6e}",
                    "scores": {str(n): v for n, v in b3_scores.items()},
                    "meets": b3_worst <= target["value"],
                },
            }
        # Case 1 sensitivity: the stability record's own 60-digit [10/4] q.
        if spec["key"] == "case1":
            saved = stability["saved"]["rel:1e-13|2^5"]
            fit_q = None
            for entry in saved:
                if entry["m"] == 10 and entry["k"] == 4:
                    fit_q = entry["fits"][0]["q"]
                    break
            p2, q2, a2, b2, hist2, _p0, _bw = refit(g, cell,
                                                    q_override=fit_q)
            scores2, _ = score(g, p2, q2, a2, b2)
            worst2 = max(float(s["worst_rel"]) for s in scores2.values())
            case["stability_q_sensitivity"] = {
                "q_source": "records/stability/pass_2026-10-22.json "
                            "saved[rel:1e-13|2^5] [10/4] remez q",
                "worst_binary64_rel": f"{worst2:.6e}",
                "meets": worst2 <= target["value"],
                "scores": {str(n): v for n, v in scores2.items()},
            }
        report["cases"].append(case)

    report["counts_cross_check"] = cross_check_counts(CASES)
    if report["counts_cross_check"]["status"] in ("mismatch",
                                                  "digest mismatch"):
        raise SystemExit("external count record does not match the review: "
                         + json.dumps(report["counts_cross_check"]))

    report["verdict"] = {
        "all_four_meet": all_meet,
        "headline_confirmed": all_meet,
        "summary": (
            "All four counted-at-returned-array cases have a nominal-pair fit "
            "that meets after the numerator is re-fitted with the denominator "
            "fixed; every one of the four reversals is removed." if all_meet
            else
            "At least one case failed to reproduce a meeting nominal fit."),
        "reversals_removed": sum(1 for c in report["cases"]
                                 if c["count_change"]["reversal_removed"]),
        "counts": {
            "paper_reported": [c["paper_reported_count"]
                               for c in report["cases"]],
            "nominal": [c["nominal_count"] for c in report["cases"]],
            "chebyshev": [c["chebyshev_count"] for c in report["cases"]],
            "D_S_paper": [c["count_change"]["D_S_paper"]
                          for c in report["cases"]],
            "D_S_corrected": [c["count_change"]["D_S_corrected"]
                              for c in report["cases"]],
        },
    }
    report["seconds"] = round(time.time() - started, 2)

    Path(args.out).write_text(json.dumps(report, indent=1) + "\n",
                              encoding="utf-8")
    print(f"wrote {args.out}")
    for c in report["cases"]:
        print(f"{c['label']:<42} [{c['pair'][0]}/{c['pair'][1]}] "
              f"nominal {c['nominal_count']:2d}  "
              f"worst {c['worst_binary64_rel']}  meets={c['meets']}  "
              f"D_S {c['count_change']['D_S_paper']:+d} -> "
              f"{c['count_change']['D_S_corrected']:+d}")
    print(f"all four meet: {all_meet}")
    return 0 if all_meet else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
