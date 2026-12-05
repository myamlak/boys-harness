#!/usr/bin/env python3
"""Paper C review M4 and M3: fixed-denominator numerator re-fits.

M4: the forty clean-edge 60-digit fits.  For every cell in
clean-edge-60dig-2026-11-24/cells/*.json, truncate the deposited accepted fit
at its nominal degrees, re-fit the numerator with the nominal denominator
fixed, and score at 60 digits and in binary64.  Also the third-edge miss
(results-third-edge/a31_run_summary.json, prior width, rel 1e-14, [5/6]).

M3: the five deep cases of the evaluation-precision control
(control-60dig/summary.json: labels 15, 16, 18, 17, 8).  Re-fit each accepted
fit at its nominal pair, score at 60 digits, and report which nominal fits
meet.  The running example at 18 is the M2 result; the local exponent is the
last-three log-log slope at rel 1e-14, recomputed with the corrected 2^5 count.

Inputs are read-only.  Outputs stay in this scratch directory.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HARNESS = Path(r"C:\Users\myaml\dev\_harness-v1045\coefficient-count-sweep")
CONTROL = HARNESS / "control-60dig/control_60dig_brasil.py"
CONTROL_SUMMARY = HARNESS / "control-60dig/summary.json"
CLEAN_CELLS = HARNESS / "clean-edge-60dig-2026-11-24/cells"
THIRD_EDGE = HARNESS / "results-third-edge/a31_run_summary.json"
REPORTED = HARNESS / "results-corrected/corrected-counts.json"
SCRATCH = Path(__file__).resolve().parent

TARGETS = ["rel:1e-08", "rel:1e-09", "rel:1e-10", "rel:1e-11",
           "rel:1e-12", "rel:1e-13", "rel:1e-14", "rel:1e-15"]
WIDTHS = ["m7", "p0", "p5", "paper", "ship"]
WIDTH_LABEL = {"m7": "2^-7", "p0": "2^0", "p5": "2^5",
               "paper": "paper", "ship": "ship"}
DEEP = ["A", "B", "C1", "C2", "D"]
# The review's "before" reader series (M4): the counts a reader gets by
# truncating the deposited fits without re-fitting.
REVIEW_BEFORE = {
    "m7": [3, 3, 3, 3, 3, 4, 4, 4],
    "p0": [4, 5, 5, 6, 6, 6, 7, 7],
    "p5": [9, 9, 10, 11, 12, 13, 15, 15],
    "paper": [7, 8, 9, 10, 11, 11, 13, 13],
    "ship": [8, 8, 9, 10, 11, 12, 13, 13],
}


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
    vals = [t * 0 + 1]
    if m >= 1:
        vals.append(t)
    for _ in range(2, m + 1):
        vals.append(2 * t * vals[-1] - vals[-2])
    return vals


def cheb_to_mono(coeffs):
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
    out = [zero] * max(len(v) for v in basis)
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
    """Q(t) = 1 + q1 t + ... + qk t^k, q = [q1..qk]."""
    acc = q[-1]
    for c in reversed(q[:-1]):
        acc = acc * t + c
    return acc * t + 1


def refit_numerator(mpf, P, Q, m, k, ts, fs, passes=3):
    """Minimax numerator re-fit with the nominal denominator fixed.

    ts are the scoring grid's double t values; fs the reference values.
    Returns the re-fitted monomial P (mpf list) and Q as [1, q1..qk].
    """
    q = [mpf(c) for c in Q[1:k + 1]]
    p = [mpf(c) for c in P[:m + 1]]
    ts_mp = [mpf(float(t)) for t in ts]
    best = None
    for _ in range(passes):
        r = [(fs[i] - horner(p, ts_mp[i]) / q_value(q, ts_mp[i])) / fs[i]
             for i in range(len(ts))]
        scale = max(abs(v) for v in r)
        if scale == 0:
            break
        qv = [q_value(q, t) for t in ts_mp]
        trows = np.array([[float(v) for v in cheb_values(t, m)]
                          for t in ts_mp])
        fqv = np.array([float(f * qq) for f, qq in zip(fs, qv)])
        rn = np.array([float(v / scale) for v in r])
        acoef = trows / fqv[:, None]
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
        res = linprog(objective, A_ub=a_ub, b_ub=b_ub,
                      bounds=[(None, None)] * (m + 1) + [(0, None)],
                      method="highs")
        if not res.success:
            raise RuntimeError(f"LP failed: {res.message}")
        coeffs = [scale * mpf(float(u)) for u in res.x[:m + 1]]
        delta = cheb_to_mono(coeffs)
        p = list(p)
        if len(delta) > len(p):
            p.extend([mpf(0)] * (len(delta) - len(p)))
        for i, v in enumerate(delta):
            p[i] += v
        worst = max(abs((fs[i] - horner(p, ts_mp[i]) / q_value(q, ts_mp[i]))
                        / fs[i]) for i in range(len(ts)))
        if best is None or worst < best[0]:
            best = (worst, list(p))
        else:
            break
    if best is None:
        best = (0, list(p))
    return best[1], [mpf(1)] + q, best[0]


def score_cell(c60, P, Q, a, w, target, grid2001=None, grid4001=None):
    """Score at 60 digits and binary64 on both grids.

    P, Q are monomial mpf arrays, Q including q0.
    """
    ts, xs, fs = grid2001 if grid2001 is not None \
        else c60.build_grid(a, w, n=2000)
    ts4, xs4, fs4 = grid4001 if grid4001 is not None \
        else c60.build_grid(a, w, n=4000)
    s60 = c60.score_at_60(P, Q, ts, fs, target)
    s64_4001 = c60.evaluate_stored_binary64(P, Q, ts4, fs4)
    s60_4001 = c60.score_4001(P, Q, ts4, fs4, target)
    return {
        "e60_2001": s60["e60"],
        "e60_4001": s60_4001["e60_4001"],
        "meets60_2001": s60["meets60"],
        "meets60_4001": s60_4001["meets60_4001"],
        "e64r_2001": s60["e64r"],
        "e64_2001": s60["e64"],
        "e64_4001": repr(s64_4001["rel"]),
        "guard60_2001": s60["guard60"],
        "guard64_2001": s60["guard64"],
        "meets60": bool(s60["meets60"] and s60_4001["meets60_4001"]),
        "worst_binary64_rel": max(float(s60["e64"]),
                                  float(s64_4001["rel"])),
    }


def d2(series):
    return max((abs(series[i - 1] - 2 * series[i] + series[i + 1])
                for i in range(1, len(series) - 1)), default=0)


def second_diffs(series):
    return [series[i - 1] - 2 * series[i] + series[i + 1]
            for i in range(1, len(series) - 1)]


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(SCRATCH / "m3_m4_result.json"))
    args = ap.parse_args(argv)
    started = time.time()

    c60 = load_module("c60", CONTROL)
    mp = c60.mp
    mpf = mp.mpf
    mp.mp.dps = c60.CONVERT_DPS

    report = {
        "schema": "paper-c-m3-m4-refit-1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "method": {
            "review": ("C:/Users/myaml/dev/bladawiec/.claude/agent-protocol/"
                       "T1/consults-2026-11-29/C/answer.md, M3 and M4"),
            "numerator": "linear minimax LP, Chebyshev basis, 2,001-point "
                         "grid, residual rescaled to unit size, up to 3 passes",
            "denominator": "deposited fit's nominal Q truncated to q1..qk, "
                           "fixed",
            "scoring": "the evaluation-precision control's own scorer: "
                       "coefficients held at 60 significant digits, 60 dps, "
                       "70-digit F_0 reference; binary64 coefficients and "
                       "Horner, both routes, 2,001 and 4,001 nodes",
            "targets": "relative to F_0 at each node",
        },
        "provenance": {
            "harness": str(HARNESS),
            "control_script": str(CONTROL),
            "control_script_sha256": sha256(CONTROL),
            "control_summary": str(CONTROL_SUMMARY),
            "control_summary_sha256": sha256(CONTROL_SUMMARY),
            "clean_edge_cells": str(CLEAN_CELLS),
            "third_edge": str(THIRD_EDGE),
            "third_edge_sha256": sha256(THIRD_EDGE),
        },
        "clean_edge": {"cells": [], "series": {}, "flagged": {},
                       "binary64_factors": {}},
        "deep_control": {"cells": [], "summary": {}},
        "local_exponent": {},
    }

    # ---------------- M4: forty clean-edge fits ----------------
    cell_rows = {}
    for wn in WIDTHS:
        cell_rows[wn] = []
        for tgt in TARGETS:
            path = CLEAN_CELLS / f"{wn}_{tgt.replace(':', '_')}.json"
            d = json.loads(path.read_text(encoding="utf-8"))
            cell = d["cell"]
            acc = d["accepted"]
            m, k = acc["m"], acc["k"]
            P = [mpf(s) for s in acc["P70"]]
            Q = [mpf(s) for s in acc["Q70"]]
            target = cell["target_value"]
            a, w = cell["a"], cell["width"]
            g1 = c60.build_grid(a, w, n=2000)
            g4 = c60.build_grid(a, w, n=4000)
            # Before: the nominal truncation, no re-fit.
            before = score_cell(c60, P[:m + 1], Q[:k + 1], a, w, target,
                                grid2001=g1, grid4001=g4)
            # After: numerator re-fit, denominator fixed.
            p_new, q_new, minimax = refit_numerator(
                mpf, P, Q, m, k, g1[0], g1[2], passes=3)
            after = score_cell(c60, p_new, q_new, a, w, target,
                               grid2001=g1, grid4001=g4)
            p_b64 = [float(v) for v in p_new]
            q_b64 = [float(v) for v in q_new]
            nominal = (m + 1) + k
            row = {
                "width_name": wn,
                "width_label": WIDTH_LABEL[wn],
                "target": tgt,
                "a": a,
                "width": w,
                "pair": [m, k],
                "nominal_count": nominal,
                "record_count": cell["record_count"],
                "accepted_count": d["count60"],
                "array_count": len(P) + len(Q) - 1,
                "minimax_60digit_residual": mp.nstr(minimax, 17),
                "before_truncation": before,
                "after_refit": after,
                "P_binary64": p_b64,
                "Q_binary64": q_b64,
                "P_60digit": [mp.nstr(v, 60) for v in p_new],
                "Q_60digit": [mp.nstr(v, 60) for v in q_new],
            }
            cell_rows[wn].append(row)
            report["clean_edge"]["cells"].append(row)

    # Series: before (the review's reader series) and after (the re-fit counts).
    for wn in WIDTHS:
        after = [r["accepted_count"] for r in cell_rows[wn]]
        before = REVIEW_BEFORE[wn]
        strict = [r["accepted_count"] if r["before_truncation"]["meets60"]
                  else r["accepted_count"] + 1 for r in cell_rows[wn]]
        report["clean_edge"]["series"][wn] = {
            "width_label": WIDTH_LABEL[wn],
            "after_refit": after,
            "before_truncation_review": before,
            "before_truncation_accepted_only": strict,
            "d2_after": d2(after),
            "d2_before_review": d2(before),
            "d2_before_accepted_only": d2(strict),
            "second_diffs_after": second_diffs(after),
            "second_diffs_before_review": second_diffs(before),
            "truncation_misses": [
                r["target"] for r in cell_rows[wn]
                if not r["before_truncation"]["meets60"]],
            "refit_misses": [
                r["target"] for r in cell_rows[wn]
                if not r["after_refit"]["meets60"]],
        }

    # The review's "before" series is the reader's scan over the count levels.
    # At 2^5 the count-15 [7/7] fit is a true nominal fit (array 15), and it
    # meets at rel 1e-15, hence also at rel 1e-14, so both deep 2^5 rows read
    # 15.  At the prior width the count-13 [6/6] fit is a true nominal fit and
    # meets, so the rel 1e-14 row reads 13.
    p5_15 = json.loads((CLEAN_CELLS / "p5_rel_1e-15.json")
                       .read_text(encoding="utf-8"))
    p5_77 = next(r for lv in p5_15["levels"]
                 if lv["stored"] == 15 and "default" in lv["label"]
                 for r in lv["rows"] if (r["m"], r["k"]) == (7, 7))
    paper_15 = json.loads((CLEAN_CELLS / "paper_rel_1e-15.json")
                          .read_text(encoding="utf-8"))
    report["clean_edge"]["before_series_basis"] = {
        "p5": {
            "supporting_pair": [7, 7],
            "count": 15,
            "array_count": 15,
            "e60_at_rel_1e-15": p5_77["e60"],
            "meets_at_rel_1e-15": p5_77["meets60"],
            "reading": "a true [7/7] nominal fit, no extra coefficients; it "
                       "meets at 1e-15, hence at 1e-14, so both deep 2^5 "
                       "rows read 15 instead of the accepted 14 and 15",
        },
        "paper": {
            "supporting_pair": [paper_15["accepted"]["m"],
                                paper_15["accepted"]["k"]],
            "count": paper_15["count60"],
            "array_count": len(paper_15["accepted"]["P70"])
            + len(paper_15["accepted"]["Q70"]) - 1,
            "e60_at_rel_1e-15": paper_15["accepted"]["e60"],
            "meets_at_rel_1e-15": paper_15["accepted"]["meets60"],
            "reading": "a true [6/6] nominal fit, no extra coefficients; it "
                       "meets at 1e-15, hence at 1e-14, so the prior-width "
                       "rel 1e-14 row reads 13 instead of 12",
        },
        "other_widths": "every accepted truncation meets at its own count",
    }

    # The flagged cells of the review's B.4 table.
    flagged = {}
    for wn, tgt in (("p5", "rel:1e-14"), ("p5", "rel:1e-15"),
                    ("paper", "rel:1e-14")):
        row = next(r for r in cell_rows[wn] if r["target"] == tgt)
        flagged[f"{wn}:{tgt}"] = {
            "pair": row["pair"],
            "nominal_count": row["nominal_count"],
            "array_count": row["array_count"],
            "truncated_e60_2001": row["before_truncation"]["e60_2001"],
            "truncated_meets": row["before_truncation"]["meets60"],
            "refit_e60_2001": row["after_refit"]["e60_2001"],
            "refit_e60_4001": row["after_refit"]["e60_4001"],
            "refit_meets60": row["after_refit"]["meets60"],
            "refit_e64r": row["after_refit"]["e64r_2001"],
            "refit_e64_2001": row["after_refit"]["e64_2001"],
        }
    report["clean_edge"]["flagged"] = flagged

    # Binary64 rounding factors at the deepest requirement, 2^5 and ship.
    for wn in ("p5", "ship"):
        row = next(r for r in cell_rows[wn] if r["target"] == "rel:1e-15")
        req = 1e-15
        a_ = row["after_refit"]
        cell_doc = json.loads((CLEAN_CELLS / f"{wn}_rel_1e-15.json")
                              .read_text(encoding="utf-8"))
        acc = cell_doc["accepted"]
        report["clean_edge"]["binary64_factors"][wn] = {
            "target": "rel:1e-15",
            "pair": row["pair"],
            "nominal_count": row["nominal_count"],
            "array_count": row["array_count"],
            "e60": a_["e60_2001"],
            "e64r": a_["e64r_2001"],
            "e64_2001": a_["e64_2001"],
            "e64_4001": a_["e64_4001"],
            "storage_factor": float(a_["e64r_2001"]) / req,
            "evaluation_factor_2001": float(a_["e64_2001"]) / req,
            "evaluation_factor_4001": float(a_["e64_4001"]) / req,
            "accepted_array_binary64": {
                "e64r": acc["e64r"],
                "e64": acc["e64"],
                "storage_factor": float(acc["e64r"]) / req,
                "evaluation_factor": float(acc["e64"]) / req,
                "note": "the paper's 2.4/1.4 (storage) and 6.0/2.0 "
                        "(evaluation) factors are these accepted-array "
                        "factors; the re-fitted nominal factors above are "
                        "the corrected ones",
            },
        }

    # ---------------- M4: the third-edge miss ----------------
    third = json.loads(THIRD_EDGE.read_text(encoding="utf-8"))
    tc = next(c for c in third["cells"]
              if c["kind"] == "rel" and abs(c["target"] - 1e-14) < 1e-30
              and c["width_name"] == "paper")
    tw = tc["witness"]
    tm, tk = tc["pair"]
    tp = [mpf(s) for s in tw["P"]]
    tq = [mpf(s) for s in tw["Q"]]
    tg1 = c60.build_grid(tc["a"], tc["W"], n=2000)
    tg4 = c60.build_grid(tc["a"], tc["W"], n=4000)
    t_before = score_cell(c60, tp[:tm + 1], tq[:tk + 1],
                          tc["a"], tc["W"], tc["target"],
                          grid2001=tg1, grid4001=tg4)
    t_full = score_cell(c60, tp, tq, tc["a"], tc["W"], tc["target"],
                        grid2001=tg1, grid4001=tg4)
    tp_new, tq_new, t_min = refit_numerator(
        mpf, tp, tq, tm, tk, tg1[0], tg1[2], passes=3)
    t_after = score_cell(c60, tp_new, tq_new, tc["a"], tc["W"], tc["target"],
                         grid2001=tg1, grid4001=tg4)
    report["clean_edge"]["third_edge"] = {
        "cell": tc["cell_id"],
        "width_name": tc["width_name"],
        "target": "rel:1e-14",
        "pair": [tm, tk],
        "a": tc["a"],
        "W": tc["W"],
        "nominal_count": (tm + 1) + tk,
        "array_count": len(tp) + len(tq) - 1,
        "full_e60": t_full["e60_2001"],
        "truncated_e60": t_before["e60_2001"],
        "truncated_meets": t_before["meets60"],
        "refit_e60": t_after["e60_2001"],
        "refit_e60_4001": t_after["e60_4001"],
        "refit_meets60": t_after["meets60"],
        "refit_e64_2001": t_after["e64_2001"],
        "P_binary64": [float(v) for v in tp_new],
        "Q_binary64": [float(v) for v in tq_new],
    }

    # ---------------- M3: five deep control cases ----------------
    summary = json.loads(CONTROL_SUMMARY.read_text(encoding="utf-8"))
    for c in summary["cells"]:
        if c["cell"]["key"] not in DEEP:
            continue
        cell = c["cell"]
        acc = c["accepted"]
        m, k = acc["m"], acc["k"]
        P = [mpf(s) for s in acc["P70"]]
        Q = [mpf(s) for s in acc["Q70"]]
        target = cell["target_value"]
        a, w = cell["a"], cell["width"]
        g1 = c60.build_grid(a, w, n=2000)
        g4 = c60.build_grid(a, w, n=4000)
        before = score_cell(c60, P[:m + 1], Q[:k + 1], a, w, target,
                            grid2001=g1, grid4001=g4)
        p_new, q_new, minimax = refit_numerator(
            mpf, P, Q, m, k, g1[0], g1[2], passes=3)
        after = score_cell(c60, p_new, q_new, a, w, target,
                           grid2001=g1, grid4001=g4)
        report["deep_control"]["cells"].append({
            "key": cell["key"],
            "width_name": cell["width_name"],
            "target": cell["target"],
            "a": a,
            "width": w,
            "pair": [m, k],
            "nominal_count": (m + 1) + k,
            "control_label": c["count60"],
            "array_count": len(P) + len(Q) - 1,
            "full_e60": acc["e60"],
            "full_meets60": acc["meets60"],
            "minimax_60digit_residual": mp.nstr(minimax, 17),
            "before_truncation": before,
            "after_refit": after,
            "P_binary64": [float(v) for v in p_new],
            "Q_binary64": [float(v) for v in q_new],
            "P_60digit": [mp.nstr(v, 60) for v in p_new],
            "Q_60digit": [mp.nstr(v, 60) for v in q_new],
        })
    report["deep_control"]["summary"] = {
        "nominal_fits_meeting_at_60_digits": [
            {"key": r["key"], "width_name": r["width_name"],
             "target": r["target"], "pair": r["pair"],
             "nominal_count": r["nominal_count"],
             "e60": r["after_refit"]["e60_2001"],
             "meets": r["after_refit"]["meets60"]}
            for r in report["deep_control"]["cells"]],
        "misses": [r["key"] for r in report["deep_control"]["cells"]
                   if not r["after_refit"]["meets60"]],
    }

    # ---------------- M3: local exponent at rel 1e-14 ----------------
    def ols(xs, ys):
        n = len(xs)
        mx = sum(xs) / n
        my = sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        b = sxy / sxx
        a = my - b * mx
        res = [y - (a + b * x) for x, y in zip(xs, ys)]
        s2 = sum(r * r for r in res) / (n - 2)
        return a, b, math.sqrt(s2 / sxx)

    xs = [3.0, 4.0, 5.0]
    variants = {
        "printed_11_21_29": [11, 21, 29],
        "literal_17_11_21_17": [11, 21, 17],
        "corrected_2^5_only_11_21_18": [11, 21, 18],
        "fully_corrected_11_14_18": [11, 14, 18],
    }
    le = {}
    for name, counts in variants.items():
        _, slope, se = ols(xs, [math.log2(v) for v in counts])
        le[name] = {
            "counts_2^3_2^4_2^5": counts,
            "slope": slope,
            "se": se,
            "model_same_range_secant": 0.208,
            "excess_over_model": slope - 0.208,
            "excess_in_nominal_se": (slope - 0.208) / se if se else None,
        }
    le["note"] = (
        "The printed 0.699 is the last-three log-log slope of the reported "
        "counts 11, 21, 29 at 2^3, 2^4, 2^5.  The 29 is the returned array "
        "whose nominal count is 17.  Replacing the 2^5 count with the "
        "re-fitted nominal 18 gives 0.355; the 2^4 count (14 after M2) does "
        "not change the slope of three equally spaced points, only the "
        "nominal standard error.")
    report["local_exponent"] = le

    # Model second differences, for the clean-edge d2 comparison.
    try:
        from mpmath import mp as _mp, mpf as _mpf, log as _log, sqrt as _sqrt
        from mpmath import ellipk as _ellipk, pi as _pi
        with _mp.workdps(40):
            a0 = _mpf("11.899848152108484")
            design = {"m7": _mpf(2) ** -7, "p0": _mpf(1),
                      "p5": _mpf(32),
                      "ship": _mpf("19.100151847891517"),
                      "paper": _mpf("17.089489586712254")}
            model = {}
            for wn in WIDTHS:
                W = design[wn]
                k = ((_sqrt(a0 + W) - _sqrt(a0))
                     / (_sqrt(a0 + W) + _sqrt(a0)))
                mu = _pi / 2 * _ellipk(1 - k * k) / _ellipk(k * k)
                counts = []
                for tgt in TARGETS:
                    L = _log(1 / _mpf(tgt.split(":")[1]))
                    n = 1 + (L + _log(4)) / mu
                    counts.append(int(math.floor(float(n) + 0.5)))
                model[wn] = counts
            report["clean_edge"]["model_series"] = {
                "widths": model,
                "d2": {wn: d2(model[wn]) for wn in WIDTHS},
                "note": "N_rat = 1 + (log(1/eps) + log 4)/mu(W), rounded to "
                        "the nearest integer.  The clean-edge widths preserve "
                        "W/a = W_x0/x0, so the x0 design widths with a = x0 "
                        "give the same Groetzsch rate mu as a = 62; the "
                        "model's series and d2 are therefore the clean-edge "
                        "model's.",
            }
            # Model same-range secant at rel 1e-14 at 2^3, 2^4, 2^5.
            vals = []
            for e in (3, 4, 5):
                W = _mpf(2) ** e
                k = ((_sqrt(a0 + W) - _sqrt(a0))
                     / (_sqrt(a0 + W) + _sqrt(a0)))
                mu = _pi / 2 * _ellipk(1 - k * k) / _ellipk(k * k)
                n = 1 + (_log(_mpf("1e14")) + _log(4)) / mu
                vals.append(float(_log(n, 2)))
            _, mslope, mse = ols([3.0, 4.0, 5.0], vals)
            report["clean_edge"]["model_series"]["same_range_secant_1e-14"] = {
                "slope": mslope, "se": mse,
                "log2_model_counts": vals,
            }
    except Exception as ex:  # noqa: BLE001 - the model check is supplementary
        report["clean_edge"]["model_series"] = {"error": repr(ex)}

    # ---------------- verdict ----------------
    after_misses = [f"{wn}:{r['target']}" for wn in WIDTHS
                    for r in cell_rows[wn]
                    if not r["after_refit"]["meets60"]]
    report["verdict"] = {
        "clean_edge_cells": len(report["clean_edge"]["cells"]),
        "clean_edge_after_refit_meets": len(report["clean_edge"]["cells"])
        - len(after_misses),
        "clean_edge_after_refit_misses": after_misses,
        "clean_edge_truncation_misses": [
            f"{wn}:{r['target']}" for wn in WIDTHS for r in cell_rows[wn]
            if not r["before_truncation"]["meets60"]],
        "flagged_confirmed": all(
            flagged[k]["refit_meets60"] for k in flagged),
        "third_edge_confirmed": report["clean_edge"]["third_edge"][
            "refit_meets60"],
        "deep_nominal_meets": [
            r["key"] for r in report["deep_control"]["cells"]
            if r["after_refit"]["meets60"]],
        "deep_nominal_misses": report["deep_control"]["summary"]["misses"],
        "local_exponent_0.699_replaced_by": le[
            "corrected_2^5_only_11_21_18"]["slope"],
    }
    report["seconds"] = round(time.time() - started, 2)
    Path(args.out).write_text(json.dumps(report, indent=1) + "\n",
                              encoding="utf-8")
    print(f"wrote {args.out} in {report['seconds']} s")
    print("clean-edge after re-fit:",
          report["verdict"]["clean_edge_after_refit_meets"], "/",
          report["verdict"]["clean_edge_cells"], "meet; misses:",
          after_misses)
    print("clean-edge truncation misses:",
          report["verdict"]["clean_edge_truncation_misses"])
    print("third edge meets:", report["verdict"]["third_edge_confirmed"])
    for r in report["deep_control"]["cells"]:
        print(f"deep {r['key']:<3} {r['width_name']:<6} {r['target']:<10} "
              f"[{r['pair'][0]}/{r['pair'][1]}] nominal "
              f"{r['nominal_count']:2d} e60 {r['after_refit']['e60_2001']} "
              f"meets {r['after_refit']['meets60']}")
    print("local exponent with 18:",
          le["corrected_2^5_only_11_21_18"]["slope"], "se",
          le["corrected_2^5_only_11_21_18"]["se"])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
