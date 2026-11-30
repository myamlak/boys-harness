"""Paper D measured-frontier verification: pointwise published figure.

Reads the deposited 576-cell records, reuses the harness basis
(fullcube_decomposition, instance, pooled_allowance, pooled_d75,
exact_verify via corrected_frontier), and reports:

  1. the per-point published figure from the record's `figure` column,
     per lane and arm, against the accessor formula;
  2. the eight frontier rows recomputed with the pointwise figure;
  3. M(t) <= sum_alpha G_alpha |chat_alpha| at every point and design;
  4. the carrying premise A(t) = max_a |mean + main effects| vs figure(t);
  5. the pointwise family/full comparison counts (a comparison, not a test).

Nothing here edits the harness or the paper.  Usage:

    set BOYS_HARNESS_REPO=<harness root>
    python -I verify_frontier.py
"""

from __future__ import annotations

import csv
import hashlib
import json
import lzma
import os
import platform
import sys
import time

import numpy as np

HARNESS = os.environ.get(
    "BOYS_HARNESS_REPO", r"C:\Users\myaml\dev\papers-harness-wt-d75")
FIXTURE = os.path.join(HARNESS, "composition-audit",
                       "support-family-2026-11-22")
sys.path.insert(0, FIXTURE)

import corrected_frontier as cf          # noqa: E402
fc = cf.fc                               # the same fullcube module cf loaded
import instance as inst                  # noqa: E402
import pooled_allowance as pa            # noqa: E402

ARMS = {
    "fused": os.path.join(HARNESS, "composition-audit", "records", "cells",
                          "cells-msvc-fused.csv.xz"),
    "separate": os.path.join(HARNESS, "composition-audit", "records", "cells",
                             "cells-msvc-separate.csv.xz"),
}
LANES = ["fp64", "fp32"]
CONST_FIG = {"fp64": 2.558314305293831e-14, "fp32": 1.5e-7}
KFLAT_FIG = 2.0 ** -22                      # 2.384185791015625e-07
F64_REL = 1e-13                              # boys src/boys.cpp kDoubleRelativeFigure
F32_FLOOR = 1.5e-7                           # LaneContractInfo fp32 bound
PLAIN_TERM = 1e-7                            # LaneContractInfo fp32 plainAdditive

COLUMNS = [
    "precision", "route", "scheme", "partition", "pack", "form", "exp",
    "n", "x_nominal", "x", "value", "ref_hi", "ref_lo", "abs_err", "f0",
    "fn", "figure", "half_digit", "limit", "accessor_ratio", "figure_ratio",
    "pack_live", "partition_in_domain", "argument_kind", "status",
]


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_figures(path):
    """Read figure, fn and the signed ratio per (lane, point, cell).

    Uses the same level ordering and point ordering as
    fullcube_decomposition.load_route, and verifies the ratio it rebuilds
    against that loader's R in the caller.
    """
    lane_index = {lane: i for i, lane in enumerate(fc.LANES)}
    level_index = {
        axis: {name: i for i, name in enumerate(fc.LEVELS[axis])}
        for axis in fc.AXES
    }
    xs, x_index, ns = [], {}, set()
    recs = []
    started = time.perf_counter()
    with lzma.open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle)
        assert next(reader) == COLUMNS
        for row in reader:
            if row[24] != "ok":
                continue
            cell = 0
            for pos, (axis, stride) in enumerate(zip(fc.AXES, fc.STRIDES)):
                cell += level_index[axis][row[1 + pos]] * stride
            n = int(row[7])
            x = float(row[8])
            if x not in x_index:
                x_index[x] = len(xs)
                xs.append(x)
            ns.add(n)
            value = float(row[10])
            ref_hi = float(row[11])
            ref_lo = float(row[12])
            f0 = float(row[14])
            signed = (value - ref_hi) - ref_lo
            recs.append((
                lane_index[row[0]], n, x, cell, float(row[16]), float(row[15]),
                signed / f0 if f0 != 0.0 else 0.0,
            ))
    ns = sorted(ns)
    xs = sorted(xs)
    x_index = {v: i for i, v in enumerate(xs)}
    n_index = {v: i for i, v in enumerate(ns)}
    npoints = len(ns) * len(xs)
    FIG = np.full((len(fc.LANES), npoints, fc.N_CELLS), np.nan)
    FN = np.full_like(FIG, np.nan)
    RATIO = np.full_like(FIG, np.nan)
    for lane, n, x, cell, fig, fn, ratio in recs:
        p = n_index[n] * len(xs) + x_index[x]
        FIG[lane, p, cell] = fig
        FN[lane, p, cell] = fn
        RATIO[lane, p, cell] = ratio
    return {
        "FIG": FIG, "FN": FN, "RATIO": RATIO,
        "xs": xs, "ns": ns,
        "seconds": time.perf_counter() - started,
        "sha256": sha256_file(path),
    }


def check_figure_formula(FIG, FN, xs, ns, lane_name):
    """Compare the record figure to the v5.3.2 accessor formula."""
    lane = fc.LANES.index(lane_name)
    nx = len(xs)
    fn = FN[lane, :, 0]
    # F_0(x) at the point's argument: the n = 0 point with the same x index.
    f0 = FN[lane, np.arange(FIG.shape[1]) % nx, 0]
    fig = FIG[lane]
    fig_base = fig[:, :].min(axis=1)
    fig_max = fig[:, :].max(axis=1)
    if lane_name == "fp64":
        predict_base = F64_REL * f0
        predict_max = predict_base
    else:
        predict_base = np.maximum(KFLAT_FIG * fn, F32_FLOOR)
        predict_max = predict_base + PLAIN_TERM
    rel_base = np.abs(fig_base - predict_base) / np.abs(fig_base)
    rel_max = np.abs(fig_max - predict_max) / np.abs(fig_max)
    return {
        "fig_base": fig_base,
        "fig_max": fig_max,
        "fn": fn,
        "f0": f0,
        "max_rel_dev_base": float(rel_base.max()),
        "max_abs_dev_base": float(np.abs(fig_base - predict_base).max()),
        "max_rel_dev_max": float(rel_max.max()),
        "max_abs_dev_max": float(np.abs(fig_max - predict_max).max()),
        "n_distinct_csv": int(np.unique(fig).size),
        "n_distinct_base": int(np.unique(fig_base).size),
    }


def frontier_metrics(R_lane):
    """Per-point frontier quantities, exactly as corrected_frontier.run_arm.

    The only difference from the reference script is that the per-point
    arrays are kept instead of only their maxima.  Every matrix, index and
    constant is taken from corrected_frontier.
    """
    npoints = R_lane.shape[0]
    out = {
        "mhat": np.zeros(npoints), "etaq": np.zeros(npoints),
        "nfull": np.zeros(npoints), "post": np.zeros(npoints),
        "charge": np.zeros(npoints), "mhat_charge_ratio": np.zeros(npoints),
        "post_block": np.zeros(npoints, dtype=np.int64),
        "block_ratio": np.zeros(npoints), "block_nfull": np.zeros(npoints),
    }
    pooled = {k: np.zeros(npoints) for k in
              ("mhat", "etaq", "nfull", "post", "charge", "mhat_charge_ratio")}
    T36, Q36, G36 = inst.T_IDX, inst.Q_IDX, inst.G_ALPHA
    PHI36 = cf.PHI36
    for point in range(npoints):
        vec = R_lane[point]

        # --- pooled D75 -------------------------------------------------
        c = pa.PHI.T @ vec / 144.0
        chat = cf.inv75 @ (cf.PP75.T @ vec[cf.D75] / 75.0)
        mhat = float(np.abs(cf.PT144 @ chat[cf.posT144]).max())
        etaq = float(np.sum(pa.G_ALPHA[pa.Q_IDX] * np.abs(c[pa.Q_IDX])))
        nfull = float(np.abs(cf.PT144 @ c[pa.T_IDX]
                             + cf.PQ144 @ c[pa.Q_IDX]).max())
        charge = float(np.sum(pa.G_ALPHA[pa.T_IDX]
                              * np.abs(chat[cf.posT144])))
        pooled["mhat"][point] = mhat
        pooled["etaq"][point] = etaq
        pooled["nfull"][point] = nfull
        pooled["post"][point] = mhat + cf.KJ75 * etaq
        pooled["charge"][point] = charge
        pooled["mhat_charge_ratio"][point] = (
            mhat / charge if charge > 0.0
            else (0.0 if mhat == 0.0 else np.inf))

        # --- pathwise D21, four fixed (route, scheme) blocks -------------
        best = {"mhat": -1.0, "etaq": -1.0, "nfull": -1.0, "post": -1.0,
                "charge": -1.0, "ratio": -1.0}
        best_block = 0
        block_nfull_at_best_post = 0.0
        for block_index, base in enumerate((0, 36, 72, 108)):
            v36 = vec[base:base + cf.N36]
            c36 = PHI36.T @ v36 / cf.N36
            chat36 = cf.inv21 @ (cf.PP21.T @ v36[cf.D21] / len(cf.D21))
            m_b = float(np.abs(cf.PT21 @ chat36[cf.posT36]).max())
            e_b = float(np.sum(G36[Q36] * np.abs(c36[Q36])))
            n_b = float(np.abs(cf.PT21 @ c36[T36]
                               + cf.PQ21 @ c36[Q36]).max())
            p_b = m_b + cf.KJ21 * e_b
            ch_b = float(np.sum(G36[T36] * np.abs(chat36[cf.posT36])))
            if p_b > best["post"]:
                best["post"] = p_b
                best_block = block_index
                block_nfull_at_best_post = n_b
                best["ratio"] = (
                    m_b / ch_b if ch_b > 0.0
                    else (0.0 if m_b == 0.0 else np.inf))
            best["mhat"] = max(best["mhat"], m_b)
            best["etaq"] = max(best["etaq"], e_b)
            best["nfull"] = max(best["nfull"], n_b)
            best["charge"] = max(best["charge"], ch_b)
        out["mhat"][point] = best["mhat"]
        out["etaq"][point] = best["etaq"]
        out["nfull"][point] = best["nfull"]
        out["post"][point] = best["post"]
        out["charge"][point] = best["charge"]
        out["mhat_charge_ratio"][point] = (
            best["mhat"] / best["charge"] if best["charge"] > 0.0
            else (0.0 if best["mhat"] == 0.0 else np.inf))
        out["post_block"][point] = best_block
        out["block_ratio"][point] = best["ratio"]
        out["block_nfull"][point] = block_nfull_at_best_post
    out["pooled"] = pooled
    return out


def additive_part(R_lane):
    """Mean + order-1 reconstruction of the full 144-cell cube."""
    C = fc.tensor_forward(R_lane)            # (points, 144)
    Phi = fc.build_phi()
    order1 = fc.component_selectors(fc.COMPONENTS, 1)
    mean = C[:, 0]
    main = C[:, order1] @ Phi[order1, :]     # (points, 144)
    A = np.abs(mean[:, None] + main).max(axis=1)
    A_nomean = np.abs(main).max(axis=1)
    TQ = np.sort(np.concatenate(
        [fc.component_selectors(fc.COMPONENTS, order)
         for order in range(2, len(fc.AXES) + 1)]))
    nonadd = C[:, TQ] @ Phi[TQ, :]
    N_tq = np.abs(nonadd).max(axis=1)
    # Exact reconstruction check: r = mean + main + orders >= 2 at every cell.
    recon = (mean[:, None] + main + nonadd) - R_lane
    return {
        "A": A, "A_nomean": A_nomean, "mean_abs": np.abs(mean),
        "N_tq": N_tq, "order1": order1.tolist(), "TQ": TQ.tolist(),
        "max_abs_reconstruction_error": float(np.abs(recon).max()),
        "n_order1": int(len(order1)),
    }


def row_report(fig, metrics, kind):
    if kind == "path":
        nfull = metrics["nfull"]
        post = metrics["post"]
        mhat = metrics["mhat"]
        etaq = metrics["etaq"]
    else:
        pooled = metrics["pooled"]
        nfull = pooled["nfull"]
        post = pooled["post"]
        mhat = pooled["mhat"]
        etaq = pooled["etaq"]
    full = fig + nfull
    family = fig + post
    ratio = family / full
    point = int(np.argmax(ratio))
    pfull = int(np.argmax(full))
    pfam = int(np.argmax(family))
    return {
        "full_nonadd": float(nfull.max()),
        "full_bound": float(full.max()),
        "eta_Q_max": float(etaq.max()),
        "M_hat_max": float(mhat.max()),
        "posterior": float(post.max()),
        "family_bound": float(family.max()),
        "ratio": float(family.max() / full.max()),
        "pointwise_ratio_max": float(ratio[point]),
        "pointwise_ratio_at": point,
        "family_at_point": float(family[point]),
        "full_at_point": float(full[point]),
        "fig_at_ratio_point": float(fig[point]),
        "post_at_ratio_point": float(post[point]),
        "nfull_at_ratio_point": float(nfull[point]),
        "full_bound_point": pfull,
        "family_bound_point": pfam,
        "family_lt_full_count": int((family < full).sum()),
    }


def attr_point(metrics, fig, point, xs, ns, lane_name, arm, kind):
    nx = len(xs)
    n_idx, x_idx = divmod(int(point), nx)
    n, x = ns[n_idx], xs[x_idx]
    src = metrics["pooled"] if kind == "pooled" else metrics
    return {
        "arm": arm, "lane": lane_name, "design": kind,
        "point_index": int(point), "n": int(n), "x": float(x),
        "region": fc.region_of(x),
        "figure": float(fig[point]),
        "post": float(src["post"][point]),
        "nfull": float(src["nfull"][point]),
        "M_hat": float(src["mhat"][point]),
        "eta_Q": float(src["etaq"][point]),
    }


def location(xs, ns, point):
    nx = len(xs)
    n_idx, x_idx = divmod(int(point), nx)
    x = xs[x_idx]
    return {"point_index": int(point), "n": int(ns[n_idx]),
            "x": float(x), "region": fc.region_of(x)}


def main():
    started = time.perf_counter()
    results = {
        "meta": {
            "harness": HARNESS,
            "fixture": FIXTURE,
            "python": sys.version,
            "numpy": np.__version__,
            "platform": platform.platform(),
            "arms": {k: {"path": v, "sha256": sha256_file(v)}
                     for k, v in ARMS.items()},
            "constant_figure": CONST_FIG,
            "accessor": (
                "boys v5.3.2 BoysAccuracyGuaranteed: fp64 base = max(1e-13*F_n(x), "
                "1e-13*F_0(x)); fp32 base = max(2^-22*F_n(x), 1.5e-7); "
                "plus 1e-7 on fp32 under the plain reciprocal"),
        },
        "item1_figures": {},
        "item2_frontier": {},
        "item3_M_vs_charge": {},
        "item4_carrying": {},
        "item5_comparison": {},
    }

    old = json.load(open(os.path.join(FIXTURE, "corrected_frontier.json")))
    fig_rows = []
    frontier_rows_csv = []
    carry_rows = []

    for arm, path in ARMS.items():
        print(f"loading {arm}", flush=True)
        run = fc.load_route(path, arm)
        cfig = load_figures(path)
        R = run["R"]
        if cfig["xs"] != run["xs"] or cfig["ns"] != run["ns"]:
            raise SystemExit(f"{arm}: point grid differs from the loader")
        ratio_dev = np.abs(cfig["RATIO"][:, :, :] - R).max()
        print(f"  {R.shape[0]} lanes x {R.shape[1]} points x {R.shape[2]} cells; "
              f"ratio re-read deviation {ratio_dev:.3e}", flush=True)

        arm_rows = {"constant_figure": {}, "pointwise_base": {},
                    "pointwise_maxcell": {}}
        arm_carry = {}
        arm_M = {}
        for lane_name in LANES:
            lane = fc.LANES.index(lane_name)
            figchk = check_figure_formula(cfig["FIG"], cfig["FN"],
                                          run["xs"], run["ns"], lane_name)
            fig_base = figchk["fig_base"]
            fig_max = figchk["fig_max"]
            metrics = frontier_metrics(R[lane])
            add = additive_part(R[lane])
            F0 = figchk["f0"]
            nx = len(run["xs"])

            # ---- item 1, per lane and arm --------------------------------
            const = CONST_FIG[lane_name]
            differs = np.flatnonzero(fig_base != const)
            detail = []
            for p in differs:
                n_idx, x_idx = divmod(int(p), nx)
                detail.append({
                    "n": int(run["ns"][n_idx]),
                    "x": float(run["xs"][x_idx]),
                    "figure": float(fig_base[p]),
                    "ratio_to_constant": float(fig_base[p] / const),
                })
            item1 = {
                "csv_min": float(cfig["FIG"][lane].min()),
                "csv_max": float(cfig["FIG"][lane].max()),
                "base_min": float(fig_base.min()),
                "base_max": float(fig_base.max()),
                "base_at_min": {
                    **location(run["xs"], run["ns"],
                               int(np.argmin(fig_base))),
                    "figure": float(fig_base.min()),
                },
                "base_at_max": {
                    **location(run["xs"], run["ns"],
                               int(np.argmax(fig_base))),
                    "figure": float(fig_base.max()),
                },
                "maxcell_min": float(fig_max.min()),
                "maxcell_max": float(fig_max.max()),
                "n_distinct_csv": figchk["n_distinct_csv"],
                "n_distinct_base": figchk["n_distinct_base"],
                "max_rel_dev_from_accessor_base":
                    figchk["max_rel_dev_base"],
                "max_abs_dev_from_accessor_base":
                    figchk["max_abs_dev_base"],
                "max_rel_dev_from_accessor_maxcell":
                    figchk["max_rel_dev_max"],
                "n_points": int(len(fig_base)),
                "n_points_base_ne_constant": int(len(differs)),
                "n_points_base_gt_constant":
                    int((fig_base > const).sum()),
                "n_points_base_lt_constant":
                    int((fig_base < const).sum()),
                "points_base_ne_constant": detail,
                "maxcell_gt_constant_count":
                    int((fig_max > const).sum()),
                "maxcell_equals_base_count":
                    int((fig_max == fig_base).sum()),
            }
            if lane_name == "fp32":
                base_gt = np.flatnonzero(fig_base > const)
                item1["points_base_above_floor"] = [
                    {"n": int(run["ns"][p // nx]),
                     "x": float(run["xs"][p % nx]),
                     "figure": float(fig_base[p]),
                     "fn": float(figchk["fn"][p]),
                     "ratio_to_floor": float(fig_base[p] / const)}
                    for p in base_gt
                ]
            else:
                item1["by_x"] = [
                    {"x": float(rep["x"]),
                     "figure": float(fig_base[0 * nx + rep["x_index"]]),
                     "F0": float(F0[rep["x_index"]]),
                     "ratio_to_constant":
                         float(fig_base[rep["x_index"]] / const)}
                    for rep in ({"x": x, "x_index": i}
                                for i, x in enumerate(run["xs"]))
                ]
            results["item1_figures"][f"{arm}/{lane_name}"] = item1
            for p in range(len(fig_base)):
                n_idx, x_idx = divmod(p, nx)
                fig_rows.append([
                    arm, lane_name, int(run["ns"][n_idx]),
                    repr(float(run["xs"][x_idx])),
                    fc.region_of(run["xs"][x_idx]),
                    repr(float(F0[p])), repr(float(figchk["fn"][p])),
                    repr(float(fig_base[p])), repr(float(fig_max[p])),
                    repr(float(fig_base[p] / const)),
                ])

            # ---- diagnostic only: figure divided by F0(x) ---------------
            # C1 compares figures only in one scale.  The record's response
            # is r = signed/F0, while the CSV `figure` is absolute.  This
            # block is not one of the eight defined rows; it reports the same
            # arithmetic with the figure expressed in the response's scale.
            for kind in ("path", "pooled"):
                rep = row_report(fig_base / F0, metrics, kind)
                point = rep.pop("pointwise_ratio_at")
                rep.pop("full_bound_point")
                rep.pop("family_bound_point")
                rep["pointwise_ratio_at"] = location(
                    run["xs"], run["ns"], point)
                results.setdefault("diagnostic_scale_corrected", {}) \
                    .setdefault(arm, {})[f"{lane_name}/{kind}"] = rep

            # ---- item 2, the eight rows ---------------------------------
            for fig_name, fig in (("constant_figure",
                                   np.full(len(fig_base), const)),
                                  ("pointwise_base", fig_base),
                                  ("pointwise_maxcell", fig_max)):
                for kind in ("path", "pooled"):
                    rep = row_report(fig, metrics, kind)
                    key = f"{fig_name}/{arm}/{lane_name}/{kind}"
                    point = rep.pop("pointwise_ratio_at")
                    rep["pointwise_ratio_at"] = attr_point(
                        metrics, fig, point, run["xs"], run["ns"],
                        lane_name, arm, kind)
                    pfull = rep.pop("full_bound_point")
                    pfam = rep.pop("family_bound_point")
                    rep["full_bound_at"] = attr_point(
                        metrics, fig, pfull, run["xs"], run["ns"],
                        lane_name, arm, kind)
                    rep["family_bound_at"] = attr_point(
                        metrics, fig, pfam, run["xs"], run["ns"],
                        lane_name, arm, kind)
                    arm_rows[fig_name][key] = rep
                    pr = rep["pointwise_ratio_at"]
                    frontier_rows_csv.append([
                        arm, lane_name, kind, fig_name,
                        repr(rep["full_nonadd"]), repr(rep["full_bound"]),
                        repr(rep["eta_Q_max"]), repr(rep["M_hat_max"]),
                        repr(rep["posterior"]), repr(rep["family_bound"]),
                        repr(rep["ratio"]), repr(rep["pointwise_ratio_max"]),
                        int(pr["n"]), repr(pr["x"]), pr["region"],
                        repr(pr["figure"]), rep["family_lt_full_count"],
                    ])

            # ---- item 3, M <= sum G |chat| ------------------------------
            # The inequality is exact algebra: |Phi_alpha(a)| <= G_alpha.
            # n_violations_strict counts bit-level over-equals from summation
            # roundoff; n_violations_tol uses a 1e-14 relative tolerance.
            def counted(mhat, charge):
                strict = int((mhat > charge).sum())
                tol = int((mhat > charge * (1.0 + 1e-14)).sum())
                return strict, tol

            path_strict, path_tol = counted(metrics["mhat"], metrics["charge"])
            pool_strict, pool_tol = counted(metrics["pooled"]["mhat"],
                                            metrics["pooled"]["charge"])
            M = {
                "path_max_ratio": float(metrics["mhat_charge_ratio"].max()),
                "path_max_ratio_at": None,
                "path_violations_strict_bitwise": path_strict,
                "path_violations_tolerance_1e14": path_tol,
                "path_min_slack": float((metrics["charge"]
                                         - metrics["mhat"]).min()),
                "path_max_M": float(metrics["mhat"].max()),
                "path_max_charge": float(metrics["charge"].max()),
                "pooled_max_ratio": float(
                    metrics["pooled"]["mhat_charge_ratio"].max()),
                "pooled_violations_strict_bitwise": pool_strict,
                "pooled_violations_tolerance_1e14": pool_tol,
                "pooled_min_slack": float(
                    (metrics["pooled"]["charge"]
                     - metrics["pooled"]["mhat"]).min()),
                "pooled_max_M": float(metrics["pooled"]["mhat"].max()),
                "pooled_max_charge": float(
                    metrics["pooled"]["charge"].max()),
                "note": (
                    "M <= sum G|chat| holds by construction because "
                    "|Phi_alpha(a)| <= G_alpha for every cell a.  The ratio "
                    "reaches 1 wherever a single target contrast is nonzero "
                    "and is evaluated at its G-extremal cell, so the "
                    "substitution is tight, not loose.  Any entry above 1 by "
                    "less than 1e-14 relative is summation roundoff."),
            }
            pp = int(np.argmax(metrics["mhat_charge_ratio"]))
            M["path_max_ratio_at"] = attr_point(
                metrics, fig_base, pp, run["xs"], run["ns"], lane_name,
                arm, "path")
            M["path_max_ratio_at"]["M_hat"] = float(metrics["mhat"][pp])
            M["path_max_ratio_at"]["sum_G_abs_chat"] = float(
                metrics["charge"][pp])
            pp = int(np.argmax(metrics["pooled"]["mhat_charge_ratio"]))
            M["pooled_max_ratio_at"] = attr_point(
                metrics, fig_base, pp, run["xs"], run["ns"], lane_name,
                arm, "pooled")
            M["pooled_max_ratio_at"]["M_hat"] = float(
                metrics["pooled"]["mhat"][pp])
            M["pooled_max_ratio_at"]["sum_G_abs_chat"] = float(
                metrics["pooled"]["charge"][pp])
            arm_M[lane_name] = M

            # ---- item 4, carrying premise -------------------------------
            A = add["A"]
            for fig_name, fig in (("base", fig_base), ("maxcell", fig_max)):
                r_paper = A / fig
                p = int(np.argmax(r_paper))
                r_c1 = A * F0 / fig           # absolute additive / absolute figure
                p_c1 = int(np.argmax(r_c1))
                arm_carry[f"{lane_name}/{fig_name}"] = {
                    "max_A_over_figure": float(r_paper[p]),
                    "at": {
                        "n": int(run["ns"][p // nx]),
                        "x": float(run["xs"][p % nx]),
                        "region": fc.region_of(run["xs"][p % nx]),
                        "A": float(A[p]), "figure": float(fig[p]),
                        "F0": float(F0[p]),
                        "A_absolute": float(A[p] * F0[p]),
                    },
                    "n_points_A_gt_figure": int((A > fig).sum()),
                    "max_A": float(A.max()),
                    "max_A_at": {
                        **location(run["xs"], run["ns"], int(np.argmax(A))),
                        "A": float(A.max()),
                        "A_nomean": float(
                            add["A_nomean"][int(np.argmax(A))]),
                        "mean_abs": float(
                            add["mean_abs"][int(np.argmax(A))]),
                        "figure_base": float(
                            fig_base[int(np.argmax(A))]),
                        "figure_used": float(fig[int(np.argmax(A))]),
                        "N_tq": float(add["N_tq"][int(np.argmax(A))]),
                    },
                    "max_figure": float(fig.max()),
                    "max_A_nomean": float(add["A_nomean"].max()),
                    "max_abs_mean": float(add["mean_abs"].max()),
                    "max_N_tq": float(add["N_tq"].max()),
                    "max_scale_corrected_ratio": float(r_c1[p_c1]),
                    "n_points_scale_corrected_gt_1": int((r_c1 > 1.0).sum()),
                    "scale_corrected_at": {
                        "n": int(run["ns"][p_c1 // nx]),
                        "x": float(run["xs"][p_c1 % nx]),
                        "region": fc.region_of(run["xs"][p_c1 % nx]),
                        "A": float(A[p_c1]), "figure": float(fig[p_c1]),
                        "F0": float(F0[p_c1]),
                        "ratio": float(r_c1[p_c1]),
                    },
                    "max_abs_reconstruction_error":
                        add["max_abs_reconstruction_error"],
                }
                carry = arm_carry[f"{lane_name}/{fig_name}"]
                carry_rows.append([
                    arm, lane_name, fig_name,
                    repr(carry["max_A_over_figure"]),
                    int(carry["at"]["n"]), repr(carry["at"]["x"]),
                    carry["at"]["region"],
                    repr(carry["max_A"]), repr(carry["max_figure"]),
                    carry["n_points_A_gt_figure"],
                    repr(carry["max_scale_corrected_ratio"]),
                    carry["n_points_scale_corrected_gt_1"],
                ])
            # max A at which point (fig independent)
            pA = int(np.argmax(A))
            arm_carry[f"{lane_name}/A_peak"] = {
                "n": int(run["ns"][pA // nx]),
                "x": float(run["xs"][pA % nx]),
                "region": fc.region_of(run["xs"][pA % nx]),
                "A": float(A[pA]),
                "A_nomean": float(add["A_nomean"][pA]),
                "mean_abs": float(add["mean_abs"][pA]),
                "figure_base": float(fig_base[pA]),
                "N_tq": float(add["N_tq"][pA]),
            }

        # ---- item 2 sanity: constant figure reproduces the fixture -------
        sanity = {}
        for lane_name in LANES:
            for kind in ("path", "pooled"):
                key = f"constant_figure/{arm}/{lane_name}/{kind}"
                new = arm_rows["constant_figure"][key]
                ref = old["table"][f"{arm}/{lane_name}/{kind}"]
                sanity[key] = {
                    "max_rel_dev_full_bound":
                        abs(new["full_bound"] - ref["full_bound"])
                        / abs(ref["full_bound"]),
                    "max_rel_dev_family_bound":
                        abs(new["family_bound"] - ref["family_bound"])
                        / abs(ref["family_bound"]),
                    "max_rel_dev_posterior":
                        abs(new["posterior"] - ref["posterior"])
                        / abs(ref["posterior"]),
                    "max_rel_dev_ratio":
                        abs(new["ratio"] - ref["ratio"])
                        / abs(ref["ratio"]),
                }
        results["item2_frontier"][arm] = {
            "sanity_vs_fixture": sanity,
            "rows": arm_rows,
        }
        results["item3_M_vs_charge"][arm] = arm_M
        results["item4_carrying"][arm] = arm_carry

        # ---- item 5, comparison counts ----------------------------------
        comp = {}
        for lane_name in LANES:
            for kind in ("path", "pooled"):
                for fig_name in ("pointwise_base", "pointwise_maxcell"):
                    rep = arm_rows[fig_name][
                        f"{fig_name}/{arm}/{lane_name}/{kind}"]
                    comp[f"{lane_name}/{kind}/{fig_name}"] = {
                        "family_lt_full_count": rep["family_lt_full_count"],
                        "pointwise_ratio_max": rep["pointwise_ratio_max"],
                        "label": "comparison, not a certificate test",
                    }
        results["item5_comparison"][arm] = comp
        print(f"  done {arm} ({time.perf_counter() - started:.1f} s)",
              flush=True)

    # arms should have identical figure columns
    results["item1_figures"]["arms_identical"] = all(
        results["item1_figures"][f"fused/{lane}"]["base_max"]
        == results["item1_figures"][f"separate/{lane}"]["base_max"]
        and results["item1_figures"][f"fused/{lane}"]["base_min"]
        == results["item1_figures"][f"separate/{lane}"]["base_min"]
        for lane in LANES)
    results["meta"]["runtime_seconds"] = time.perf_counter() - started

    def write_csv(name, header, rows):
        with open(name, "w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(header)
            writer.writerows(rows)

    write_csv(
        "figures_per_point.csv",
        ["arm", "lane", "n", "x", "region", "F0", "Fn", "figure_base",
         "figure_max_cell", "base_over_constant"],
        fig_rows)
    write_csv(
        "frontier_rows.csv",
        ["arm", "lane", "design", "figure_variant", "full_nonadd",
         "full_bound", "eta_Q_max", "M_hat_max", "posterior", "family_bound",
         "ratio", "pointwise_ratio_max", "ratio_n", "ratio_x", "ratio_region",
         "figure_at_ratio_point", "family_lt_full_count"],
        frontier_rows_csv)
    write_csv(
        "carrying.csv",
        ["arm", "lane", "figure_variant", "max_A_over_figure", "at_n",
         "at_x", "region", "max_A", "max_figure", "n_points_A_gt_figure",
         "scale_corrected_max_ratio", "n_points_scale_corrected_gt_1"],
        carry_rows)

    with open("results.json", "w", encoding="utf-8") as handle:
        json.dump(results, handle, indent=1, default=float)
    print(f"wrote results.json ({time.perf_counter() - started:.1f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
