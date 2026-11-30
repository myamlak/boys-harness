"""Scale-corrected frontier with the max-over-cells (conservative) figure.

The record's `figure` is absolute; the frontier's M and N are F0-scaled.
This script divides the per-point figure by F0(x), and uses the largest
per-cell figure at each point (so the fp32 plain-reciprocal +1e-7 term is
included), then recomputes the eight rows.  It also repeats the carrying
check A(t)*F0(x)/figure(t).

Reuses verify_frontier's loaded quantities and corrected_frontier's basis.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(
    os.environ.get("BOYS_HARNESS_REPO",
                   r"C:\Users\myaml\dev\papers-harness-wt-d75"),
    "composition-audit", "support-family-2026-11-22"))

import verify_frontier as vf          # noqa: E402
cf = vf.cf                            # corrected_frontier
fc = cf.fc                            # fullcube_decomposition


def at(xs, ns, point, value_map=None):
    out = vf.location(xs, ns, point)
    if value_map:
        out.update(value_map)
    return out


def row_scaled(fig_scaled, metrics, kind, xs, ns):
    rep = vf.row_report(fig_scaled, metrics, kind)
    point = rep.pop("pointwise_ratio_at")
    pfull = rep.pop("full_bound_point")
    pfam = rep.pop("family_bound_point")
    src = metrics["pooled"] if kind == "pooled" else metrics
    rep["pointwise_ratio_at"] = at(xs, ns, point, {
        "figure_scaled": float(fig_scaled[point]),
        "family": float(fig_scaled[point] + src["post"][point]),
        "full": float(fig_scaled[point] + src["nfull"][point]),
        "post": float(src["post"][point]),
        "nfull": float(src["nfull"][point]),
    })
    rep["full_bound_at"] = at(xs, ns, pfull, {
        "figure_scaled": float(fig_scaled[pfull]),
        "nfull": float(src["nfull"][pfull]),
    })
    rep["family_bound_at"] = at(xs, ns, pfam, {
        "figure_scaled": float(fig_scaled[pfam]),
        "post": float(src["post"][pfam]),
    })
    return rep


def main():
    out = {
        "meta": {
            "definition": (
                "tilde_figure(t) = max_over_cells figure(cell,t) / F0(x); "
                "full = tilde_figure + Nfull; "
                "family = tilde_figure + M + kappa_joint*etaQ"),
            "measurement_term": (
                "omitted; corrected_frontier.py omits it and the fixture "
                "README bounds it below 2.5e-27 (fp64) / 2.5e-20 (fp32), "
                "at least 7 orders below the smallest figure term"),
            "arms": {k: vf.sha256_file(v) for k, v in vf.ARMS.items()},
        },
        "per_lane": {},
        "rows": {},
        "carrying": {},
        "comparison_with_base_scaled": {},
    }
    for arm, path in vf.ARMS.items():
        print(f"loading {arm}", flush=True)
        run = fc.load_route(path, arm)
        cfig = vf.load_figures(path)
        if cfig["xs"] != run["xs"] or cfig["ns"] != run["ns"]:
            raise SystemExit(f"{arm}: point grid differs")
        R = run["R"]
        nx = len(run["xs"])
        for lane_name in vf.LANES:
            lane = fc.LANES.index(lane_name)
            figchk = vf.check_figure_formula(
                cfig["FIG"], cfig["FN"], run["xs"], run["ns"], lane_name)
            fig_base = figchk["fig_base"]
            fig_max = figchk["fig_max"]
            F0 = figchk["f0"]
            metrics = vf.frontier_metrics(R[lane])
            A = vf.additive_part(R[lane])["A"]
            tilde = fig_max / F0
            base_scaled = fig_base / F0

            diff = tilde != base_scaled
            pmin = int(np.argmin(tilde))
            pmax = int(np.argmax(tilde))
            out["per_lane"][f"{arm}/{lane_name}"] = {
                "tilde_min": float(tilde.min()),
                "tilde_min_at": at(run["xs"], run["ns"], pmin,
                                   {"F0": float(F0[pmin]),
                                    "figure_abs": float(fig_max[pmin])}),
                "tilde_max": float(tilde.max()),
                "tilde_max_at": at(run["xs"], run["ns"], pmax,
                                   {"F0": float(F0[pmax]),
                                    "figure_abs": float(fig_max[pmax])}),
                "base_scaled_min": float(base_scaled.min()),
                "base_scaled_max": float(base_scaled.max()),
                "n_points": int(len(tilde)),
                "n_points_tilde_ne_base_scaled": int(diff.sum()),
                "max_abs_diff_from_base_scaled":
                    float(np.abs(tilde - base_scaled).max()),
                "n_points_finite": int(np.isfinite(tilde).sum()),
            }

            for kind in ("path", "pooled"):
                rep = row_scaled(tilde, metrics, kind, run["xs"], run["ns"])
                rep_base = row_scaled(base_scaled, metrics, kind,
                                      run["xs"], run["ns"])
                out["rows"][f"{arm}/{lane_name}/{kind}"] = rep
                out["comparison_with_base_scaled"][
                    f"{arm}/{lane_name}/{kind}"] = {
                        "ratio_maxcell_scaled": rep["ratio"],
                        "ratio_base_scaled": rep_base["ratio"],
                        "pointwise_maxcell_scaled": rep["pointwise_ratio_max"],
                        "pointwise_base_scaled": rep_base["pointwise_ratio_max"],
                    }

            # Carrying check, same scale.
            r_carry = A * F0 / fig_max
            p = int(np.argmax(r_carry))
            out["carrying"][f"{arm}/{lane_name}"] = {
                "figure_variant": "max_over_cells (plain +1e-7 included)",
                "max_A_times_F0_over_figure": float(r_carry.max()),
                "at": at(run["xs"], run["ns"], p, {
                    "A": float(A[p]),
                    "A_absolute": float(A[p] * F0[p]),
                    "F0": float(F0[p]),
                    "figure_abs": float(fig_max[p]),
                }),
                "n_points_above_1": int((r_carry > 1.0).sum()),
                "max_A": float(A.max()),
                "max_figure_abs": float(fig_max.max()),
            }
        print(f"  done {arm}", flush=True)

    with open("results_maxcell_scaled.json", "w", encoding="utf-8") as h:
        json.dump(out, h, indent=1, default=float)

    # Compact console table.
    print("\nscale-corrected, max-over-cells figure")
    print(f"{'row':30s} {'full_max':>15s} {'family_max':>15s} "
          f"{'ratio_maxima':>14s} {'ptwise_max':>14s} "
          f"{'ptwise at (n,x)':>18s}")
    for key, rep in out["rows"].items():
        pr = rep["pointwise_ratio_at"]
        print(f"{key:30s} {rep['full_bound']:.6e} {rep['family_bound']:.6e} "
              f"{rep['ratio']:.10f} {rep['pointwise_ratio_max']:.10f} "
              f"({pr['n']},{pr['x']:g})")
    print("\ncarrying A*F0/figure(maxcell):")
    for key, c in out["carrying"].items():
        print(f"{key:22s} max {c['max_A_times_F0_over_figure']:.10f} "
              f"above1 {c['n_points_above_1']}")
    print("\nper-lane tilde_figure:")
    for key, p in out["per_lane"].items():
        print(f"{key:22s} min {p['tilde_min']:.6e} max {p['tilde_max']:.6e} "
              f"diff-from-base {p['n_points_tilde_ne_base_scaled']}")

    # Append the README section.
    with open("README.txt", "a", encoding="utf-8") as h:
        h.write("\nMAX-CELL SCALE-CORRECTED FRONTIER (coordinator request)\n")
        h.write("--------------------------------------------------------\n")
        h.write("Command: python -I maxcell_scaled.py  -> exit 0\n")
        h.write("Writes results_maxcell_scaled.json.\n")
        h.write("tilde_figure(t) = max_over_cells figure(cell,t) / F0(x); "
                "fp32 includes the plain-reciprocal +1e-7.\n")
        h.write("Rows (full max, family max, ratio of maxima, max pointwise "
                "ratio):\n")
        for key, rep in out["rows"].items():
            pr = rep["pointwise_ratio_at"]
            h.write(f"  {key}: full {rep['full_bound']!r}, family "
                    f"{rep['family_bound']!r}, ratio {rep['ratio']!r}, "
                    f"pointwise {rep['pointwise_ratio_max']!r} at "
                    f"n={pr['n']}, x={pr['x']:g}\n")
        h.write("Carrying A*F0/figure(maxcell):\n")
        for key, c in out["carrying"].items():
            h.write(f"  {key}: max {c['max_A_times_F0_over_figure']!r}, "
                    f"points above 1: {c['n_points_above_1']}\n")
        h.write("Per-lane tilde_figure min/max and points differing from "
                "base/F0:\n")
        for key, p in out["per_lane"].items():
            h.write(f"  {key}: min {p['tilde_min']!r}, max "
                    f"{p['tilde_max']!r}, differing "
                    f"{p['n_points_tilde_ne_base_scaled']}/"
                    f"{p['n_points']}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
