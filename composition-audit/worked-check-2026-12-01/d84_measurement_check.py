"""Recompute the D84 retrospective rejection counts under the theorem's lower bound.

Section 5.2 and supplement S9.6.  The script reads the deposited
576-cell composition record through the D84 record-check module in

    <harness>/composition-audit/support-family-d84-2026-11-24/

and applies the criterion of Corollary 2 of the main text:

    a point rejects the additive branch when there exists a target alpha with
        |chat_alpha| > delta_alpha + kappa_alpha * eta_Q,

where delta_alpha is the deterministic measurement threshold of equation (12),

    delta_alpha = epsilon * sum_gamma |(Omega^{-1})_{alpha gamma}|
                  * (1/r) sum_{a in D} |Phi_gamma(a)|,

with r = 84 and D the D84 design.  The comparison is per target: both
delta_alpha and kappa_alpha vary across targets, so a point is counted when
the largest value of (|chat_alpha| - delta_alpha - kappa_alpha eta_Q) is
positive.  Comparing the largest target estimate with the largest bound is a
different, stronger condition and is not used here.

The per-cell reference error epsilon is the record's arithmetic floor,
2e-29 in fp64 and 1e-22 in fp32, because the recorded ratio is evaluated in
double arithmetic at that scale.  The reference's own representation floor,
1e-32, is smaller; the script also reports the counts at 1e-32 so that the
sensitivity is visible.  The alias-only count is the same criterion with
delta_alpha = 0.

Usage, from this directory with the harness checkout:

    set BOYS_HARNESS_REPO=C:\\path\\to\\boys-harness
    python -I d84_measurement_check.py

It writes d84_measurement_check.json beside the script.
"""

from __future__ import annotations

import importlib.util
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HARNESS = os.environ.get("BOYS_HARNESS_REPO")
if not HARNESS:
    raise SystemExit("set BOYS_HARNESS_REPO to a checkout of the harness repository")
DEPOSIT = os.path.join(
    HARNESS, "composition-audit", "support-family-d84-2026-11-24"
)
CHECK = os.path.join(DEPOSIT, "pooled_d84_record_check.py")
if not os.path.isfile(CHECK):
    raise SystemExit(f"missing deposited record check: {CHECK}")

spec = importlib.util.spec_from_file_location("d84_record_check", CHECK)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

PHI = m.PHI
P_IDX = m.P_IDX
T_IDX = m.T_IDX
invPP = m.invPP
pos = m.pos
kappa_t = m.kappa_t
G = m.G
CELLS = m.CELLS
ND = m.ND
T_LOCAL = np.array([pos[int(t)] for t in T_IDX])

assert len(P_IDX) == 84 and len(T_IDX) == 75 and ND == 84

# (1/r) sum over the D84 design cells of |Phi_gamma|
mean_abs = np.array([np.abs(PHI[CELLS, gamma]).mean() for gamma in P_IDX])


def delta_for(epsilon):
    """The per-target threshold of equation (12), one entry per target."""
    out = np.empty(len(T_IDX))
    for i, t in enumerate(T_IDX):
        row = pos[int(t)]
        out[i] = epsilon * np.sum(np.abs(invPP[row, :]) * mean_abs)
    return out


def counts_for(path, label, lane_name, epsilon):
    data = m.fc.load_route(path, label)
    R = data["R"]
    lane = m.fc.LANES.index(lane_name)
    delta = delta_for(epsilon) if epsilon else np.zeros(len(T_IDX))
    n_alias = 0
    n_measured = 0
    worst_target = 0.0
    worst_delta = 0.0
    for point in range(R.shape[1]):
        vec = R[lane, point, :]
        c = PHI.T @ vec / m.N
        raw = m.PP.T @ vec[CELLS] / ND
        chat = invPP @ raw
        etaQ = float(np.sum(G[m.Q_IDX] * np.abs(c[m.Q_IDX])))
        est = np.abs(chat[T_LOCAL])
        bound = kappa_t * etaQ
        worst_target = max(worst_target, float(est.max()))
        worst_delta = max(worst_delta, float((bound + delta).max()))
        if np.any(est > bound):
            n_alias += 1
        if np.any(est > bound + delta):
            n_measured += 1
    return {
        "lane": lane_name,
        "epsilon": epsilon,
        "points": int(R.shape[1]),
        "alias_only_per_target": n_alias,
        "with_measurement_per_target": n_measured,
        "max_target_estimate": worst_target,
        "max_bound_plus_delta": worst_delta,
    }


def main():
    arms = {
        "fused": os.path.join(
            HARNESS, "composition-audit", "records", "cells",
            "cells-msvc-fused.csv.xz",
        ),
        "separate": os.path.join(
            HARNESS, "composition-audit", "records", "cells",
            "cells-msvc-separate.csv.xz",
        ),
    }
    result = {
        "criterion": "per-target: |chat_alpha| > delta_alpha + kappa_alpha * eta_Q",
        "delta": "eq. (12): epsilon * sum_gamma |(Omega^-1)_{alpha gamma}| * mean_D |Phi_gamma|",
        "per_cell_epsilon": {"fp64": 2e-29, "fp32": 1e-22},
        "reference_floor_for_comparison": 1e-32,
        "arms": {},
    }
    for label, path in arms.items():
        result["arms"][label] = {}
        for lane_name in ("fp64", "fp32"):
            eps = 2e-29 if lane_name == "fp64" else 1e-22
            result["arms"][label][lane_name] = {
                "paper_epsilon": counts_for(path, label, lane_name, eps),
                "reference_floor": counts_for(path, label, lane_name, 1e-32),
            }
            for key, row in result["arms"][label][lane_name].items():
                print(label, lane_name, key, row)
    out = os.path.join(HERE, "d84_measurement_check.json")
    with open(out, "w", encoding="utf-8") as handle:
        json.dump(result, handle, indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()
