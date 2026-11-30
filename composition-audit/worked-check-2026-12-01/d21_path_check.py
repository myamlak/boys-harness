"""Per-path retrospective check of the 21-run design D21.

Section 5.2 of the main text checks D84 on the pooled 144-cell cube.  This
script applies the same criterion to D21 on each of the four 36-cell
(route, scheme) path cubes of the two resolving lanes, so that both certified
designs have a record check.

The criterion is Corollary 2 of the main text: a point rejects the additive
branch when there exists a target alpha with

    |chat_alpha| > delta_alpha + kappa_alpha * eta_Q,

with delta_alpha from equation (12) and epsilon = 2e-29 in fp64 and 1e-22 in
fp32.  The alias identity residual

    max |chat_I - c_I - A c_Q|

is reported beside the counts.

The record is the deposited 576-cell composition record read through the D21
fixture at harness tag support-family-2026-11-22-fix3.  The path blocks are
the four 36-cell cubes at cell offsets 0, 36, 72 and 108 of the 144-cell lane
cube, indexed by 12*partition + 6*pack + 2*form + exp.

Usage, from this directory with the harness checkout:

    set BOYS_HARNESS_REPO=C:\\path\\to\\boys-harness
    python -I d21_path_check.py

It writes d21_path_check.json beside the script.
"""

from __future__ import annotations

import importlib.util
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HARNESS = os.environ.get("BOYS_HARNESS_REPO")
if not HARNESS:
    raise SystemExit("set BOYS_HARNESS_REPO to a checkout of the harness repository")
FIXTURE = os.path.join(HARNESS, "composition-audit", "support-family-2026-11-22")
if not os.path.isfile(os.path.join(FIXTURE, "corrected_frontier.py")):
    raise SystemExit(f"missing D21 fixture: {FIXTURE}")

spec = importlib.util.spec_from_file_location(
    "d21_fixture", os.path.join(FIXTURE, "corrected_frontier.py")
)
cf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cf)
fc = cf.fc

PHI = cf.PHI36
P36 = cf.ev.P_IDX
T36 = cf.T36
Q36 = cf.Q36
G36 = cf.G36
D21 = cf.D21
inv21 = cf.inv21
PP21 = cf.PP21
posT = cf.posT36
N36 = cf.N36
KJ = cf.KJ21

# Alias operator and per-target contamination constants.
PQ21 = PHI[np.ix_(D21, Q36)]
A = inv21 @ (PP21.T @ PQ21 / len(D21))          # 21 x |Q|
kappa_t = np.array(
    [np.max(np.abs(A[i, :]) / G36[Q36]) for i in posT]
)

# (1/r) sum over the D21 cells of |Phi_gamma|, for equation (12).
mean_abs = np.abs(PHI[D21, :]).mean(axis=0)
amp = np.abs(inv21) @ mean_abs[P36]             # per-target measurement factor
amp_target = amp[posT]
amp_max = float(amp_target.max())
amp_sum = float((G36[T36] * amp_target).sum())


def delta_for(epsilon):
    out = np.empty(len(T36))
    for i, t in enumerate(T36):
        out[i] = epsilon * np.sum(np.abs(inv21[posT[i], :]) * mean_abs[P36])
    return out


def check_arm(path, label):
    data = fc.load_route(path, label)
    R = data["R"]
    out = {}
    for lane_name in ("fp64", "fp32"):
        lane = fc.LANES.index(lane_name)
        eps = 2e-29 if lane_name == "fp64" else 1e-22
        delta = delta_for(eps)
        blocks = []
        for base in (0, 36, 72, 108):
            n_alias = n_meas = 0
            worst_resid = 0.0
            worst_target = 0.0
            worst_perm_target = 0.0
            for point in range(R.shape[1]):
                v36 = R[lane, point, base:base + N36]
                c36 = PHI.T @ v36 / N36
                chat = inv21 @ (PP21.T @ v36[D21] / len(D21))
                etaQ = float(np.sum(G36[Q36] * np.abs(c36[Q36])))
                est = np.abs(chat[posT])
                c_target = np.abs(c36[T36])
                alias = chat - c36[P36] - A @ c36[Q36]
                worst_resid = max(worst_resid, float(np.abs(alias).max()))
                worst_target = max(worst_target, float(est.max()))
                worst_perm_target = max(worst_perm_target, float(c_target.max()))
                if np.any(est > kappa_t * etaQ):
                    n_alias += 1
                if np.any(est > kappa_t * etaQ + delta):
                    n_meas += 1
            blocks.append({
                "path_base": base,
                "alias_residual": worst_resid,
                "alias_only_points": n_alias,
                "with_measurement_points": n_meas,
                "max_target_estimate": worst_target,
                "max_permitted_target_coefficient": worst_perm_target,
                "points": int(R.shape[1]),
            })
        out[lane_name] = blocks
    return out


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
        "criterion": "per target: |chat_alpha| > delta_alpha + kappa_alpha * eta_Q",
        "per_cell_epsilon": {"fp64": 2e-29, "fp32": 1e-22},
        "design": "D21",
        "cells": D21,
        "amplification_all_permitted": float(amp.max()),
        "amplification_max_target": amp_max,
        "target_sum": amp_sum,
        "kappa_target_max": float(kappa_t.max()),
        "arms": {},
    }
    for label, path in arms.items():
        result["arms"][label] = check_arm(path, label)
        print(label, json.dumps(result["arms"][label]["fp64"], indent=1))
        print(label, json.dumps(result["arms"][label]["fp32"], indent=1))
    out = os.path.join(HERE, "d21_path_check.json")
    with open(out, "w", encoding="utf-8") as handle:
        json.dump(result, handle, indent=1)
    print("amplification", result["amplification_all_permitted"],
          result["amplification_max_target"], result["target_sum"],
          "kappa_max", result["kappa_target_max"])
    print("wrote", out)


if __name__ == "__main__":
    main()
