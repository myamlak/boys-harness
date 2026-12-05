"""D W5: margins at the D84 fp64 points that flip between the observed-only
and certified rejection counts.

Observed-only:  est > kappa_t * eta + delta            (eta_Q observed)
Certified:      est > kappa_t * eta_plus + delta       (eta_Q^+)

For each point that rejects under the first and not the second, record
m = max_t(est_t - kappa_t*eta - delta_t) and a = max_t(kappa_t*(eta_plus-eta)).
The point is within the allowance iff m <= a.
"""
import importlib.util
import json
import os
import sys

import numpy as np

HARNESS = os.environ["BOYS_HARNESS_REPO"]
EP = os.path.join(HARNESS, "composition-audit", "eta-plus-2026-12-01",
                  "eta_plus_counts.py")
spec = importlib.util.spec_from_file_location("ep", EP)
ep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ep)

m84 = ep.m84
LD = np.longdouble
U80 = ep.U80


def run_arm(arm):
    data = m84.fc.load_route(arm, "fused" if "fused" in arm else "separate")
    R = data["R"]
    levels = [2, 2, 3, 2, 3, 2]
    phi, g = ep.basis_and_g(levels)
    q = m84.Q_IDX
    p = m84.P_IDX
    t = m84.T_IDX
    n = m84.N
    cells = m84.CELLS
    nd = m84.ND
    inv = m84.invPP.astype(LD)
    pos = m84.pos
    t_local = np.array([pos[int(x)] for x in t])
    phi_abs_t = np.abs(phi).T
    pp = phi[np.ix_(cells, p)]
    mean_abs = np.abs(phi[cells, :]).mean(axis=0)
    mean_abs_full = np.abs(phi).mean(axis=0)
    factor = float((g[q] * mean_abs_full[q]).sum())
    gamma = 2 * (n + 1) * U80 / (1 - 2 * (n + 1) * U80)
    lane = m84.fc.LANES.index("fp64")
    eps = LD(2e-29)
    delta = np.empty(len(t), dtype=LD)
    for i, target in enumerate(t):
        row = pos[int(target)]
        delta[i] = eps * (np.abs(inv[row, :]) * mean_abs[p]).sum()
    kappa = m84.kappa_t.astype(LD)
    n_obs = n_cert = 0
    flips = []
    for point in range(R.shape[1]):
        vec = R[lane, point, :].astype(LD)
        c = phi.T @ vec / n
        eta = (g[q] * np.abs(c[q])).sum()
        bound_t = ep.transform_bound(phi_abs_t, g, q, np.abs(vec), n)
        eta_plus = eta + factor * eps + gamma * bound_t
        chat = inv @ (pp.T @ vec[cells] / nd)
        est = np.abs(chat[t_local])
        obs = bool((est > kappa * eta + delta).any())
        cert = bool((est > kappa * eta_plus + delta).any())
        n_obs += int(obs)
        n_cert += int(cert)
        if obs and not cert:
            margin = est - kappa * eta - delta
            j = int(np.argmax(margin))
            add = kappa * (eta_plus - eta)
            flips.append({
                "point": point,
                "margin": float(margin[j]),
                "allowance": float(add[j]),
                "ratio": float(margin[j] / add[j]),
                "kappa": float(kappa[j]),
                "delta": float(delta[j]),
                "eta": float(eta),
                "eta_plus_minus_eta": float(eta_plus - eta),
            })
    ms = np.array([f["margin"] for f in flips], dtype=float)
    rs = np.array([f["ratio"] for f in flips], dtype=float)
    out = {
        "arm": arm,
        "observed_only_count": n_obs,
        "certified_count": n_cert,
        "flips": len(flips),
        "margin_min": float(ms.min()) if len(ms) else None,
        "margin_median": float(np.median(ms)) if len(ms) else None,
        "margin_max": float(ms.max()) if len(ms) else None,
        "ratio_max": float(rs.max()) if len(rs) else None,
        "all_within_allowance": bool((rs <= 1.0).all()) if len(rs) else None,
        "rows": sorted(flips, key=lambda f: -f["ratio"]),
    }
    return out


def main():
    arms = {
        "fused": os.path.join(HARNESS, "composition-audit", "records", "cells",
                              "cells-msvc-fused.csv.xz"),
        "separate": os.path.join(HARNESS, "composition-audit", "records", "cells",
                                 "cells-msvc-separate.csv.xz"),
    }
    res = {label: run_arm(path) for label, path in arms.items()}
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "w5_margins.json")
    json.dump(res, open(out, "w"), indent=1)
    for label, r in res.items():
        print(label, "observed", r["observed_only_count"],
              "certified", r["certified_count"], "flips", r["flips"],
              "ratio_max", r["ratio_max"],
              "all_within", r["all_within_allowance"])


if __name__ == "__main__":
    main()
