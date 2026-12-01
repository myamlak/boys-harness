"""Corrected D84 and D21 rejection counts with eta_Q^+.

Theorem 1 assumption (ii) needs an upper bound on the true outside-family
coefficient total.  The observed full-cube total is computed from y = e + nu,
so the bound must add

  * the full-cube measurement allowance  eps * sum_Q G_beta mean_a |Phi_beta(a)|,
  * an enclosure of the coefficient transform.

The transform here is done in 80-bit extended precision (numpy longdouble,
63-bit mantissa), and the enclosure below is the standard summation bound for
that precision, with a factor two to cover the basis constants' own rounding.
The observed total itself is therefore tight to ~1e-19 relative, and the
allowance is negligible at the printed precision.
"""
import importlib.util
import json
import math
import os
import sys

import numpy as np

HARNESS = os.environ["BOYS_HARNESS_REPO"]
DEP84 = os.path.join(HARNESS, "composition-audit", "support-family-d84-2026-11-24")
DEP21 = os.path.join(HARNESS, "composition-audit", "support-family-2026-11-22")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m84 = load("m84", os.path.join(DEP84, "pooled_d84_record_check.py"))
cf = load("cf", os.path.join(DEP21, "corrected_frontier.py"))

LD = np.longdouble
U80 = LD(2) ** -63


def axis_rows(n):
    if n == 2:
        return np.array([[1, 1], [1, -1]], dtype=LD)
    s = LD(1.5) ** LD(0.5)
    t = LD(1) / LD(2) ** LD(0.5)
    return np.array([[1, 1, 1], [s, 0, -s], [t, -2 * t, t]], dtype=LD)


def strides(levels):
    out, s = [], 1
    for c in reversed(levels):
        out.append(s)
        s *= c
    return list(reversed(out))


def basis_and_g(levels):
    """Basis matrix and G, in the deposit's own component ordering."""
    rows = [axis_rows(n) for n in levels]
    sups = [np.abs(r).max(axis=1) for r in rows]
    n = 1
    for c in levels:
        n *= c
    strd = strides(levels)
    cells = np.array([[(c // s) % cnt for cnt, s in zip(levels, strd)]
                      for c in range(n)])
    phi = np.empty((n, n), dtype=LD)
    g = np.empty(n, dtype=LD)
    for idx in range(n):
        ch = [(idx // s) % c for c, s in zip(levels, strd)]
        v = np.ones(n, dtype=LD)
        gg = LD(1)
        for ax, cv in enumerate(ch):
            v *= rows[ax][cv][cells[:, ax]]
            gg *= sups[ax][cv]
        phi[:, idx] = v
        g[idx] = gg
    return phi, g


def transform_bound(phi_abs_t, g, q, vec_abs, n):
    dot_abs = phi_abs_t @ vec_abs / n
    return float((g[q] * dot_abs[q]).sum())


def d84_counts(arm, epsilon):
    data = m84.fc.load_route(arm, "fused" if "fused" in arm else "separate")
    R = data["R"]
    levels = [2, 2, 3, 2, 3, 2]
    phi, g = basis_and_g(levels)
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
    assert abs(factor - 680.0 / 9.0) < 1e-9, factor
    gamma = 2 * (n + 1) * U80 / (1 - 2 * (n + 1) * U80)
    out = {}
    for lane_name in ("fp64", "fp32"):
        lane = m84.fc.LANES.index(lane_name)
        eps = LD(2e-29) if lane_name == "fp64" else LD(1e-22)
        if epsilon is None:
            eps = LD(0)
        delta = np.empty(len(t), dtype=LD)
        for i, target in enumerate(t):
            row = pos[int(target)]
            delta[i] = eps * (np.abs(inv[row, :]) * mean_abs[p]).sum()
        n_alias = n_meas = 0
        for point in range(R.shape[1]):
            vec = R[lane, point, :].astype(LD)
            c = phi.T @ vec / n
            eta = (g[q] * np.abs(c[q])).sum()
            eta_plus = eta
            if eps:
                bound_t = transform_bound(phi_abs_t, g, q, np.abs(vec), n)
                eta_plus = eta + factor * eps + gamma * bound_t
            chat = inv @ (pp.T @ vec[cells] / nd)
            est = np.abs(chat[t_local])
            if (est > m84.kappa_t.astype(LD) * eta).any():
                n_alias += 1
            if (est > m84.kappa_t.astype(LD) * eta_plus + delta).any():
                n_meas += 1
        out[lane_name] = {"alias_only": n_alias, "with_measurement": n_meas,
                          "epsilon": None if epsilon is None else float(epsilon)}
    return out


def d21_counts(arm, epsilon):
    data = cf.fc.load_route(arm, "fused" if "fused" in arm else "separate")
    R = data["R"]
    levels = [3, 2, 3, 2]
    phi, g = basis_and_g(levels)
    q = cf.Q36
    p = cf.P36
    t = cf.T36
    n = cf.N36
    d21 = cf.D21
    inv = cf.inv21.astype(LD)
    phi_abs_t = np.abs(phi).T
    pp = phi[np.ix_(d21, p)]
    mean_abs = np.abs(phi[d21, :]).mean(axis=0)
    mean_abs_full = np.abs(phi).mean(axis=0)
    factor = float((g[q] * mean_abs_full[q]).sum())
    assert abs(factor - 170.0 / 9.0) < 1e-9, factor
    PQ21 = phi[np.ix_(d21, q)]
    Aalias = inv @ (pp.T @ PQ21 / len(d21))
    kappa_t = np.array([(np.abs(Aalias[i, :]) / g[q]).max()
                        for i in cf.posT36], dtype=LD)
    gamma = 2 * (n + 1) * U80 / (1 - 2 * (n + 1) * U80)
    out = {}
    for lane_name in ("fp64", "fp32"):
        lane = cf.fc.LANES.index(lane_name)
        eps = LD(2e-29) if lane_name == "fp64" else LD(1e-22)
        if epsilon is None:
            eps = LD(0)
        delta = np.empty(len(t), dtype=LD)
        for i, target in enumerate(t):
            delta[i] = eps * (np.abs(inv[cf.posT36[i], :]) * mean_abs[p]).sum()
        blocks = []
        for base in (0, 36, 72, 108):
            n_alias = n_meas = 0
            for point in range(R.shape[1]):
                vec = R[lane, point, base:base + n].astype(LD)
                c = phi.T @ vec / n
                eta = (g[q] * np.abs(c[q])).sum()
                eta_plus = eta
                if eps:
                    bound_t = transform_bound(phi_abs_t, g, q, np.abs(vec), n)
                    eta_plus = eta + factor * eps + gamma * bound_t
                chat = inv @ (pp.T @ vec[d21] / len(d21))
                est = np.abs(chat[cf.posT36])
                if (est > kappa_t * eta).any():
                    n_alias += 1
                if (est > kappa_t * eta_plus + delta).any():
                    n_meas += 1
            blocks.append({"base": base, "alias_only": n_alias,
                           "with_measurement": n_meas})
        out[lane_name] = blocks
    return out


def main():
    arms = {
        "fused": os.path.join(HARNESS, "composition-audit", "records", "cells",
                              "cells-msvc-fused.csv.xz"),
        "separate": os.path.join(HARNESS, "composition-audit", "records", "cells",
                                 "cells-msvc-separate.csv.xz"),
    }
    res = {"d84": {}, "d21": {}, "note": "longdouble transform, eta_Q^+ = observed + eps*factor + gamma*bound"}
    for label, path in arms.items():
        res["d84"][label] = d84_counts(path, 2e-29)
        res["d21"][label] = d21_counts(path, 2e-29)
        # alias-only diagnostics use eps = 0
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "eta_plus_counts.json")
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
