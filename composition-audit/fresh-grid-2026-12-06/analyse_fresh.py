#!/usr/bin/env python3
"""Pre-registered fresh-grid transport test of the frozen outside-family bound.

The plan is `protocol.md`, committed and tagged before any fresh measurement.
The frozen premises are `frozen.json`; the fresh arguments are
`arguments-plan.json` and `arguments-plan.csv`.

The script always runs its self-check first, on the old archive, with the
frozen scalars.  The self-check must reproduce the deposited numbers before
any fresh cell file is read:

  * the frozen bound covers every (point, configuration) pair of the old
    archive on every row;
  * the fp64 D21 path pointwise family/full ratio is 1.011051;
  * the worst fp32 pointwise family/full ratio is 1.705403 (separate, D84).

If the self-check fails the script stops with exit 1.  The protocol is not
changed after the data is seen; a needed bug fix is committed separately with
a note and the self-check is shown to pass again.

Usage, from this directory:

    python -I analyse_fresh.py
        self-check only (the old archive from the harness records).

    python -I analyse_fresh.py --cells fused=<path> --cells separate=<path>
        self-check, then the fresh analysis; writes results.json.

Each --cells path is a driver cell file with the fullcube column schema.  The
figure column is read from the same file, as in the old archive.

The six-axis basis, the D84 fixture and the D21 design list are imported from
the deposited evidence directory
(composition-audit/support-family-d84-evidence-2026-11-24) unchanged.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HARNESS = os.environ.get("BOYS_HARNESS_REPO") or os.path.abspath(
    os.path.join(HERE, "..", ".."))
EVIDENCE = os.path.join(HARNESS, "composition-audit",
                        "support-family-d84-evidence-2026-11-24")
if not os.path.isfile(os.path.join(EVIDENCE, "d84_fixture.py")):
    raise SystemExit("set BOYS_HARNESS_REPO to the harness repository root")
sys.path.insert(0, EVIDENCE)

import d84_fixture as fx             # noqa: E402
import record_figures as rf          # noqa: E402
import prospective_d84 as p84        # noqa: E402

fc = fx.fc
cf = fx.cf
pa = fx.pa

LANES = ("fp64", "fp32")
ARM_NAMES = ("fused", "separate")
PATH_NAMES = ("00", "01", "10", "11")

with open(os.path.join(HERE, "frozen.json"), encoding="utf-8") as _handle:
    FROZEN = json.load(_handle)
ETA_FROZEN = {lane: float(FROZEN["eta_frozen"][lane]) for lane in LANES}
KJ = float(FROZEN["kappa_joint"])
EPS = {lane: float(FROZEN["epsilon"][lane]) for lane in LANES}

# The self-check values deposited with the protocol.
SELF_FP64_PATH_RATIO = 1.011051
SELF_FP32_WORST_RATIO = 1.705403


# --------------------------------------------------------------------------
# Loading and design constants
# --------------------------------------------------------------------------


def old_arm_paths():
    return p84.arm_paths()


def load_archive(paths):
    archive = {}
    for arm, path in paths.items():
        run = fc.load_route(path, arm)
        figures = rf.load_figures(path)
        archive[arm] = {"run": run, "figures": figures,
                        "sha256": rf.sha256_file(path)}
    return archive


def design_constants(d):
    """Per-interaction kappa and the delta factor of Eq. (delta).

    kappa_alpha = max_beta |A_alpha,beta| / G_beta, and the delta factor is
    sum_gamma |(Omega_II^-1)_alpha,gamma| (1/r) sum_a |Phi_gamma(a)|, so that
    delta_alpha = epsilon * factor.
    """
    # D21: the 4-axis path cube.
    A21 = cf.inv21 @ (cf.PP21.T @ cf.PQ21[cf.D21, :] / float(len(cf.D21)))
    kappa21 = (np.abs(A21[cf.posT36, :])
               / cf.G36[cf.Q36][None, :]).max(axis=1)
    avg21 = np.abs(cf.PP21).mean(axis=0)
    delta21 = np.abs(cf.inv21[cf.posT36, :]) @ avg21
    # D84: the pooled design.
    kappa84 = (np.abs(d["B"][d["posT"], :])
               / d["GQ"][None, :]).max(axis=1)
    avg84 = np.abs(d["PP"]).mean(axis=0)
    delta84 = np.abs(d["inv"][d["posT"], :]) @ avg84
    return {
        "D21": {"kappa": kappa21, "delta_factor": delta21},
        "D84": {"kappa": kappa84, "delta_factor": delta84},
    }


def measurement_terms(d):
    """epsilon * sum_alpha G_alpha delta_alpha / epsilon, per design."""
    mi21 = cf.measurement_inflation(cf.D21, cf.P36, cf.T36, cf.PHI36,
                                    cf.inv21, cf.G36)
    mi84 = d["measurement_inflation"]
    return {
        "path": {lane: EPS[lane] * mi21["sum_G_amp_targets"]
                 for lane in LANES},
        "pooled": {lane: EPS[lane] * mi84["sum_G_amp_targets"]
                   for lane in LANES},
    }


# --------------------------------------------------------------------------
# The four tests
# --------------------------------------------------------------------------


def _where(run, point):
    nx = len(run["xs"])
    return {"point_index": int(point),
            "n": int(run["ns"][point // nx]),
            "x": float(run["xs"][point % nx]),
            "region": fc.region_of(run["xs"][point % nx])}


def coverage_block(run, block, bound, label):
    """Coverage over every (point, configuration) pair of one design block."""
    values = np.abs(block["N"])
    ratios = values / bound[:, None]
    point_ratio = block["Nfull"] / bound
    nfail_cells = int((ratios > 1.0).sum())
    nfail_points = int((point_ratio > 1.0).sum())
    flat = int(np.argmax(ratios))
    p, c = divmod(flat, ratios.shape[1])
    worst = {"ratio": float(ratios[p, c]), **_where(run, p),
             "configuration": int(c)}
    pwp = int(np.argmax(point_ratio))
    worst_point = {"ratio": float(point_ratio[pwp]), **_where(run, pwp)}
    return {
        "block": label,
        "failing_pairs": nfail_cells,
        "failing_points": nfail_points,
        "largest_pair_ratio": worst,
        "largest_point_ratio": worst_point,
        "pairs": int(ratios.size),
    }


def coverage(run, blocks, pooled, kind, d, lane, meas):
    eta = ETA_FROZEN[lane]
    out = []
    if kind == "path":
        for index, block in enumerate(blocks):
            bound = (block["S"] + KJ * eta + meas["path"][lane])
            out.append(coverage_block(run, block, bound, PATH_NAMES[index]))
    else:
        bound = pooled["S"] + KJ * eta + meas["pooled"][lane]
        out.append(coverage_block(run, pooled, bound, "pooled"))
    return out


def premise_block(run, eta, lane, label):
    ratio = eta / ETA_FROZEN[lane]
    p = int(np.argmax(ratio))
    return {"block": label,
            "max_eta_over_frozen": float(ratio[p]),
            **_where(run, p),
            "observed_eta": float(eta[p]),
            "eta_frozen": ETA_FROZEN[lane]}


def family_full(run, blocks, pooled, kind, lane, tilde, meas):
    """The S9.5 pointwise family/full ratio, with the fresh archive's own eta."""
    if kind == "path":
        nfull = np.max([b["Nfull"] for b in blocks], axis=0)
        post = np.max([b["M"].__abs__().max(axis=1) + cf.KJ21 * b["eta"]
                       for b in blocks], axis=0)
        measure = meas["path"][lane]
    else:
        nfull = pooled["Nfull"]
        post = np.abs(pooled["M"]).max(axis=1) + KJ * pooled["eta"]
        measure = meas["pooled"][lane]
    family = tilde + post + measure
    full = tilde + nfull
    ratio = family / full
    p = int(np.argmax(ratio))
    return {"max": float(ratio[p]), **_where(run, p),
            "family": float(family[p]), "full": float(full[p]),
            "n_points": int(ratio.size)}


def rejections(run, blocks, pooled, kind, lane, side, d):
    """Points at which Corollary `rej` rejects the additive branch.

    The certified condition |c_hat_alpha| > delta_alpha + kappa_alpha eta is
    evaluated with eta_frozen in place of the measured eta_Q^+.  A point
    counts once when at least one estimated interaction satisfies it.
    """
    out = []
    if kind == "path":
        kappa = side["D21"]["kappa"]
        delta = EPS[lane] * side["D21"]["delta_factor"]
        items = [(PATH_NAMES[i], b["chat"][:, cf.posT36])
                 for i, b in enumerate(blocks)]
    else:
        kappa = side["D84"]["kappa"]
        delta = EPS[lane] * side["D84"]["delta_factor"]
        items = [("pooled", pooled["chat"][:, d["posT"]])]
    threshold = delta + kappa * ETA_FROZEN[lane]
    for label, chat in items:
        above = np.abs(chat) > threshold[None, :]
        hit = above.any(axis=1)
        out.append({"block": label,
                    "points_rejecting": int(hit.sum()),
                    "points": int(hit.size),
                    "max_interactions_above": int(above.sum(axis=1).max())})
    return out


# --------------------------------------------------------------------------
# One row set
# --------------------------------------------------------------------------


def analyse(archive, d, side):
    """Return the row list for every arm and lane of an archive."""
    meas = measurement_terms(d)
    rows = []
    for arm in ARM_NAMES:
        if arm not in archive:
            continue
        entry = archive[arm]
        run = entry["run"]
        for lane in LANES:
            lane_index = fc.LANES.index(lane)
            scaled = rf.scaled_figure(entry["figures"]["FIG"],
                                      entry["figures"]["FN"], lane,
                                      len(run["xs"]))
            tilde = scaled["tilde"]
            blocks, pooled = p84.precompute(run["R"][lane_index], d)
            for kind in ("path", "pooled"):
                cov = coverage(run, blocks, pooled, kind, d, lane, meas)
                if kind == "path":
                    for index, block in enumerate(blocks):
                        rows.append({
                            "arm": arm, "lane": lane, "design": "D21",
                            "kind": "path", "path": PATH_NAMES[index],
                            "coverage": cov[index],
                            "premise": premise_block(run, block["eta"], lane,
                                                     PATH_NAMES[index]),
                            "rejections": rejections(
                                run, [block], None, "path", lane,
                                side, d)[0]["points_rejecting"],
                        })
                    premise = [premise_block(run, b["eta"], lane,
                                             PATH_NAMES[i])
                               for i, b in enumerate(blocks)]
                    reject = [rejections(run, [b], None, "path", lane,
                                         side, d)[0]["points_rejecting"]
                              for b in blocks]
                    rows.append({
                        "arm": arm, "lane": lane, "design": "D21",
                        "kind": "path", "path": "worst",
                        "coverage": max(cov, key=lambda r: r[
                            "largest_pair_ratio"]["ratio"]),
                        "premise": max(premise, key=lambda r: r[
                            "max_eta_over_frozen"]),
                        "family_full": family_full(run, blocks, pooled,
                                                   "path", lane, tilde, meas),
                        "rejections_worst_path": int(max(reject)),
                        "rejections_per_path": dict(zip(PATH_NAMES, reject)),
                    })
                else:
                    rows.append({
                        "arm": arm, "lane": lane, "design": "D84",
                        "kind": "pooled", "path": None,
                        "coverage": cov[0],
                        "premise": premise_block(run, pooled["eta"], lane,
                                                 "pooled"),
                        "family_full": family_full(run, blocks, pooled,
                                                   "pooled", lane, tilde,
                                                   meas),
                        "rejections": rejections(
                            run, blocks, pooled, "pooled", lane,
                            side, d)[0]["points_rejecting"],
                    })
    return {"rows": rows, "measurement_terms": meas}


def summarise(result):
    """The numbers the paper will quote, per row."""
    summary = []
    for row in result["rows"]:
        if row.get("path") not in ("worst", None):
            continue
        entry = {
            "arm": row["arm"], "lane": row["lane"], "design": row["design"],
            "coverage_failing_pairs": row["coverage"]["failing_pairs"],
            "coverage_largest_ratio":
                row["coverage"]["largest_pair_ratio"]["ratio"],
            "coverage_at": row["coverage"]["largest_pair_ratio"],
            "eta_over_frozen": row["premise"]["max_eta_over_frozen"],
        }
        if "family_full" in row:
            entry["family_full_ratio"] = row["family_full"]["max"]
            entry["family_full_at"] = row["family_full"]
        if row["design"] == "D21":
            entry["rejections"] = row["rejections_worst_path"]
            entry["rejections_per_path"] = row["rejections_per_path"]
        else:
            entry["rejections"] = row["rejections"]
        summary.append(entry)
    return summary


# --------------------------------------------------------------------------
# Self-check
# --------------------------------------------------------------------------


def self_check(d, side):
    archive = load_archive(old_arm_paths())
    result = analyse(archive, d, side)
    result["archive"] = {arm: archive[arm]["sha256"] for arm in archive}
    rows = result["rows"]
    failures = []
    for row in rows:
        cov = row["coverage"]
        if cov["failing_pairs"] != 0:
            failures.append((row["arm"], row["lane"], row["design"],
                             row.get("path"), cov["failing_pairs"]))
    # The two deposited ratios.  Path rows carry their own ratio in the
    # "worst" rows through family_full.
    fp64_path = [
        row["family_full"]["max"] for row in rows
        if row["design"] == "D21" and row["path"] == "worst"
        and row["lane"] == "fp64"]
    fp32_rows = [
        row["family_full"]["max"] for row in rows
        if row["path"] in ("worst", None) and row["lane"] == "fp32"]
    fp64_ok = all(round(v, 6) == round(SELF_FP64_PATH_RATIO, 6)
                  for v in fp64_path)
    fp32_worst = max(fp32_rows)
    fp32_ok = round(fp32_worst, 6) == round(SELF_FP32_WORST_RATIO, 6)
    compact = summarise(result)
    checks = {
        "coverage_zero_failures": not failures,
        "coverage_failures": failures,
        "fp64_path_ratios": fp64_path,
        "fp64_path_target": SELF_FP64_PATH_RATIO,
        "fp64_path_ok": fp64_ok,
        "fp32_worst_ratio": fp32_worst,
        "fp32_worst_target": SELF_FP32_WORST_RATIO,
        "fp32_worst_ok": fp32_ok,
    }
    return {"checks": checks, "summary": compact,
            "archive": result["archive"],
            "measurement_terms": result["measurement_terms"]}


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------


def parse_cells(values):
    cells = {}
    for value in values or []:
        if "=" not in value:
            raise SystemExit("--cells wants arm=path")
        arm, path = value.split("=", 1)
        if arm not in ARM_NAMES:
            raise SystemExit(f"unknown arm {arm}")
        cells[arm] = os.path.abspath(path)
    return cells


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cells", action="append", default=None,
                        help="arm=path of a fresh driver cell file")
    parser.add_argument("--out", default=os.path.join(HERE, "results.json"))
    parser.add_argument("--skip-self-check", action="store_true",
                        help="only for debugging, never for a result")
    args = parser.parse_args()

    d = fx.build("d84")
    fx.verify_against_certificate(d)
    side = design_constants(d)
    # The stated per-interaction constants, as a consistency record.
    d21_kappa = side["D21"]["kappa"]
    d84_kappa = side["D84"]["kappa"]
    print(f"D21 kappa_alpha: max {d21_kappa.max():.6f}, "
          f"min {d21_kappa.min():.6f}")
    print(f"D84 kappa_alpha: max {d84_kappa.max():.9f}, "
          f"min {d84_kappa.min():.9f}")

    output = {"meta": {
        "protocol": "protocol.md (pre-registered)",
        "frozen": os.path.join(HERE, "frozen.json"),
        "frozen_sha256": rf.sha256_file(os.path.join(HERE, "frozen.json")),
        "harness": HARNESS,
        "script": os.path.abspath(__file__),
        "epsilon": EPS,
        "kappa_joint": KJ,
        "eta_frozen": ETA_FROZEN,
        "kappa_alpha": {
            "D21": {"max": float(d21_kappa.max()),
                    "min": float(d21_kappa.min())},
            "D84": {"max": float(d84_kappa.max()),
                    "min": float(d84_kappa.min())},
        },
    }}

    if not args.skip_self_check:
        print("self-check on the old archive", flush=True)
        check = self_check(d, side)
        output["self_check"] = check
        ok = (check["checks"]["coverage_zero_failures"]
              and check["checks"]["fp64_path_ok"]
              and check["checks"]["fp32_worst_ok"])
        print(json.dumps(check["checks"], indent=1, default=float))
        if not ok:
            with open(args.out, "w", encoding="utf-8") as handle:
                json.dump(output, handle, indent=1, default=float)
            print("self-check FAILED: fresh data not analysed", flush=True)
            return 1

    cells = parse_cells(args.cells)
    if not cells:
        print("self-check passed; no fresh cells given", flush=True)
        with open(args.out, "w", encoding="utf-8") as handle:
            json.dump(output, handle, indent=1, default=float)
        return 0

    print("fresh archive", flush=True)
    archive = load_archive(cells)
    result = analyse(archive, d, side)
    output["fresh"] = {
        "cells": {arm: {"path": cells[arm], "sha256": archive[arm]["sha256"]}
                  for arm in archive},
        "rows": result["rows"],
        "summary": summarise(result),
        "measurement_terms": result["measurement_terms"],
    }
    with open(args.out, "w", encoding="utf-8") as handle:
        json.dump(output, handle, indent=1, default=float)
    print(json.dumps(output["fresh"]["summary"], indent=1, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main())
