"""Classify the 836-grid comparisons and rescore them with tighter radii.

Reads the deposited per-cell table (t, e, r, C, eps, F, mode) and the band
classification.  Implements the paper's comparison set and band aggregation:
the interval at a point is [max(0, |t|-h), |t|+h], with h = C + eps for the
certified radius, h = |r| for the smallest sound radius, and the sign-aware
endpoints described in the paper; the band interval takes the maxima of the
lower and of the upper endpoints separately over x >= theta0.
"""
import argparse
import csv
import json
from collections import defaultdict

THETA0 = 1.0855252345349333


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cert-dir", default=None,
                    help="directory holding cells_cert.csv and band_cert.csv")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    cert = args.cert_dir or "../results-underflow-fix"
    out = args.out or "summary.json"

    data = defaultdict(dict)
    with open(cert + "/cells_cert.csv", newline="") as h:
        for r in csv.DictReader(h):
            data[(r["band"], float(r["x"]), int(r["n"]))][r["method"]] = dict(
                t=float(r["t"]), e=float(r["e"]), r=float(r["r"]),
                C=float(r["C"]), eps=float(r["eps"]), F=float(r["F"]),
                mode=r["mode"])
    decisions = set()
    with open(cert + "/band_cert.csv", newline="") as h:
        for r in csv.DictReader(h):
            if r["state"] != "abstain":
                decisions.add((r["band"], r["metric"], int(r["n"])))

    def points(b, n):
        return sorted(x for (bb, x, nn) in data
                      if bb == b and nn == n and x >= THETA0)

    def scale(d, met):
        return 1.0 / d["F"] if met == "relative" else 1.0

    def measured_max(b, n, met, m):
        return max(abs(data[(b, x, n)][m]["e"]) * scale(data[(b, x, n)][m], met)
                   for x in points(b, n))

    def trunc_max(b, n, met, m):
        return max(abs(data[(b, x, n)][m]["t"]) * scale(data[(b, x, n)][m], met)
                   for x in points(b, n))

    def band(b, n, met, m, mode):
        lo, hi = [], []
        for x in points(b, n):
            d = data[(b, x, n)][m]
            sc = scale(d, met)
            t = abs(d["t"]) * sc
            if mode == "oracle":
                h = abs(d["r"]) * sc
            elif mode == "magmin":
                # smallest radius for the magnitude interval: it must contain |e|,
                # not the signed e, so the distance is ||e|-|Delta||.
                h = abs(abs(d["e"]) * sc - t)
            else:
                h = (d["C"] + d["eps"]) * sc
            if mode == "sign":
                same = (d["r"] >= 0) == (d["t"] >= 0)
                if same:
                    lo.append(t)
                    hi.append(t + h)
                else:
                    lo.append(max(0.0, t - h))
                    hi.append(max(t, h - t))
            else:
                lo.append(max(0.0, t - h))
                hi.append(t + h)
        return max(lo), max(hi)

    def sep(b, n, met, mode):
        ls, hs = band(b, n, met, "ship", mode)
        lp, hp = band(b, n, met, "product", mode)
        if hs < lp:
            return "ship"
        if hp < ls:
            return "product"
        return None

    stats = defaultdict(int)
    for b in ("A1", "A2"):
        for met in ("absolute", "relative"):
            for n in range(33):
                es = measured_max(b, n, met, "ship")
                ep = measured_max(b, n, met, "product")
                if es == ep:
                    stats["measured_tie"] += 1
                    continue
                stats["strict"] += 1
                measured = "ship" if es < ep else "product"
                stats["measured_" + measured] += 1
                ts = trunc_max(b, n, met, "ship")
                tp = trunc_max(b, n, met, "product")
                if ts == tp:
                    stats["trunc_tie"] += 1
                    struct = True
                    if all(data[(b, x, n)]["ship"]["mode"] == "same-fit"
                           for x in points(b, n)):
                        stats["same_fit_tie"] += 1
                elif (measured == "ship" and ts > tp) or (
                        measured == "product" and tp > ts):
                    stats["trunc_reversal"] += 1
                    struct = True
                else:
                    stats["trunc_agreeing"] += 1
                    struct = False
                if sep(b, n, met, "cert") == measured:
                    stats["certified_sep"] += 1
                if sep(b, n, met, "oracle") == measured:
                    stats["oracle_sep"] += 1
                elif sep(b, n, met, "oracle") is not None:
                    stats["oracle_wrong"] += 1
                if sep(b, n, met, "magmin") == measured:
                    stats["magmin_sep"] += 1
                elif sep(b, n, met, "magmin") is not None:
                    stats["magmin_wrong"] += 1
                if measured == "ship":
                    _, wu = band(b, n, met, "ship", "cert")
                    loser = measured_max(b, n, met, "product")
                else:
                    _, wu = band(b, n, met, "product", "cert")
                    loser = measured_max(b, n, met, "ship")
                if wu < loser:
                    stats["hybrid_126"] += 1
                key = (b, met, n)
                if key in decisions:
                    stats["decisions"] += 1
                    if sep(b, n, met, "sign") == measured:
                        stats["sign_sep"] += 1
                    if measured == "ship":
                        _, wu = band(b, n, met, "ship", "cert")
                        loser = measured_max(b, n, met, "product")
                        ll, _ = band(b, n, met, "product", "cert")
                    else:
                        _, wu = band(b, n, met, "product", "cert")
                        loser = measured_max(b, n, met, "ship")
                        ll, _ = band(b, n, met, "ship", "cert")
                    if wu < loser:
                        stats["hybrid_sep"] += 1
                    if ll == 0.0:
                        stats["loser_lower_zero"] += 1
                    if struct:
                        stats["structural"] += 1
                    else:
                        stats["width_blocked"] += 1
                        if sep(b, n, met, "oracle") == measured:
                            stats["oracle_51_sep"] += 1
                        else:
                            stats["oracle_51_not"] += 1
                        if sep(b, n, met, "magmin") == measured:
                            stats["magmin_51_sep"] += 1
                        elif sep(b, n, met, "magmin") is None:
                            stats["magmin_51_not"] += 1
                        else:
                            stats["magmin_51_wrong"] += 1

    # B1 orders 17-32 measured ordering, absolute and relative.
    b1 = {}
    for met in ("absolute", "relative"):
        w = {"product": 0, "ship": 0, "tie": 0}
        for n in range(17, 33):
            es = measured_max("A1", n, met, "ship")
            ep = measured_max("A1", n, met, "product")
            if es == ep:
                w["tie"] += 1
            elif ep < es:
                w["product"] += 1
            else:
                w["ship"] += 1
        b1[met] = w

    # Shared-fit delivered values.
    seen = set()
    shared = {"cells": 0, "different": 0}
    for (b, x, n), d in data.items():
        if "ship" in d and d["ship"]["mode"] == "same-fit":
            if (b, x, n) in seen:
                continue
            seen.add((b, x, n))
            shared["cells"] += 1
            if d["ship"]["e"] != d["product"]["e"]:
                shared["different"] += 1

    summary = {
        "record": "836-grid comparison classification and tighter-radius rescoring",
        "theta0": THETA0,
        "comparisons": 132,
        "measured_ties": stats["measured_tie"],
        "strict": stats["strict"],
        "truncation_reversals": stats["trunc_reversal"],
        "truncation_ties": stats["trunc_tie"],
        "truncation_agreeing": stats["trunc_agreeing"],
        "certified_separations": stats["certified_sep"],
        "oracle_separations": stats["oracle_sep"],
        "oracle_wrong_direction": stats["oracle_wrong"],
        "magnitude_min_separations": stats["magmin_sep"],
        "magnitude_min_wrong_direction": stats["magmin_wrong"],
        "same_fit_truncation_ties": stats["same_fit_tie"],
        "decisions": stats["decisions"],
        "structural": stats["structural"],
        "width_blocked": stats["width_blocked"],
        "oracle_51_separations": stats["oracle_51_sep"],
        "oracle_51_not_separated": stats["oracle_51_not"],
        "magnitude_min_51_separations": stats["magmin_51_sep"],
        "magnitude_min_51_not_separated": stats["magmin_51_not"],
        "magnitude_min_51_wrong_direction": stats["magmin_51_wrong"],
        "sign_separations_65": stats["sign_sep"],
        "hybrid_separations_65": stats["hybrid_sep"],
        "hybrid_separations_126": stats["hybrid_126"],
        "loser_lower_endpoint_zero_65": stats["loser_lower_zero"],
        "baseline": {"product": stats["measured_product"], "recursed": stats["measured_ship"], "tie": stats["measured_tie"]},
        "b1_orders_17_32": b1,
        "shared_fit": shared,
    }
    with open(out, "w") as h:
        json.dump(summary, h, indent=1)
        h.write("\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
