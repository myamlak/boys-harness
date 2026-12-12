"""Run the Paper A per-cell enclosure validation on the first (9,353) grid.

The enclosure's model and the deposited 60-digit reference are the objects the
second-grid validation uses; this record applies the same test to the
9,353-argument first sweep.  It writes summary.json, a violations CSV and the
run log in the selected output directory.
"""
import argparse
import csv
import datetime
import hashlib
import json
import math
import platform
import sys
import time
from collections import Counter
from pathlib import Path

from mpmath import mp, mpf

HERE = Path(__file__).resolve().parent
# This copy lives in classification-9353/, one level below first-grid/:
# CERT is certified-bound/ and HARNESS is the repository root.
CERT = HERE.parents[1]
HARNESS = CERT.parents[1]
sys.path.insert(0, str(CERT / "code"))
import exactroute as er  # noqa: E402
import model  # noqa: E402

mp.dps = 70
EPS_BASE = mpf("1e-45")


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_describe(path):
    try:
        import subprocess
        out = subprocess.run(["git", "-C", str(path), "describe", "--tags", "--always"],
                             capture_output=True, text=True, check=False)
        return out.stdout.strip() or None
    except Exception:
        return None


def kernel_version(path):
    import re
    text = (Path(path) / "include" / "boys" / "version.hpp").read_text()
    parts = [re.search(r"kVersion%s\s*=\s*(\d+);" % p, text)
             for p in ("Major", "Minor", "Patch")]
    if not all(parts):
        return None
    return ".".join(m.group(1) for m in parts)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--kernel", required=True,
                    help="kernel checkout root (its include/boys headers are read)")
    ap.add_argument("--grid-root", default=None,
                    help="first-sweep directory with data/reference.csv and results/cells.csv")
    ap.add_argument("--exp-bits", default=str(CERT / "exp" / "exp_bits.txt"))
    ap.add_argument("--out", default=str(HERE))
    ap.add_argument("--per-band", type=int, default=0,
                    help="if positive, sample this many arguments per band")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    grid_root = Path(args.grid_root) if args.grid_root else (
        HARNESS / "amplification-sweeps" / "product-amplification"
        / "first-sweep-9353" / "sweeps" / "product_amplification")
    t0 = time.time()
    model.configure(kernel=args.kernel, exp_bits=args.exp_bits)
    ref = er.load_reference(grid_root)
    cells = {}
    with open(grid_root / "results" / "cells.csv", newline="") as h:
        for r in csv.DictReader(h):
            cells[(r["band"], float(r["x"]), int(r["n"]))] = (
                float(r["recursed"]), float(r["direct"]))
    exp = model.load_exp()
    print("loaded", len(ref), "reference arguments", len(cells), "cells")

    dump = open(out / "cells_cert_9353.csv", "w", newline="")
    dw = csv.writer(dump)
    dw.writerow(["band", "x", "n", "method", "t", "e", "r", "C", "eps", "F", "mode"])
    viol = []
    worst = mpf(0)
    worst_at = None
    modes = Counter()
    n_cells = 0
    for b in ("A1", "A2"):
        xs = sorted(x for bb, x in ref if bb == b)
        if args.per_band > 0 and len(xs) > args.per_band:
            step = (len(xs) - 1) / (args.per_band - 1)
            xs = [xs[round(i * step)] for i in range(args.per_band)]
        bi = 0 if b == "A1" else 1
        print(b, len(xs), "arguments")
        for x in xs:
            expx = exp[x][1]
            sv = er.ship_values(x, mp.exp(-mpf(x)) / 2)
            pv = er.product_values(x)
            sC = model.ship_batch(x, expx)
            pC = model.product_batch(x, bi)
            for n in range(33):
                F = ref[(b, x)][n]
                ts = sv[n] - F
                tp = pv[n] - F
                for meth, t, C, route in (
                        ("ship", ts, sC[n], sv[n]),
                        ("product", tp, pC[n], pv[n])):
                    key = (b, x, n)
                    if key not in cells:
                        raise SystemExit("missing cell %r" % (key,))
                    delivered = cells[key][0 if meth == "ship" else 1]
                    e = mpf(delivered) - F
                    r = mpf(delivered) - route
                    tf = float(t)
                    eps = EPS_BASE + mpf(2) ** -51 * abs(tf)
                    c = float(C["radius"])
                    if not (math.isfinite(c) and c >= 0.0):
                        raise SystemExit("bad radius %r %r" % (key + (meth,), (c,)))
                    ratio = abs(r) / mpf(c) if c > 0 else mpf(0)
                    if ratio > worst:
                        worst, worst_at = ratio, [b, x, n, meth]
                    inside = abs(e - t) <= eps + mpf(c)
                    if not inside:
                        viol.append([b, x, n, meth, float(abs(r)),
                                     float(mpf(c)), float(t), float(e)])
                    modes[C["mode"]] += 1
                    dw.writerow([b, repr(x), n, meth, repr(float(t)), repr(float(e)),
                                 repr(float(r)), repr(c), repr(float(eps)), repr(float(F)),
                                 C["mode"]])
                    n_cells += 1

    dump.close()
    elapsed = time.time() - t0
    summary = {
        "record": "Paper A first-grid per-cell enclosure validation",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "kernel": {"path": str(Path(args.kernel).resolve()),
                   "describe": git_describe(args.kernel),
                   "version": kernel_version(args.kernel)},
        "grid_root": str(grid_root.resolve()),
        "exp_bits": str(Path(args.exp_bits).resolve()),
        "cells": n_cells,
        "modes": dict(modes),
        "violations": len(viol),
        "worst_ratio": float(worst),
        "worst_at": worst_at,
        "per_band": args.per_band,
        "elapsed_seconds": round(elapsed, 1),
        "inputs": {
            "data/reference.csv": digest(grid_root / "data" / "reference.csv"),
            "results/cells.csv": digest(grid_root / "results" / "cells.csv"),
            "exp_bits.txt": digest(Path(args.exp_bits)),
        },
        "python": sys.version.split()[0],
        "platform": platform.platform(),
    }
    with open(out / "summary.json", "w") as h:
        json.dump(summary, h, indent=1)
        h.write("\n")
    with open(out / "first-grid-violations.csv", "w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["band", "x", "n", "method", "abs_r", "C", "t", "e"])
        w.writerows(viol)
    print("cells", n_cells, "modes", dict(modes))
    print("violations", len(viol), "worst |r|/C", float(worst), "at", worst_at)
    print("elapsed %.1f s" % elapsed)
    print("wrote", out / "summary.json")


if __name__ == "__main__":
    main()
