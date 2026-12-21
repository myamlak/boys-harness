"""Copy of the deposited held-out containment test (paper-a-data-2026-12-19,
amplification-sweeps/certified-bound/held-out-validation/heldout_containment.py)
with paths as arguments and a per-point dump for the one-bound test.
usage: python3 heldout_dump.py HARNESS_ROOT BOYS_V532_ROOT OUTDIR"""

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

REC = Path(sys.argv[1])
CERT = REC / "amplification-sweeps" / "certified-bound"
HELDOUT = REC / "amplification-sweeps" / "held-out-v532"
OUT = Path(sys.argv[3])
KERNEL = Path(sys.argv[2])
EXP_BITS = CERT / "exp" / "exp_bits.txt"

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


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    model.configure(kernel=str(KERNEL), exp_bits=str(EXP_BITS))
    ref = {}
    with open(HELDOUT / "data" / "reference.csv", newline="") as h:
        for row in csv.DictReader(h):
            ref[(row["band"], float(row["x"]))] = [mpf(row[c]) for c in list(row)[2:]]
    cells = {}
    with open(HELDOUT / "results" / "cells.csv", newline="") as h:
        for r in csv.DictReader(h):
            cells[(r["band"], float(r["x"]), int(r["n"]))] = (
                float(r["recursed"]), float(r["direct"]))
    print("loaded", len(ref), "reference arguments", len(cells), "cells")

    viol = []
    dump = open(OUT / "cells_cert_heldout.csv", "w", newline="")
    dw = csv.writer(dump); dw.writerow(["band","x","n","method","t","e","C","eps","F"])
    worst = mpf(0)
    worst_at = None
    modes = Counter()
    n_cells = 0
    for b in ("A1", "A2"):
        xs = sorted(x for bb, x in ref if bb == b)
        bi = 0 if b == "A1" else 1
        print(b, len(xs), "arguments")
        for x in xs:
            expx = math.exp(-x) * 0.5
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
                    delivered = cells[key][0 if meth == "ship" else 1]
                    e = mpf(delivered) - F
                    r = mpf(delivered) - route
                    tf = float(t)
                    eps = EPS_BASE + mpf(2) ** -51 * abs(tf)
                    c = float(C["radius"])
                    ratio = abs(r) / mpf(c) if c > 0 else mpf(0)
                    if ratio > worst:
                        worst, worst_at = ratio, [b, x, n, meth]
                    inside = abs(e - t) <= eps + mpf(c)
                    if not inside:
                        viol.append([b, x, n, meth, float(abs(r)),
                                     float(mpf(c)), float(t), float(e)])
                    dw.writerow([b, repr(x), n, meth, repr(float(t)), repr(float(e)), repr(c), repr(float(eps)), repr(float(F))])
                    modes[C["mode"]] += 1
                    n_cells += 1

    elapsed = time.time() - t0
    summary = {
        "record": "Paper A held-out per-cell enclosure containment test (E5)",
        "derived_from": "amplification-sweeps/certified-bound/first-grid/validate_first_grid.py",
        "note": "the delivered exp(-x) double is computed with math.exp; the deposited exp-bits table covers only the earlier grids",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "kernel_version": "5.3.2",
        "grid_root": str(HELDOUT),
        "cells": n_cells,
        "modes": dict(modes),
        "violations": len(viol),
        "worst_ratio": float(worst),
        "worst_at": worst_at,
        "elapsed_seconds": round(elapsed, 1),
        "inputs": {
            "data/reference.csv": digest(HELDOUT / "data" / "reference.csv"),
            "results/cells.csv": digest(HELDOUT / "results" / "cells.csv"),
        },
        "python": sys.version.split()[0],
        "platform": platform.platform(),
    }
    with open(OUT / "summary.json", "w", encoding="utf-8") as h:
        json.dump(summary, h, indent=1)
        h.write("\n")
    with open(OUT / "heldout-violations.csv", "w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(["band", "x", "n", "method", "abs_r", "C", "t", "e"])
        w.writerows(viol)
    print("cells", n_cells, "modes", dict(modes))
    print("violations", len(viol), "worst |r|/C", float(worst), "at", worst_at)
    print("elapsed %.1f s" % elapsed)


if __name__ == "__main__":
    main()
