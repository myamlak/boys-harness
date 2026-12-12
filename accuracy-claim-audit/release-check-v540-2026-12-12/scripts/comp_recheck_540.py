"""Re-read the deposited v5.3.3 composition cells (harness v1.0.50,
composition-audit/v533-rerun/results-*/cells.csv.xz) against the v5.4.0
published half-lane figure: 1e-7 (2e-7 in the plain-reciprocal form) plus half a
ULP of the returned value. The deposit's own `limit` used the v5.3.x figure
1.5e-7 (2.5e-7 plain) plus half a ULP."""
import csv, lzma, sys, collections
root = sys.argv[1]
for route in ("fused", "separate"):
    worst = collections.defaultdict(lambda: (0.0, None)); over = collections.Counter(); n = collections.Counter()
    worst_old = collections.defaultdict(float)
    with lzma.open(f"{root}/results-{route}/cells.csv.xz", "rt") as fh:
        for r in csv.DictReader(fh):
            p = r["precision"]
            if p not in ("fp16", "bf16"):
                continue
            base = 2e-7 if r["form"] == "plain-reciprocal" else 1e-7
            lim = base + float(r["half_digit"])
            ratio = float(r["abs_err"]) / lim
            n[p] += 1
            worst_old[p] = max(worst_old[p], float(r["figure_ratio"]))
            if ratio > 1.0 + 1e-12:
                over[p] += 1
            if ratio > worst[p][0]:
                worst[p] = (ratio, (r["route"], r["scheme"], r["partition"], r["pack"], r["form"], r["exp"], r["n"], r["x"], r["abs_err"], r["half_digit"]))
    for p in ("fp16", "bf16"):
        print(route, p, "cells", n[p], "old-figure worst", round(worst_old[p], 6), "v5.4.0-figure worst", round(worst[p][0], 6), "cells over", over[p], worst[p][1])
