#!/usr/bin/env python3
"""The clean-edge level comparison: the two-constant model against the controls.

The model's admissible counts are

    I_cheb = ceil(1 + (L + log C_c) / log(1/kappa)),
    I_rat  = 2 ceil((1 + (L + log C_r) / mu(kappa) - 1) / 2) + 1,

with kappa = (sqrt(a+W) - sqrt(a)) / (sqrt(a+W) + sqrt(a)),
mu(kappa) = (pi/2) K(kappa') / K(kappa), L = log(1/epsilon),
C_c = 0.025 and C_r = 4 (the paper's two constants).

The measured side is the deposited clean-edge scan's Chebyshev counts and the
60-digit control's rational counts.  This check reports the largest absolute
deviation per family over the forty cases (five widths at eight relative
requirements), the statistic the paper's clean-edge level sentence rests on.

Run from this directory:

    python -I level_check.py

Exit 0 when the computation completes; the printed maxima are the record.
"""

from __future__ import annotations

import json
import pathlib

from mpmath import ceil, ellipk, log, mp, mpf, sqrt

HERE = pathlib.Path(__file__).resolve().parent
SCAN = HERE.parent / "clean-edge-2026-11-22" / "edge62_sweep.json"
CONTROL = HERE.parent / "clean-edge-60dig-2026-11-24" / "combined_60dig.json"

C_C = mpf("0.025")
C_R = mpf(4)


def kappa_of(width: mpf, a: mpf) -> mpf:
    """The cross-ratio of the interval [a, a+W] and its branch point."""
    return (sqrt(a + width) - sqrt(a)) / (sqrt(a + width) + sqrt(a))


def mu_of(kappa: mpf) -> mpf:
    """The Groetzsch ring function, (pi/2) K(kappa') / K(kappa)."""
    m = kappa * kappa
    return (mp.pi / 2) * ellipk(1 - m) / ellipk(m)


def main() -> int:
    mp.dps = 50
    scan = json.loads(SCAN.read_text(encoding="utf-8"))["rows"]
    control = json.loads(CONTROL.read_text(encoding="utf-8"))["cells"]
    counts = {(c["width_name"], c["target"].replace("rel:", "")): c["count60"]
              for c in control}

    worst_cheb = (0, None)
    worst_rat = (0, None)
    rows = []

    for row in scan:
        width_name = row["width_name"]
        target = row["target"].replace("rel:", "")
        width = mpf(row["width_f"])
        a = mpf(row["a"])
        epsilon = mpf(10) ** (-int(target.split("e-")[1]))
        level = log(1 / epsilon)
        kappa = kappa_of(width, a)
        ell = log(1 / kappa)
        mu = mu_of(kappa)

        n_cheb = 1 + (level + log(C_C)) / ell
        n_rat = 1 + (level + log(C_R)) / mu
        i_cheb = int(ceil(n_cheb))
        i_rat = int(2 * ceil((n_rat - 1) / 2) + 1)

        cheb_measured = row["cheb"]["stored"]
        rat_measured = counts[(width_name, target)]
        d_cheb = abs(i_cheb - cheb_measured)
        d_rat = abs(i_rat - rat_measured)

        if d_cheb > worst_cheb[0]:
            worst_cheb = (d_cheb, (width_name, target, i_cheb, cheb_measured))
        if d_rat > worst_rat[0]:
            worst_rat = (d_rat, (width_name, target, i_rat, rat_measured))

        rows.append({
            "width": width_name,
            "target": target,
            "i_cheb": i_cheb,
            "cheb_measured": cheb_measured,
            "i_rat": i_rat,
            "rat_measured": rat_measured,
        })

    summary = {
        "record": "clean-edge level comparison of the two-constant model",
        "cases": len(rows),
        "constants": {"C_c": float(C_C), "C_r": float(C_R)},
        "chebyshev_max_deviation": worst_cheb[0],
        "chebyshev_worst": worst_cheb[1],
        "rational_max_deviation": worst_rat[0],
        "rational_worst": worst_rat[1],
        "rows": rows,
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n",
                                       encoding="utf-8")

    print(f"clean-edge level comparison, {len(rows)} cases")
    print(f"  Chebyshev max |I_cheb - measured| = {worst_cheb[0]} at {worst_cheb[1]}")
    print(f"  rational  max |I_rat  - measured| = {worst_rat[0]} at {worst_rat[1]}")
    print("  summary.json written beside this script")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
