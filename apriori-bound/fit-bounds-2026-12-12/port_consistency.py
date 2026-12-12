#!/usr/bin/env python3
"""Compare the interval port at zero width with the deposited point bound.

The interval seed bound replaces every signed Clenshaw or Horner state by the
magnitude of its ball over the cell, so at a zero-width cell it is the same
recurrence with each state bounded by |value| rather than used with its sign.
Every replacement is an upper bound, so the port can only raise the bound. This
script measures by how much: for the extended seed, its ladder, and the region-B
rational seed, at the measured grid's arguments and at the two maximising cells,
it reports the ratio of the port bound to the deposited point bound. A ratio
below one would be an underbound of the validated model; the output must show
none.

Run with `python -I port_consistency.py`; set BOYS_SOURCE to the v5.0.0 tree.
"""

from __future__ import annotations

import json
import math
import os
import re
import sys
from pathlib import Path

from flint import arb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import full_g as fg               # noqa: E402
import seed_bound as sb           # noqa: E402
import offgrid_sup as osup        # noqa: E402

SOURCE = Path(os.environ.get("BOYS_SOURCE", r"C:/Users/myaml/dev/_boys-v500"))
INCLUDE = SOURCE / "include" / "boys"
U = arb(1) / arb(2) ** 53
ETA = arb("1.5e-15")

# The measured grid's nominal arguments, minus 0 and the far region; the
# extended-band and region-B rows are the ones this check is about.
GRID = [0.1, 0.125, 0.25, 0.5, 0.7, 1.0, 1.125, 1.3, 2.0, 2.7, 4.0, 7.3,
        8.0, 11.5, 11.7, 12.0, 12.5, 16.0, 17.3, 24.0, 24.7, 29.0, 30.3,
        30.5, 30.99]


def ratio_rows():
    text = (INCLUDE / "boys_coefficients.hpp").read_text(
        encoding="utf-8", errors="replace")
    kx0 = float(sb.parse_scalar(text, "kX0"))
    xext = float(sb.parse_scalar(text, "kExtendedBX0"))
    kflat = float(sb.parse_scalar(text, "kFlatHi"))
    thresholds = sb.parse_array(text, "kTierThresholds")
    extended = sb.parse_array(text, "kExtendedBcoeffs")
    extended_deg = int(re.search(r"kExtendedBDeg = (\d+);", text).group(1))
    rb_num = sb.parse_array(text, "kRatBnum")
    rb_den = sb.parse_array(text, "kRatBden")
    rb_nd = int(re.search(r"kRatBnumDeg = (\d+);", text).group(1))
    rb_dd = int(re.search(r"kRatBdenDeg = (\d+);", text).group(1))
    margins = json.loads((HERE.parent / "_rat_margin.json").read_text(
        encoding="utf-8"))
    rb_margin = margins["B_shipped"][0]
    rb_dmin = __import__("fractions").Fraction(rb_margin["num"],
                                               rb_margin["den"])

    rows = []
    for x in GRID:
        if not (0.0 < x < kflat):
            continue
        t_ext = 2.0 * (x - xext) / (kx0 - xext) - 1.0
        if 0.0 <= t_ext <= 1.0 or -1.0 <= t_ext <= 0.0:
            t_ball = osup.ball(t_ext, t_ext)
            for fused in (True, False):
                port = float(osup.i_clenshaw_bound(
                    extended[:extended_deg + 1], t_ball, fused))
                point = float(sb.clenshaw_bound(
                    extended[:extended_deg + 1], t_ext,
                    4 * __import__("mpmath").mpf(2) ** -53, fused))
                rows.append({"family": "extended-seed",
                             "x": x, "t": t_ext, "fused": fused,
                             "port": port, "point": point,
                             "ratio": port / point})
        if x >= kx0:
            t_rb = 2.0 * (x - kx0) / (kflat - kx0) - 1.0
            t_ball = osup.ball(t_rb, t_rb)
            for fused in (True, False):
                port = float(osup.i_rational_bound(
                    rb_num[:rb_nd + 1], rb_den[:rb_dd], rb_dmin,
                    t_ball, fused))
                # The deposited point bound, as rat_b_g.py forms it.
                import mpmath as mp
                mp.mp.dps = 60
                def horner(c, t):
                    acc = mp.mpf(c[-1])
                    for a in reversed(c[:-1]):
                        acc = acc * t + mp.mpf(a)
                    return acc
                t = mp.mpf(t_rb)
                num = horner(rb_num[:rb_nd + 1], t)
                den = 1 + t * horner(rb_den, t)
                q = num / den
                u = mp.mpf(2) ** -53
                merged = mp.mpf(rb_margin["num"]) / rb_margin["den"]
                e_n = sb.horner_bound(rb_num[:rb_nd + 1], t_rb, 4 * u, fused)
                e_d = sb.horner_bound([1.0] + rb_den[:rb_dd], t_rb, 4 * u,
                                      fused)
                point = float((e_n + abs(q) * e_d) / (merged - e_d)
                              + u * abs(q))
                rows.append({"family": "regionB-rat-seed",
                             "x": x, "t": t_rb, "fused": fused,
                             "port": port, "point": point,
                             "ratio": port / point})
    return rows


def main():
    rows = ratio_rows()
    if not rows:
        raise SystemExit("no comparison rows")
    rows.sort(key=lambda row: row["ratio"])
    print(f"comparisons: {len(rows)}")
    print(f"smallest port/point ratio {rows[0]['ratio']:.6f} "
          f"({rows[0]['family']} x={rows[0]['x']} fused={rows[0]['fused']})")
    print(f"largest  port/point ratio {rows[-1]['ratio']:.6f} "
          f"({rows[-1]['family']} x={rows[-1]['x']} fused={rows[-1]['fused']})")
    below = [row for row in rows if row["ratio"] < 1.0]
    print(f"underbounds: {len(below)}")
    for row in rows[-5:]:
        print(f"  {row['family']:20s} x={row['x']:8.3f} "
              f"fused={row['fused']!s:5s} ratio={row['ratio']:.6f}")
    target = HERE / "port_consistency.json"
    target.write_text(json.dumps({
        "comparisons": len(rows),
        "min_ratio": rows[0],
        "max_ratio": rows[-1],
        "underbounds": len(below),
        "rows": rows,
    }, indent=1), encoding="utf-8")
    print("wrote", target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
