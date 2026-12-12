"""Re-run the 2026-10-22 stability pass's Chebyshev doubled-grid checks at v5.3.2.

The pass's records name no generator. This script rebuilds its procedure from
stability_save_verify.py: each core row's 4,001-node doubled grid and the full
Chebyshev degree ladder, and compares the counts with the pass's cheb_checks.

    python stability_v532.py --boys-root <boys at v5.3.2> [--out stability_v532.json]

Run from this directory: the harness modules are imported from beside it.
"""

import argparse
import json
import sys
from pathlib import Path

CS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CS))
import count_sweep as cs  # noqa: E402

SOURCES = ["records/core/sweep_rel_1e-13.json", "records/core/sweep_abs_5e-14.json"]


def doubled_grid(g, row, xs_default, ref_default):
    a = g.mpf(row["a"])
    b = g.mpf(row["b"])
    n = len(xs_default) - 1
    odd_xs = []
    for i in range(n):
        t = 2 * (i + g.mpf("0.5")) / n - 1
        odd_xs.append(a + (b - a) * (t + 1) / 2)
    odd_ref = cs.reference(g, odd_xs)
    xs4 = []
    ref4 = []
    for i in range(n):
        xs4.append(xs_default[i])
        ref4.append(ref_default[i])
        xs4.append(odd_xs[i])
        ref4.append(odd_ref[i])
    xs4.append(xs_default[n])
    ref4.append(ref_default[n])
    return xs4, ref4


def target_of(row):
    return {"kind": row["target_kind"], "value": row["target_value"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boys-root", required=True)
    ap.add_argument("--out", default="stability_v532.json")
    args = ap.parse_args()
    boys = Path(args.boys_root)
    g = cs.load_generator(boys)
    rows = []
    for name in SOURCES:
        for row in json.loads((CS / name).read_text(encoding="utf-8"))["rows"]:
            if row.get("cheb", {}).get("stored") is None or row.get("rat", {}).get("stored") is None:
                continue
            rows.append(row)
    recorded = json.loads((CS / "records/stability/pass_2026-10-22.json").read_text(encoding="utf-8"))
    checks = recorded["cheb_checks"]
    results = []
    changed = []
    for row in rows:
        key = f"{row['target']}|{row['width_name']}"
        if key not in checks:
            continue
        a = g.mpf(row["a"])
        b = g.mpf(row["b"])
        ts, xs = cs.make_nodes(g, a, b, 2000)
        ref = cs.reference(g, xs)
        xs4, ref4 = doubled_grid(g, row, xs, ref)
        c = cs.cheb_count(g, a, b, xs4, ref4, target_of(row),
                          max_deg=min(row["cheb"]["stored"] + 2, cs.CHEB_MAX_DEG))
        old = checks[key]["doubled"]["stored"]
        entry = {"key": key, "reported": checks[key]["reported"], "old_doubled": old,
                 "new_doubled": c["stored"], "same": old == c["stored"]}
        results.append(entry)
        if old != c["stored"]:
            changed.append(entry)
        print(key, "old", old, "new", c["stored"], flush=True)
    Path(args.out).write_text(json.dumps({"boys": str(boys), "rows": results,
                                          "changed": changed}, indent=1) + "\n",
                              encoding="utf-8")
    print("changed", len(changed), "of", len(results))


if __name__ == "__main__":
    main()
