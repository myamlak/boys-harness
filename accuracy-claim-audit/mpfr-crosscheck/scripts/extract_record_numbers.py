#!/usr/bin/env python3
"""Print the final numbers needed by the record README."""
import json
from pathlib import Path

R = Path(r"C:\Users\myaml\dev\_mpfr-crosscheck\results")
d = json.loads((R / "comparison_summary.json").read_text())
print("total cells:", sum(s["cells_checked"] for s in d["sets"]))
print("total runtime:", d["total_runtime_s"])
for s in d["sets"]:
    print(f"\n{s['set']}: cells={s['cells_checked']} args={s['arguments']} "
          f"max={s['max_rel']:.6e} at n={s['max_cell']['n']} x={s['max_cell']['x']} "
          f"over_half={s['over_half_ulp']} over_one={s['over_one_ulp']} "
          f"route={s['route_counts']} dps={s['dps_min']}..{s['dps_max']} "
          f"runtime={s['runtime_s']:.1f}")
    for band, w in s.get("per_band", {}).items():
        print(f"   band {band}: cells={w['cells']} max={w['max_rel']:.6e} "
              f"n={w['cell']['n']} x={w['cell']['x']}")
    for dom, w in s.get("per_domain", {}).items():
        print(f"   domain {dom}: cells={w['cells']} max={w['max_rel']:.6e} "
              f"n={w['cell']['n']} x={w['cell']['x']}")

v = json.loads((R / "self_validation.json").read_text())
print("\nself validation:")
print(" x=0:", v["samples"]["x=0"])
print(" worst:", v["worst"])
print(" verdict:", v["verdict"])

a = json.loads((R / "arb_summary.json").read_text())
print("\narb:")
for key in ("cells", "series_cells", "leading_cells", "mpfr_target_dps",
            "arb_prec_bits", "arb_prec_decimal_digits", "min_arb_relative_digits",
            "max_rel_mpfr_vs_gamma_series", "max_rel_mpfr_vs_gamma_leading",
            "max_rel_gamma_vs_1f1", "leading_cells_testable",
            "leading_cells_over_proven_bound", "max_log10_rel_over_bound",
            "runtime_s"):
    print(f" {key}: {a[key]}")
print(" leading cell:", a["max_cell_mpfr_vs_gamma_leading"])
