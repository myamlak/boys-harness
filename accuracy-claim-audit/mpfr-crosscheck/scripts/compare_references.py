#!/usr/bin/env python3
"""Compare the MPFR Boys reference against the deposited reference records.

Every deposited argument is the exact binary64 parsed from its x text; every
deposited value is a decimal rounded to the record's stated significant
digits.  The comparison reports the relative difference and the number of
agreeing digits, and compares the maximum against the record's half-unit and
one-unit bounds at its last written digit.

Usage:
    python compare_references.py --sets all --outdir ..\\results
    python compare_references.py --sets gate,far --outdir ..\\results
    python compare_references.py --sets gate,far --orders all --outdir ..\\results-fullorder
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import lzma
import math
import os
import platform
import sys
import time
from pathlib import Path

import gmpy2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import boys_mpfr as B  # noqa: E402

PAPERS = Path(r"C:\Users\myaml\dev\papers-harness-repo")
BOYS = Path(r"C:\Users\myaml\dev\_boys-library")
SELECTED_ORDERS = [0, 1, 2, 5, 10, 20, 32]
ALL_ORDERS = list(range(33))

SETS = {
    "gate": {
        "path": BOYS / "tests/data/boys_accuracy_gate_reference.csv",
        "value_col": "value",
        "orders": SELECTED_ORDERS,
        "digits": 25,
        "target_dps": 80,
        "role": "Boys v5.3.x accuracy gate (25 significant digits)",
    },
    "far": {
        "path": BOYS / "tests/data/boys_far_gate_reference.csv",
        "value_col": "value",
        "orders": SELECTED_ORDERS,
        "digits": 25,
        "target_dps": 80,
        "role": "Boys v5.3.x far-gate reference (25 significant digits)",
    },
    "boys45": {
        "path": BOYS / "tests/data/boys_reference.csv",
        "value_col": "value",
        "orders": ALL_ORDERS,
        "digits": 45,
        "target_dps": 80,
        "role": "Boys v5.3.x committed 45-digit grid",
    },
    "amplification": {
        "path": PAPERS / "amplification-sweeps/amplification-form/data/reference.csv",
        "value_col": None,
        "orders": ALL_ORDERS,
        "digits": 60,
        "target_dps": 100,
        "role": "Paper A amplification-form 60-digit reference (836 arguments)",
    },
    "product": {
        "path": PAPERS / "amplification-sweeps/product-amplification/first-sweep-9353/sweeps/product_amplification/data/reference.csv",
        "value_col": None,
        "orders": ALL_ORDERS,
        "digits": 60,
        "target_dps": 100,
        "role": "Paper A published product-amplification 60-digit reference (9,353 arguments)",
    },
    "heldout": {
        "path": PAPERS / "amplification-sweeps/held-out/data/reference.csv",
        "value_col": None,
        "orders": ALL_ORDERS,
        "digits": 60,
        "target_dps": 100,
        "role": "Paper A held-out 60-digit reference (1,300 arguments)",
    },
    "r4": {
        "path": PAPERS / "boys-crossover/r4-and-9353/r4-cells.csv",
        "value_col": "value_45_digit",
        "orders": ALL_ORDERS,
        "digits": 45,
        "target_dps": 80,
        "role": "Paper A R4 subset of the committed 45-digit grid (2,409 cells)",
    },
    "paperc_f1": {
        "path": PAPERS / "coefficient-count-sweep/results-second-instance-f1/f1_validation.json",
        "kind": "json_f1",
        "orders": [0, 1],
        "digits": 25,
        "target_dps": 80,
        "role": "Paper C F0/F1 validation samples (10 arguments, 25 significant digits)",
    },
}

K_EXT_B = 1.0855252345349333
K_X0 = 11.899848152108484
K_X1 = 28.98933773882074


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def open_text(path: Path):
    if path.suffix == ".xz":
        return lzma.open(path, "rt", newline="")
    return open(path, "rt", newline="")


def domain(x: float) -> str:
    if x == 0.0:
        return "x=0"
    if x < 1e-8:
        return "0<x<1e-8"
    if x < K_EXT_B:
        return "1e-8<=x<kExtendedB"
    if x < K_X0:
        return "region B (<kX0)"
    if x < K_X1:
        return "kX0..kX1"
    if x <= B.SERIES_MAX_X:
        return f"kX1..{B.SERIES_MAX_X:g} (series)"
    return f">{B.SERIES_MAX_X:g} (leading)"


class Worst:
    def __init__(self):
        self.rel = -1.0
        self.cell = None
        self.cells = 0

    def add(self, rel: float, cell: dict):
        self.cells += 1
        if rel > self.rel:
            self.rel = rel
            self.cell = cell

    def as_dict(self):
        return {"cells": self.cells, "max_rel": self.rel, "cell": self.cell}


def compare_set(name: str, spec: dict, outdir: Path) -> dict:
    path = spec["path"]
    started = time.perf_counter()
    print(f"\n=== {name}: {path}", flush=True)
    rows = []
    with open_text(path) as handle:
        reader = csv.DictReader(handle)
        header = reader.fieldnames or []
        for row in reader:
            rows.append(row)
    orders_wanted = set(spec["orders"])
    by_x: dict[str, list] = {}
    long_format = "n" in header
    for row in rows:
        x_text = row["x"]
        band = row.get("band", "")
        if long_format and row.get("n") not in (None, ""):
            n = int(row["n"])
            if n not in orders_wanted:
                continue
            dep_text = (row[spec["value_col"]] if spec["value_col"]
                        else row.get(f"f{n}"))
            if dep_text not in (None, ""):
                by_x.setdefault(x_text, []).append((n, dep_text, band))
        else:
            # Wide format: one row carries f0..f32 for this x.
            for n in sorted(orders_wanted):
                dep_text = row.get(f"f{n}")
                if dep_text not in (None, ""):
                    by_x.setdefault(x_text, []).append((n, dep_text, band))

    digits_written = spec["digits"]
    with B.workdps(200):
        half_bound = gmpy2.mpfr(5) * gmpy2.mpfr(10) ** (-digits_written)
        one_bound = gmpy2.mpfr(10) ** (-(digits_written - 1))
    worst = Worst()
    bands: dict[str, Worst] = {}
    domains: dict[str, Worst] = {}
    route_counts = {"series": 0, "leading": 0}
    dps_min, dps_max, terms_max = 10**9, 0, 0
    over_half = over_one = 0
    cells = 0

    out_path = outdir / f"{name}_comparisons.csv"
    outdir.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="", encoding="utf-8") as out_handle:
        writer = csv.writer(out_handle)
        writer.writerow(["set", "band", "n", "x", "deposited", "mpfr",
                         "rel_diff", "digits_agree", "half_ulp_bound",
                         "one_ulp_bound", "over_half_ulp", "over_one_ulp",
                         "route", "dps", "terms"])
        done = 0
        for x_text, entries in by_x.items():
            x = B.arg_from_text(x_text)
            xs = float(x)
            ords = sorted({n for n, _, _ in entries})
            values, meta = B.evaluate_orders(x, ords, spec["target_dps"])
            route = meta["route"]
            for n, dep_text, band in entries:
                value = values[n]
                with B.workdps(200):
                    dep = gmpy2.mpfr(dep_text)
                    if dep == 0:
                        rel_mp = gmpy2.mpfr("inf")
                    else:
                        rel_mp = abs(gmpy2.mpfr(value) - dep) / abs(dep)
                    rel = float(rel_mp)
                    is_over_half = bool(rel_mp > half_bound)
                    is_over_one = bool(rel_mp > one_bound)
                    digits = 999.0 if rel_mp == 0 else float(-gmpy2.log10(rel_mp))
                cell = {
                    "n": n,
                    "x": x_text,
                    "band": band,
                    "deposited": dep_text,
                    "mpfr": B.fmt(value, min(digits_written + 20, 90)),
                    "rel": rel,
                    "digits": digits,
                    "route": route,
                    "dps": meta["dps"],
                }
                worst.add(rel, cell)
                bands.setdefault(band or "none", Worst()).add(rel, cell)
                domains.setdefault(domain(xs), Worst()).add(rel, cell)
                route_counts[route] = route_counts.get(route, 0) + 1
                dps_min = min(dps_min, meta["dps"])
                dps_max = max(dps_max, meta["dps"])
                terms_max = max(terms_max, meta.get("terms", 0))
                over_half += int(is_over_half)
                over_one += int(is_over_one)
                cells += 1
                writer.writerow([
                    name, band, n, x_text, dep_text,
                    B.fmt(value, min(digits_written + 20, 90)),
                    f"{rel:.6e}", f"{digits:.3f}",
                    f"{float(half_bound):.6e}", f"{float(one_bound):.6e}",
                    int(is_over_half), int(is_over_one),
                    route, meta["dps"], meta.get("terms", ""),
                ])
            done += 1
            if done % 250 == 0:
                print(f"    {done}/{len(by_x)} arguments, {cells} cells, "
                      f"{time.perf_counter() - started:.1f}s", flush=True)
    elapsed = time.perf_counter() - started
    summary = {
        "set": name,
        "role": spec["role"],
        "path": str(path),
        "sha256": sha256(path),
        "decompressed_sha256": None,
        "rows_in_file": len(rows),
        "cells_checked": cells,
        "arguments": len(by_x),
        "orders": spec["orders"],
        "digits_written": digits_written,
        "half_ulp_bound": float(half_bound),
        "one_ulp_bound": float(one_bound),
        "max_rel": worst.rel,
        "max_cell": worst.cell,
        "over_half_ulp": over_half,
        "over_one_ulp": over_one,
        "per_band": {k: v.as_dict() for k, v in bands.items()},
        "per_domain": {k: v.as_dict() for k, v in domains.items()},
        "route_counts": route_counts,
        "dps_min": dps_min,
        "dps_max": dps_max,
        "terms_max": terms_max,
        "runtime_s": elapsed,
        "comparison_csv": str(out_path),
    }
    if path.suffix == ".xz":
        h = hashlib.sha256()
        with lzma.open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        summary["decompressed_sha256"] = h.hexdigest()
    print(f"  cells={cells} max_rel={worst.rel:.6e} "
          f"({worst.cell['n']}, x={worst.cell['x']}) "
          f"over half={over_half} over one={over_one} "
          f"runtime={elapsed:.1f}s", flush=True)
    return summary


def compare_paperc_f1(name: str, spec: dict, outdir: Path) -> dict:
    """Paper C stores F0/F1 samples in JSON, not a CSV grid.

    Its F0 reference is computed on demand at 60-70 dps and never deposited as
    a grid; these 25-digit samples are the only deposited Paper C F0/F1
    values.  The sample arguments are decimal texts and were evaluated as
    decimals by the Paper C validator, so this comparison uses the decimal x
    (not the nearest binary64).
    """
    path = spec["path"]
    started = time.perf_counter()
    data = json.loads(path.read_text(encoding="utf-8"))
    samples = data["samples"]
    digits_written = spec["digits"]
    with B.workdps(200):
        half_bound = gmpy2.mpfr(5) * gmpy2.mpfr(10) ** (-digits_written)
        one_bound = gmpy2.mpfr(10) ** (-(digits_written - 1))
    fields = [(0, "F0_boys_ref"), (1, "F1_reference")]
    worst = Worst()
    per_field: dict[str, Worst] = {}
    out_path = outdir / f"{name}_comparisons.csv"
    outdir.mkdir(parents=True, exist_ok=True)
    cells = over_half = over_one = 0
    dps_min, dps_max = 10**9, 0
    with open(out_path, "w", newline="", encoding="utf-8") as out_handle:
        writer = csv.writer(out_handle)
        writer.writerow(["set", "field", "n", "x", "deposited", "mpfr",
                         "rel_diff", "digits_agree", "half_ulp_bound",
                         "one_ulp_bound", "over_half_ulp", "over_one_ulp",
                         "route", "dps"])
        for x_text, entry in samples.items():
            with B.workdps(200):
                x = gmpy2.mpfr(x_text)
            values, meta = B.evaluate_orders(x, [0, 1], spec["target_dps"])
            for n, field in fields:
                dep_text = entry.get(field)
                if not dep_text:
                    continue
                value = values[n]
                with B.workdps(200):
                    dep = gmpy2.mpfr(dep_text)
                    rel_mp = abs(gmpy2.mpfr(value) - dep) / abs(dep)
                    rel = float(rel_mp)
                    is_over_half = bool(rel_mp > half_bound)
                    is_over_one = bool(rel_mp > one_bound)
                    digits = 999.0 if rel_mp == 0 else float(-gmpy2.log10(rel_mp))
                cell = {
                    "n": n,
                    "x": x_text,
                    "band": field,
                    "deposited": dep_text,
                    "mpfr": B.fmt(value, min(digits_written + 20, 90)),
                    "rel": rel,
                    "digits": digits,
                    "route": meta["route"],
                    "dps": meta["dps"],
                }
                worst.add(rel, cell)
                per_field.setdefault(field, Worst()).add(rel, cell)
                over_half += int(is_over_half)
                over_one += int(is_over_one)
                dps_min = min(dps_min, meta["dps"])
                dps_max = max(dps_max, meta["dps"])
                cells += 1
                writer.writerow([
                    name, field, n, x_text, dep_text,
                    B.fmt(value, min(digits_written + 20, 90)),
                    f"{rel:.6e}", f"{digits:.3f}",
                    f"{float(half_bound):.6e}", f"{float(one_bound):.6e}",
                    int(is_over_half), int(is_over_one),
                    meta["route"], meta["dps"],
                ])
    elapsed = time.perf_counter() - started
    summary = {
        "set": name,
        "role": spec["role"],
        "path": str(path),
        "sha256": sha256(path),
        "rows_in_file": len(samples),
        "cells_checked": cells,
        "arguments": len(samples),
        "orders": spec["orders"],
        "digits_written": digits_written,
        "half_ulp_bound": float(half_bound),
        "one_ulp_bound": float(one_bound),
        "max_rel": worst.rel,
        "max_cell": worst.cell,
        "over_half_ulp": over_half,
        "over_one_ulp": over_one,
        "per_field": {k: v.as_dict() for k, v in per_field.items()},
        "route_counts": {},
        "dps_min": dps_min,
        "dps_max": dps_max,
        "runtime_s": elapsed,
        "comparison_csv": str(out_path),
        "note": ("Paper C deposits no 60-digit F_n grid; its F0 reference is "
                 "computed on demand. These are its only deposited F0/F1 "
                 "values (25 significant digits)."),
    }
    print(f"  cells={cells} max_rel={worst.rel:.6e} "
          f"({worst.cell['n']}, x={worst.cell['x']}) "
          f"over half={over_half} over one={over_one} runtime={elapsed:.1f}s",
          flush=True)
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sets", default="all")
    parser.add_argument("--orders", choices=("selected", "all"), default="selected",
                        help="orders for the gate and far sets; the other sets always use all 33")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--summary", default="")
    args = parser.parse_args(argv)
    if args.orders == "all":
        SETS["gate"]["orders"] = ALL_ORDERS
        SETS["far"]["orders"] = ALL_ORDERS
    outdir = Path(args.outdir)
    names = list(SETS) if args.sets == "all" else args.sets.split(",")
    summaries = []
    started = time.perf_counter()
    for name in names:
        if name not in SETS:
            raise SystemExit(f"unknown set {name!r}; known: {', '.join(SETS)}")
        spec = SETS[name]
        if spec.get("kind") == "json_f1":
            summaries.append(compare_paperc_f1(name, spec, outdir))
        else:
            summaries.append(compare_set(name, spec, outdir))
    payload = {
        "environment": {
            "python": sys.version,
            "platform": platform.platform(),
            "gmpy2": gmpy2.version(),
            "mpfr": gmpy2.mpfr_version(),
            "mpc": gmpy2.mpc_version(),
        },
        "sets": summaries,
        "total_runtime_s": time.perf_counter() - started,
    }
    summary_path = Path(args.summary) if args.summary else outdir / "comparison_summary.json"
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"\nwrote {summary_path}  total {payload['total_runtime_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
