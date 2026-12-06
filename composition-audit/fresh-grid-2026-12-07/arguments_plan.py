#!/usr/bin/env python3
"""Pre-registered fresh 26-argument grid, revision 2.

Revision 1 (`fresh-grid-prereg-2026-12-06`) was withdrawn before any cell was
measured: two of its generic values narrow to the same bf16 value as other
values (25.659 and 25.582 both to 25.625; 20.114 and 20.12 both to 20.125),
and the driver requires the per-lane arguments to be distinct.  Revision 2
keeps the seed, the region mix and the exact values, and adds one rejection
rule: a draw whose fp16 or bf16 narrowing coincides with that of an accepted
value is redrawn.  The frozen premises, the tests and the analysis script are
unchanged.

Run: python -I arguments_plan.py
Writes arguments-plan.json and arguments-plan.csv beside itself.
"""

from __future__ import annotations

import json
import math
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 20261206
KGRID = [0.0, 0.125, 0.25, 0.5, 1.0, 1.125, 2.0, 4.0, 8.0, 11.5, 12.0,
         16.0, 24.0, 29.0, 30.5, 32.0, 0.1, 0.7, 1.3, 2.7, 7.3, 11.7, 12.7,
         17.3, 24.7, 30.3]
REGIONS = (
    ("A", 0.0, 11.899848152108484, 9, (3.0, 9.5)),
    ("B", 11.899848152108484, 31.0, 13, (20.0,)),
    ("far", 31.0, 40.0, 4, (35.0,)),
)


def bf16(value: float) -> float:
    """Round a double to bfloat16, rounding to nearest with ties to even."""
    bits = struct.unpack(">I", struct.pack(">f", float(value)))[0]
    lsb = (bits >> 16) & 1
    rounded = (bits + 0x7FFF + lsb) >> 16
    return struct.unpack(">f", struct.pack(">I", rounded << 16))[0]


def narrowed(value: float):
    return {
        "fp64": float(value),
        "fp32": float(np.float32(value)),
        "fp16": float(np.float16(value)),
        "bf16": bf16(value),
    }


def representable(value: float) -> bool:
    return Fraction(value) == Fraction(str(value))


def main():
    rng = np.random.default_rng(SEED)
    accepted = {}
    for value in KGRID:
        accepted.setdefault("fp64", set()).add(float(value))
    lanes = {lane: set() for lane in ("fp64", "fp32", "fp16", "bf16")}
    arguments = []
    rejected = {"kgrid": 0, "representable": 0, "lane_collision": 0,
                "range": 0}

    def add(value: float, kind: str, region: str):
        narrowed_values = narrowed(value)
        for lane, narrowed_value in narrowed_values.items():
            lanes[lane].add(narrowed_value)
        arguments.append({"x": value, "kind": kind, "region": region})

    # The hand-placed exact values first, so generic draws avoid them.
    for region, _, _, _, exacts in REGIONS:
        for value in exacts:
            add(float(value), "exact", region)

    for region, low, high, count, exacts in REGIONS:
        need = count - len(exacts)
        drawn = 0
        while drawn < need:
            value = round(float(rng.uniform(low, high)), 3)
            if value <= low or value >= high:
                rejected["range"] += 1
                continue
            if any(value == grid for grid in KGRID):
                rejected["kgrid"] += 1
                continue
            if representable(value):
                rejected["representable"] += 1
                continue
            candidate = narrowed(value)
            collision = any(candidate[lane] in lanes[lane]
                            for lane in lanes)
            if collision:
                rejected["lane_collision"] += 1
                continue
            add(value, "generic", region)
            drawn += 1

    # Region order in the file: A's arguments, then B's, then the far ones,
    # with the exact values at the start of each region's run.
    order = {"A": 0, "B": 1, "far": 2}
    arguments.sort(key=lambda row: order[row["region"]])

    out = {
        "plan": ("Fresh 26-argument grid for a pre-registered transport test "
                 "of the frozen outside-family bound, revision 2"),
        "supersedes": (
            "revision 1, tag fresh-grid-prereg-2026-12-06; withdrawn before "
            "any measurement because two generic values collide with others "
            "after bf16 narrowing (25.659 and 25.582 to 25.625; 20.114 and "
            "20.12 to 20.125), and the driver requires distinct per-lane "
            "arguments"),
        "created": "2026-12-07",
        "seed": SEED,
        "generator": (
            "numpy.random.default_rng(20261206); uniform in each region; "
            "rounded to 3 decimals; a draw is rejected and redrawn if it is "
            "outside the region, equals any of the driver's kGrid values, is "
            "exactly representable in binary, or its fp16 or bf16 narrowing "
            "coincides with that of an accepted value"),
        "rejections": rejected,
        "regions": {
            "A": {"interval": "(0, 11.899848152108484)", "count": 9},
            "B": {"interval": "[11.899848152108484, 31)", "count": 13},
            "far": {"interval": "[31, 40]", "count": 4},
        },
        "exact_values": "3.0 and 9.5 in A, 20.0 in B, 35.0 in the far region",
        "x_zero": (
            "x = 0 is excluded: every configuration returns the same double "
            "there, so it carries no interaction information"),
        "arguments": arguments,
        "old_grid_exclusion": "No value equals any of the driver's kGrid values.",
        "lane_collision_rule": (
            "fp64, fp32 (numpy), fp16 (numpy) and bf16 (round-to-nearest-even "
            "of the float32 image) narrowed values are kept distinct"),
    }

    (HERE / "arguments-plan.json").write_text(
        json.dumps(out, indent=1) + "\n", encoding="utf-8")
    with open(HERE / "arguments-plan.csv", "w", encoding="utf-8",
              newline="") as handle:
        handle.write("x_nominal,kind\n")
        for row in arguments:
            handle.write(f"{row['x']!r},{row['kind']}\n")

    counts = {}
    for row in arguments:
        counts[row["region"]] = counts.get(row["region"], 0) + 1
    print("counts", counts)
    print("rejections", rejected)
    for row in arguments:
        print(row["region"], row["x"], row["kind"])
    for lane in lanes:
        print(lane, "distinct", len(lanes[lane]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
