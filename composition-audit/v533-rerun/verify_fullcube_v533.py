#!/usr/bin/env python3
"""Recompute the v5.3.3 full-cube variance decomposition and check the record.

The deposited ``fullcube_summary.json`` is a decomposition of the two cell
archives in this directory, produced by the unmodified
``composition-audit/fullcube/fullcube_decomposition.py``.  This script
re-runs that decomposition in a temporary directory, compares every global
order-block share with the deposited summary, and checks the rounded values
the manuscript quotes.

    python -I verify_fullcube_v533.py [--summary fullcube_summary.json]

Exit 0 only when every check passes.  The recomputation takes about 50 s.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parent / "fullcube" / "fullcube_decomposition.py"
CELLS = {
    "fused": HERE / "results-fused" / "cells.csv.xz",
    "separate": HERE / "results-separate" / "cells.csv.xz",
}
ROUTES = ("fused", "separate")
LANES = ("fp64", "fp32", "fp16", "bf16")
TOLERANCE = 1e-12

FAILURES: list[str] = []


def check(condition: bool, message: str) -> None:
    if not condition:
        FAILURES.append(message)
    print(("PASS " if condition else "FAIL ") + message)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def order_shares(lane: dict) -> dict[str, float]:
    """The order 1-6 blocks; order 0 is the global mean, not a share."""
    return {
        key: stat["global_ss_share"]
        for key, stat in lane["orders"].items()
        if "global_ss_share" in stat
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        type=Path,
        default=HERE / "fullcube_summary.json",
        help="deposited decomposition summary",
    )
    args = parser.parse_args()

    record = load(args.summary)
    provenance = record["provenance"]

    for route, path in CELLS.items():
        check(path.exists(), f"input exists: {path.name}")
        if not path.exists():
            continue
        check(
            sha256(path) == provenance["inputs"][route]["sha256"],
            f"input sha256 matches the record: {route}",
        )

    with tempfile.TemporaryDirectory(prefix="fullcube-v533-") as tmp:
        command = [
            sys.executable,
            "-I",
            str(SCRIPT),
            "--fused",
            str(CELLS["fused"]),
            "--separate",
            str(CELLS["separate"]),
            "--out-dir",
            tmp,
        ]
        completed = subprocess.run(
            command, capture_output=True, text=True, encoding="utf-8"
        )
        if completed.returncode != 0:
            print(completed.stdout)
            print(completed.stderr, file=sys.stderr)
            check(False, "decomposition re-run exits 0")
            return 1
        fresh = load(Path(tmp) / "summary.json")

    for route in ROUTES:
        for lane_name in LANES:
            recorded = order_shares(record["full_cube"][route][lane_name])
            recomputed = order_shares(fresh["full_cube"][route][lane_name])
            check(
                recorded.keys() == recomputed.keys(),
                f"order blocks agree in name: {route} {lane_name}",
            )
            worst = max(
                abs(recorded[key] - recomputed[key]) for key in recorded
            )
            check(
                worst <= TOLERANCE,
                f"global shares reproduce: {route} {lane_name} "
                f"(largest difference {worst:.3e})",
            )
            total = sum(recorded.values())
            check(
                abs(total - 1.0) <= TOLERANCE,
                f"order shares sum to one: {route} {lane_name} "
                f"(sum {total:.15f})",
            )

    def parts(route: str, lane_name: str) -> tuple[float, float, float]:
        shares = order_shares(record["full_cube"][route][lane_name])
        higher = sum(
            value for key, value in shares.items() if int(key) >= 3
        )
        return shares["1"], shares["2"], higher

    fused_main, fused_pair, fused_high = parts("fused", "fp64")
    separate_main, separate_pair, separate_high = parts("separate", "fp64")
    single_fused = parts("fused", "fp32")
    single_separate = parts("separate", "fp32")

    expected = [
        ("double lane fused main", f"{100 * fused_main:.1f}", "60.0"),
        ("double lane fused pairwise", f"{100 * fused_pair:.1f}", "40.0"),
        ("double lane fused orders>=3", f"{fused_high:.1e}", "1.6e-05"),
        ("double lane fused orders>=3 per cent", f"{100 * fused_high:.4f}",
         "0.0016"),
        ("double lane separate main", f"{100 * separate_main:.1f}", "60.0"),
        ("double lane separate pairwise", f"{100 * separate_pair:.1f}",
         "40.0"),
        ("double lane separate orders>=3", f"{separate_high:.1e}", "1.7e-05"),
        ("single lane fused main", f"{100 * single_fused[0]:.1f}", "49.6"),
        ("single lane fused pairwise", f"{100 * single_fused[1]:.1f}", "38.9"),
        ("single lane fused orders>=3", f"{100 * single_fused[2]:.1f}",
         "11.5"),
        ("single lane separate main", f"{100 * single_separate[0]:.1f}",
         "50.7"),
        ("single lane separate pairwise", f"{100 * single_separate[1]:.1f}",
         "38.2"),
        ("single lane separate orders>=3",
         f"{100 * single_separate[2]:.1f}", "11.0"),
    ]
    for name, observed, wanted in expected:
        check(observed == wanted, f"quoted value: {name} = {observed}")

    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
