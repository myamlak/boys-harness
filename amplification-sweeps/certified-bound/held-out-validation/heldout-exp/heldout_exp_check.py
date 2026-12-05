#!/usr/bin/env python3
"""The platform exponential at the 1,300 held-out arguments, against 100 digits.

Paper A's H3 states |exp(-x) - fl(exp(-x))| <= 2^-52 exp(-x) at every argument
of the validation grid. Earlier records probe the 9,541 arguments of the two
main grids. This check probes the third grid, whose 1,300 arguments are
disjoint from both by construction (amplification-sweeps/held-out/data/grid.csv).

Input: exp_bits.txt, written by amplification-sweeps/certified-bound/exp/exp_probe.cpp
on this platform (one line per argument: xbits expbits halfbits). The reference
is mpmath's exp at 100 decimal digits. Statistic: the maximum of
|E_hat / exp(-x) - 1|, reported in units of 2^-53; the premise is supported
when nothing exceeds 2^-52.

Run from this directory:

    python -I heldout_exp_check.py

Exit 0 when every argument is read and the statistic is computed.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import struct

from mpmath import mp, mpf

HERE = pathlib.Path(__file__).resolve().parent
GRID = HERE.parents[2] / "held-out" / "data" / "grid.csv"
EXP_BITS = HERE / "exp_bits.txt"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--grid", type=pathlib.Path, default=GRID)
    parser.add_argument("--exp-bits", type=pathlib.Path, default=EXP_BITS)
    arguments = parser.parse_args()

    mp.dps = 100
    grid = [float(row["x"]) for row in csv.DictReader(
        arguments.grid.read_text(encoding="utf-8").splitlines())]

    worst = (mpf(0), None)
    over = 0
    count = 0

    for line in arguments.exp_bits.read_text(encoding="utf-8").splitlines():
        xb_s, eb_s, _hb_s = line.split()
        x = struct.unpack(">d", struct.pack(">Q", int(xb_s, 16)))[0]
        e = struct.unpack(">d", struct.pack(">Q", int(eb_s, 16)))[0]
        reference = mp.exp(-mpf(x))
        relative = abs(mpf(e) - reference) / reference
        if relative > worst[0]:
            worst = (relative, x)
        if relative > mpf(2) ** -52:
            over += 1
        count += 1

    if count != len(grid):
        print(f"heldout_exp_check: {count} probe rows for {len(grid)} grid arguments")
        return 1

    print(f"arguments {count}")
    print(f"worst |E_hat/E - 1| = {mp.nstr(worst[0], 12)} at x = {worst[1]}")
    print(f"in 2^-53 units = {mp.nstr(worst[0] / (mpf(2) ** -53), 12)}")
    print(f"arguments above 2^-52: {over}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
