#!/bin/sh
# Reproduce the per-point dumps and the summary.
#   BOYS_SOURCE  a boys worktree at v5.0.0 (482fd338)
#   CELLS        composition-audit/records/cells/cells-msvc-fused.csv.xz
set -eu
: "${BOYS_SOURCE:?set BOYS_SOURCE to a boys v5.0.0 worktree}"
: "${CELLS:?set CELLS to the fp64 fused cell archive}"
HERE=$(cd "$(dirname "$0")" && pwd)
S=$HERE/scripts
cd "$S"
export BOYS_SOURCE CELLS
PW_OUT=$HERE/out/out_region_a.json   python -I region_a_g.py "$BOYS_SOURCE" "$CELLS"
PW_OUT=$HERE/out/out_rat_a.json      python -I rat_a_g.py "$BOYS_SOURCE" "$CELLS"
PW_OUT=$HERE/out/out_rat_b.json      python -I rat_b_g.py "$BOYS_SOURCE" "$CELLS"
PW_OUT=$HERE/out/out_orders_rat.json python -I orders_rat_g.py "$CELLS"
python -I summarise.py
