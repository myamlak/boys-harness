#!/bin/sh
# Run every validation script over the four measured cell archives.
#
#   BOYS_SOURCE  a boys worktree at v5.0.0 (482fd338)
#   CELLS_DIR    composition-audit/records/cells of the harness repo
#
set -u
cd "$(dirname "$0")" || exit 1
: "${BOYS_SOURCE:?set BOYS_SOURCE to a boys v5.0.0 worktree}"
: "${CELLS_DIR:?set CELLS_DIR to composition-audit/records/cells}"
H=$BOYS_SOURCE/include/boys/boys_coefficients.hpp
I=$BOYS_SOURCE/include/boys/boys_impl.hpp
for b in msvc-fused msvc-separate gcc-fused gcc-separate; do
  C=$CELLS_DIR/cells-$b.csv.xz
  python -I full_g.py "$C" "$H" "$I" shipped > _b_${b}_shipped.log 2>&1
  python -I full_g.py "$C" "$H" "$I" narrow > _b_${b}_narrow.log 2>&1
  python -I region_a_g.py "$BOYS_SOURCE" "$C" > _a_${b}.log 2>&1
  python -I uniform_g.py "$BOYS_SOURCE" "$C" > _u_${b}.log 2>&1
  python -I uniform_rat_g.py "$BOYS_SOURCE" "$C" > _u_rat_${b}.log 2>&1
  python -I rat_b_g.py "$BOYS_SOURCE" "$C" > _rat_b_${b}.log 2>&1
  python -I rat_a_g.py "$BOYS_SOURCE" "$C" > _rat_a_${b}.log 2>&1
  python -I far_asym_g.py "$BOYS_SOURCE" "$C" > _f_${b}.log 2>&1
  echo "$b done"
done
echo MATRIX-DONE
