#!/bin/bash
# all runs of integral_error for the paper: total orders 2..16, two ranges, 100000 arguments each
mkdir -p out
for L in 16 14 12 10 8 6 4 2; do
  echo "$L 100000 0.001 60 1 out/wide-$L.txt"
  echo "$L 100000 0.001 11.8998 2 out/near-$L.txt"
done | xargs -P "${JOBS:-4}" -L1 bash -c './integral_error $0 $1 $2 $3 $4 > $5'
