#!/bin/bash
# all runs of nuclear, arguments below 11.9 and from 31 to 60: electric field gradients, and their second derivatives
# with respect to the position of the nucleus
mkdir -p out
{ for l in 4 3 2; do
    echo "$l 2 50000 1 0 11.8998 out/efg-near-$l.txt"
    echo "$l 2 50000 1 31 60 out/efg-far-$l.txt"
  done
  for l in 4 3 2; do for seed in 1 2 3 4; do
    echo "$l 4 12500 $seed 0 11.8998 out/efg-second-near-$l-$seed.txt"
    echo "$l 4 12500 $seed 31 60 out/efg-second-far-$l-$seed.txt"
  done; done
} | xargs -P "${JOBS:-4}" -L1 bash -c './nuclear $0 $1 $2 $3 $4 $5 > $6'
