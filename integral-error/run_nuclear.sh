#!/bin/bash
# all runs of nuclear for the paper: second derivatives, arguments below 11.9 and from 31 to 60
mkdir -p out
for l in 4 3 2; do
  echo "$l 2 50000 1 0 11.8998 out/efg-near-$l.txt"
  echo "$l 2 50000 1 31 60 out/efg-far-$l.txt"
done | xargs -P "${JOBS:-4}" -L1 bash -c './nuclear $0 $1 $2 $3 $4 $5 > $6'
