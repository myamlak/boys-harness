#!/bin/bash
# all runs of integrals for the paper: arguments below 11.9 and from 31 to 60
mkdir -p out
{ for s in 1 2 3 4 5 6; do echo "4 500 $s 0 11.8998 out/eri-near-4-$s.txt"; echo "4 250 $s 31 60 out/eri-far-4-$s.txt"; done
  for s in 1 2 3 4; do echo "3 2000 $s 0 11.8998 out/eri-near-3-$s.txt"; echo "3 1000 $s 31 60 out/eri-far-3-$s.txt"; done
  for s in 1 2; do echo "2 12000 $s 0 11.8998 out/eri-near-2-$s.txt"; echo "2 8000 $s 31 60 out/eri-far-2-$s.txt"; done
} | xargs -P "${JOBS:-4}" -L1 bash -c './integrals $0 $1 $2 $3 $4 > $5'
