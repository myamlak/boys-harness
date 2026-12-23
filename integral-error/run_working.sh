#!/bin/bash
# every step in single or double precision: Hermite integrals, two-electron integrals, electric field gradients and
# their second derivatives
mkdir -p out
{ for L in 4 8 12 16; do echo "working_precision $L 100000 out/working-$L.txt"; done
  echo "integrals_working_precision 2 20000 1 60 out/eri-working-2.txt"
  echo "integrals_working_precision 3 4000 1 60 out/eri-working-3.txt"
  echo "integrals_working_precision 4 500 1 60 out/eri-working-4.txt"
  for derivatives in 2 4; do
    echo "nuclear_working_precision 2 $derivatives 20000 1 60 out/efg-working-2-$derivatives.txt"
    echo "nuclear_working_precision 3 $derivatives 10000 1 60 out/efg-working-3-$derivatives.txt"
    echo "nuclear_working_precision 4 $derivatives 3000 1 60 out/efg-working-4-$derivatives.txt"
  done
} | xargs -P "${JOBS:-4}" -L1 bash -c 'n=$#; f="${@:n:1}"; ./"$0" "${@:1:n-1}" > "$f"'
