#!/bin/bash
# every step in single or double precision: Hermite integrals and complete two-electron integrals
mkdir -p out
{ for L in 4 8 12 16; do echo "working_precision $L 100000 out/working-$L.txt"; done
  echo "integrals_working_precision 2 20000 1 60 out/eri-working-2.txt"
  echo "integrals_working_precision 3 4000 1 60 out/eri-working-3.txt"
  echo "integrals_working_precision 4 500 1 60 out/eri-working-4.txt"
} | xargs -P "${JOBS:-4}" -L1 bash -c 'n=$#; f="${@:n:1}"; ./"$0" "${@:1:n-1}" > "$f"'
