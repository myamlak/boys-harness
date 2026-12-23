#!/bin/bash
# runs between the two ranges of the tables, and just above the published limit 28.98934
mkdir -p out
{ for s in 1 2 3 4; do echo "./integrals 4 250 $s 11.8998 31 out/eri-mid-4-$s.txt"; echo "./integrals 4 250 $s 28.98934 31 out/eri-limit-4-$s.txt"; done
  for s in 1 2; do echo "./integrals 3 1000 $s 11.8998 31 out/eri-mid-3-$s.txt"; echo "./integrals 3 1000 $s 28.98934 31 out/eri-limit-3-$s.txt"; done
  echo "./integrals 2 8000 1 11.8998 31 out/eri-mid-2-1.txt"; echo "./integrals 2 8000 1 28.98934 31 out/eri-limit-2-1.txt"
  for l in 4 3 2; do echo "./nuclear $l 2 50000 1 11.8998 31 out/efg-mid-$l.txt"; echo "./nuclear $l 2 50000 1 28.98934 31 out/efg-limit-$l.txt"
    echo "./nuclear $l 4 12500 1 11.8998 31 out/efg-second-mid-$l-1.txt"; echo "./nuclear $l 4 12500 1 28.98934 31 out/efg-second-limit-$l-1.txt"; done
} | xargs -P "${JOBS:-4}" -L1 bash -c 'n=$#; f="${@:n:1}"; "$0" "${@:1:n-1}" > "$f"'
