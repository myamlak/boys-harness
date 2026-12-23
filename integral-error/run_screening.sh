#!/bin/bash
# f shells with other limits for leaving out negligible charge distributions: exp(-10) and exp(-40) in place of exp(-20)
mkdir -p out
{ for k in 10 40; do for s in 1 2 3 4; do
    echo "./integrals 3 2000 $s 0 11.8998 $k out/eri-near-3-$s-limit$k.txt"; echo "./integrals 3 1000 $s 31 60 $k out/eri-far-3-$s-limit$k.txt"
    echo "./nuclear 3 4 12500 $s 0 11.8998 $k out/efg-second-near-3-$s-limit$k.txt"; echo "./nuclear 3 4 12500 $s 31 60 $k out/efg-second-far-3-$s-limit$k.txt"; done
    echo "./nuclear 3 2 50000 1 0 11.8998 $k out/efg-near-3-limit$k.txt"; echo "./nuclear 3 2 50000 1 31 60 $k out/efg-far-3-limit$k.txt"; done
} | xargs -P "${JOBS:-4}" -L1 bash -c 'n=$#; f="${@:n:1}"; "$0" "${@:1:n-1}" > "$f"'
