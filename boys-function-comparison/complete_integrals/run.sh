#!/bin/bash
# The errors of complete integrals over f functions, for three ranges of x. Writes one file for each run into out/.
#
#     run.sh BOYS COMPARISON
#
# BOYS is the repository of boys, and COMPARISON the folder of an earlier run of ../compare_libraries.py (--into),
# which has the sources of the other implementations.
set -e
boys=$(realpath "$1")
made=$(realpath "$2")
cd "$(dirname "$0")"
mkdir -p out

flags="-std=gnu++20 -O3 -march=native -DNDEBUG -DHWY_COMPILE_ONLY_STATIC -I$boys/include -I$made/made/include"
for folder in fabo/include fabo highway fabo/benchmark/ports/cpu libint2/include eigen; do
    flags="$flags -isystem$made/sources/$folder"
done
g++ $flags electron_repulsion.cpp -o out/electron_repulsion -lquadmath -lmvec -lm &
g++ $flags field_gradients.cpp -o out/field_gradients -lquadmath -lmvec -lm
wait $!

for range in "0 32" "32 106" "106 200"; do
    set -- $range
    out/electron_repulsion 3 250 1 $1 $2 > "out/electron-repulsion-$1-$2.txt" &
    out/field_gradients 3 1000 1 $1 $2 > "out/field-gradient-second-derivatives-$1-$2.txt"
    wait $!
done
