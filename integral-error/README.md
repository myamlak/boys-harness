# Which errors of the Boys function reach a molecular integral

A Coulomb integral over Gaussian functions combines many orders n of the Boys
function F_n(x). These programs measure how errors of single orders act on the
integral. They compare the Boys function values of libcint 6.2.0, Libint2
2.13.1 and boys v5.5.0 with exact values.

Two quantities decide the error of the integral: the relative error of the
highest order, and the relative mismatch of neighbouring orders, which is the
amount by which the values violate 2x F_n = (2n-1) F_(n-1) - exp(-x).

## Programs

| file | what it does |
| --- | --- |
| `integral_error.cpp` | errors of single orders, their mismatch, the error of Hermite integrals and the bound on it |
| `integrals.cpp` | two-electron integrals over four shells of benzene, inexact only in the Boys function |
| `nuclear.cpp` | nuclear attraction and electric field gradient integrals, in the same way |
| `check_nuclear.py` | compares the exact integrals of `nuclear.cpp` with PySCF |
| `working_precision.cpp`, `integrals_working_precision.cpp` | every step in single or in double precision |
| `formulas.py` | the identity for the error, the factors and the limits for leaving out the exponential, with mpmath |
| `truncated_legendre.py` | exact proof of the inequality behind the bound for L up to 100 |
| `theory.py` | the largest factor of the highest order, and the largest effect of the mismatches |
| `libint2_table.py` | writes the coefficient table of Libint2 as raw doubles |
| `codes.hpp` | the ways of computing the Boys function, and the reference |

## Results (folder `out`)

| files | made by |
| --- | --- |
| `wide-L.txt`, `near-L.txt` | `run_errors.sh`, arguments up to 60 and up to 11.9 |
| `eri-near-*`, `eri-far-*` | `run_integrals.sh`, arguments below 11.9 and from 31 to 60. The number after the range is l, the last one the seed |
| `efg-near-*`, `efg-far-*` | `run_nuclear.sh` |
| `*-mid-*`, `*-limit-*` | `run_more.sh`, arguments from 11.9 to 31 and from 28.98934 to 31 |
| `working-*`, `eri-working-*` | `run_working.sh` |
| `formulas-*.txt`, `factors-L.txt` | `formulas.py NAME`, `theory.py L` |
| `check-nuclear.txt` | `check_nuclear.py` |

The row `boys-no-exponential` is the asymptotic formula used from x = 31 on, in
the `limit` files from 28.98934 on. Its results in the `mid` files cover only
arguments above 28.98934.

## Run

x86-64 Linux with AVX2, GCC 13 or later, Python with mpmath and numpy.

    pip download --no-deps --only-binary=:all: --platform manylinux2014_x86_64 pyscf==2.15.1
    unzip pyscf-*.whl -d wheel
    export LIBCINT_SO=$PWD/wheel/pyscf/lib/deps/lib/libcint.so
    python3 libint2_table.py <libint 2.13.1>/include/libint2/boys_cheb7_v2.h table.bin
    export LIBINT2_TABLE=$PWD/table.bin
    export BOYS=<boys v5.5.0>
    for p in integral_error integrals nuclear working_precision integrals_working_precision; do
      g++ -std=gnu++20 -O3 -mavx2 -ffp-contract=off -I$BOYS/include $p.cpp $BOYS/src/boys_defaults.cpp -o $p -lquadmath -ldl
    done
    ./run_errors.sh; ./run_integrals.sh; ./run_nuclear.sh; ./run_more.sh; ./run_working.sh

The runs use four processes at a time (`JOBS`). `table.bin` has the
SHA-256 `da7d64541d8563f113303c1649842d4970b7350c5b268b80fe61725023f57c94`.
