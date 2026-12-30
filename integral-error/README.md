# Which errors of the Boys function reach a molecular integral

A Coulomb integral over Gaussian functions combines many orders n of the Boys
function F_n(x). These programs measure how errors of single orders act on the
integral. They compare the Boys function values of libcint 6.2.0, Libint2
2.13.1 and boys v6.1.0 with exact values.

Two quantities decide the error of the integral: the relative error of the
highest order, and the relative mismatch of neighbouring orders, which is the
amount by which the values violate 2x F_n = (2n-1) F_(n-1) - exp(-x).

## Programs

| file | what it does |
| --- | --- |
| `integral_error.cpp` | errors of single orders, their mismatch, the error of Hermite integrals and the bound on it |
| `integrals.cpp` | two-electron integrals over four shells of benzene, inexact only in the Boys function |
| `nuclear.cpp` | nuclear attraction integrals, electric field gradients (without the trace) and their second derivatives, in the same way |
| `check_nuclear.py` | compares the exact integrals of `nuclear.cpp` with PySCF |
| `energy.cpp`, `energy.py` | changes of integrals, of Hartree-Fock and MP2 energies and of electric field gradients of benzene when the exponential is left out |
| `fitting.py` | the same with density fitting |
| `working_precision.cpp`, `integrals_working_precision.cpp`, `nuclear_working_precision.cpp` | every step in single or in double precision |
| `hermite_forms.hpp` | the two forms of the Hermite integrals for these programs |
| `formulas.py` | the identity for the error, the factors and the limits for leaving out the exponential, with mpmath |
| `truncated_legendre.py` | exact check of the inequality behind the bound for L up to 100 |
| `theory.py` | the largest factor of the highest order, and the largest effect of the mismatches |
| `libint2_table.py` | writes the coefficient table of Libint2 as raw doubles |
| `codes.hpp` | the ways of computing the Boys function, and the reference |

## Results (folder `out`)

| files | made by |
| --- | --- |
| `wide-L.txt`, `near-L.txt` | `run_errors.sh`, arguments up to 60 and up to 11.9 |
| `eri-near-*`, `eri-far-*` | `run_integrals.sh`, arguments below 11.9 and from 31 to 60. The number after the range is l, the last one the seed |
| `efg-near-*`, `efg-far-*` | `run_nuclear.sh`, electric field gradients |
| `efg-second-near-*`, `efg-second-far-*` | `run_nuclear.sh`, second derivatives of electric field gradients. The last number is the seed |
| `*-mid-*`, `*-limit-*` | `run_more.sh`, arguments from 11.9 to 31 and from 28.98934 to 31 |
| `*-limit10.txt`, `*-limit40.txt` | `run_screening.sh`, f shells with other limits for leaving out negligible charge distributions |
| `working-*`, `eri-working-*`, `efg-working-*` | `run_working.sh`. The last number of `efg-working-*` is the number of derivatives |
| `formulas-*.txt`, `factors-L.txt` | `formulas.py NAME`, `theory.py L` |
| `check-nuclear.txt` | `check_nuclear.py` |
| `energy-*`, `fitting-*`, `check-energy.txt`, `check-fitting.txt` | `run_energy.sh`. The last part of the name is the argument above which the exponential is left out |

The results have three rows for boys: `boys-function-table` is the default, `boys-recurrence` computes the highest order
from a fit and the lower ones from it, and `boys-separate-fits` has a fit for every order.

The row `no-exponential` is the asymptotic formula, used here from x = 31 on, in
the `*-limit-*` files from 28.98934 on. Its results in the `mid` files cover only
arguments above 28.98934. boys itself uses this formula only from x = 106 on, where the exponential is negligible.

`integrals` and `nuclear` also print two factors for the complete integrals. The error of an integral, relative to the
largest one of its combination of shells, is at most the highest-order factor times the relative error of the highest
order plus the mismatch factor times the largest relative mismatch.

## Run

x86-64 Linux with AVX2, GCC 13 or later, Python with mpmath and numpy.
The energies also need PySCF 2.15.1 and SciPy.

    pip download --no-deps --only-binary=:all: --platform manylinux2014_x86_64 pyscf==2.15.1
    unzip pyscf-*.whl -d wheel
    export LIBCINT_SO=$PWD/wheel/pyscf/lib/deps/lib/libcint.so
    python3 libint2_table.py <libint 2.13.1>/include/libint2/boys_cheb7_v2.h table.bin
    export LIBINT2_TABLE=$PWD/table.bin
    export BOYS=<boys v6.1.0>
    for p in integral_error integrals nuclear working_precision integrals_working_precision nuclear_working_precision; do
      g++ -std=gnu++20 -O3 -mavx2 -mfma -ffp-contract=off -I$BOYS/include $p.cpp -o $p -lquadmath -ldl
    done
    g++ -std=c++20 -O3 -mavx2 -mfma -fopenmp -shared -fPIC energy.cpp -o libenergy.so
    ./run_errors.sh; ./run_integrals.sh; ./run_nuclear.sh; ./run_more.sh; ./run_screening.sh; ./run_working.sh; ./run_energy.sh

The runs use four processes at a time (`JOBS`). `run_energy.sh` takes about 15 minutes on four cores. Its
energy changes are below 2e-12 hartree. They are numerical noise and differ from run to run, while the changes of
the integrals do not. `table.bin` has the
SHA-256 `da7d64541d8563f113303c1649842d4970b7350c5b268b80fe61725023f57c94`.
