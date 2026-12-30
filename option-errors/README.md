# When do the errors of options in numerical software add up?

Every program tested here has options that trade accuracy for speed. The tests run all combinations of six options, of
seven for the library boys, of ten for a second test of GCC, or of twelve for the solver MUMPS, and compare the true errors
with the sum of the errors measured one option at a time, with the sums of other short tests, and with the best sums that
are possible at all. They also test a simpler rule: some options keep their base values and all others are free.

| folder or file | contents |
| --- | --- |
| `compiler/` | flags of GCC and Clang, applied to the functions of musl and to double-double arithmetic (QD) |
| `solver/run.py`, `mumps.c`, `matrices.py` | options of the sparse direct solvers PARDISO and MUMPS |
| `solver/more_matrices.py` | writes the additional systems |
| `solver/procedure.py` | protective options found from short tests, the limit for any numbers, and the optimum (PARDISO) |
| `solver/transfer.py` | whether numbers found with some matrices hold for others, and the same procedure with random settings |
| `solver/keep.py`, `lists.py` | protective options found from short lists alone, without sums |
| `solver/together.py` | one short list of protective options for many matrices, size of the remaining errors, and a final check with random settings |
| `solver/least.py` | the bound that needs the smallest number of runs |
| `chemistry/` | options of PySCF for the energies of small molecules |
| `boys/` | options of the library boys, version 6.1.0 |
| `example/smooth.py` | computed example with smooth options |
| `analyse.py` | the rules: which settings each test runs, the sums, and the number of options that trigger an effect |
| `protective.py` | choice of the protective options, limit and optimum |
| `group.py`, `overestimate.py` | options that act together, treated as one option |
| `collect.py`, `tables.py`, `figure.py` | collect all results in `out/all.json`, and make the tables and the figure |
| `out/` | all results |

In the files, a setting is a string of digits, one for each option. The digit 0 is the base value. The rules are named
`alone`, `both ends` (no other option switched, and all others switched), `pairs+ends` (in addition, one other option
switched), `covering` (every two options take all combinations of their values), `combined` (`pairs+ends` and `covering`
together) and `all`. `pairs` is `pairs+ends` without the setting in which all others are switched. With options of more than
two values, `covering` runs the same settings as `pairs+ends`. The entry `exceeded` is the largest ratio of an error above the
level of rounding to its sum, `ratio` the same with all errors, `path` the smallest constant for which every setting can be
reached by steps that the test has seen, `too large` the 50th, 90th and 100th percentile of the ratio of the sum to the error.
The lists `numberings`, `combined numberings`, `random` and `random, long` hold 500 values of `exceeded` for random orders of the
options and for random settings with as many runs as `pairs+ends` and `combined`.

## Requirements

Linux on x86-64 with fused multiply-add. The results were made on Ubuntu 24.04 with Python 3.13 and

    pip install numpy==2.5.3 scipy==1.18.1 mpmath==1.4.1 matplotlib==3.11.2 pyscf==2.15.1 pypardiso==0.4.7 mkl==2026.3.0 pyamg==5.4.1
    apt install gcc g++ clang libmumps-seq-dev libopenblas-dev

## Run

Compilers. MUSL is the source tree of musl 1.2.4 after `./configure && make obj/include/bits/alltypes.h obj/include/bits/syscall.h obj/src/internal/version.h`,
QD the source tree of QD 2.3.23 after `./configure`.

    python3 compiler/run.py MUSL QD out/gcc.json
    python3 compiler/run.py MUSL QD out/clang.json clang
    MORE=1 python3 compiler/run.py MUSL QD out/gcc-more.json

The last command uses ten flags and builds the codes 1,024 times, which takes about half an hour on four cores. The file
`out/gcc-more-sizes.npz` holds the largest error of every setting.

Linear solvers. MATRICES is a folder with the files `*.mtx` listed in `solver/matrices.py`. They are in the source tree of
SuiteSparse 7.6.1 and at https://sparse.tamu.edu. Names after the output file select matrices, and `ONLY=PARDISO` or
`ONLY=MUMPS` selects one program. The largest matrices take several minutes each.

    KEEP=SOLUTIONS python3 solver/run.py MATRICES out/solver-1.json 494_bus bfwa62 impcol_a

`KEEP` names a folder for all computed solutions, which the next step needs. `TOL` sets another tolerance than 1e-6.

    KEEP=SOLUTIONS python3 solver/procedure.py MATRICES out/protective-first-pardiso.json PARDISO

The additional systems, with the file `EXAMPLE/g20.rua` of SuperLU 6.0.1, are run in the same way and stored as `out/new-*.json` and
`out/protective-new-*.json`:

    python3 solver/more_matrices.py MORE g20.rua

Numbers found with some matrices, applied to others (SOLUTIONS2 holds the solutions of the additional systems):

    python3 solver/transfer.py SOLUTIONS MATRICES SOLUTIONS2 MORE PARDISO out/transfer-pardiso.json

Quantum chemistry. Each molecule takes several minutes.

    OMP_NUM_THREADS=1 python3 chemistry/run.py out/chem-1.json water

Library boys. BOYS is a checkout of boys at version 6.1.0. The program has all 432 settings, and compiling it takes about six minutes.

    g++ -std=c++23 -O2 -mavx2 -mfma -ffp-contract=off -IBOYS/include boys/factorial.cpp -o /tmp/factorial
    python3 boys/run.py /tmp/factorial out/boys.json

Tables and figure:

    python3 overestimate.py out
    python3 collect.py out
    python3 solver/keep.py out/all.json out/keep.json      # some minutes
    python3 solver/together.py out/all.json out/together.json      # two minutes
    python3 tables.py out/all.json FOLDER
    python3 figure.py out/all.json FIGURE.png
    python3 solver/least.py out/all.json
    python3 example/smooth.py

## Notes

- `rajat01` (both programs) and `nnc1374` (PARDISO) are left out of the tables by `collect.py`, because the base setting gives
  no useful solution. `zenios` is structurally singular and is skipped.
- MUMPS gives slightly different results from run to run for the matrix `Pd` in single precision, so this matrix was used with PARDISO
  only. `bayer10`, `c-62` and `xenon1` were also used with PARDISO only, because of their size.
- `unit_square` of PyAMG is singular and is left out of the tables by `collect.py`.
- The option of low-rank compression in MUMPS is not included, because its results change from run to run.
