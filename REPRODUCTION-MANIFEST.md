# Reproduction manifest

This file names the commands that repeat or check the results in this repository, and what the
repository does not carry. The times and errors of boys were measured with the current version, v6.1.0.

Every command runs from the root of this repository unless its section names another folder.
boys is checked out beside it:

```sh
git clone https://github.com/myamlak/boys-harness.git
git clone --branch v6.1.0 https://github.com/myamlak/boys.git boys
cd boys-harness
```

Studies of boys 5 are at the tag `fit-lengths-2026-12-28`, with their own manifest.

## Times and errors of implementations

Records: `boys-function-timings/`. Programs: `boys-function-comparison/`. `sha256sum -c SHA256SUMS` in
`boys-function-timings/` checks the files.

```sh
python3 boys-function-comparison/measure.py ../boys
python3 boys-function-comparison/compare_libraries.py --boys ../boys --into ../comparison
bash boys-function-comparison/complete_integrals/run.sh ../boys ../comparison
```

The first command repeats the measurements of `laptop/`. The other two repeat the comparison on the processor and the
errors of complete integrals. `boys-function-timings/README.md` has the settings of the measurements in `server/`. A rerun
gives other times. The errors stay the same, except in the last digits.

## Errors of combined options from calculation steps

Records: `step-errors/` (results only). `sha256sum -c SHA256SUMS` in the folder
checks the files. The boys records are for boys v6.1.0 (v6.0.1 to v6.0.3 give
the same numbers); the bounds follow from `tools/fit_bounds.py` and
`tools/function_table.py` of boys at tag `v6.1.0`. MUMPS 5.6.2 and PySCF 2.15.1
give the solver and molecular-energy records. `step-errors/README.md` describes
the files.

Reproduced and re-serialised:

- Delivered as measured: the result files are the recorded outputs. The boys
  measured errors are summaries over the 26,038 arguments described in the
  article and Supplement; the deposit carries the argument list but not the
  measurement program or the seed. The timing values quoted in the
  article and the random sample of Fig. 3 are not deposited.
  The bounds can be checked with the two boys programs at tag `v6.1.0`.

Missing artifacts:

- The programs that generated the records, the seed of the boys measured
  errors, and the timing logs: results only are deposited.

## Minimal fit lengths

Records: `fit-lengths/` (results only). `sha256sum -c SHA256SUMS` in the folder checks the
files. The records give the shortest polynomial and quotient fits in the construction of
`tools/fits.py` at boys v6.0.3 (v6.1.0 has the same fits and tools), their proved bounds and the failing one-shorter candidates,
with the scan locating the orders and intervals that set the length. `published-interval/`
holds the certificates at the interval [11.90,28.99] for absolute error 5e-14 of an
earlier study. `fit-lengths/README.md` describes the files.

## Errors in molecular integrals

Records: `integral-error/out/`. `sha256sum -c SHA256SUMS` in the folder checks the files, and its README has the
commands. A rerun of `run_errors.sh`, `run_integrals.sh`, `run_nuclear.sh`, `run_more.sh` and `run_screening.sh` gives the same
files on processors with fused multiply-add. The runs in single and double precision (`run_working.sh`) and those of the energies
(`run_energy.sh`) do not use boys.

## Option-error study

Records: `option-errors/out/` (all results, with `out/all.json` collected) and
the test programs and analysis scripts in `option-errors/`. The study runs all
combinations of the accuracy options of GCC and Clang (six flags each),
PARDISO, MUMPS (six and twelve options), PySCF (six) and boys v6.1.0 (seven), and
compares the true errors with the sums of the errors measured one option at a
time.

Commands, from `option-errors`:

```sh
python3 collect.py out
python3 tables.py out/all.json /tmp
python3 solver/least.py out/all.json
python3 example/smooth.py
```

The full campaign commands are in `option-errors/README.md`. Requirements:
Python 3 with numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1, matplotlib 3.11.2,
pyscf 2.15.1, pypardiso 0.4.7, mkl 2026.3.0 and pyamg 5.4.1; gcc, g++ and
clang; libmumps-seq-dev and libopenblas-dev; and the musl 1.2.4 and QD 2.3.23
source trees. The four commands above need only numpy, scipy and mpmath with
the deposited `out/` files; `collect.py out` leaves `out/all.json`
byte-identical (`SHA256SUMS` checks clean).

Reproduced and re-serialised:

- Reproduced on the deposit: `collect.py out`, `tables.py`, `solver/least.py`
  and `example/smooth.py` run from the deposited `out/` without changing
  `out/all.json` (SHA-256 identical).
- Delivered as measured: the compiler, solver, chemistry, boys, transfer and
  protective JSON/npz records in `out/` are the measurement-tree runs; the full
  campaigns are not rerun here because they need the external compilers,
  solvers, PySCF and source trees.

Missing artifacts:

- musl 1.2.4 and QD 2.3.23 source trees, SuiteSparse 7.6.1/Matrix Market
  `*.mtx` matrices, SuperLU 6.0.1 `g20.rua`, and the external PARDISO, MUMPS
  and PySCF installations: external inputs named in `option-errors/README.md`;
  the test programs and results are deposited.

## Audit of two libraries

Records: `accuracy-claim-audit/`. The headline numbers follow from the records:

```sh
python3 accuracy-claim-audit/headline_numbers.py
```

The measurements need the sources of Boost.Math 1.92.0 (archive SHA-256
`c4a3b310ddd2472416e091067166b0713be97c63f38c212c484ada022fd296ce`) and crlibm 1.0beta5 (archive SHA-256
`79d626f9515fccdbc724e8b74cbf848331317b1891ef22aaaf6a195e20bbbfe5`), which are not included.
`accuracy-claim-audit/README.md` has the commands.

## Fractional designs

Records: `composition-audit/second-instance/` (the three-axis and four-axis
fractional designs, their full-factorial coefficients, certificates and
claimgate books).

Commands, from `composition-audit/second-instance`:

```sh
bash reproduce.sh
```

The script snapshots the claimgate public tag `v0.1.0` with `git archive`,
builds and tests claimgate, installs it, builds the instance driver against it
and runs both instances. It writes `commands.txt`, `logs/`,
`results/instances.csv` and both `results/*-axis/` directories. The recorded run
had 20 commands and 0 failures; claimgate's `ctest` passed 3/3. Requirements:
Git, CMake 3.20 or newer, a C++17 compiler (MSVC 14.5 in the recorded run), and
the claimgate `v0.1.0` tag in a clone named by `CLAIMGATE_REPO` (default
`../claimgate` beside this repository).

Reproduced and re-serialised:

- Reproduced from the claimgate `v0.1.0` tag: `results/` is byte-identical on
  a fresh run, and `commands.txt` differs only in its date line.
- Delivered as measured: `commands.txt`, `logs/` and `results/` are the
  measurement-tree run; a fresh run regenerates them with the same result
  values and the same relative commands.

Missing artifacts:

- claimgate 0.1.0 itself: external, at its public tag `v0.1.0` (tag object
  `92298bb7ad9623d560fa31d2a9d61e2c04e68a0d`, commit
  `97c4105c21d60f2b0e151fb48edce309630dda6e`); the driver and this record are
  deposited.

Finite-grid versus continuous: the designs are finite two-level factorial
designs; the certificate bounds the joint call at the measured cells. No
continuum statement is made.
