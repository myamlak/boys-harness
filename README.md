# Boys-function measurement harnesses

This repository is the code-and-data deposit behind the measurement studies of the
Boys-function library ([myamlak/boys](https://github.com/myamlak/boys)): the
harnesses, inputs and recorded outputs of a set of campaigns, kept together so
that every reported number can be traced to a record and, where the deposit
carries enough, reproduced or verified.

It is a deposit of records rather than one current harness. Each record names
the kernel revision it was measured at in its provenance; an earlier revision
named there is that record's history, not a current reference.

## Start here

- **`REPRODUCTION-MANIFEST.md`** — the map of the deposit. For every campaign
  study it names the records, the commands that reproduce or verify them, the
  environments they were measured in, and what the deposit does not carry.
  Read it first.
- **`NEUTRAL-RECORDS.md`** — neutral copies of records whose originals carry
  historical internal names. The copies change only prose and descriptive
  fields; every measured value, table row and digest is identical, and the
  copies are the citation targets.
- **`VERSION`** — the harness release identifier named by the current tag.

## The campaigns

| Folder | What it measures |
| --- | --- |
| `amplification-sweeps/` | How the error of the Boys recurrence grows with order: the product-amplification and amplification-form sweeps, their analysis, and the interval/enclosure record. |
| `coefficient-count-sweep/` | The smallest stored coefficient count each fit family needs, with a stability pass and a 60-digit evaluation control. |
| `composition-audit/` | How per-axis accuracy figures compose under a joint call: a full-factorial six-axis, four-lane design measured against 60-digit references, and a second fractional-design instance. |
| `apriori-bound/` | The a priori rounding bound and its four-build validation against the composition cube. |
| `accuracy-claim-audit/` | Documented accuracy claims of two external libraries (Boost.Math 1.92.0 and crlibm 1.0beta5) measured against independent references, and the libint2 accuracy comparison. |
| `boys-crossover/` | The route-comparison study's exact-tag replays at boys v5.3.1 and v5.3.2 and the two reconstructed input lists. |
| `chemistry-bridge/` | The integral-engine bridge: the same host tensor built through two Boys evaluation routes, compared at the floating-point contract and in total energy. |
| `option-errors/` | Whether the errors of accuracy options add up: all combinations of the options of two compilers, two sparse solvers, a quantum chemistry program and boys v5.5.0. |
| `boys-function-timings/` | Times and errors of boys 6.0.1 and of seven other implementations of the Boys function, on two processors and one graphics processor. |
| `boys-function-comparison/` | The programs of this comparison, also for the errors of complete integrals. They download the other implementations from their own repositories. |
| `step-errors/` | Bounds and measured errors for all combinations of options from the errors of the calculation steps, for boys 6.0.3, the solver MUMPS and molecular energies with PySCF. |
| `fit-lengths/` | Minimal polynomial and quotient lengths of Boys-function fits with proved bounds, and proof data at one published interval. |

Each campaign folder has its own README with build and run commands. For each
record those READMEs say whether the deposit regenerates it, only verifies it,
or cannot reproduce it, and the manifest's table collects the limitations.

## Requirements

- A C++23 compiler and CMake 3.20 or newer for the C++ harnesses.
- The Boys source, checked out beside this repository or named by the
  environment or CMake option the campaign README states (`BOYS_SOURCE`,
  `BOYS_TREE`, `-DBOYS_SOURCE_DIR`).
- Python 3.10 or newer with `mpmath`.
- Some campaigns need external material as well: the Boost.Math 1.92.0 sources
  and documentation and crlibm 1.0beta5 with MPFR 4.2.2 for the accuracy-claim
  audit; a libint2 2.13.1 install with g++ 15.2 on Linux or WSL for the libint2
  comparison; and claimgate 0.1.0 (tag `v0.1.0`) with a C++17 compiler for the
  second-instance record.

## Record conventions

- **Provenance.** Each record's own `provenance.json` names the kernel revision
  it was measured at (for example boys v5.0.0, v5.1.1, v5.2.5, v5.2.6, v5.3.1
  or v5.3.2). The current kernel lives at
  <https://github.com/myamlak/boys>.
- **Line endings.** Recorded SHA-256 values are of the bytes the measurement
  machine read. Several deposited CSVs were committed with LF line endings
  while the measurement tree carried CRLF, so a fresh clone's copy of one can
  hash differently while parsing identically; value checks parse the files,
  and digest checks use the record's own `digests.txt`.
- **Neutral copies.** Originals that carry a historical internal name have a
  neutral copy under the tree's `neutral/` directory; see
  `NEUTRAL-RECORDS.md` for the list.

## Licence

BSD-3-Clause — see `LICENSE`.
