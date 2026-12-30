# Boys-function measurement harnesses

Programs, inputs and results of measurements around the Boys-function library
[boys](https://github.com/myamlak/boys): its speed and errors, those of other
implementations, and the effect of errors and options in programs that use them.

The current version of boys is v6.1.0. The programs here are tested with it, and the
times and errors of boys were measured with it. The bounds in `step-errors/` and the lengths in `fit-lengths/` were
computed with v6.0 and are the same for v6.1.0.

`REPRODUCTION-MANIFEST.md` lists the commands that repeat or check the results.
`VERSION` is the version of this repository.

## Speed and errors of boys

| Folder | Content |
| --- | --- |
| `boys-function-comparison/` | Programs that compare boys with seven other implementations, also in complete integrals. They download the others from their own repositories. |
| `boys-function-timings/` | Times and errors measured with these programs, on two processors and one graphics processor. |
| `fit-lengths/` | Minimal polynomial and quotient lengths of fits with proved bounds, and proof data at one published interval. |
| `step-errors/` | Bounds and measured errors for all combinations of options, from the errors of the calculation steps: boys, the solver MUMPS, and molecular energies with PySCF. |

## Other studies

| Folder | Content |
| --- | --- |
| `integral-error/` | How errors of single orders of the Boys function act on molecular integrals, for libcint, Libint2 and boys. |
| `option-errors/` | Whether the errors of accuracy options add up: two compilers, two sparse solvers, a quantum chemistry program and boys. |
| `accuracy-claim-audit/` | Documented accuracy claims of Boost.Math 1.92.0 and crlibm 1.0beta5, compared with independent references. |
| `composition-audit/second-instance/` | Fractional designs for accuracy bounds of joint calls, checked with claimgate 0.1.0. |

## Studies of boys 5

Earlier studies measured the methods of boys 5.0 to 5.5, which boys 6 replaced. They are not kept on the main branch.
The tag [`fit-lengths-2026-12-28`](https://github.com/myamlak/boys-harness/tree/fit-lengths-2026-12-28) has all of them:

| Folder at the tag | For boys 6 see |
| --- | --- |
| `amplification-sweeps/`, `apriori-bound/`, `boys-crossover/` | the [proved bounds](https://github.com/myamlak/boys/blob/v6.1.0/docs/accuracy.md) of boys, `boys-function-timings/` |
| `coefficient-count-sweep/` | `fit-lengths/` |
| `composition-audit/` | `step-errors/` |
| `accuracy-claim-audit/` (parts about boys) | `boys-function-timings/`, and the tests of boys |
| `chemistry-bridge/` | `boys-function-timings/integrals/` |

## Requirements

- Linux or WSL on x86-64, GCC 13 or newer, git, and CMake 3.25 or newer
- boys, checked out beside this repository
- Python 3.10 or newer; some studies also need mpmath, numpy or PySCF

The README of each folder names what else it needs.

## Licence

BSD-3-Clause, see `LICENSE`.
