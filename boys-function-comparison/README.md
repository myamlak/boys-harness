# Comparison of libraries for the Boys function

`compare_libraries.py` compares the speed and the accuracy of [boys](https://github.com/myamlak/boys) with those of other
implementations on the local machine. It downloads the others into a folder of their own, compiles all of them with
the same compiler options, and measures them in the same loops. `../boys-function-timings/` has results that were measured
with these programs.

| File | Content |
| --- | --- |
| `compare_libraries.py`, `sources/` | the comparison, on a CPU and on a CUDA device |
| `price_of_accuracy.cpp`, `fewer_corrections.hpp`, `rough.hpp` | the time that the default of boys needs, compared with less accurate sums |
| `complete_integrals/` | the errors that the implementations cause in complete integrals over f functions |
| `measure.py` | makes all measurements of `../boys-function-timings/laptop/` in one run |

The author of boys wrote these programs. Comments on the setup, and better ways to call one of the other libraries, are
welcome as an issue.

## Usage

The script needs Linux or WSL on x86-64, Python 3, git, GCC, and the repository of boys, version 6.0.1 or newer:

```
git clone --branch v6.1.0 https://github.com/myamlak/boys.git ~/boys
python3 compare_libraries.py --boys ~/boys --into ~/comparison
```

The first run takes about ten minutes, most of it for compiling, which needs up to 2.5 GB of memory for each file
(`--jobs 2` compiles two at a time). No other program should run during the measurement. The folder `~/comparison` then has

| File | Content |
| --- | --- |
| `report.md` | tables of the times and errors, with the machine, the compiler and the versions |
| `times.csv` | one line for each time |
| `errors.csv` | one line for each error |
| `integrals.csv` | the errors in integrals, on the CPU |

On a CUDA device:

```
python3 compare_libraries.py --boys ~/boys --into ~/comparison --cuda --nvcc /usr/local/cuda/bin/nvcc
```

This writes `report-cuda.md`, `times-cuda.csv` and `errors-cuda.csv` into the same folder.

The first tables of a report are for the calls of a real calculation: the electron repulsion integrals of a water dimer in
the basis set cc-pV5Z, with their orders and arguments in the proportions in which they occur. `tools/molecule_calls.py` of
boys writes them. On the CPU they are measured twice: quartet by quartet, as in a program that computes one integral after
the other, and with 64 arguments of the same order together. On a CUDA device, the arguments of one order are computed
together, and the line *all calls* adds up the orders in their proportions. The errors are reported there for the ranges
of x only.

## All measurements in one run

```
python3 measure.py ~/boys --quick      # a trial with short times
python3 measure.py ~/boys
```

The second command measures for about 30 minutes and compiles before that, which can take as long. The results go into
`boys-measurements-6.1.0/` beside the checkout, with the version of boys in the name. A laptop should be connected to its power supply, and no other program should run.

| Step | What |
| --- | --- |
| 1 | the calls of the electron repulsion integrals of a water dimer (cc-pV5Z) and of benzene (cc-pVDZ), written by `tools/molecule_calls.py` of boys |
| 2 | boys and the other implementations with these calls, and for seven highest orders in three ranges of x |
| 3 | all options of boys, with the option probe |
| 4 | the default of boys and shorter sums |
| 5 | on the CUDA device: the options in a kernel whose highest order is known to the compiler |

`--only cpu` leaves the CUDA device out, `--nvcc PATH` names the compiler for it, and `--cpu N` chooses the processor core. It
also needs CMake 3.25 and `taskset`.

## Errors in complete integrals

```
complete_integrals/run.sh ~/boys ~/comparison
```

`run.sh` computes electron repulsion integrals and second derivatives of electric field gradients over f functions of a
benzene molecule, in three ranges of x, once with the values of each implementation and once with exact values. It needs the
folder that `compare_libraries.py` made (`--into`, or `boys-measurements/compare` of `measure.py`), GCC and libquadmath,
and takes less than a minute. The results go into `complete_integrals/out/`, which git ignores. `../boys-function-timings/integrals/`
has the results of the author.

## Libraries and methods

| Name in the report | What it is | Highest order |
| --- | --- | --- |
| boys, … | boys: the function table, and the fits with the default settings. From version 6.1.0 on, on CUDA devices also the function table with its other settings: the fine grid, rows for large x, and both | 32 |
| FABO | [FABO](https://github.com/LXYan2333/fabo) ([Yan, Wu, Su, 2026](https://arxiv.org/abs/2611.32943)), on the CPU and on CUDA devices | 24 |
| Vikhamar-Sandberg | the method of Vikhamar-Sandberg and Repisky, [J. Chem. Phys. 164, 154111 (2026)](https://doi.org/10.1063/5.0316073), as written by the authors of FABO | 24 on the CPU, 12 on CUDA |
| Laikov | the method of Laikov, [J. Chem. Phys. 163, 024104 (2025)](https://doi.org/10.1063/5.0275063), as written by the authors of FABO | 24 |
| Libint 2, Libint 2 Taylor | the two evaluators of [Libint](https://github.com/evaleev/libint); the first is its default | 32 |
| libcint | the function `gamma_inc_like` of [libcint](https://github.com/sunqm/libcint) ([Sun, 2015](https://doi.org/10.1002/jcc.23981)) | 32 |
| LibintX | the Chebyshev interpolation of [LibintX](https://github.com/ValeevGroup/LibintX) ([Asadchev, Valeev, 2024](https://doi.org/10.1063/5.0217001)), on the CPU | 32 |

The versions are fixed at the top of the script, and the report names them. So two runs, months apart, compare the
same programs. To compare a newer version, change the commit there.

## Licenses

The files in this folder are under the BSD 3-Clause license of this repository. They contain no code of the other libraries:
`sources/` has our own adapters, which call the public functions of those libraries. The script downloads the libraries from
their own addresses into the folder of `--into` and builds them only there. They keep their own licenses:

| Library | License |
| --- | --- |
| [FABO](https://github.com/LXYan2333/fabo) | MPL-2.0 or LGPL-3.0-only |
| [Highway](https://github.com/google/highway) | Apache-2.0 or BSD-3-Clause |
| [Libint 2](https://github.com/evaleev/libint) | LGPL-3.0 for the library and GPL-3.0 for its compiler |
| [libcint](https://github.com/sunqm/libcint) | Apache-2.0 |
| [LibintX](https://github.com/ValeevGroup/LibintX) | LGPL-3.0 |
| [Eigen](https://gitlab.com/libeigen/eigen) | MPL-2.0, with some files under other free licenses |

The versions of the methods of Vikhamar-Sandberg and Repisky and of Laikov come with FABO. They are adaptations by the authors of
FABO of material that the authors of the methods published under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and FABO's license does not replace that one:

- R. Vikhamar-Sandberg and M. Repisky: [benchmark code](https://doi.org/10.60893/figshare.jcp.31890538.v1) and
  [coefficients](https://doi.org/10.60893/figshare.jcp.31890535.v1)
- D. N. Laikov: [computer codes](https://doi.org/10.60893/figshare.jcp.29287937.v1)

The compiled program and the downloaded sources do not belong into this repository. Whoever shares them has to meet the terms
of all these licenses. The reports and tables have no such conditions.

## Settings

| Setting | Option |
| --- | --- |
| other highest orders | `--orders 0,4,12` |
| other x | `--x 0-20,20-200` |
| only some libraries | `--libraries fabo,libint2` |
| more reliable times | `--seconds 600`, and `--cpu 2` to stay on one core |
| CPU: other numbers of x in one call | `--count 64` |
| CPU: a program that needs the caches for other data | `--other-data 2048` reads 2 MB between groups of 64 arguments, in the calls of a file only; `--other-data-every 1` reads them before every call |
| CUDA: a kernel that needs the cache for other data | `--other-data 512`: in the calls of a file, every thread also reads four numbers at places all over 512 KiB |
| the calls of another molecule or program | `--calls-file calls.txt`, on the CPU also several times for several files |
| CPU: another compiler, other options | `--cxx g++-14 --cc gcc-14 --flags "-O3 -march=x86-64-v3 -maes -mpclmul"` |
| CUDA: another compiler, other options | `--nvcc /path/to/nvcc --cuda-flags=-arch=sm_90` |

A file of calls has a line `order x` for each argument and an empty line after each call. All arguments of a call have the
same order. FABO needs the instructions of `-maes -mpclmul` on the CPU, which `-march=native` includes on processors
that have them. `--help` lists all options.

## Adding a library or a method

Write a type as in [User-defined methods](https://github.com/myamlak/boys/blob/main/docs/your-own-method.md) of boys that
calls the other library, and name its header:

```cpp
// other_library.hpp, after the lines that include boys/own_method.hpp and the header of the other library
struct Mine {
    static constexpr const char* kName = "other library";

    static void AllOrders(int nmax, double x, double* out) noexcept {
        other_library_boys(out, x, nmax);
    }
};
```

```
python3 compare_libraries.py --boys ~/boys --into ~/comparison --mine other_library.hpp \
    --flags "-O3 -march=native -I/opt/other/include" --link "-L/opt/other/lib -lother"
```

If the other library has a call for many x, add it as `AllN`, and calls for one order as `Single` and `FixedN`. What is
missing is made from `AllOrders`, with a loop over the x, and the report marks those times with a star. If it ends
below order 32, say so with `static constexpr int kHighestOrder = 24;`, and it is left out above. With `--cuda` the
type needs `DeviceAllOrders`, and `DeviceValues` for its tables.

A type with another name than `Mine` is given as `--mine other_library.hpp:TheName`. The files in `sources/` are
examples. `libcint.hpp` is the shortest one.

## Interpreting the report

- **A time is for one x**, with all the orders that the call computes. It is the shortest of many runs, which take
  turns, so that a change of the clock speed meets all methods. The report says by how much two separate sets of these
  runs differ. Smaller differences between methods mean nothing.
- **Compare the calls that the application makes.** A method can be the fastest for many x at once and slow for a single
  one, or the other way round.
- **Compare errors together with times.** boys promises a small *relative* error for every order. Some of the others
  promise a small *absolute* error, which is less work, and lose digits where F_n(x) is small: at high orders and large
  x. The report shows both errors, and the errors in integrals of L derivatives, where a loss of digits has its effect.
- **LibintX** has one table for the orders 0 to 8 and one for all orders, and the calls of a file use the second one.
- **libcint** computes order 1 with a division by x, so its error has no limit as x goes to 0. The calls of a molecule
  contain x of about 1e-30, which come from rounding. libcint itself treats small x separately before it calls this
  function.
- **All methods are compiled into the loop** where their authors allow it. The orders are known when compiling, except in
  the tables for the calls of a molecule or a program on the CPU.
- **The times are not those of a complete program.** There, the integrals around the Boys function also need the caches.
  `--other-data` shows how the times and the order of the methods change then.
