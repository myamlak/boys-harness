# Speed and errors of implementations of the Boys function

Measured times and errors of [boys](https://github.com/myamlak/boys) 6.1.0, with all its options, and of seven other
implementations: FABO, Libint (two methods), libcint, LibintX, and the methods of Vikhamar-Sandberg and Repisky and of Laikov
as written by the authors of FABO. The programs of the comparison are in `../boys-function-comparison/`, and
`laptop/report.md` names the exact versions.

All times are nanoseconds for one argument x with all the orders that the call computes. `SHA256SUMS` lists the files, and
`sha256sum -c SHA256SUMS` checks them.

## Machines

| Folder | Machine | Compilers |
| --- | --- | --- |
| `laptop/` | Intel Core i7-9850H (AVX2) and NVIDIA Quadro T1000, Linux in WSL2 | GCC 15.2, CUDA 13.3 |
| `server/` | one core of an Intel Xeon with 2.1 GHz in a virtual machine | GCC 13.3, Clang 18.1 |

## laptop

| File | Content |
| --- | --- |
| `machine.txt` | processor, device, compilers and the commit of boys |
| `calls-*.txt.gz` | the calls: the highest order and x of each argument, with an empty line after each call. They belong to the electron repulsion integrals of a water dimer with cc-pV5Z and of benzene with cc-pVDZ, one shell quartet after another (`quartets`) or 64 arguments of one order together (`collected`) |
| `report.md`, `times.csv`, `errors.csv`, `integrals.csv` | all implementations on the CPU: for these calls, and for seven highest orders in three ranges of x |
| `report-cuda.md`, `times-cuda.csv`, `errors-cuda.csv` | the same on the GPU, where three of them run |
| `probe-cpu-*`, `probe-gpu-*` | all options of boys in every kind of call: for evenly spread arguments (`even`), with 2 MB of other data between the calls (`even-busy`), and for the calls above. During `probe-cpu-even-busy` the times changed by up to 18 percent |
| `price.txt` | the default of boys and sums with fewer corrections. First column: the shortest time of all runs; second column: the median of all runs |
| `gpu-order-known.txt` | the options of boys in a kernel with the highest order known to the compiler: the output of the three programs built from `tests/accuracy_cuda.cu` of boys, one after the other |
| `gpu-6.1.0/` | the function table on the GPU with all its settings, and FABO: times and errors for six highest orders (`orders-*`), times for the calls of the two molecules (`calls-*`), the same while every thread also reads other data (`cache-*`), and times for calls with 0 to 100 percent of large x (`mixed.csv`). `calls.csv` describes the calls, `device-*.txt` and `versions.txt` the device and the versions, and `cuda-tests-6.1.0.txt` has the tests of boys on this device |

## server

| File | Content |
| --- | --- |
| `molecules-1.csv` to `molecules-3.csv`, `molecules-errors.csv` | all implementations with the calls of `laptop/`, three runs with AVX-512 |
| `molecules-other-machine-1.csv` to `molecules-other-machine-3.csv` | the same on another virtual machine with the same type of processor, with boys 6.0.3, see below |
| `molecules-aligned.csv`, `molecules-unaligned.csv` | the same with two other builds: functions and loops aligned to 64 bytes, and without alignment |
| `molecules-busy-1.csv` to `molecules-busy-3.csv` | the same calls with 2 MB of other data read before each group of 64 arguments (`--other-data 2048`), three runs with AVX-512 |
| `molecules-warm-1.csv` to `molecules-warm-3.csv` | the same program without other data, run in turn with the former |
| `molecules-busy-each-*.csv` | the first 5000 quartets of the water dimer, with 32, 256 or 2048 KiB of other data read before every quartet (`--other-data 32 --other-data-every 1`), three runs each |
| `price-1.txt` to `price-3.txt` | as `price.txt`, with AVX-512 |
| `price-rough-1.txt` to `price-rough-3.txt` | the same with AVX2, and with the method `rough.hpp` |
| `times-*.csv`, `errors-*.csv` | all implementations for seven highest orders in three ranges of x, three runs with AVX-512, with AVX2, and with Clang. |
| `probe-*.csv` | all options of boys, three runs each |

`../boys-function-comparison/compare_libraries.py` builds the program of the comparison. Each measurement ran alone, on one core. The
compiler options were `-O3 -march=native` (AVX-512) and `-O3 -march=haswell -maes -mpclmul` (AVX2 and Clang). The probe of boys ran with
`--orders 0-8 --x 0-40 --all --seconds 60`.

Reading from the last cache is slow on this machine: a random read from 16 MB took about 140 ns. This slows down methods with large
tables most. For the calls of the molecules, FABO needs 1.3 to 1.8 times as long as on the other machine (`molecules-other-machine-*`),
and the other methods 0.9 to 1.2 times. The version of boys is not the reason: with 6.0.3, boys and FABO are as fast on this machine
as with 6.1.0, within the variation of the runs. So compare FABO with other methods on both machines and in `laptop/`.

## errors and integrals

| File | Content |
| --- | --- |
| `errors/orders-0-to-16.csv` | the largest relative error of the orders 0 to 16, for x in intervals of width 0.5. The values of boys are for 4096 arguments in each interval |
| `integrals/hermite-*.csv` | the largest errors that the values cause in Hermite integrals with 4 to 16 derivatives |
| `integrals/electron-repulsion-*`, `integrals/field-gradient-*` | errors of complete integrals over f functions, for three ranges of x |

`../boys-function-comparison/complete_integrals/run.sh` computes the complete integrals.

A rerun gives other times. The errors do not depend on the machine, except in the last digits.
