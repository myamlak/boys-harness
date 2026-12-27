# Speed and errors of implementations of the Boys function

Measured times and errors of [boys](https://github.com/myamlak/boys) 6.0.1, with all its options (the calculations of 6.0.2 are the same), and of seven other
implementations: FABO, Libint (two methods), libcint, LibintX, and the methods of Vikhamar-Sandberg and Repisky and of Laikov
as written by the authors of FABO. The programs of the comparison are in `../boys-function-comparison/`, and
`laptop/report.md` names the exact versions.

All times are nanoseconds for one argument x with all the orders that the call computes. `SHA256SUMS` lists the files, and
`sha256sum -c SHA256SUMS` checks them.

## Machines

| Folder | Machine | Compilers |
| --- | --- | --- |
| `laptop/` | Intel Core i7-9850H (AVX2) and NVIDIA Quadro T1000, Linux in WSL2 | GCC 15.2, CUDA 13.3 |
| `server/` | one core of an Intel Xeon with 2.1 or 2.3 GHz in a virtual machine | GCC 13.3, Clang 18.1 |

## laptop

| File | Content |
| --- | --- |
| `machine.txt` | processor, device, compilers and the commit of boys. Its calculations are those of version 6.0.1 |
| `calls-*.txt.gz` | the calls: the highest order and x of each argument, with an empty line after each call. They belong to the electron repulsion integrals of a water dimer with cc-pV5Z and of benzene with cc-pVDZ, one shell quartet after another (`quartets`) or 64 arguments of one order together (`collected`) |
| `report.md`, `times.csv`, `errors.csv`, `integrals.csv` | all implementations on the CPU: for these calls, and for seven highest orders in three ranges of x |
| `report-cuda.md`, `times-cuda.csv`, `errors-cuda.csv` | the same on the GPU, where three of them run |
| `probe-cpu-*`, `probe-gpu-*` | all options of boys in every kind of call: for evenly spread arguments (`even`), with 2 MB of other data between the calls (`even-busy`), and for the calls above. During `probe-cpu-even-busy` the times changed by up to 15 percent |
| `price.txt` | the default of boys and sums with fewer corrections. First column: the shortest time of all runs; second column: the median of all runs |
| `gpu-order-known.txt` | the options of boys in a kernel with the highest order known to the compiler, measured by `tests/accuracy_cuda.cu` of boys with version 6.0.0, which has the same code for the GPU |

## server

| File | Content |
| --- | --- |
| `molecules-1.csv` to `molecules-3.csv`, `molecules-errors.csv` | all implementations with the calls of `laptop/`, three runs with AVX-512 |
| `molecules-aligned.csv`, `molecules-unaligned.csv` | the same with two other builds: functions and loops aligned to 64 bytes, and without alignment |
| `molecules-busy-1.csv` to `molecules-busy-3.csv` | the same calls with 2 MB of other data read before each group of 64 arguments (`--other-data 2048`), three runs with AVX-512 |
| `molecules-warm-1.csv` to `molecules-warm-3.csv` | the same program without other data, run in turn with the former |
| `molecules-busy-each-*.csv` | the first 5000 quartets of the water dimer, with 32, 256 or 2048 KiB of other data read before every quartet (`--other-data 32 --other-data-every 1`), three runs each |
| `price-1.txt` to `price-3.txt` | as `price.txt`, with AVX-512 |
| `price-rough-1.txt` to `price-rough-3.txt` | the same with AVX2, and with the method `rough.hpp` |
| `times-*.csv`, `errors-*.csv` | all implementations for seven highest orders in three ranges of x, three runs with AVX-512, with AVX2, and with Clang. The rows with order -1 are for calls of the water dimer: from another random choice of shell quartets (`one`, `many`), and recorded in Libint (`libint_one`, `libint_many`) |
| `probe-*.csv` | all options of boys, three runs each |

## errors and integrals

| File | Content |
| --- | --- |
| `errors/orders-0-to-16.csv` | the largest relative error of the orders 0 to 16, for x in intervals of width 0.5 |
| `integrals/hermite-*.csv` | the largest errors that the values cause in Hermite integrals with 4 to 16 derivatives |
| `integrals/electron-repulsion-*`, `integrals/field-gradient-*` | errors of complete integrals over f functions, for three ranges of x |

`../boys-function-comparison/complete_integrals/run.sh` computes the complete integrals.

A rerun gives other times. The errors do not depend on the machine, except in the last digits.
