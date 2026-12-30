# Comparison of libraries for the Boys function

- 2026-12-30, Intel(R) Core(TM) i7-9850H CPU @ 2.60GHz
- g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0, -O3 -march=native
- boys: v6.1.0
- fabo: https://github.com/LXYan2333/fabo, commit 028a6f4e2ac1d5ceb281427af3ab9b232b0c8d75
- highway: https://github.com/google/highway, 1.4.0
- libint2: https://github.com/evaleev/libint, v2.14.1
- libcint: https://github.com/sunqm/libcint, v6.2.1
- libintx: https://github.com/ValeevGroup/LibintX, commit dd5bb8b9536c913afea3260a1ef68dae4ce1dc0e
- eigen: https://gitlab.com/libeigen/eigen, 3.4.0

Times are nanoseconds for one argument x with all the orders the call computes, the shortest of many. The first and the second half of the runs differ by up to 13 %.

\* The method has no version for this call. It is made from its call for all orders at one x, so one order costs as much as all, and many x as much as a loop over them.

## all orders, one x, calls of dimer-quartets, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **8.84** | 10.45 | 35.41 | 20.81 | 29.36 | 13.99 | 15.46 | 38.54 | 18.92 |

## all orders, one x, calls of dimer-collected, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **7.32** | 8.93 | 30.30 | 17.65 | 26.27 | 10.72 | 12.56 | 36.98 | 15.96 |

## all orders, one x, calls of benzene-quartets, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **6.04** | 6.63 | 15.23 | 10.95 | 17.59 | 7.74 | 8.39 | 31.82 | 9.79 |

## all orders, one x, calls of benzene-collected, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **5.87** | 6.39 | 14.33 | 10.89 | 17.83 | 7.20 | 8.24 | 32.01 | 9.63 |

## all orders, one x, x 0-32

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 3.65 | 5.12 | 4.04 | **2.81** | 17.15 | 4.64 | 6.50 | 38.30 | 4.10 |
| 2 | **5.33** | 5.47 | 10.15 | 11.85 | 24.20 | 6.70 | 10.60 | 41.30 | 6.80 |
| 4 | **7.03** | 10.80 | 15.30 | 15.30 | 30.90 | 8.32 | 13.80 | 41.90 | 10.45 |
| 8 | **9.18** | 15.35 | 24.70 | 27.50 | 40.50 | 13.10 | 20.20 | 48.60 | 17.75 |
| 16 | **15.90** | 24.40 | 40.20 | 49.20 | 89.30 | 23.60 | 29.50 | 66.60 | 39.70 |
| 24 | **20.40** | 33.30 | 55.30 | 105.50 | 137.30 | 29.90 | 37.10 | 88.10 | 56.00 |
| 32 | **24.10** | 38.40 |  |  |  | 35.60 | 42.60 | 113.70 | 73.60 |

## all orders, one x, x 32-106

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 3.95 | 4.44 | 4.42 | 2.51 | 2.51 | 4.76 | **2.42** | 16.55 | 3.67 |
| 2 | 5.65 | 5.70 | 9.35 | 3.39 | 6.47 | 7.00 | **2.80** | 18.30 | 3.84 |
| 4 | 8.03 | 8.03 | 16.25 | **3.64** | 12.75 | 9.47 | 4.00 | 21.30 | 4.89 |
| 8 | 11.45 | 11.50 | 26.40 | **6.90** | 23.60 | 14.65 | 7.17 | 28.10 | 8.32 |
| 16 | 18.85 | 18.60 | 43.20 | **14.70** | 61.50 | 26.60 | 15.70 | 42.70 | 44.90 |
| 24 | 23.70 | **23.60** | 56.20 | 24.80 | 113.90 | 34.40 | 27.00 | 57.50 | 60.30 |
| 32 | **27.60** | 27.70 |  |  |  | 41.00 | 38.40 | 72.30 | 77.10 |

## all orders, one x, x 106-1000

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.28 | 2.28 | 4.40 | 2.51 | **2.27** | 2.44 | 2.35 | 23.10 | 3.41 |
| 2 | **2.58** | 2.69 | 9.68 | 3.39 | 2.62 | 2.65 | 2.70 | 27.00 | 3.45 |
| 4 | **2.88** | 3.29 | 15.60 | 3.64 | 4.45 | 3.77 | 3.96 | 30.80 | 4.65 |
| 8 | **3.48** | 3.85 | 24.50 | 7.03 | 6.47 | 7.22 | 7.17 | 39.70 | 7.88 |
| 16 | **4.83** | 4.99 | 42.00 | 14.40 | 14.70 | 16.05 | 15.85 | 60.90 | 21.60 |
| 24 | **6.05** | 6.40 | 61.10 | 24.80 | 25.00 | 27.60 | 26.60 | 83.90 | 34.20 |
| 32 | **7.53** | 7.75 |  |  |  | 37.30 | 37.40 | 106.90 | 47.70 |

## all orders, many x, calls of dimer-quartets, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **12.03** | 16.27 | 30.89 | 21.95 | 25.61 | 16.70 \* | 17.79 \* | 42.71 \* | 23.36 |

## all orders, many x, calls of dimer-collected, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **7.48** | 13.24 | 14.29 | 9.67 | 11.98 | 11.78 \* | 14.08 \* | 39.87 \* | 9.44 |

## all orders, many x, calls of benzene-quartets, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | 7.00 | 10.60 | 8.49 | **6.62** | 9.50 | 8.87 \* | 9.88 \* | 34.88 \* | 7.08 |

## all orders, many x, calls of benzene-collected, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | 6.14 | 9.46 | 7.18 | **5.97** | 8.75 | 8.44 \* | 9.49 \* | 34.46 \* | 6.31 |

## all orders, many x, x 0-32

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 1.96 | 6.78 | 2.88 | **1.88** | 8.45 | 4.92 \* | 7.12 \* | 40.10 \* | 4.21 |
| 2 | **2.75** | 7.85 | 4.84 | 8.38 | 10.35 | 7.05 \* | 11.40 \* | 43.40 \* | 5.47 |
| 4 | **3.60** | 13.95 | 7.28 | 10.95 | 12.65 | 9.43 \* | 14.70 \* | 44.70 \* | 7.50 |
| 8 | **5.17** | 18.30 | 10.65 | 16.75 | 17.20 | 14.45 \* | 22.20 \* | 52.80 \* | 10.50 |
| 16 | **8.47** | 29.70 | 28.80 | 39.40 | 30.20 | 24.80 \* | 31.40 \* | 75.10 \* | 31.90 |
| 24 | **15.75** | 40.90 | 45.60 | 58.10 | 50.00 | 35.40 \* | 41.30 \* | 102.40 \* | 46.70 |
| 32 | **21.00** | 50.40 |  |  |  | 45.60 \* | 49.50 \* | 129.40 \* | 62.70 |

## all orders, many x, x 32-106

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.37 | 5.47 | 2.95 | **1.14** | 1.68 | 4.94 \* | 2.46 \* | 16.90 \* | 1.84 |
| 2 | 3.27 | 7.42 | 4.69 | **1.59** | 5.20 | 7.40 \* | 3.58 \* | 20.70 \* | 2.16 |
| 4 | 4.54 | 8.20 | 7.38 | **1.60** | 8.47 | 10.35 \* | 5.15 \* | 23.90 \* | 2.85 |
| 8 | 6.50 | 10.25 | 10.35 | **1.88** | 15.60 | 17.80 \* | 9.55 \* | 33.60 \* | 5.40 |
| 16 | 9.40 | 14.40 | 28.30 | **6.08** | 36.10 | 31.00 \* | 20.70 \* | 53.10 \* | 34.50 |
| 24 | 16.60 | 21.50 | 42.30 | **8.80** | 52.30 | 43.10 \* | 39.40 \* | 72.10 \* | 51.20 |
| 32 | **22.40** | 27.00 |  |  |  | 50.90 \* | 57.70 \* | 89.80 \* | 68.30 |

## all orders, many x, x 106-1000

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **0.73** | 1.01 | 2.80 | 1.14 | 1.14 | 2.36 \* | 2.46 \* | 24.50 \* | 1.60 |
| 2 | 1.23 | 1.52 | 4.84 | 1.59 | **1.14** | 3.09 \* | 3.45 \* | 30.20 \* | 1.64 |
| 4 | 1.84 | 2.16 | 7.30 | 1.60 | **1.15** | 4.88 \* | 5.15 \* | 33.70 \* | 2.24 |
| 8 | 2.64 | 3.14 | 10.45 | **1.91** | **1.91** | 8.88 \* | 9.20 \* | 44.70 \* | 4.14 |
| 16 | **4.94** | 5.83 | 28.80 | 5.95 | 6.08 | 21.50 \* | 20.10 \* | 69.70 \* | 10.70 |
| 24 | 9.62 | 9.62 | 42.00 | 8.75 | **8.62** | 40.40 \* | 39.10 \* | 96.70 \* | 19.65 |
| 32 | **13.60** | 14.10 |  |  |  | 56.60 \* | 57.70 \* | 124.80 \* | 37.20 |

## one order, one x, x 0-32

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 3.58 | 4.72 | 4.12 | **2.65** \* | 17.10 \* | 4.75 \* | 6.55 \* | 39.50 \* | 4.10 \* |
| 2 | **3.64** | 4.78 | 4.39 | 10.75 \* | 24.40 \* | 4.49 \* | 6.72 \* | 41.10 \* | 4.38 \* |
| 4 | **3.70** | 4.72 | 4.96 | 12.90 \* | 30.80 \* | 4.72 \* | 6.85 \* | 42.50 \* | 4.41 \* |
| 8 | **3.65** | 4.75 | 4.83 | 27.80 \* | 40.50 \* | 4.49 \* | 6.72 \* | 48.80 \* | 4.42 \* |
| 16 | **3.64** | 4.74 | 5.20 | 49.10 \* | 90.20 \* | 4.60 \* | 6.88 \* | 67.50 \* | 39.40 \* |
| 24 | **3.71** | 4.78 | 5.38 | 105.70 \* | 140.20 \* | 4.59 \* | 6.75 \* | 89.40 \* | 54.00 \* |
| 32 | **3.73** | 4.78 |  |  |  | 4.58 \* | 6.88 \* | 115.00 \* | 67.50 \* |

## one order, one x, x 32-106

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 3.95 | 4.03 | 4.33 | **2.29** \* | 2.51 \* | 4.69 \* | 2.44 \* | 16.80 \* | 3.73 \* |
| 2 | 4.16 | 4.17 | 4.49 | 3.42 \* | 6.58 \* | 4.50 \* | **2.75** \* | 18.20 \* | 3.74 \* |
| 4 | 4.33 | 4.26 | 5.28 | **3.54** \* | 13.05 \* | 4.64 \* | 3.56 \* | 22.30 \* | 3.96 \* |
| 8 | **3.96** | 4.08 | 5.03 | 6.72 \* | 23.90 \* | 4.61 \* | 5.70 \* | 29.70 \* | 6.25 \* |
| 16 | **4.04** | 4.09 | 5.33 | 14.45 \* | 62.20 \* | 4.65 \* | 11.95 \* | 43.60 \* | 43.60 \* |
| 24 | **4.03** | 4.10 | 5.90 | 25.30 \* | 113.40 \* | 4.65 \* | 27.50 \* | 58.60 \* | 58.90 \* |
| 32 | **4.06** | 4.09 |  |  |  | 4.53 \* | 37.70 \* | 73.10 \* | 74.70 \* |

## one order, one x, x 106-1000

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **2.27** | 2.33 | 4.34 | 2.34 \* | 2.31 \* | 2.44 \* | 2.39 \* | 23.10 \* | 3.41 \* |
| 2 | **2.28** | **2.28** | 4.72 | 3.41 \* | 2.85 \* | 2.61 \* | 2.65 \* | 27.20 \* | 3.50 \* |
| 4 | **2.28** | 2.31 | 5.33 | 3.54 \* | 4.55 \* | 3.25 \* | 3.49 \* | 31.10 \* | 3.66 \* |
| 8 | 2.37 | **2.31** | 5.01 | 6.72 \* | 6.55 \* | 5.38 \* | 5.62 \* | 40.00 \* | 5.97 \* |
| 16 | **2.48** | 2.52 | 5.60 | 14.50 \* | 16.05 \* | 12.10 \* | 11.95 \* | 61.80 \* | 22.90 \* |
| 24 | **2.66** | 2.77 | 5.88 | 25.00 \* | 25.20 \* | 27.60 \* | 27.40 \* | 84.70 \* | 35.60 \* |
| 32 | **3.14** | 3.21 |  |  |  | 37.60 \* | 37.50 \* | 107.50 \* | 47.00 \* |

## one order, many x, x 0-32

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **1.88** | 4.75 | 2.86 | 2.64 \* | 17.15 \* | 4.36 \* | 6.40 \* | 39.00 \* | 3.84 \* |
| 2 | **1.79** | 4.85 | 3.19 | 10.90 \* | 24.60 \* | 4.39 \* | 6.47 \* | 40.60 \* | 4.24 \* |
| 4 | **1.86** | 4.80 | 4.00 | 12.65 \* | 30.80 \* | 4.29 \* | 6.58 \* | 42.40 \* | 4.14 \* |
| 8 | **2.01** | 5.03 | 3.76 | 27.60 \* | 40.60 \* | 4.31 \* | 6.62 \* | 48.90 \* | 4.47 \* |
| 16 | **1.97** | 4.94 | 4.45 | 49.40 \* | 90.20 \* | 4.39 \* | 6.47 \* | 67.40 \* | 39.70 \* |
| 24 | **1.98** | 4.94 | 4.91 | 105.60 \* | 140.40 \* | 4.29 \* | 6.53 \* | 88.80 \* | 53.70 \* |
| 32 | **1.96** | 5.08 |  |  |  | 4.29 \* | 6.60 \* | 113.60 \* | 69.10 \* |

## one order, many x, x 32-106

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **2.32** | 4.59 | 2.91 | 2.33 \* | 2.52 \* | 4.49 \* | 2.38 \* | 16.65 \* | 3.74 \* |
| 2 | **2.27** | 4.55 | 3.00 | 3.41 \* | 6.60 \* | 4.51 \* | 2.55 \* | 18.20 \* | 3.74 \* |
| 4 | **2.38** | 4.59 | 3.96 | 3.62 \* | 12.95 \* | 4.31 \* | 3.20 \* | 21.80 \* | 3.84 \* |
| 8 | **2.38** | 4.46 | 3.45 | 6.75 \* | 23.90 \* | 4.34 \* | 5.53 \* | 29.00 \* | 6.28 \* |
| 16 | **2.39** | 4.47 | 4.44 | 14.85 \* | 62.20 \* | 4.41 \* | 12.10 \* | 42.90 \* | 45.10 \* |
| 24 | **2.34** | 4.47 | 5.17 | 25.30 \* | 114.30 \* | 4.42 \* | 30.40 \* | 58.10 \* | 58.10 \* |
| 32 | **2.38** | 4.46 |  |  |  | 4.42 \* | 37.90 \* | 72.90 \* | 76.50 \* |

## one order, many x, x 106-1000

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **0.70** | 0.78 | 2.84 | 2.28 \* | 2.28 \* | 2.20 \* | 2.28 \* | 23.00 \* | 3.41 \* |
| 2 | **0.93** | 1.04 | 3.10 | 3.41 \* | 2.80 \* | 2.55 \* | 2.51 \* | 27.30 \* | 3.49 \* |
| 4 | **0.99** | 1.09 | 3.95 | 3.60 \* | 4.56 \* | 3.00 \* | 3.20 \* | 31.30 \* | 3.59 \* |
| 8 | **1.16** | 1.19 | 3.54 | 6.90 \* | 6.58 \* | 5.15 \* | 5.30 \* | 39.80 \* | 6.10 \* |
| 16 | **1.32** | **1.32** | 4.44 | 14.85 \* | 15.15 \* | 11.90 \* | 11.85 \* | 61.50 \* | 23.70 \* |
| 24 | 1.46 | **1.43** | 5.12 | 25.30 \* | 25.70 \* | 27.10 \* | 30.00 \* | 84.30 \* | 35.60 \* |
| 32 | 1.60 | **1.59** |  |  |  | 37.20 \* | 36.90 \* | 107.40 \* | 46.70 \* |

## Largest errors

Relative to F_n(x), and in brackets absolute, over all orders from 0 to n. The two are different promises: a method made for a small absolute error can lose all digits of the small values at high orders.

### calls of dimer-quartets

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | 1.4e-15 (1.3e-16) | 1.4e-15 (1.1e-16) | 1.6e-16 (7.2e-17) | 1.4e-04 (4.4e-14) | 3.4e-14 (1.3e-15) | 1.3e-15 (2.2e-16) | 1.3e-05 (5.5e-16) | 1.2e+18 (3.9e+17) | 3.6e-15 (3.0e-16) |

### calls of dimer-collected

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | 1.2e-15 (1.4e-16) | 1.2e-15 (1.1e-16) | 1.6e-16 (7.4e-17) | 2.7e-04 (4.4e-14) | 3.1e-14 (8.2e-16) | 1.4e-15 (1.9e-16) | 2.2e-05 (5.6e-16) | 1.2e+18 (3.9e+17) | 4.0e-15 (3.0e-16) |

### calls of benzene-quartets

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | 6.8e-16 (1.4e-16) | 6.8e-16 (1.1e-16) | 1.4e-16 (7.4e-17) | 1.0e-08 (4.4e-14) | 4.9e-15 (4.5e-16) | 7.5e-16 (1.9e-16) | 1.8e-10 (5.6e-16) | 1.0e+16 (3.4e+15) | 1.8e-15 (2.6e-16) |

### calls of benzene-collected

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | 6.9e-16 (1.3e-16) | 6.9e-16 (1.1e-16) | 1.5e-16 (7.5e-17) | 1.6e-08 (4.4e-14) | 4.9e-15 (4.2e-16) | 6.7e-16 (2.0e-16) | 2.2e-10 (5.6e-16) | 2.3e+15 (7.6e+14) | 1.8e-15 (2.6e-16) |

### x 0-32

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.3e-16 (1.3e-16) | 2.1e-16 (1.1e-16) | 1.3e-16 (6.9e-17) | 5.9e-14 (1.5e-14) | 2.0e-16 (1.6e-16) | 3.8e-16 (1.9e-16) | 1.6e-15 (5.6e-16) | 3.2e-16 (2.2e-16) | 5.1e-16 (2.6e-16) |
| 2 | 2.7e-16 (1.3e-16) | 2.1e-16 (1.1e-16) | 1.4e-16 (5.6e-17) | 3.2e-11 (4.4e-14) | 1.6e-15 (3.2e-16) | 6.1e-16 (1.9e-16) | 1.8e-15 (5.4e-16) | 1.7e-15 (1.8e-16) | 1.2e-15 (2.6e-16) |
| 4 | 2.7e-16 (1.3e-16) | 2.2e-16 (1.1e-16) | 1.4e-16 (5.6e-17) | 3.3e-09 (1.3e-14) | 3.4e-15 (4.9e-16) | 7.4e-16 (1.9e-16) | 1.9e-15 (5.4e-16) | 6.7e-15 (1.9e-16) | 1.9e-15 (2.6e-16) |
| 8 | 2.8e-16 (1.3e-16) | 2.4e-16 (1.1e-16) | 1.3e-16 (6.1e-17) | 2.3e-06 (2.9e-14) | 9.9e-15 (5.6e-16) | 1.1e-15 (1.9e-16) | 2.2e-15 (5.4e-16) | 4.5e-14 (2.0e-16) | 3.7e-15 (2.6e-16) |
| 16 | 2.8e-16 (1.3e-16) | 2.6e-16 (1.1e-16) | 1.4e-16 (5.6e-17) | 4.6e-03 (9.5e-15) | 4.6e-14 (1.2e-15) | 1.8e-15 (1.9e-16) | 2.2e-15 (5.4e-16) | 1.3e-12 (2.1e-16) | 6.4e-15 (2.6e-16) |
| 24 | 2.9e-16 (1.3e-16) | 2.7e-16 (1.1e-16) | 1.7e-16 (7.2e-17) | 2.2e-01 (1.7e-14) | 1.1e-13 (1.9e-15) | 2.2e-15 (1.9e-16) | 3.0e-15 (5.4e-16) | 3.2e-11 (2.1e-16) | 7.2e-15 (2.6e-16) |
| 32 | 2.9e-16 (1.3e-16) | 2.8e-16 (1.1e-16) |  |  |  | 2.2e-15 (1.9e-16) | 3.2e-15 (5.4e-16) | 9.4e-10 (2.1e-16) | 7.6e-15 (2.6e-16) |

### x 32-106

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.2e-16 (2.8e-17) | 2.2e-16 (2.8e-17) | 1.8e-16 (2.7e-17) | 1.4e-15 (2.1e-16) | 2.0e-16 (3.0e-17) | 3.9e-16 (5.1e-17) | 1.1e-15 (1.7e-16) | 3.1e-16 (4.7e-17) | 4.1e-16 (6.2e-17) |
| 2 | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 1.2e-16 (1.4e-17) | 1.8e-12 (2.1e-16) | 6.0e-16 (9.3e-17) | 5.6e-16 (5.1e-17) | 1.4e-12 (1.7e-16) | 5.0e-16 (4.7e-17) | 3.9e-14 (6.2e-17) |
| 4 | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 1.6e-16 (1.4e-17) | 2.3e-10 (2.2e-16) | 1.5e-15 (2.2e-16) | 7.3e-16 (5.1e-17) | 1.8e-10 (1.7e-16) | 8.7e-16 (4.7e-17) | 6.1e-12 (6.2e-17) |
| 8 | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 1.2e-16 (1.4e-17) | 2.3e-07 (2.6e-16) | 2.7e-15 (4.0e-16) | 1.2e-15 (5.1e-17) | 1.9e-07 (2.0e-16) | 1.3e-15 (4.7e-17) | 9.7e-09 (6.2e-17) |
| 16 | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 1.5e-16 (1.4e-17) | 9.7e-04 (3.7e-16) | 6.5e-15 (8.8e-16) | 2.1e-15 (5.1e-17) | 8.5e-04 (2.9e-16) | 2.2e-15 (4.7e-17) | 6.6e-15 (7.1e-17) |
| 24 | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 1.4e-16 (1.4e-17) | 7.9e-02 (6.2e-16) | 7.6e-15 (1.0e-15) | 2.9e-15 (5.1e-17) | 7.3e-02 (4.8e-16) | 3.2e-15 (4.7e-17) | 9.7e-15 (7.1e-17) |
| 32 | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) |  |  |  | 3.8e-15 (5.1e-17) | 9.8e-01 (1.1e-15) | 4.5e-15 (4.7e-17) | 1.3e-14 (7.1e-17) |

### x 106-1000

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.6e-16 (1.9e-17) | 2.6e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 2.1e-16 (1.7e-17) | 2.1e-16 (1.4e-17) | 2.6e-16 (2.2e-17) | 2.6e-16 (1.9e-17) | 2.1e-16 (1.7e-17) | 2.6e-16 (1.9e-17) |
| 2 | 5.5e-16 (1.9e-17) | 5.5e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 5.4e-16 (1.7e-17) | 5.2e-16 (1.4e-17) | 5.8e-16 (2.2e-17) | 5.8e-16 (1.9e-17) | 5.1e-16 (1.7e-17) | 5.8e-16 (1.9e-17) |
| 4 | 8.8e-16 (1.9e-17) | 8.8e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 8.2e-16 (1.7e-17) | 7.9e-16 (1.4e-17) | 8.4e-16 (2.2e-17) | 8.4e-16 (1.9e-17) | 7.8e-16 (1.7e-17) | 8.4e-16 (1.9e-17) |
| 8 | 1.6e-15 (1.9e-17) | 1.6e-15 (1.9e-17) | 1.2e-16 (7.0e-18) | 1.4e-15 (1.7e-17) | 1.3e-15 (1.4e-17) | 1.4e-15 (2.2e-17) | 1.4e-15 (1.9e-17) | 1.4e-15 (1.7e-17) | 1.4e-15 (1.9e-17) |
| 16 | 3.0e-15 (1.9e-17) | 3.0e-15 (1.9e-17) | 1.1e-16 (7.0e-18) | 2.2e-15 (1.7e-17) | 2.2e-15 (1.4e-17) | 2.5e-15 (2.2e-17) | 2.5e-15 (1.9e-17) | 2.3e-15 (1.7e-17) | 4.6e-15 (3.0e-17) |
| 24 | 4.5e-15 (1.9e-17) | 4.5e-15 (1.9e-17) | 1.3e-16 (6.9e-18) | 3.2e-15 (1.7e-17) | 3.4e-15 (1.4e-17) | 3.5e-15 (2.2e-17) | 3.5e-15 (1.9e-17) | 3.3e-15 (1.7e-17) | 6.6e-15 (3.0e-17) |
| 32 | 5.8e-15 (1.9e-17) | 5.8e-15 (1.9e-17) |  |  |  | 4.4e-15 (2.2e-17) | 4.4e-15 (1.9e-17) | 4.4e-15 (1.7e-17) | 9.0e-15 (3.0e-17) |

## Errors of integrals

The largest error that the values of a method cause in Coulomb integrals with L derivatives, relative to the largest such integral at the same x. The integral adds up several orders with large factors of both signs, so even exact values, rounded to double precision, give an error. No method can do much better than that.

| x | L | exact values, rounded | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0-32 | 4 | 1.3e-15 | 1.9e-15 | 2.2e-15 | 1.3e-15 | 1.3e-08 | 2.5e-15 | 2.5e-15 | 9.6e-15 | 2.3e-15 | 5.2e-15 |
| 0-32 | 8 | 2.6e-14 | 4.5e-14 | 4.7e-14 | 2.5e-14 | 6.7e-05 | 2.1e-14 | 6.5e-14 | 2.2e-13 | 2.2e-14 | 6.9e-14 |
| 0-32 | 12 | 5.5e-13 | 8.9e-13 | 8.8e-13 | 5.5e-13 | 3.5e-02 | 4.9e-13 | 1.4e-12 | 5.5e-12 | 4.8e-13 | 1.8e-12 |
| 0-32 | 16 | 1.1e-11 | 1.8e-11 | 1.8e-11 | 1.1e-11 | 1.3e+00 | 8.1e-12 | 3.0e-11 | 9.6e-11 | 9.2e-12 | 2.5e-11 |
| 32-106 | 4 | 8.1e-16 | 1.5e-15 | 1.5e-15 | 8.1e-16 | 9.0e-10 | 1.7e-15 | 2.1e-15 | 7.2e-10 | 1.4e-15 | 3.8e-15 |
| 32-106 | 8 | 1.7e-14 | 2.9e-14 | 2.9e-14 | 1.7e-14 | 7.1e-06 | 1.5e-14 | 4.1e-14 | 5.9e-06 | 1.7e-14 | 6.2e-14 |
| 32-106 | 12 | 4.6e-13 | 7.7e-13 | 7.7e-13 | 4.6e-13 | 5.8e-03 | 3.8e-13 | 1.2e-12 | 4.9e-03 | 3.7e-13 | 1.3e-12 |
| 32-106 | 16 | 1.6e-11 | 2.3e-11 | 2.3e-11 | 1.6e-11 | 9.9e-01 | 1.2e-11 | 4.9e-11 | 9.5e-01 | 1.2e-11 | 3.7e-11 |
| 106-1000 | 4 | 7.9e-16 | 2.4e-15 | 2.4e-15 | 7.9e-16 | 1.6e-15 | 1.5e-15 | 1.8e-15 | 1.8e-15 | 1.8e-15 | 4.0e-15 |
| 106-1000 | 8 | 1.8e-14 | 5.4e-14 | 5.4e-14 | 1.8e-14 | 1.8e-14 | 1.8e-14 | 3.4e-14 | 1.5e-14 | 1.5e-14 | 4.4e-14 |
| 106-1000 | 12 | 4.2e-13 | 1.2e-12 | 1.2e-12 | 4.2e-13 | 4.5e-13 | 4.5e-13 | 8.6e-13 | 3.8e-13 | 3.8e-13 | 1.1e-12 |
| 106-1000 | 16 | 1.3e-11 | 3.7e-11 | 3.7e-11 | 1.3e-11 | 1.2e-11 | 1.2e-11 | 2.3e-11 | 9.7e-12 | 9.7e-12 | 2.4e-11 |
