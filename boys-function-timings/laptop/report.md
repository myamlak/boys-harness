# Comparison of libraries for the Boys function

- 2026-12-25, Intel(R) Core(TM) i7-9850H CPU @ 2.60GHz
- g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0, -O3 -march=native
- boys: v6.0.0-3-g93be352
- fabo: https://github.com/LXYan2333/fabo, commit 028a6f4e2ac1d5ceb281427af3ab9b232b0c8d75
- highway: https://github.com/google/highway, 1.4.0
- libint2: https://github.com/evaleev/libint, v2.14.1
- libcint: https://github.com/sunqm/libcint, v6.2.1
- libintx: https://github.com/ValeevGroup/LibintX, commit dd5bb8b9536c913afea3260a1ef68dae4ce1dc0e
- eigen: https://gitlab.com/libeigen/eigen, 3.4.0

Times are nanoseconds for one argument x with all the orders the call computes, the shortest of many. The first and the second half of the runs differ by up to 8 %.

\* The method has no version for this call. It is made from its call for all orders at one x, so one order costs as much as all, and many x as much as a loop over them.

## all orders, one x, calls of dimer-quartets, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **8.63** | 9.88 | 32.05 | 19.36 | 27.82 | 14.16 | 14.85 | 36.59 | 17.68 |

## all orders, one x, calls of dimer-collected, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **7.42** | 8.97 | 29.07 | 17.30 | 26.26 | 11.94 | 12.41 | 34.69 | 15.59 |

## all orders, one x, calls of benzene-quartets, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **6.30** | 6.90 | 14.64 | 10.94 | 17.84 | 8.88 | 8.39 | 30.61 | 9.85 |

## all orders, one x, calls of benzene-collected, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **6.08** | 6.72 | 13.83 | 10.90 | 17.66 | 8.68 | 8.22 | 30.37 | 9.52 |

## all orders, one x, x 0-32

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 3.44 | 4.84 | 3.90 | **2.55** | 16.30 | 4.44 | 6.22 | 36.10 | 3.91 |
| 2 | **4.97** | 5.15 | 9.28 | 11.15 | 23.20 | 6.25 | 9.93 | 38.00 | 6.30 |
| 4 | **6.67** | 10.35 | 15.05 | 14.50 | 29.30 | 7.97 | 12.45 | 39.70 | 9.20 |
| 8 | **8.72** | 14.35 | 23.00 | 26.30 | 38.90 | 12.30 | 18.15 | 45.80 | 16.85 |
| 16 | **15.20** | 22.80 | 36.90 | 46.70 | 85.20 | 21.30 | 27.50 | 63.70 | 37.60 |
| 24 | **19.25** | 30.80 | 53.50 | 100.90 | 134.20 | 28.10 | 34.50 | 84.50 | 51.00 |
| 32 | **23.10** | 36.20 |  |  |  | 35.10 | 39.40 | 108.90 | 69.00 |

## all orders, one x, x 32-106

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 3.76 | 4.16 | 4.14 | 2.41 | 2.39 | 4.47 | **2.34** | 15.80 | 3.51 |
| 2 | 5.35 | 5.42 | 8.78 | 3.24 | 6.15 | 6.47 | **2.67** | 17.40 | 3.65 |
| 4 | 7.55 | 7.60 | 14.30 | **3.48** | 12.30 | 8.72 | 3.80 | 20.30 | 4.67 |
| 8 | 10.60 | 10.70 | 25.30 | **6.62** | 22.80 | 14.15 | 6.88 | 26.90 | 7.95 |
| 16 | 17.70 | 17.80 | 40.80 | **13.90** | 58.70 | 24.20 | 15.00 | 41.00 | 41.70 |
| 24 | 22.00 | **21.90** | 54.00 | 23.70 | 108.80 | 31.70 | 25.10 | 54.90 | 55.80 |
| 32 | 25.80 | **25.60** |  |  |  | 38.80 | 35.60 | 68.90 | 72.10 |

## all orders, one x, x 106-1000

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **2.17** | **2.17** | 4.15 | 2.41 | **2.17** | 2.32 | 2.22 | 21.60 | 3.26 |
| 2 | **2.43** | 2.54 | 9.25 | 3.24 | 2.51 | 2.54 | 2.58 | 25.30 | 3.30 |
| 4 | **2.76** | 3.05 | 14.40 | 3.48 | 4.39 | 3.61 | 3.73 | 28.80 | 4.28 |
| 8 | **3.31** | 3.60 | 22.90 | 6.62 | 6.17 | 6.75 | 6.72 | 37.50 | 7.53 |
| 16 | **4.50** | 4.76 | 39.40 | 13.60 | 14.00 | 14.95 | 15.05 | 58.20 | 20.30 |
| 24 | **5.65** | 6.00 | 56.70 | 23.60 | 23.80 | 26.30 | 25.30 | 80.00 | 32.50 |
| 32 | **7.05** | 7.40 |  |  |  | 36.50 | 35.30 | 102.20 | 44.80 |

## all orders, many x, calls of dimer-quartets, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **11.01** | 15.03 | 29.25 | 17.36 | 21.34 | 15.28 \* | 17.12 \* | 40.50 \* | 21.96 |

## all orders, many x, calls of dimer-collected, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | **6.95** | 12.44 | 13.19 | 7.23 | 8.41 | 10.99 \* | 13.13 \* | 37.20 \* | 8.56 |

## all orders, many x, calls of benzene-quartets, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | 6.54 | 10.08 | 7.75 | **4.90** | 7.07 | 8.43 \* | 9.48 \* | 32.76 \* | 6.67 |

## all orders, many x, calls of benzene-collected, highest order known at run time

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all calls | 5.68 | 9.20 | 6.28 | **4.15** | 6.22 | 7.77 \* | 8.97 \* | 32.19 \* | 5.89 |

## all orders, many x, x 0-32

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 1.84 | 6.40 | 2.79 | **1.79** | 4.61 | 4.70 \* | 6.72 \* | 37.90 \* | 4.00 |
| 2 | **2.61** | 7.38 | 4.56 | 5.58 | 6.22 | 6.72 \* | 10.65 \* | 41.30 \* | 5.17 |
| 4 | **3.42** | 12.85 | 6.55 | 8.03 | 8.07 | 8.57 \* | 14.00 \* | 42.20 \* | 6.50 |
| 8 | **4.88** | 17.35 | 9.65 | 13.40 | 12.85 | 13.05 \* | 20.50 \* | 50.30 \* | 10.05 |
| 16 | **8.07** | 27.60 | 24.60 | 34.00 | 25.90 | 23.40 \* | 27.60 \* | 71.60 \* | 28.30 |
| 24 | **15.00** | 37.00 | 36.90 | 52.40 | 46.40 | 33.20 \* | 38.50 \* | 96.10 \* | 43.30 |
| 32 | **18.75** | 46.50 |  |  |  | 41.80 \* | 47.00 \* | 123.50 \* | 57.90 |

## all orders, many x, x 32-106

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.19 | 5.25 | 2.79 | **1.09** | 1.41 | 4.72 \* | 2.36 \* | 16.10 \* | 1.76 |
| 2 | 3.09 | 6.97 | 4.36 | **1.52** | 3.42 | 6.95 \* | 3.41 \* | 19.10 \* | 2.07 |
| 4 | 4.28 | 7.80 | 6.50 | **1.53** | 6.00 | 9.32 \* | 4.88 \* | 23.40 \* | 2.74 |
| 8 | 6.00 | 9.62 | 9.60 | **1.77** | 11.65 | 14.85 \* | 8.65 \* | 32.20 \* | 4.95 |
| 16 | 8.93 | 13.45 | 22.50 | **5.83** | 30.80 | 28.40 \* | 18.55 \* | 50.20 \* | 32.40 |
| 24 | 15.95 | 18.90 | 36.30 | **8.53** | 49.30 | 38.60 \* | 37.00 \* | 68.60 \* | 46.70 |
| 32 | **21.00** | 25.20 |  |  |  | 48.50 \* | 53.20 \* | 84.90 \* | 62.80 |

## all orders, many x, x 106-1000

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **0.69** | 0.96 | 2.67 | 1.09 | 1.09 | 2.24 \* | 2.33 \* | 23.40 \* | 1.53 |
| 2 | 1.18 | 1.41 | 4.58 | 1.52 | **1.09** | 2.94 \* | 3.31 \* | 28.50 \* | 1.57 |
| 4 | 1.72 | 2.06 | 6.53 | 1.52 | **1.11** | 4.53 \* | 4.76 \* | 32.20 \* | 2.08 |
| 8 | 2.46 | 3.01 | 9.28 | **1.81** | 1.82 | 8.47 \* | 8.53 \* | 41.50 \* | 3.99 |
| 16 | **4.65** | 5.70 | 22.60 | 5.58 | 5.90 | 19.45 \* | 18.45 \* | 66.40 \* | 10.20 |
| 24 | 9.45 | 9.22 | 36.10 | 8.40 | **8.22** | 38.50 \* | 37.20 \* | 92.60 \* | 18.45 |
| 32 | 13.55 | **13.25** |  |  |  | 52.40 \* | 52.80 \* | 114.40 \* | 33.90 |

## one order, one x, x 0-32

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 3.40 | 4.42 | 3.89 | **2.49** \* | 16.35 \* | 4.44 \* | 6.22 \* | 36.80 \* | 3.90 \* |
| 2 | **3.41** | 4.45 | 4.15 | 10.20 \* | 23.50 \* | 4.28 \* | 6.42 \* | 38.50 \* | 4.12 \* |
| 4 | **3.58** | 4.47 | 4.74 | 12.30 \* | 29.40 \* | 4.41 \* | 6.50 \* | 40.70 \* | 4.12 \* |
| 8 | **3.49** | 4.47 | 4.40 | 26.50 \* | 38.80 \* | 4.39 \* | 6.42 \* | 46.50 \* | 4.12 \* |
| 16 | **3.48** | 4.50 | 4.96 | 47.10 \* | 86.10 \* | 4.41 \* | 6.45 \* | 64.60 \* | 34.90 \* |
| 24 | **3.49** | 4.49 | 5.12 | 101.00 \* | 134.00 \* | 4.28 \* | 6.58 \* | 85.20 \* | 49.10 \* |
| 32 | **3.52** | 4.50 |  |  |  | 4.38 \* | 6.42 \* | 109.50 \* | 66.60 \* |

## one order, one x, x 32-106

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 3.74 | 3.79 | 4.15 | **2.17** \* | 2.40 \* | 4.46 \* | 2.34 \* | 16.05 \* | 3.58 \* |
| 2 | 3.88 | 3.94 | 4.16 | 3.26 \* | 6.30 \* | 4.31 \* | **2.61** \* | 17.45 \* | 3.58 \* |
| 4 | 4.03 | 4.05 | 4.74 | **3.38** \* | 12.55 \* | 4.44 \* | 3.41 \* | 20.90 \* | 3.77 \* |
| 8 | **3.83** | 3.89 | 5.85 | 6.45 \* | 22.60 \* | 4.44 \* | 5.45 \* | 27.80 \* | 5.83 \* |
| 16 | **3.83** | 3.89 | 5.60 | 13.65 \* | 59.10 \* | 4.44 \* | 11.45 \* | 41.60 \* | 40.20 \* |
| 24 | **3.83** | 3.89 | 5.45 | 24.00 \* | 108.80 \* | 4.31 \* | 27.00 \* | 55.50 \* | 54.80 \* |
| 32 | **3.85** | 3.89 |  |  |  | 4.30 \* | 35.90 \* | 69.60 \* | 68.20 \* |

## one order, one x, x 106-1000

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **2.17** | **2.17** | 4.14 | 2.18 \* | **2.17** \* | 2.24 \* | 2.24 \* | 21.90 \* | 3.26 \* |
| 2 | **2.18** | **2.18** | 4.38 | 3.26 \* | 2.67 \* | 2.49 \* | 2.52 \* | 26.10 \* | 3.29 \* |
| 4 | **2.18** | 2.28 | 4.97 | 3.38 \* | 4.38 \* | 3.11 \* | 3.33 \* | 29.40 \* | 3.49 \* |
| 8 | 2.26 | **2.20** | 4.67 | 6.45 \* | 6.28 \* | 5.12 \* | 5.40 \* | 38.50 \* | 5.72 \* |
| 16 | **2.37** | 2.42 | 5.50 | 13.70 \* | 14.10 \* | 11.35 \* | 11.40 \* | 59.10 \* | 20.90 \* |
| 24 | **2.55** | 2.65 | 5.38 | 23.90 \* | 24.20 \* | 26.10 \* | 27.60 \* | 81.00 \* | 32.40 \* |
| 32 | **2.96** | 3.12 |  |  |  | 35.80 \* | 35.50 \* | 103.00 \* | 44.30 \* |

## one order, many x, x 0-32

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **1.81** | 4.44 | 2.79 | 2.48 \* | 16.40 \* | 4.12 \* | 6.10 \* | 36.70 \* | 3.66 \* |
| 2 | **1.72** | 4.49 | 3.09 | 10.35 \* | 23.50 \* | 4.10 \* | 6.17 \* | 38.10 \* | 3.95 \* |
| 4 | **1.78** | 4.49 | 3.85 | 12.15 \* | 29.40 \* | 4.10 \* | 6.25 \* | 40.30 \* | 3.95 \* |
| 8 | **1.88** | 4.58 | 3.50 | 26.60 \* | 38.70 \* | 4.11 \* | 6.20 \* | 46.40 \* | 4.26 \* |
| 16 | **1.88** | 4.59 | 4.34 | 47.20 \* | 86.10 \* | 4.10 \* | 6.17 \* | 64.30 \* | 35.70 \* |
| 24 | **1.88** | 4.59 | 4.70 | 100.80 \* | 134.20 \* | 4.11 \* | 6.22 \* | 84.90 \* | 48.50 \* |
| 32 | **1.88** | 4.71 |  |  |  | 4.10 \* | 6.17 \* | 109.10 \* | 63.50 \* |

## one order, many x, x 32-106

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.21 | 4.34 | 2.79 | **2.18** \* | 2.41 \* | 4.15 \* | 2.26 \* | 15.95 \* | 3.54 \* |
| 2 | **2.09** | 4.26 | 2.89 | 3.26 \* | 6.30 \* | 4.11 \* | 2.42 \* | 17.40 \* | 3.56 \* |
| 4 | **2.16** | 4.35 | 3.74 | 3.45 \* | 12.35 \* | 4.12 \* | 3.06 \* | 20.70 \* | 3.66 \* |
| 8 | **2.23** | 4.26 | 3.39 | 6.45 \* | 22.70 \* | 4.14 \* | 5.15 \* | 27.60 \* | 5.95 \* |
| 16 | **2.23** | 4.19 | 4.34 | 13.85 \* | 59.10 \* | 4.12 \* | 11.30 \* | 41.50 \* | 42.20 \* |
| 24 | **2.23** | 4.25 | 4.92 | 24.10 \* | 108.70 \* | 4.14 \* | 25.10 \* | 55.40 \* | 53.90 \* |
| 32 | **2.23** | 4.25 |  |  |  | 4.14 \* | 35.40 \* | 69.30 \* | 69.90 \* |

## one order, many x, x 106-1000

| n | boys, function table | boys, uniform horner orders | FABO | Vikhamar-Sandberg | Laikov | Libint 2 | Libint 2, Taylor | libcint | LibintX |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **0.67** | 0.75 | 2.67 | 2.18 \* | 2.18 \* | 2.14 \* | 2.18 \* | 22.00 \* | 3.26 \* |
| 2 | **0.89** | 0.99 | 3.04 | 3.26 \* | 2.69 \* | 2.44 \* | 2.40 \* | 26.30 \* | 3.34 \* |
| 4 | **0.95** | 1.04 | 3.81 | 3.44 \* | 4.36 \* | 2.80 \* | 2.99 \* | 29.50 \* | 3.42 \* |
| 8 | **1.11** | 1.13 | 3.34 | 6.45 \* | 6.28 \* | 4.92 \* | 5.05 \* | 38.30 \* | 5.80 \* |
| 16 | **1.25** | 1.27 | 4.45 | 13.85 \* | 14.10 \* | 11.10 \* | 11.30 \* | 58.80 \* | 21.20 \* |
| 24 | 1.39 | **1.37** | 4.69 | 23.80 \* | 24.10 \* | 25.50 \* | 25.20 \* | 80.80 \* | 32.90 \* |
| 32 | 1.53 | **1.51** |  |  |  | 35.40 \* | 35.20 \* | 102.60 \* | 44.30 \* |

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
