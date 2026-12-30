# Comparison of libraries for the Boys function

- 2026-12-30, Quadro T1000
- nvcc: Cuda compilation tools, release 13.3, V13.3.73, -O3 -arch=native
- boys: v6.1.0
- fabo: https://github.com/LXYan2333/fabo, commit 028a6f4e2ac1d5ceb281427af3ab9b232b0c8d75

Times are nanoseconds for one argument x with all the orders the call computes, the shortest of many. The first and the second half of the runs differ by up to 35 %.

## all orders, used in the kernel, calls of water dimer

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.68 | 0.89 | 1.42 | 0.54 | 0.52 | **0.37** | 0.43 | 1.25 |
| 1 | 0.87 | 1.21 | 1.61 | 0.74 | 0.72 | **0.52** | 0.59 | 2.37 |
| 2 | 1.11 | 1.60 | 1.92 | 0.94 | 0.94 | **0.66** | 0.73 | 3.17 |
| 3 | 1.35 | 1.97 | 2.24 | 1.13 | 1.11 | **0.78** | 0.93 | 3.91 |
| 4 | 1.61 | 2.51 | 2.67 | 1.31 | 1.33 | **0.96** | 1.20 | 5.05 |
| 5 | 1.84 | 3.01 | 3.06 | 1.49 | 1.56 | **1.11** | 1.35 | 5.89 |
| 6 | 2.04 | 3.44 | 3.39 | 1.67 | 1.75 | **1.22** | 1.55 | 6.83 |
| 7 | 2.23 | 3.79 | 3.66 | 1.86 | 1.99 | **1.32** | 1.79 | 7.55 |
| 8 | 2.49 | 4.28 | 4.10 | 2.04 | 2.18 | **1.48** | 1.95 | 8.38 |
| 9 | 2.65 | 4.72 | 4.40 | 2.21 | 2.67 | 2.67 | **2.13** | 9.29 |
| 10 | 2.89 | 5.81 | 4.71 | **2.38** | 2.86 | 2.99 | 2.40 | 10.17 |
| 11 | 2.94 | 5.82 | 4.86 | **2.56** | 2.93 | 3.04 | 2.59 | 10.91 |
| 12 | 3.16 | 7.03 | 5.21 | **2.75** | 3.19 | 3.32 | 2.82 | 11.66 |
| 13 | 3.56 | 6.65 | 5.74 | **2.93** | 3.60 | 3.71 | 3.06 |  |
| 14 | 3.60 | 7.00 | 5.93 | **3.12** | 3.61 | 3.72 | 3.28 |  |
| 15 | 3.35 | 6.85 | 5.68 | **3.28** | 3.35 | 3.40 | 3.50 |  |
| 16 | 3.49 | 6.81 | 5.94 | **3.44** | 3.50 | 3.49 | 3.73 |  |
| 17 | 3.68 | 7.17 | 6.41 | **3.64** | 3.68 | 3.67 | 3.98 |  |
| 18 | 3.87 | 4.29 | **3.33** | 3.78 | 3.86 | 3.84 | 4.20 |  |
| all calls | 1.69 | 2.75 | 2.83 | 1.39 | 1.46 | **1.09** | 1.26 |  |

## all orders, used in the kernel, x 0-32

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.60 | 0.77 | 1.05 | 0.60 | 0.44 | **0.44** | 0.45 | 1.74 |
| 2 | 0.99 | 1.60 | 1.29 | 0.96 | 0.69 | **0.67** | 0.73 | 4.12 |
| 4 | 1.34 | 2.78 | 1.50 | 1.31 | 0.97 | **0.95** | 1.15 | 5.65 |
| 8 | 2.06 | 5.10 | 1.98 | 2.03 | 1.48 | **1.45** | 1.93 | 8.52 |
| 16 | 3.79 | 11.17 | **3.06** | 3.44 | 3.72 | 3.72 | 3.76 |  |
| 24 | 5.19 | 18.70 | **4.46** | 4.88 | 5.32 | 5.33 | 5.77 |  |
| 32 | 6.88 | 25.81 | **5.29** | 6.91 | 6.87 | 6.86 |  |  |

## all orders, used in the kernel, x 32-106

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.63 | 0.64 | 0.63 | 0.64 | 0.66 | **0.45** | 0.47 | 0.55 |
| 2 | 0.98 | 1.01 | 1.02 | 0.95 | 1.12 | **0.68** | 0.75 | 1.14 |
| 4 | 1.36 | 1.38 | 1.37 | 1.31 | 1.49 | **0.95** | 1.17 | 1.67 |
| 8 | 2.07 | 2.12 | 2.09 | 2.03 | 2.25 | **1.47** | 1.95 | 2.76 |
| 16 | 3.81 | 3.87 | 3.77 | **3.45** | 3.87 | 3.79 | 3.74 |  |
| 24 | 5.47 | 5.49 | 5.44 | **4.89** | 5.50 | 5.45 | 5.79 |  |
| 32 | 7.21 | **6.94** | 7.29 | 7.18 | 7.21 | 7.06 |  |  |

## all orders, used in the kernel, x 106-1000

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.33 | 0.36 | 0.36 | 0.73 | **0.33** | 0.45 | 0.48 | 0.57 |
| 2 | **0.57** | 0.60 | 0.59 | 0.97 | 0.57 | 0.69 | 0.75 | 1.13 |
| 4 | 0.74 | 0.78 | 0.81 | 1.30 | **0.74** | 0.95 | 1.16 | 1.68 |
| 8 | **1.11** | 1.14 | 1.15 | 2.04 | 1.12 | 1.46 | 1.94 | 2.75 |
| 16 | 2.08 | 2.11 | 2.08 | 3.50 | 2.12 | **2.07** | 3.75 |  |
| 24 | 2.96 | 2.94 | 3.00 | 4.91 | 2.98 | **2.93** | 5.82 |  |
| 32 | **3.57** | 3.82 | 3.79 | 3.74 | 3.77 | 3.65 |  |  |

## all orders, stored, x 0-32

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.61 | 0.71 | 1.03 | 0.60 | **0.38** | 0.42 | 0.47 | 1.72 |
| 2 | 0.91 | 1.95 | 1.20 | 0.85 | 0.62 | **0.59** | 0.75 | 4.04 |
| 4 | 1.23 | 3.25 | 1.39 | 1.21 | 0.81 | **0.79** | 1.03 | 5.52 |
| 8 | 1.81 | 5.84 | 1.79 | 1.84 | 1.26 | **1.23** | 1.76 | 8.27 |
| 16 | 3.02 | 12.34 | **2.66** | 3.13 | 3.04 | 3.18 | 3.48 |  |
| 24 | 4.27 | 20.68 | **3.92** | 4.70 | 4.22 | 4.53 | 5.59 |  |
| 32 | 5.44 | 27.97 | **4.78** | 5.93 | 5.80 | 5.84 |  |  |

## all orders, stored, x 32-106

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.63 | 0.63 | 0.64 | 0.63 | 0.62 | **0.38** | 0.46 | 0.54 |
| 2 | 0.89 | 0.95 | 0.95 | 0.91 | 1.02 | **0.57** | 0.76 | 1.04 |
| 4 | 1.22 | 1.27 | 1.27 | 1.19 | 1.34 | **0.77** | 1.01 | 1.52 |
| 8 | 1.81 | 1.89 | 1.86 | 1.81 | 2.00 | **1.23** | 1.75 | 2.51 |
| 16 | **3.01** | 3.42 | 3.37 | 3.42 | 3.04 | 3.42 | 3.71 |  |
| 24 | 4.26 | 4.74 | 4.88 | 4.81 | **4.25** | 4.70 | 5.65 |  |
| 32 | **5.43** | 6.26 | 6.21 | 5.99 | 6.19 | 6.20 |  |  |

## all orders, stored, x 106-1000

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.31 | 0.33 | 0.33 | 0.74 | **0.30** | 0.37 | 0.48 | 0.53 |
| 2 | 0.49 | 0.51 | 0.51 | 1.00 | **0.48** | 0.59 | 0.78 | 1.05 |
| 4 | 0.60 | 0.65 | 0.64 | 1.20 | **0.60** | 0.76 | 1.04 | 1.54 |
| 8 | 0.88 | 0.87 | **0.87** | 1.80 | 0.87 | 1.22 | 1.84 | 2.51 |
| 16 | 1.58 | 1.55 | **1.53** | 3.46 | 1.63 | 1.57 | 3.72 |  |
| 24 | **2.20** | 2.24 | 2.23 | 4.92 | 2.22 | 2.24 | 5.87 |  |
| 32 | 2.85 | 2.92 | 2.90 | **2.85** | 2.93 | 2.85 |  |  |

## Largest errors

Relative to F_n(x), and in brackets absolute, over all orders from 0 to n. The two are different promises: a method made for a small absolute error can lose all digits of the small values at high orders.

### x 0-32

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.3e-16 (1.3e-16) | 2.1e-16 (1.1e-16) | 2.1e-16 (1.1e-16) | 2.3e-16 (1.3e-16) | 3.4e-16 (3.3e-16) | 3.4e-16 (3.3e-16) | 1.3e-16 (6.9e-17) | 5.9e-14 (1.5e-14) |
| 2 | 2.6e-16 (1.3e-16) | 2.1e-16 (1.1e-16) | 4.4e-16 (2.1e-16) | 2.6e-16 (1.3e-16) | 5.9e-16 (3.3e-16) | 5.9e-16 (3.3e-16) | 1.4e-16 (5.6e-17) | 3.2e-11 (4.4e-14) |
| 4 | 2.7e-16 (1.3e-16) | 2.2e-16 (1.1e-16) | 5.7e-16 (1.9e-16) | 2.7e-16 (1.3e-16) | 6.3e-16 (3.3e-16) | 6.3e-16 (3.3e-16) | 1.4e-16 (5.6e-17) | 3.3e-09 (1.3e-14) |
| 8 | 2.8e-16 (1.3e-16) | 2.4e-16 (1.1e-16) | 7.9e-16 (2.1e-16) | 2.8e-16 (1.3e-16) | 6.4e-16 (3.3e-16) | 6.4e-16 (3.3e-16) | 1.3e-16 (6.1e-17) | 2.3e-06 (2.9e-14) |
| 16 | 2.8e-16 (1.3e-16) | 2.6e-16 (1.1e-16) | 1.2e-15 (2.3e-16) | 2.8e-16 (1.3e-16) | 2.8e-16 (1.3e-16) | 2.8e-16 (1.3e-16) | 1.4e-16 (5.6e-17) |  |
| 24 | 2.9e-16 (1.3e-16) | 2.7e-16 (1.1e-16) | 1.2e-15 (2.2e-16) | 2.9e-16 (1.3e-16) | 2.9e-16 (1.3e-16) | 2.9e-16 (1.3e-16) | 1.7e-16 (7.2e-17) |  |
| 32 | 2.9e-16 (1.3e-16) | 2.8e-16 (1.1e-16) | 1.1e-15 (2.3e-16) | 2.9e-16 (1.3e-16) | 2.9e-16 (1.3e-16) | 2.9e-16 (1.3e-16) |  |  |

### x 32-106

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.2e-16 (2.8e-17) | 2.2e-16 (2.8e-17) | 2.2e-16 (2.8e-17) | 2.2e-16 (2.8e-17) | 2.5e-16 (3.5e-17) | 2.5e-16 (3.5e-17) | 1.8e-16 (2.7e-17) | 1.4e-15 (2.1e-16) |
| 2 | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 4.9e-16 (3.5e-17) | 4.6e-16 (3.5e-17) | 1.2e-16 (1.4e-17) | 1.8e-12 (2.1e-16) |
| 4 | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 7.7e-16 (3.5e-17) | 5.5e-16 (3.5e-17) | 1.6e-16 (1.4e-17) | 2.3e-10 (2.2e-16) |
| 8 | 2.6e-16 (2.8e-17) | 2.6e-16 (2.8e-17) | 2.6e-16 (2.8e-17) | 2.6e-16 (2.8e-17) | 1.2e-15 (3.5e-17) | 6.1e-16 (3.5e-17) | 1.2e-16 (1.4e-17) | 2.3e-07 (2.6e-16) |
| 16 | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 1.5e-16 (1.4e-17) |  |
| 24 | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 1.4e-16 (1.4e-17) |  |
| 32 | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) |  |  |

### x 106-1000

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.5e-16 (1.7e-17) | 2.5e-16 (1.7e-17) | 2.5e-16 (1.7e-17) | 2.2e-16 (1.4e-17) | 2.5e-16 (1.7e-17) | 2.5e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 2.1e-16 (1.7e-17) |
| 2 | 4.8e-16 (1.7e-17) | 4.8e-16 (1.7e-17) | 4.8e-16 (1.7e-17) | 2.4e-16 (1.4e-17) | 4.8e-16 (1.7e-17) | 4.7e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 4.2e-16 (1.7e-17) |
| 4 | 8.1e-16 (1.7e-17) | 8.1e-16 (1.7e-17) | 8.1e-16 (1.7e-17) | 2.5e-16 (1.4e-17) | 8.1e-16 (1.7e-17) | 5.5e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 5.7e-16 (1.7e-17) |
| 8 | 1.2e-15 (1.7e-17) | 1.2e-15 (1.7e-17) | 1.2e-15 (1.7e-17) | 2.7e-16 (1.4e-17) | 1.2e-15 (1.7e-17) | 6.0e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 8.2e-16 (1.7e-17) |
| 16 | 2.1e-15 (1.7e-17) | 2.1e-15 (1.7e-17) | 2.1e-15 (1.7e-17) | 2.7e-16 (1.4e-17) | 2.1e-15 (1.7e-17) | 2.1e-15 (1.7e-17) | 1.1e-16 (7.0e-18) |  |
| 24 | 3.2e-15 (1.7e-17) | 3.2e-15 (1.7e-17) | 3.2e-15 (1.7e-17) | 1.1e-15 (1.4e-17) | 3.2e-15 (1.7e-17) | 3.2e-15 (1.7e-17) | 1.3e-16 (6.9e-18) |  |
| 32 | 4.0e-15 (1.7e-17) | 4.0e-15 (1.7e-17) | 4.0e-15 (1.7e-17) | 4.0e-15 (1.7e-17) | 4.0e-15 (1.7e-17) | 4.0e-15 (1.7e-17) |  |  |
