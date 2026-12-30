# Comparison of libraries for the Boys function

- 2026-12-30, Quadro T1000
- nvcc: Cuda compilation tools, release 13.3, V13.3.73, -O3 -arch=native
- boys: v6.1.0
- fabo: https://github.com/LXYan2333/fabo, commit 028a6f4e2ac1d5ceb281427af3ab9b232b0c8d75

Times are nanoseconds for one argument x with all the orders the call computes, the shortest of many. The first and the second half of the runs differ by up to 33 %.

## all orders, used in the kernel, calls of benzene

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.77 | 1.11 | 1.66 | 0.56 | 0.61 | **0.37** | 0.45 | 1.45 |
| 1 | 1.03 | 1.53 | 1.95 | 0.75 | 0.83 | **0.52** | 0.61 | 2.82 |
| 2 | 1.24 | 1.88 | 2.22 | 0.95 | 1.02 | **0.66** | 0.76 | 3.63 |
| 3 | 1.45 | 2.25 | 2.50 | 1.14 | 1.17 | **0.79** | 0.92 | 4.50 |
| 4 | 1.54 | 2.43 | 2.58 | 1.32 | 1.26 | **0.93** | 1.16 | 5.30 |
| 5 | 1.70 | 2.69 | 2.60 | 1.50 | 1.40 | **1.07** | 1.35 | 5.98 |
| 6 | 1.71 | 3.10 | 2.02 | 1.66 | 1.35 | **1.18** | 1.54 | 5.48 |
| 7 | 1.89 | 3.09 | 1.85 | 1.84 | 1.34 | **1.31** | 1.74 | 5.75 |
| 8 | 2.01 | 2.19 | 1.97 | 2.00 | 1.46 | **1.44** | 1.91 | 3.29 |
| all calls | 1.11 | 1.67 | 2.06 | 0.84 | 0.90 | **0.58** | 0.69 | 3.08 |

## all orders, used in the kernel, x 0-32

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.61 | 0.78 | 1.05 | 0.61 | 0.45 | **0.44** | 0.47 | 1.75 |
| 2 | 0.98 | 1.61 | 1.27 | 0.95 | 0.69 | **0.67** | 0.74 | 4.10 |
| 4 | 1.35 | 2.79 | 1.51 | 1.31 | 0.96 | **0.94** | 1.16 | 5.68 |
| 8 | 2.06 | 5.17 | 1.98 | 2.02 | 1.50 | **1.46** | 1.93 | 8.52 |
| 16 | 3.78 | 11.39 | **3.06** | 3.45 | 3.76 | 3.78 | 3.73 |  |
| 24 | 5.34 | 18.76 | **4.46** | 4.89 | 5.34 | 5.31 | 5.79 |  |

## all orders, used in the kernel, x 32-60

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.61 | 0.62 | 0.62 | 0.60 | 0.45 | 0.44 | **0.42** | 0.56 |
| 2 | 0.98 | 1.02 | 1.01 | 0.94 | 0.68 | **0.66** | 0.74 | 1.14 |
| 4 | 1.33 | 1.39 | 1.39 | 1.31 | 0.97 | **0.95** | 1.16 | 1.67 |
| 8 | 2.06 | 2.10 | 2.09 | 2.01 | 1.48 | **1.45** | 1.92 | 2.75 |
| 16 | 3.78 | 3.74 | 3.82 | **3.44** | 3.79 | 3.81 | 3.76 |  |
| 24 | 5.38 | 5.38 | 5.27 | **4.88** | 5.33 | 5.35 | 5.75 |  |

## all orders, used in the kernel, x 60-106

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.62 | 0.62 | 0.62 | 0.62 | **0.33** | 0.45 | 0.41 | 0.55 |
| 2 | 0.99 | 1.01 | 1.01 | 0.94 | **0.58** | 0.68 | 0.74 | 1.12 |
| 4 | 1.35 | 1.39 | 1.39 | 1.32 | **0.74** | 0.94 | 1.17 | 1.67 |
| 8 | 2.07 | 2.09 | 2.10 | 2.03 | **1.12** | 1.44 | 1.93 | 2.77 |
| 16 | 3.86 | 3.82 | 3.85 | **3.46** | 3.83 | 3.80 | 3.75 |  |
| 24 | 5.15 | 5.48 | 5.47 | **4.89** | 5.22 | 5.51 | 5.80 |  |

## all orders, used in the kernel, x 106-1000

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **0.33** | 0.36 | 0.36 | 0.74 | 0.33 | 0.45 | 0.48 | 0.56 |
| 2 | **0.56** | 0.60 | 0.60 | 0.95 | 0.57 | 0.67 | 0.75 | 1.13 |
| 4 | 0.78 | 0.78 | 0.76 | 1.32 | **0.75** | 0.93 | 1.16 | 1.68 |
| 8 | 1.12 | 1.14 | 1.15 | 2.04 | **1.12** | 1.45 | 1.95 | 2.76 |
| 16 | **2.09** | 2.11 | 2.09 | 3.45 | 2.11 | 2.10 | 3.75 |  |
| 24 | 2.97 | 2.99 | 2.99 | 4.91 | **2.88** | 2.93 | 5.81 |  |

## all orders, stored, x 0-32

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.61 | 0.69 | 1.02 | 0.61 | **0.37** | 0.41 | 0.47 | 1.72 |
| 2 | 0.88 | 1.95 | 1.18 | 0.86 | 0.60 | **0.59** | 0.77 | 4.00 |
| 4 | 1.25 | 3.26 | 1.42 | 1.19 | 0.81 | **0.78** | 1.05 | 5.52 |
| 8 | 1.84 | 5.84 | 1.80 | 1.78 | 1.25 | **1.24** | 1.80 | 8.26 |
| 16 | 3.04 | 12.41 | **2.63** | 3.21 | 3.09 | 3.25 | 3.53 |  |
| 24 | 4.23 | 20.74 | **3.92** | 4.70 | 4.23 | 4.58 | 5.49 |  |

## all orders, stored, x 32-60

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.60 | 0.61 | 0.60 | 0.60 | **0.37** | 0.41 | 0.41 | 0.53 |
| 2 | 0.92 | 0.95 | 0.93 | 0.86 | 0.61 | **0.59** | 0.76 | 1.05 |
| 4 | 1.25 | 1.28 | 1.26 | 1.21 | 0.81 | **0.77** | 1.01 | 1.53 |
| 8 | 1.82 | 1.87 | 1.86 | 1.80 | 1.27 | **1.21** | 1.75 | 2.50 |
| 16 | **3.03** | 3.29 | 3.35 | 3.29 | 3.04 | 3.28 | 3.60 |  |
| 24 | 4.23 | 4.67 | 4.66 | 4.50 | **4.23** | 4.57 | 5.53 |  |

## all orders, stored, x 60-106

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.61 | 0.62 | 0.62 | 0.62 | **0.30** | 0.38 | 0.40 | 0.53 |
| 2 | 0.87 | 0.91 | 0.96 | 0.84 | **0.48** | 0.56 | 0.74 | 1.04 |
| 4 | 1.21 | 1.25 | 1.27 | 1.20 | **0.62** | 0.77 | 1.04 | 1.53 |
| 8 | 1.84 | 1.87 | 1.86 | 1.82 | **0.87** | 1.21 | 1.78 | 2.50 |
| 16 | **3.06** | 3.39 | 3.37 | 3.36 | 3.09 | 3.33 | 3.68 |  |
| 24 | 4.25 | 4.81 | 4.80 | 4.72 | **4.24** | 4.66 | 5.55 |  |

## all orders, stored, x 106-1000

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | **0.30** | 0.33 | 0.33 | 0.73 | 0.30 | 0.37 | 0.48 | 0.53 |
| 2 | 0.49 | 0.50 | 0.51 | 0.99 | **0.49** | 0.55 | 0.76 | 1.04 |
| 4 | 0.62 | 0.65 | 0.64 | 1.23 | **0.61** | 0.79 | 1.04 | 1.53 |
| 8 | 0.87 | **0.87** | 0.88 | 1.82 | 0.88 | 1.21 | 1.76 | 2.51 |
| 16 | 1.58 | **1.52** | 1.57 | 3.43 | 1.59 | 1.53 | 3.76 |  |
| 24 | **2.19** | 2.23 | 2.24 | 5.03 | 2.19 | 2.22 | 5.82 |  |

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

### x 32-60

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.1e-16 (2.9e-17) | 2.1e-16 (2.9e-17) | 2.1e-16 (2.9e-17) | 2.1e-16 (2.9e-17) | 2.6e-16 (3.7e-17) | 2.6e-16 (3.7e-17) | 1.8e-16 (2.6e-17) | 1.4e-15 (2.3e-16) |
| 2 | 2.3e-16 (2.9e-17) | 2.3e-16 (2.9e-17) | 2.3e-16 (2.9e-17) | 2.3e-16 (2.9e-17) | 4.3e-16 (3.7e-17) | 4.3e-16 (3.7e-17) | 1.2e-16 (1.4e-17) | 1.8e-12 (2.3e-16) |
| 4 | 2.4e-16 (2.9e-17) | 2.4e-16 (2.9e-17) | 2.4e-16 (2.9e-17) | 2.4e-16 (2.9e-17) | 5.5e-16 (3.7e-17) | 5.5e-16 (3.7e-17) | 1.7e-16 (1.4e-17) | 2.3e-10 (2.3e-16) |
| 8 | 2.7e-16 (2.9e-17) | 2.7e-16 (2.9e-17) | 2.7e-16 (2.9e-17) | 2.7e-16 (2.9e-17) | 6.0e-16 (3.7e-17) | 6.0e-16 (3.7e-17) | 1.2e-16 (1.4e-17) | 2.3e-07 (2.6e-16) |
| 16 | 2.8e-16 (2.9e-17) | 2.8e-16 (2.9e-17) | 2.8e-16 (2.9e-17) | 2.8e-16 (2.9e-17) | 2.8e-16 (2.9e-17) | 2.8e-16 (2.9e-17) | 1.1e-16 (1.4e-17) |  |
| 24 | 2.8e-16 (2.9e-17) | 2.8e-16 (2.9e-17) | 2.8e-16 (2.9e-17) | 2.8e-16 (2.9e-17) | 2.8e-16 (2.9e-17) | 2.8e-16 (2.9e-17) | 1.1e-16 (1.4e-17) |  |

### x 60-106

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 1.5e-16 (1.4e-17) | 1.5e-16 (1.4e-17) | 1.5e-16 (1.4e-17) | 1.5e-16 (1.4e-17) | 2.1e-16 (2.3e-17) | 1.9e-16 (2.0e-17) | 8.0e-17 (7.4e-18) | 2.1e-16 (2.3e-17) |
| 2 | 2.1e-16 (1.4e-17) | 2.1e-16 (1.4e-17) | 2.1e-16 (1.4e-17) | 2.1e-16 (1.4e-17) | 5.1e-16 (2.3e-17) | 4.6e-16 (2.0e-17) | 1.1e-16 (7.0e-18) | 4.4e-16 (2.3e-17) |
| 4 | 2.3e-16 (1.4e-17) | 2.3e-16 (1.4e-17) | 2.3e-16 (1.4e-17) | 2.3e-16 (1.4e-17) | 7.8e-16 (2.3e-17) | 5.7e-16 (2.0e-17) | 1.1e-16 (7.0e-18) | 5.5e-16 (2.3e-17) |
| 8 | 2.6e-16 (1.4e-17) | 2.6e-16 (1.4e-17) | 2.6e-16 (1.4e-17) | 2.6e-16 (1.4e-17) | 1.2e-15 (2.3e-17) | 6.0e-16 (2.0e-17) | 1.2e-16 (7.4e-18) | 7.7e-16 (2.3e-17) |
| 16 | 2.7e-16 (1.4e-17) | 2.7e-16 (1.4e-17) | 2.7e-16 (1.4e-17) | 2.7e-16 (1.4e-17) | 2.7e-16 (1.4e-17) | 2.7e-16 (1.4e-17) | 1.6e-16 (7.0e-18) |  |
| 24 | 2.8e-16 (1.4e-17) | 2.8e-16 (1.4e-17) | 2.8e-16 (1.4e-17) | 2.8e-16 (1.4e-17) | 2.8e-16 (1.4e-17) | 2.8e-16 (1.4e-17) | 1.4e-16 (7.0e-18) |  |

### x 106-1000

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | boys, function table, table for large x | boys, function table, fine grid | boys, function table, fine grid, table for large x | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 2.5e-16 (1.7e-17) | 2.5e-16 (1.7e-17) | 2.5e-16 (1.7e-17) | 2.2e-16 (1.4e-17) | 2.5e-16 (1.7e-17) | 2.5e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 2.1e-16 (1.7e-17) |
| 2 | 4.8e-16 (1.7e-17) | 4.8e-16 (1.7e-17) | 4.8e-16 (1.7e-17) | 2.4e-16 (1.4e-17) | 4.8e-16 (1.7e-17) | 4.7e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 4.2e-16 (1.7e-17) |
| 4 | 8.1e-16 (1.7e-17) | 8.1e-16 (1.7e-17) | 8.1e-16 (1.7e-17) | 2.5e-16 (1.4e-17) | 8.1e-16 (1.7e-17) | 5.5e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 5.7e-16 (1.7e-17) |
| 8 | 1.2e-15 (1.7e-17) | 1.2e-15 (1.7e-17) | 1.2e-15 (1.7e-17) | 2.7e-16 (1.4e-17) | 1.2e-15 (1.7e-17) | 6.0e-16 (1.9e-17) | 1.1e-16 (7.0e-18) | 8.2e-16 (1.7e-17) |
| 16 | 2.1e-15 (1.7e-17) | 2.1e-15 (1.7e-17) | 2.1e-15 (1.7e-17) | 2.7e-16 (1.4e-17) | 2.1e-15 (1.7e-17) | 2.1e-15 (1.7e-17) | 1.1e-16 (7.0e-18) |  |
| 24 | 3.2e-15 (1.7e-17) | 3.2e-15 (1.7e-17) | 3.2e-15 (1.7e-17) | 1.1e-15 (1.4e-17) | 3.2e-15 (1.7e-17) | 3.2e-15 (1.7e-17) | 1.3e-16 (6.9e-18) |  |
