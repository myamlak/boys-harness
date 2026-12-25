# Comparison of libraries for the Boys function

- 2026-12-25, Quadro T1000
- nvcc: Cuda compilation tools, release 13.3, V13.3.73, -O3 -arch=native
- boys: v6.0.0-3-g93be352
- fabo: https://github.com/LXYan2333/fabo, commit 028a6f4e2ac1d5ceb281427af3ab9b232b0c8d75

Times are nanoseconds for one argument x with all the orders the call computes, the shortest of many. The first and the second half of the runs differ by up to 21 %.

## all orders, used in the kernel, calls of water dimer

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- |
| 0 | 0.68 | 0.86 | 1.41 | **0.40** | 1.23 |
| 1 | 0.87 | 1.22 | 1.60 | **0.56** | 2.36 |
| 2 | 1.11 | 1.60 | 1.91 | **0.72** | 3.16 |
| 3 | 1.34 | 1.99 | 2.20 | **0.89** | 3.89 |
| 4 | 1.58 | 2.50 | 2.65 | **1.18** | 5.01 |
| 5 | 1.82 | 2.98 | 3.04 | **1.34** | 5.84 |
| 6 | 2.02 | 3.41 | 3.38 | **1.54** | 6.77 |
| 7 | 2.20 | 3.80 | 3.66 | **1.74** | 7.51 |
| 8 | 2.45 | 4.26 | 4.04 | **1.91** | 8.34 |
| 9 | 2.65 | 4.69 | 4.38 | **2.11** | 9.24 |
| 10 | 2.85 | 5.67 | 4.71 | **2.37** | 10.08 |
| 11 | 2.91 | 5.71 | 4.85 | **2.55** | 10.84 |
| 12 | 3.18 | 6.74 | 5.19 | **2.79** | 11.61 |
| 13 | 3.55 | 6.93 | 5.69 | **3.03** |  |
| 14 | 3.58 | 7.01 | 5.83 | **3.26** |  |
| 15 | **3.35** | 7.14 | 5.64 | 3.47 |  |
| 16 | **3.48** | 6.78 | 5.90 | 3.72 |  |
| 17 | **3.65** | 7.14 | 6.36 | 3.96 |  |
| 18 | 3.84 | 4.26 | **3.30** | 4.20 |  |
| all calls | 1.67 | 2.74 | 2.81 | **1.24** |  |

## all orders, used in the kernel, x 0-32

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- |
| 0 | 0.61 | 0.79 | 1.03 | **0.47** | 1.73 |
| 2 | 0.99 | 1.61 | 1.27 | **0.73** | 4.10 |
| 4 | 1.36 | 2.78 | 1.53 | **1.16** | 5.65 |
| 8 | 2.06 | 5.09 | 1.99 | **1.95** | 8.55 |
| 16 | 3.74 | 11.10 | **3.06** | 3.75 |  |
| 24 | 5.18 | 18.27 | **4.44** | 5.78 |  |
| 32 | 6.84 | 25.79 | **5.42** |  |  |

## all orders, used in the kernel, x 32-106

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- |
| 0 | 0.63 | 0.63 | 0.63 | **0.46** | 0.55 |
| 2 | 0.99 | 0.99 | 1.01 | **0.74** | 1.13 |
| 4 | 1.35 | 1.36 | 1.38 | **1.13** | 1.67 |
| 8 | 2.05 | 2.09 | 2.10 | **1.95** | 2.73 |
| 16 | 3.81 | 3.84 | 3.84 | **3.73** |  |
| 24 | **5.48** | 5.51 | 5.51 | 5.76 |  |
| 32 | **6.98** | 7.15 | 7.12 |  |  |

## all orders, used in the kernel, x 106-1000

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- |
| 0 | **0.33** | 0.36 | 0.36 | 0.47 | 0.55 |
| 2 | **0.57** | 0.60 | 0.59 | 0.74 | 1.13 |
| 4 | **0.75** | 0.77 | 0.78 | 1.16 | 1.65 |
| 8 | **1.11** | 1.14 | 1.16 | 1.93 | 2.76 |
| 16 | **2.05** | 2.07 | 2.09 | 3.77 |  |
| 24 | **2.92** | 2.93 | 2.96 | 5.75 |  |
| 32 | 3.77 | 3.79 | **3.76** |  |  |

## all orders, stored, x 0-32

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- |
| 0 | 0.60 | 0.70 | 1.03 | **0.44** | 1.72 |
| 2 | 0.88 | 1.97 | 1.19 | **0.72** | 4.02 |
| 4 | 1.24 | 3.25 | 1.40 | **1.01** | 5.55 |
| 8 | 1.85 | 5.84 | 1.81 | **1.77** | 8.31 |
| 16 | 3.10 | 12.67 | **2.60** | 3.44 |  |
| 24 | 4.25 | 20.26 | **3.89** | 5.63 |  |
| 32 | 5.42 | 27.92 | **4.48** |  |  |

## all orders, stored, x 32-106

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- |
| 0 | 0.63 | 0.63 | 0.63 | **0.44** | 0.53 |
| 2 | 0.89 | 0.93 | 0.91 | **0.72** | 1.04 |
| 4 | 1.22 | 1.27 | 1.27 | **1.02** | 1.53 |
| 8 | 1.85 | 1.83 | 1.88 | **1.79** | 2.50 |
| 16 | **3.05** | 3.37 | 3.33 | 3.52 |  |
| 24 | **4.25** | 4.72 | 4.76 | 5.61 |  |
| 32 | **5.47** | 6.09 | 6.02 |  |  |

## all orders, stored, x 106-1000

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- |
| 0 | **0.30** | 0.33 | 0.33 | 0.42 | 0.53 |
| 2 | **0.48** | 0.52 | 0.52 | 0.73 | 1.05 |
| 4 | **0.61** | 0.65 | 0.65 | 1.04 | 1.50 |
| 8 | 0.89 | 0.89 | **0.86** | 1.76 | 2.49 |
| 16 | 1.55 | **1.54** | 1.56 | 3.64 |  |
| 24 | **2.21** | 2.23 | 2.22 | 5.66 |  |
| 32 | 2.84 | **2.83** | 2.86 |  |  |

## Largest errors

Relative to F_n(x), and in brackets absolute, over all orders from 0 to n. The two are different promises: a method made for a small absolute error can lose all digits of the small values at high orders.

### x 0-32

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- |
| 0 | 2.3e-16 (1.3e-16) | 2.1e-16 (1.1e-16) | 2.1e-16 (1.1e-16) | 1.3e-16 (6.9e-17) | 5.9e-14 (1.5e-14) |
| 2 | 2.6e-16 (1.3e-16) | 2.1e-16 (1.1e-16) | 4.4e-16 (2.1e-16) | 1.4e-16 (5.6e-17) | 3.2e-11 (4.4e-14) |
| 4 | 2.7e-16 (1.3e-16) | 2.2e-16 (1.1e-16) | 5.7e-16 (1.9e-16) | 1.4e-16 (5.6e-17) | 3.3e-09 (1.3e-14) |
| 8 | 2.8e-16 (1.3e-16) | 2.4e-16 (1.1e-16) | 7.9e-16 (2.1e-16) | 1.3e-16 (6.1e-17) | 2.3e-06 (2.9e-14) |
| 16 | 2.8e-16 (1.3e-16) | 2.6e-16 (1.1e-16) | 1.2e-15 (2.3e-16) | 1.4e-16 (5.6e-17) |  |
| 24 | 2.9e-16 (1.3e-16) | 2.7e-16 (1.1e-16) | 1.2e-15 (2.2e-16) | 1.7e-16 (7.2e-17) |  |
| 32 | 2.9e-16 (1.3e-16) | 2.8e-16 (1.1e-16) | 1.1e-15 (2.3e-16) |  |  |

### x 32-106

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- |
| 0 | 2.2e-16 (2.8e-17) | 2.2e-16 (2.8e-17) | 2.2e-16 (2.8e-17) | 1.8e-16 (2.7e-17) | 1.4e-15 (2.1e-16) |
| 2 | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 1.2e-16 (1.4e-17) | 1.8e-12 (2.1e-16) |
| 4 | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 2.3e-16 (2.8e-17) | 1.6e-16 (1.4e-17) | 2.3e-10 (2.2e-16) |
| 8 | 2.6e-16 (2.8e-17) | 2.6e-16 (2.8e-17) | 2.6e-16 (2.8e-17) | 1.2e-16 (1.4e-17) | 2.3e-07 (2.6e-16) |
| 16 | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 1.5e-16 (1.4e-17) |  |
| 24 | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 1.4e-16 (1.4e-17) |  |
| 32 | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) | 2.8e-16 (2.8e-17) |  |  |

### x 106-1000

| n | boys, function table | boys, uniform horner orders | boys, narrow horner arguments reciprocal fast-exp | FABO | Vikhamar-Sandberg |
| --- | --- | --- | --- | --- | --- |
| 0 | 2.5e-16 (1.7e-17) | 2.5e-16 (1.7e-17) | 2.5e-16 (1.7e-17) | 1.1e-16 (7.0e-18) | 2.1e-16 (1.7e-17) |
| 2 | 4.8e-16 (1.7e-17) | 4.8e-16 (1.7e-17) | 4.8e-16 (1.7e-17) | 1.1e-16 (7.0e-18) | 4.2e-16 (1.7e-17) |
| 4 | 8.1e-16 (1.7e-17) | 8.1e-16 (1.7e-17) | 8.1e-16 (1.7e-17) | 1.1e-16 (7.0e-18) | 5.7e-16 (1.7e-17) |
| 8 | 1.2e-15 (1.7e-17) | 1.2e-15 (1.7e-17) | 1.2e-15 (1.7e-17) | 1.1e-16 (7.0e-18) | 8.2e-16 (1.7e-17) |
| 16 | 2.1e-15 (1.7e-17) | 2.1e-15 (1.7e-17) | 2.1e-15 (1.7e-17) | 1.1e-16 (7.0e-18) |  |
| 24 | 3.2e-15 (1.7e-17) | 3.2e-15 (1.7e-17) | 3.2e-15 (1.7e-17) | 1.3e-16 (6.9e-18) |  |
| 32 | 4.0e-15 (1.7e-17) | 4.0e-15 (1.7e-17) | 4.0e-15 (1.7e-17) |  |  |
