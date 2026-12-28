# Minimal fit lengths in the boys 6.0.3 construction

The fits are those of the library's `tools/fits.py` construction (Chebyshev interpolation,
the quotient denominator from three neighbouring interpolations, numerator refitted to the
rounded denominator, and the order-dependent `exp(x) F_n(x)` scaling). Only the lengths of
the polynomial and of the quotient numerator and denominator were varied as inputs. The
bounds below are the largest proved relative errors over all orders, intervals, packs,
divisions and exponential choices, relative to `F_n(x)`, rounded down to the shown digits.

Double precision requires a relative bound of `1e-14`; single precision of `3e-7` on a CUDA
device (`kRelativeBoundF32` in boys 6.0.3). "Shorter" bounds are the smallest certified
bound among the candidates of one shorter length; all quotient splits of that length fail.
Shorter lengths were also checked by the scan logs; they were not all individually run
through the prover.

## Double precision

| Width | Shortest polynomial | Bound | Next shorter polynomial | Bound | Shortest quotient | Bound | Next shorter quotient splits | Bounds range |
| ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 1/16 | 7 | 1.04e-15 | 6 | 2.09e-13 | 7 `[4/2]` | 7.74e-16 | 6 | 1.82e-14 to 3.87e-13 |
| 1/2 | 10 | 7.15e-15 | 9 | 1.12e-14 | 8 `[2/5]` | 9.19e-15 | 7 | 1.04e-12 to 4.41e-11 |
| 2 | 13 | 7.66e-15 | 12 | 1.36e-13 | 11 `[5/5]` | 7.84e-15 | 10 | 3.14e-13 to 1.57e-10 |
| 4 | 17 | 8.71e-15 | 16 | 1.60e-14 | 14 `[10/3]` | 7.45e-15 | 13 | 1.75e-14 to 1.16e-10 |

The full logs are `prover-minimal.txt` (widths 1/16, 1/2, 2, 4; minimal candidates and
failing neighbors), `prover-shipped.txt` (the fitted options written by boys 6.0.3), and
`prover-shorter.txt` (all quotient splits of the one-shorter lengths and the one-shorter
polynomials). The library ships polynomials/quotients of lengths 7/7, 10/9, 14/12 at widths
1/16, 1/2, 2 and does not ship width 4.

## Single precision

| Width | Shortest polynomial | Bound | Next shorter polynomial | Bound | Shortest quotient | Bound | Next shorter quotient splits | Bounds range |
| ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 1/16 | 4 | 1.34e-7 | 3 | 2.64e-6 (Horner) | 4 `[2/1]` | 1.25e-7 | 3 | 1.29e-6 |
| 1/2 | 5 | 2.08e-7 | 4 | 4.43e-6 | 5 `[3/1]` | 1.23e-7 | 4 | 1.85e-6 to 5.50e-6 |
| 2 | 8 | 1.83e-7 | 7 | 6.57e-7 | 7 `[3/3]` | 1.23e-7 | 6 | 8.13e-7 to 1.70e-6 |

The library ships 4/4, 5/5 and 9/8 at widths 1/16, 1/2 and 2. At width 4 it ships no single
precision fit; a quotient of length 8 passes at 2.78e-7 while the length-9 polynomial bound
is 9.77e-7.

## Where the length is set

`where-length-set.txt` is the scan output (`explore_where.py`) for the shortest fits. At
widths 1/2, 2 and 4 the worst cases are in low orders (n = 1 to 4) at small x (up to about
12 bohr); at width 1/16 the rounding estimate is flat across the orders (about
2e-16 to 4e-16), so no single order sets the length.
