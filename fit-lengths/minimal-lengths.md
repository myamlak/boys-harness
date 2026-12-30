# Minimal fit lengths in the boys 6.0.3 construction

The fits are those of the library's `tools/fits.py` construction (Chebyshev interpolation, the quotient
denominator from three neighbouring rational interpolants, the numerator refitted to the rounded denominator,
and the order-dependent `exp(x) F_n(x)` scaling). Only the lengths of the polynomial and of the quotient
numerator and denominator were changed. Bounds are the largest proved relative errors over all orders,
intervals, evaluation schemes and divisions, relative to `F_n(x)`. In single precision each bound is the larger
of the processor (`fp32`) and the device (`device`) bound. A length is certified when its bound is at or below
the requirement and the length one shorter is not. Lengths count stored coefficients: a polynomial of degree d
stores d+1, a quotient [m/k] stores (m+1)+k.

## Double precision (requirement 1e-14)

Bounds of the shortest fits are the largest over Clenshaw summation and Horner's scheme. Bounds of the fits
one shorter are the smallest over the evaluation schemes and, for quotients, over all types.

| Width | Shortest polynomial (bound) | One shorter | Shortest quotient (bound) | One shorter, best type | Shipped |
| ---: | ---: | ---: | --- | ---: | ---: |
| 1/16 | 7 (1.04e-15) | 6: 2.09e-13 | 7 [4/2] (7.74e-16) | 6 [3/2]: 1.82e-14 | 7/7 |
| 1/2 | 10 (7.15e-15) | 9: 1.09e-14 | 8 [2/5] (9.19e-15) | 7: 1.04e-12 | 10/9 |
| 2 | 13 (7.66e-15) | 12: 1.36e-13 | 11 [5/5] (7.84e-15) | 10: 3.14e-13 | 14/12 |
| 4 | 17 (8.71e-15) | 16: 1.60e-14 | 14 [10/3] (7.45e-15) | 13 [4/8]: 1.75e-14 | not shipped |

## Single precision (requirement 3e-7)

Each bound is the larger of the processor (`fp32`) and device (`device`) bound, with the same rules as above.

| Width | Shortest polynomial (bound) | One shorter | Shortest quotient (bound) | One shorter, best type | Shipped |
| ---: | ---: | ---: | --- | ---: | ---: |
| 1/16 | 4 (1.35e-7) | 3: 2.64e-6 (Horner's scheme only) | 4 [2/1] (1.26e-7) | 3 [1/1]: 1.29e-6 | 4/4 |
| 1/2 | 5 (2.34e-7) | 4: 4.37e-6 | 5 [3/1] (1.77e-7) | 4 [2/1]: 1.85e-6 | 5/5 |
| 2 | 8 (2.60e-7) | 7: 5.92e-7 | 7 [3/3] (2.05e-7) | 6 [3/2]: 8.13e-7 | 9/8 |

At width 4 no single-precision fit tried passes on the device (the quotient of length 8 has processor bound
2.78e-7 and device bound 4.38e-7).

## Sampled errors

`scan-widths.txt`, `scan-width4.txt` and `scan-width4-short.txt` give the largest sampled relative errors
(65 points per interval, every order, rounding estimate added). They give the shortest measured lengths
7/6, 9/8, 13/11 and 16/14 (polynomial/quotient) at widths 1/16, 1/2, 2 and 4 in double precision, and the
certified lengths in single precision.

## Files

- `prover-minimal.txt`: prover output for the shortest certified fits (and, at widths 1/2 and 1/16, some
  one-shorter candidates).
- `prover-shipped.txt`: prover output for the fits shipped by boys 6.0.3.
- `prover-shorter.txt`: prover output for every quotient type one coefficient shorter and for the one-shorter
  polynomials at widths 1/16, 1/2 and 2.
- `prover-wide-poly16.txt`: prover output with the width-4 polynomial of 16 coefficients (degree 15).
- `where-length-set.txt`: locations of the largest sampled errors.
- `published-interval/`: certificates for F_0 on [11.90, 28.99] at absolute requirement 5e-14.
