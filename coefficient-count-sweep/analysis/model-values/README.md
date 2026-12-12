# Paper C's width-model values

`model_values.py` computes the model values the main text's width-slope
subsection quotes, from the model's own equations and no measurement. The
script prints `model_values.json`.

## What it computes

For each requirement, the model's counts over the thirteen scaling widths
(W = 2^-7 ... 2^5) at a = x0 = 11.899848152108484:

- Chebyshev: N_cheb = 1 + (L + ln C_c) / ln(1/kappa(W)), real-valued, with
  C_c = 0.025 at the centre and the measured band 0.021 to 0.032 at its edges;
- off-diagonal even stored count: 2 ceil((L + ln 4) / (2 mu(kappa(W))));
- real-valued diagonal rational count: N_rat = 1 + (L + ln 4) / mu(kappa(W));
- odd admissible diagonal rational count: I_rat = 2 ceil((N_rat - 1) / 2) + 1,
  the diagonal type storing an odd count.

Unless a field names another estimator, its slope is the least-squares fit of
log2 count against log2 W over the thirteen widths. The secant estimator is
(log2 N(2^5) - log2 N(2^-7)) / 12 over the twelve octaves. The `_3pt` fields
are least-squares fits over the last three widths only, 2^3, 2^4 and 2^5, the
estimator the main text uses for the local exponent. The three requirements
are relative 1e-13, absolute 5e-14 and relative 1e-14, with
L = ln(1/eps) or L = ln(F_0(x0)/eps).

## Values at the centre (C_c = 0.025)

| Requirement | Chebyshev slope | even slope | real slope | even gap | real gap |
| --- | --- | --- | --- | --- | --- |
| rel 1e-13 | 0.2052 | 0.1532 | 0.1424 | 0.0520 | 0.0628 |
| abs 5e-14 | 0.2045 | 0.1532 | 0.1419 | 0.0513 | 0.0626 |
| rel 1e-14 | 0.2073 | 0.1512 | 0.1438 | 0.0561 | 0.0634 |

Across the three requirements and the measured C_c band the gaps span 0.0511
to 0.0563 on the off-diagonal even counts and 0.0624 to 0.0636 on the
real-valued diagonal counts, printed to three decimals as 0.051-0.056 and
0.062-0.064. The Chebyshev slope moves by at most 0.0005 within a requirement
across the band and spans 0.2045 to 0.2073 across requirements and band, so
less than 0.003 in both readings.

The odd-count, secant and last-three-width values at the centre:

| Requirement | odd slope | Chebyshev secant | Chebyshev 3-pt | rational 3-pt |
| --- | --- | --- | --- | --- |
| rel 1e-13 | 0.1331 | 0.2137 | 0.3933 | 0.2064 |
| abs 5e-14 | 0.1331 | 0.2131 | 0.3927 | 0.2060 |
| rel 1e-14 | 0.1318 | 0.2158 | 0.3951 | 0.2076 |

The odd-count slope does not depend on C_c: it is 0.1331 at relative 1e-13
and at the absolute requirement, and 0.1318 at relative 1e-14, repeated beside
each C_c entry in the JSON so the records stay uniform. The Chebyshev secant
spans 0.2131 to 0.2158 at the centre and 0.2129 to 0.2160 over the band edges,
the main text's 0.213-0.216. The last-three-width slopes span 0.3926 to 0.3952
for Chebyshev and 0.2060 to 0.2076 for the real-valued rational count; the
main text quotes 0.393 and 0.206 at relative 1e-13 and 0.395 and 0.208 at
relative 1e-14. In the JSON these are `odd_slope`, `cheb_secant`,
`cheb_slope_3pt` and `real_slope_3pt`.

## Run

    python model_values.py > model_values.json

Needs mpmath and numpy. The output is deterministic.
