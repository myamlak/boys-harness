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
- real-valued diagonal rational count: N_rat = 1 + (L + ln 4) / mu(kappa(W)).

The slope is the least-squares fit of log2 count against log2 W over the
thirteen widths, the estimator the main text names. The three requirements are
relative 1e-13, absolute 5e-14 and relative 1e-14, with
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

## Run

    python model_values.py > model_values.json

Needs mpmath and numpy. The output is deterministic.
