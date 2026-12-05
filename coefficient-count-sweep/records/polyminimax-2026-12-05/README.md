# Matched coefficient counts: polynomial minimax

For the 45 range-and-requirement cases of the coefficient-count paper, this
record gives the smallest degree of a minimax polynomial on `[x0, x0+W]` that
meets the requirement on the test grid. The polynomial count is degree + 1.

The Chebyshev interpolation counts and rational counts are the already
deposited values. Against the minimax polynomial count, the rational count is
smaller in 35 cases, equal in 10 and larger in none.

## Method

The solver is a Remez exchange in the Chebyshev basis on a 4001-point grid. The
reference function is evaluated at 60 decimal digits. For each case the search
starts at the Chebyshev count minus ten and stops at the first degree whose
polynomial meets the requirement on the grid. The published case is a built-in
check: absolute `5e-14` on `[x0, x1]` must return the proved polynomial minimum
of 18.

## Files

- `polyminimax.py`: the solver and the case table.
- `polyminimax.csv`: the 45 per-case counts and Remez errors.

## Run

    python -I polyminimax.py

Expected final lines:

    summary: rational smaller 35, equal 10, larger 0
    published-case polynomial minimum: 18

Requires numpy and mpmath.
