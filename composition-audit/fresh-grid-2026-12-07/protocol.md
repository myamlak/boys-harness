# Pre-registered protocol: fresh-grid transport test, revision 2

Committed and tagged before any fresh measurement. The tag proves the plan
preceded the data. The frozen premises are in `frozen.json`; the arguments are
in `arguments-plan.json` and `arguments-plan.csv`.

## Amendment: why this revision exists

Revision 1 (tag `fresh-grid-prereg-2026-12-06`) was withdrawn before any cell
was measured. Two of its generic values narrow to the same bf16 value as other
values: 25.659 and 25.582 both to 25.625, and 20.114 and 20.12 both to 20.125.
The driver requires the per-lane arguments to be distinct, so revision 1 could
not be emitted. No cells were produced from it.

Revision 2 keeps the seed (20261206), the region mix (9 in A, 13 in B, 4 in the
far region), the exact values (3.0 and 9.5 in A, 20.0 in B, 35.0 in the far
region) and every test below. It adds one rejection rule to the stated
generator: a draw whose fp16 or bf16 narrowing coincides with that of an
accepted value is redrawn. `frozen.json` and `analyse_fresh.py` are unchanged
from revision 1 byte for byte.

## What is measured

The full 36-configuration interaction cube is measured on the 26 fresh
arguments at `boys` v5.0.0 (revision `482fd3388c276091834a6c12a642d9de2481c9f2`),
on both multiply-add routes, by the deposited `measure_interaction.cpp` with a
run-time grid (`--grid arguments-plan.csv`). The reference is the 60-digit
generator on the driver's emitted per-lane arguments.

Eight rows are reported: {fused, separate} x {fp64, fp32} x {D21 paths, D84
pooled}. D21 is evaluated on each of the four paths and reported per path, plus
the worst path.

## Tests, fixed now

1. **Coverage test (the main result).** At every fresh point t and every
   configuration a of the cube (pathwise for D21 on each path, pooled for D84),
   check

       |N(a)| <= sum_alpha G_alpha |c_hat_alpha(t)| + kappa_joint * eta_frozen
                 + sum_alpha G_alpha delta_alpha,

   where c_hat comes from the design configurations only, measured at t, and
   N(a) is the full cube's measured non-additive part at t. Report the number
   of failing (point, configuration) pairs, the largest ratio |N(a)|/bound and
   where it occurs. **Pass = zero failures.**
2. **Premise check.** Compute the fresh archive's own observed eta_Q(t) on the
   full cube at each point. Report max_t eta_Q(t) / eta_frozen per row. If it
   exceeds 1 anywhere, premise (ii) of Theorem 1 failed there: report that as
   the finding and report the coverage test anyway.
3. **Pointwise family-bound ratio.** As in S9.5: the largest pointwise ratio of
   family to full bound on the fresh grid, per row. Descriptive, not pass/fail.
4. **Rejection counts.** The certified per-interaction rejection test of
   Corollary 2 with eta_frozen in place of the measured eta^+: the number of
   points rejecting the additive branch, per row. Descriptive.

## Self-check before the fresh data is used

`analyse_fresh.py` run on the old archive with the frozen scalars must
reproduce the deposited results: the bound covers every point, the fp64
pathwise ratio is 1.011051, and the worst fp32 ratio is 1.705403. A failure of
the self-check stops the analysis and the script is fixed first, separately,
with a note saying what changed and why.

## Honest outcomes

The results are reported whatever they are. If the premise fails or coverage
fails, that is the result: the frozen bound did not transport, and the paper
says where. The protocol is not changed after seeing the data.
