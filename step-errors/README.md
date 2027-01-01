# Errors of combined options from the errors of calculation steps: results

Many numerical programs have options that trade accuracy for speed. The error of every calculation step was determined for the few options
that the step reads, and followed to the final result. This gives an error bound for every combination of options (a *setting*).
The files hold these bounds and the errors of complete calculations, for the library boys, the solver MUMPS and molecular energies with PySCF.

`.npz` files are archives of arrays for NumPy (`numpy.load`). `.json` files are text. `SHA256SUMS` holds the SHA-256 checksums of all files
other than itself; `sha256sum -c SHA256SUMS` verifies them.
In all files the *usual estimate* is the error of the default setting plus the sizes of the effects of the single changed options.

## Library boys

Double precision, GCC 13.3.0 with `-std=c++23 -O2 -mavx2 -mfma -ffp-contract=off`. The bounds for version 6.1.1 follow from the programs
`tools/fit_bounds.py` and `tools/function_table.py` in the source of boys at the tag `v6.1.1`. The measured errors are maxima over the
arguments in `boys-arguments.txt`, compared with values of 40 digits.

| file | contents |
| --- | --- |
| `boys-steps.json` | bounds for the steps (`function_table`, `short_formula` and `carried_formula` for x >= 106, `exponential`, `library_exponential`, `fits`) and for every combination of steps (`bounds`; `no restart`: without the restart of the recursion). `restart` is 16, the largest number of recursion steps before the recursion starts again from a fit. The two recursion bounds of Table 2 of the article are 4u and 3u with u = 2^-53, rounded upwards to 4.5e-16 and 3.4e-16 |
| `boys-arguments.txt` | the 26,038 arguments of the tests, with 17 digits |
| `boys-settings.json` | largest measured errors and bounds for all 432 settings, named by the options that they read; see below |

`boys-settings.json` holds results for the 432 settings, which give 104 different calculations (`kinds`): 52 calculation classes for
x < 106, named by the options that they read (`bounds` and `errors`; `None` is the function table), each combined with the two values of the
large-argument option. For x >= 106 the calculation depends only on the large-argument option, so `large_arguments` gives the two bounds and
errors for that range (simple products, and products with corrections). `different_results` is the number of distinct results among the 104
calculations; `largest` and `largest_bound` are the largest measured error and the largest bound; `above` is the number of calculations with
an error above the bound; `arguments` is the number of arguments tested (26,038); `largest_at_zero` is the largest error for the argument 0, which was tested separately; `attained` lists three error-to-bound ratios found among
the settings. `runs` gives the number of settings with at most 1, 2 or 3 options changed from the default (11, 53 and 149), and `reached`
gives the number of different calculations reached by those settings (4, 11 and 26).

## Solver MUMPS

MUMPS 5.6.2, twelve options with two values, 44 linear systems. The number of a setting (0 to 4095) is written with twelve binary digits.
The first digit belongs to option 1, and 1 means the alternative value:
1 no refinement, 2 no pivoting, 3 small pivots replaced, 4 no scaling, 5 no matching, 6 factorisation in single precision, 7 residual in single precision,
8 ordering by minimum degree, 9 solution stored in single precision, 10 detection of zero pivots, 11 transposed matrix, 12 small elements removed.

| file | contents |
| --- | --- |
| `mumps-outputs.npz` | for every system the relative errors of all 4,096 settings (1 for errors above 1) |
| `mumps-differences.npz` | the same with the solution in the default setting in place of the exact solution |
| `mumps-steps.npz` | for every system 512 rows, one for each combination of the options 2, 3, 4, 5, 6, 8, 10, 11, 12 (option 2 in the highest digit). Columns 1 to 4: norm of v - MAv for four random vectors v. Columns 5 to 8: norm of Md for four random vectors d with the size of the rounding errors of the residual in double precision. Column 9: 1 if MUMPS reported an error |
| `mumps-certificate.json` | a proved bound for the error of every setting: if z are approximate solutions of Az = Dv for eight random vectors v, with the sums of the sizes of the elements of each row of A in the diagonal matrix D, then with a probability of 99 % the error of every vector x is at most `factor` times the norm of (b - Ax)/D, for all right-hand sides b. `lengths` holds the norms of z, and `remainders` bounds for the norms of (Dv - Az)/D. The bounds were compared with the errors of all 4,096 settings for five right-hand sides (one for unit_square), in two ways: `own residual` uses the residual of each solution, and `default solution` the residual of the solution in the default setting and the difference from it. For each right-hand side: number of bounds below 1 (`below_1`), numbers of accurate and of inaccurate settings with a bound of at most 1e-6 (`accepted`), bound for the default setting (`default_bound`), its error (`default_error`) and number of accurate settings (`accurate`). `exceeded` is the number of errors above their bound, `largest_ratio` the largest ratio of error to bound |
| `mumps-certificate.npz` | for every system the errors (first block), the bounds from the own residual and the bounds from the default solution, each with one row for every right-hand side and one column for every setting |
| `mumps-large.json`, `mumps-large.npz` | the same for four larger systems and two right-hand sides: the matrices bayer10 (13,436 rows) and c-62 (41,731 rows) of SuiteSparse, and diffusion and convection on a grid of 320 by 320 points (102,400 rows). For c-62 only the settings with 48 of the 512 combinations of the options 2, 3, 4, 5, 6, 8, 10, 11, 12 were run, those with the numbers 205 c modulo 512 for c = 0 to 47 |
| `mumps-error-analysis.json` | the error analysis of MUMPS (ICNTL(11) = 1) for the default setting: estimate of the relative error in the maximum norm (`estimate`) and the error in this norm (`error`) |
| `mumps-methods.json` | eleven ways to find the settings with an error of at most 1e-6 (`limit`) without the exact solution, see below |
| `mumps-table.csv` | the numbers of Table S2 for all 44 systems, written by `mumps/compare.py` |
| `mumps-solutions.json`, `mumps-solutions.npz` | four other exact solutions for 42 systems: summary, and arrays with the errors (first row) and bounds (second row) of all settings |
| `mumps-steps-computed-solution.npz` | the same as `mumps-steps.npz`, with the solution computed in the default setting in place of the exact solution |

The per-system columns "Model estimate", "Below 1", "Ratio" and "Confirmed" of Table S2 of the article are derived from `mumps-steps.npz` and
`mumps-outputs.npz` with the estimator of Section S3.3, and are stored in `mumps-table.csv`.

`mumps-methods.json` compares the methods for the 31 systems with an accurate default solution and some inaccurate settings, and for the eight
systems with an inaccurate default solution (`inaccurate_default`). `accurate` is the number of accurate settings of each system. For every method,
`accepted` gives for each system the numbers of accurate and of inaccurate settings that are accepted; `confirmed` is the share of the accurate
settings that are accepted and `wrong` the share of the accepted settings that are inaccurate, both averaged over the 31 systems; `mistakes` and
`mistakes_inaccurate_default` are the numbers of systems with an accepted inaccurate setting among the 31 and the eight. The two methods with random
settings use 515 of them, and `choices` holds the results for 20 and for 5 random choices, of which the numbers above are the means.
`other_solutions` describes how the settings accepted by the method `all settings and model estimate`, and the model estimates themselves, hold for the
four other solutions in `mumps-solutions.npz`: numbers of accepted and of wrongly accepted cases, the systems with wrong cases, the largest error, the
number of model estimates below 1, how many of them are exceeded, and the largest ratio of the error to the estimate.

## Molecular energies

PySCF 2.15.1, B3LYP, def2-SVP, energies in hartree. `molecules.json` holds the positions of the atoms in angstrom; it is written by `energies/molecules.py` from `MOLECULES` in `energies/calculation.py`. A setting has thirteen numbers, one for each option, counted from 0:

1. Coulomb energy: exact, density fitting
2. auxiliary functions: def2-universal-jkfit, def2-universal-jfit, ahlrichs
3. threshold: 1e-13, 1e-6, 1e-4
4. to 6. the same for the exchange energy
7. radial points: 75, 50, 35, 25
8. angular points: 302, 590, 194, 110
9. radial formula: treutler_ahlrichs, gauss_chebyshev, mura_knowles
10. fewer angular points near the nuclei: nwchem_prune, treutler_prune, none
11. division of space: original_becke, stratmann
12. atomic radii: treutler_atomic_radii_adjust, becke_atomic_radii_adjust, none
13. limit for the gradient: 1e-5, 1e-4, 1e-3

| file | contents |
| --- | --- |
| `dft-steps-MOLECULE.npz` | reference `energy`; errors of the steps at the density of the reference: Coulomb `dJ`, exchange `dK` (six variants: three thresholds, then three sets of auxiliary functions), integration `dX` (864 variants, options 7 to 12 with the last one running fastest), and the errors of the gradient `gJ`, `gK`, `gX`; differences of the orbital energies `gap`; `norm_check`, the PySCF norm of the final gradient of the reference calculation; second derivative `hessian` and its smallest eigenvalue `lowest`. `hessian` is stored with a factor 1/2 relative to the second derivative in the paper's norm: with the weights 4(eps_a - eps_i) its smallest generalized eigenvalue is `lowest`/2, while `lowest` is the smallest generalized eigenvalue with the weights 2(eps_a - eps_i). The bounds use mu = `lowest`/2 |
| `dft-runs-MOLECULE.npz` | `settings`, `energies`, `converged` and `gradient` (norm of the gradient of PySCF at the end of the calculation) for the default setting, all changes of one option, and 200 random settings (the last 200) |
| `dft-steps-benzene.npz`, `dft-runs-benzene.npz` | the raw step data and the 86 complete calculations (default, 25 single changes, 60 random settings) for benzene; `dft-steps-benzene.npz` has `lowest` without the dense `hessian` |
| `dft-other-MOLECULE.npz` | the same for all changes among the options of one step and all changes of two options |
| `dft-moved-MOLECULE.npz` | the settings of `dft-runs` with moved atoms (`atoms`), and the reference `energy` for these positions |
| `dft-random-MOLECULE.npz` | `settings`, `energies` and `converged` for 876 other random settings |
| `dft-convexity.npz` | for the 200 random settings of each molecule (the last 200 rows of `dft-runs-MOLECULE.npz`) four numbers that test whether the approximate energy is convex enough between the density matrix P0 of the reference and the density matrix P at which the calculation stopped: the squared distance n2 in the norm with the weights 4(eps_a - eps_i); the energy at P minus the energy and the linear term at P0; the energy at P0 minus the energy and the linear term at P; and the norm of the gradient at P. The inequality with the constant mu holds if the second and the third number are at least mu n2 / 2 |
| `dft-compare.json` | comparison of the random settings with the usual estimate and with the two-sided bounds. The bounds are predictions, with an allowance for the final gradient that follows from the stopping rule; entries with `measured` in the name use the measured final gradient instead |
| `dft-other.json` | settings with an error of at most 1e-4 hartree by each method: accepted correctly, accepted wrongly, all accurate settings |
| `dft-random-settings.json` | the same numbers for two predictions from the 876 settings of `dft-random-MOLECULE.npz`: a least-squares fit of the effects of all single options and pairs (`fit`), and a Gaussian process (`gaussian_process`) |
| `dft-transfer.json` | settings accepted with a limit of 1e-4 hartree by the bounds (`bound`) and by the usual estimate (`usual`), judged for other atoms than those for which they were accepted: with moved atoms (`moved`), or for the ninth molecule if they are accepted for the eight others (`other molecules`). Number `accepted`, number with an error above the limit (`wrong`), and the largest error in hartree |
| `dft-fixed-water-dimer.json` | the settings outside the bounds, repeated with a fixed set of omitted integrals. `before` and `after` are the distances from the predicted bounds, `before_measured` and `after_measured` those from the bounds with the measured final gradient; negative if inside |
| `dft-larger.json`, `dft-fixed-benzene.json` | the summary of the 86 benzene calculations (default, 25 single changes, 60 random settings): error, lower and upper predicted bound, usual estimate, and the accuracy counts; entries with `measured` in the name use the measured final gradient. `dft-fixed-benzene.json` holds the calculations outside the bounds, repeated with a fixed set of omitted integrals |

## Remarks

The timing statements of the article were measured on the stated Xeon/Ubuntu machine and are not stored in this deposit. The 30,000 marks sampled
for Fig. 3 are not stored either; `mumps-outputs.npz` holds the outputs of all settings, from which a sample can be drawn.
