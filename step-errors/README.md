# Errors of combined options from the errors of calculation steps: results

Many numerical programs have options that trade accuracy for speed. The error of every calculation step was determined for the few options
that the step reads, and followed to the final result. This gives an error bound for every combination of options (a *setting*).
The files hold these bounds and the errors of complete calculations, for the library boys, the solver MUMPS and molecular energies with PySCF.

`.npz` files are archives of arrays for NumPy (`numpy.load`). `.json` files are text. `SHA256SUMS` holds the SHA-256 checksums of all files
other than itself; `sha256sum -c SHA256SUMS` verifies them.
In all files the *usual estimate* is the error of the default setting plus the sizes of the effects of the single changed options.

## Library boys

Double precision, GCC 13.3.0 with `-std=c++23 -O2 -mavx2 -mfma -ffp-contract=off`. The bounds for version 6.0.1 follow from the programs
`tools/fit_bounds.py` and `tools/function_table.py` in the source of boys at the tag `v6.0.1`, and were checked against them at that tag. The
measured errors are maxima over the arguments described in the Supplement (Section S1.6), compared with values of 40 digits; the deposit
carries the maxima, not the list of arguments or the measurement program.

| file | contents |
| --- | --- |
| `boys-steps.json` | version 6.0.1: bounds for the steps (`function_table`, `short_formula` and `carried_formula` for x >= 106, `exponential`, `library_exponential`, `fits`) and for every combination of steps (`bounds`; `no restart`: without the restart of the recursion). `restart` is 16, the largest number of recursion steps before the recursion starts again from a fit. The two recursion bounds of Table 2 of the article are 4u and 3u with u = 2^-53, rounded upwards to 4.5e-16 and 3.4e-16 |
| `boys-settings.json` | version 6.0.1: largest measured errors and bounds for all 432 settings, named by the options that they read; see below |

`boys-settings.json` holds results for the 432 settings, which give 104 different calculations (`kinds`): 52 calculation classes for
x < 106, named by the options that they read (`bounds` and `errors`; `None` is the function table), each combined with the two values of the
large-argument option. For x >= 106 the calculation depends only on the large-argument option, so `large_arguments` gives the two bounds and
errors for that range (simple products, and products with corrections). `different_results` is the number of distinct results among the 104
calculations; `largest` and `largest_bound` are the largest measured error and the largest bound; `above` is the number of calculations with
an error above the bound; `arguments` is the number of arguments tested (26,038); `attained` lists three error-to-bound ratios found among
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
| `mumps-steps.npz` | for every system 512 rows, one for each combination of the options 2, 3, 4, 5, 6, 8, 10, 11, 12 (option 2 in the highest digit). Columns 1 to 4: norm of v - MAv for four random vectors v. Columns 5 to 8: norm of Md for four random vectors d with the size of the rounding errors of the residual in double precision. Column 9: 1 if MUMPS reported an error |
| `mumps-compare.json` | for the 31 systems with an accurate default setting and some inaccurate settings: settings accepted correctly and wrongly for an error of at most 1e-6, by the usual estimate (`sum`) and by the bound (`steps`) |
| `mumps-pairs.json` | the same for the usual estimate (`single`), with the joint effects of all pairs of options (`pairs`), and for the bound (`steps`) |
| `mumps-local.json` | the same if all combinations of the options of one step are run |
| `mumps-solutions.json`, `mumps-solutions.npz` | four other exact solutions for 42 systems: summary, and arrays with the errors (first row) and bounds (second row) of all settings |

The per-system columns "Bound", "Below 1", "Ratio" and "Confirmed" of Table S3 of the article are derived from `mumps-steps.npz` and
`mumps-outputs.npz` with the estimator of Section S3.3 and are not stored as separate arrays.

## Molecular energies

PySCF 2.15.1, B3LYP, def2-SVP, energies in hartree. `molecules.json` holds the positions of the atoms in angstrom. A setting has thirteen numbers, one for each option, counted from 0:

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
| `dft-steps-MOLECULE.npz` | reference `energy`; errors of the steps at the density of the reference: Coulomb `dJ`, exchange `dK` (six variants: three thresholds, then three sets of auxiliary functions), integration `dX` (864 variants, options 7 to 12 with the last one running fastest), and the errors of the gradient `gJ`, `gK`, `gX`; differences of the orbital energies `gap`; second derivative `hessian` and its smallest eigenvalue `lowest`. `hessian` is stored with a factor 1/2 relative to the second derivative in the paper's norm: with the weights 4(eps_a - eps_i) its smallest generalized eigenvalue is `lowest`/2, while `lowest` is the smallest generalized eigenvalue with the weights 2(eps_a - eps_i). The bounds use mu = `lowest`/2 |
| `dft-runs-MOLECULE.npz` | `settings`, `energies` and `converged` for the default setting, all changes of one option, and 200 random settings (the last 200) |
| `dft-other-MOLECULE.npz` | the same for all changes among the options of one step and all changes of two options |
| `dft-moved-MOLECULE.npz` | the settings of `dft-runs` with moved atoms (`atoms`), and the reference `energy` for these positions |
| `dft-compare.json` | comparison of the random settings with the two-sided bounds and with the usual estimate |
| `dft-other.json` | settings with an error of at most 1e-4 hartree by each method: accepted correctly, accepted wrongly, all accurate settings |
| `dft-fixed-water-dimer.json` | the 21 settings outside the bounds, repeated with a fixed set of omitted integrals. `before` and `after` are the distances from the bounds, negative if inside |
| `dft-larger.json`, `dft-larger-fixed.json` | the tests for benzene. `dft-larger.json` holds 86 calculations: the default setting, the 25 single changes and the 60 random settings; each entry of `energies` holds the error, the lower and the upper bound, and the usual estimate. `dft-larger-fixed.json` holds the 15 calculations outside the bounds, repeated with a fixed set of omitted integrals |

The `seconds` field of `dft-larger.json` is a list of three wall-clock times in seconds; the file does not label the stages they time. The other
timing statements of the article were measured on the stated Xeon/Ubuntu machine and are not stored in this deposit. The 30,000 marks sampled
for Fig. 2 are not stored either; `mumps-outputs.npz` holds the outputs of all settings, from which a sample can be drawn.
