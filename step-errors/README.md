# Errors of combined options from the errors of calculation steps: results

Many numerical programs have options that trade accuracy for speed. The error of every calculation step was determined for the few options
that the step reads, and followed to the final result. This gives an error bound for every combination of options (a *setting*).
The files hold these bounds and the errors of complete calculations, for the library boys, the solver MUMPS and molecular energies with PySCF.

`.npz` files are archives of arrays for NumPy (`numpy.load`). `.json` files are text. `SHA256SUMS` holds the checksums of all files.
In all files the *usual estimate* is the error of the default setting plus the sizes of the effects of the single changed options.

## Library boys

Double precision, GCC 13.3.0 with `-std=c++23 -O2 -mavx2 -mfma -ffp-contract=off`. The bounds for version 6.0.0 follow from the programs
`tools/fit_bounds.py` and `tools/function_table.py` in the source of boys at the tag `v6.0.0`.

| file | contents |
| --- | --- |
| `boys-steps.json` | version 6.0.0: bounds for the steps (`function_table`, `short_formula` and `carried_formula` for x >= 106, `exponential`, `library_exponential`, `fits`) and for every combination of steps (`bounds`; `no restart`: without the restart of the recursion) |
| `boys-settings.json` | version 6.0.0: largest measured errors and bounds for all 432 settings, named by the options that they read; `above` is the number of settings with an error above the bound |
| `boys55-steps.json`, `boys55-steps.npz` | version 5.5.1: bounds for the steps and for all 144 settings; the `.npz` file has them for each of 2,273 cells of the argument and each order |
| `boys55-settings.json` | version 5.5.1: measured errors, usual estimates and effects of single options, relative to F_0, to F_n for n <= 8, and to F_n for n <= 32 |

A setting of version 5.5.1 is a string of six digits: method (0 polynomials, 1 quotients), summation (0 Clenshaw, 1 Horner), vector instructions
(0 over arguments, 1 over orders), partition (0 coarse, 1 narrow, 2 uniform), division (0 exact, 1 rounded reciprocal, 2 corrected reciprocal),
exponential function (0 C library, 1 fast). The default is `011210`. Each entry of `bounds` has three numbers, relative to F_0, to F_n for n <= 8, and to F_n for n <= 32.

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
| `dft-steps-MOLECULE.npz` | reference `energy`; errors of the steps at the density of the reference: Coulomb `dJ`, exchange `dK` (six variants: three thresholds, then three sets of auxiliary functions), integration `dX` (864 variants, options 7 to 12 with the last one running fastest), and the errors of the gradient `gJ`, `gK`, `gX`; differences of the orbital energies `gap`; second derivative `hessian` and its smallest eigenvalue `lowest` in the norm of the orbital energies |
| `dft-runs-MOLECULE.npz` | `settings`, `energies` and `converged` for the default setting, all changes of one option, and 200 random settings (the last 200) |
| `dft-other-MOLECULE.npz` | the same for all changes among the options of one step and all changes of two options |
| `dft-moved-MOLECULE.npz` | the settings of `dft-runs` with moved atoms (`atoms`), and the reference `energy` for these positions |
| `dft-compare.json` | comparison of the random settings with the two-sided bounds and with the usual estimate |
| `dft-other.json` | settings with an error of at most 1e-4 hartree by each method: accepted correctly, accepted wrongly, all accurate settings |
| `dft-fixed-water-dimer.json` | the 21 settings outside the bounds, repeated with a fixed set of omitted integrals. `before` and `after` are the distances from the bounds, negative if inside |
| `dft-larger.json`, `dft-larger-fixed.json` | the same tests for benzene with 60 random settings. Each entry of `energies` holds the error, the lower and the upper bound, and the usual estimate |
