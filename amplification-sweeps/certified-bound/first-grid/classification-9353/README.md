# The comparison classification on the 9,353-argument grid

validate_first_grid_dump.py is ../validate_first_grid.py with one addition: it also
writes the per-cell table (band, x, n, method, t, e, r, C, eps, F, mode) to
cells_cert_9353.csv. classify_9353.py applies the classification of
../../oracle/analysis.py to that table.

Run (85 s):
  python -I validate_first_grid_dump.py --kernel <boys v5.3.2 checkout> --out .
  python classify_9353.py cells_cert_9353.csv

Check: run on ../../results-underflow-fix/cells_cert.csv, classify_9353.py gives
the paper's 836-grid counts (126 strict, 29 same-fit, 24 reversals, 5 mixed ties,
20 no separation, 48 smallest-sound-radius separations, 0 certified).

Result on the 9,353-argument grid: 131 strict orderings, 32 same-fit truncation
ties, 99 strict method comparisons: 25 reversals, 7 mixed-path ties, 19 that no
sound radius separates, 48 that only the smallest sound radius separates. The
certified radius separates none, and no radius separates in the wrong direction.
The validation pass reproduces ../summary.json (617,298 values, 0 violations,
worst ratio 0.71875). cells_cert_9353.csv has SHA-256
801d3cf393536a33123a6e7ed93652d1cd6b02881adb7c1dd6a14e52d882cc6a.
