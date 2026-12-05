# Worked checks for the published-case certificate

Paper C's rational-minimum certificate uses two worked checks: an interval
Taylor enclosure for the stored-coefficient form, and a Markov grid-to-uniform
bridge. This record deposits their scripts, outputs and logs at a public tag.

## Rational enclosure

`rational_enclosure_paper_cell.json` computes an outward-rounded interval
Taylor expansion (100 scale digits, degree 5, 2,000 subintervals, 101 samples
per subinterval) for the count-12 rational fit on the published interval. The
stored-coefficient bound is 1.0295410869514761e-14, below the 5e-14 target;
the binary64-coefficient bound is 9.831008e-15. The certificate digest and the
exact endpoints are in the JSON.

## Markov bridge

`markov_bridge.json` bounds the between-node excursion of the degree-14
interpolant: second-difference bound 2e-7, Markov factor 1.644736842105263,
second-derivative bound 3.3202160656047586e-7, excursion 4.150270082005948e-14,
uniform error bound 9.150270082005948e-14. That is below the degree-16
certificate of 2.2125700393662003e-13.

## Files

- `rational_enclosure/` — `rational_enclosure.py`, its paper-cell JSON, the run
  log and a README.
- `markov_bridge/` — `markov_bridge_check.py`, its JSON and logs, and a README.
- `MANIFEST.sha256` — digests of the files above.
