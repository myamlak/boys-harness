# Worked check: the polynomial grid-to-uniform Markov bridge

The polynomial certificate at the prior-work cell is a continuum lower
bound at degree 16. The manuscript claims no degree-16 polynomial meets the grid
acceptance rule either. This check supplies the three constants that carry the
grid maximum to the uniform norm:

- the second-difference bound `4 eps / h^2 = 2e-7`,
- the uniform error of the degree-14 Chebyshev interpolant of `F0''`, bounded
  by the Chebyshev coefficient tail with the Lebesgue factor (`1.1624e-9`),
- the Markov factor `1 / (1 - 2 h n^2) = 1.644736842`, with `n = 14`.

The result is a uniform error bound of `9.150270e-14`, 0.414 of the degree-16
certificate `2.212570e-13`. The constants agree with the paper's rounded values
(`3.32e-7`, `4.15e-14`, `9.15e-14`).

Run:

```
python -I markov_bridge_check.py
```

Exit 0 means the bridge clears the certificate. The JSON output is
`markov_bridge.json`, and `markov_bridge.log` records the run.
