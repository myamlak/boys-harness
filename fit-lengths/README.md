# Minimal fit lengths of the Boys function: results

Results only. The deposit supports the comparison of polynomial and quotient fits of the
Boys function in the construction of the library `boys` at tag `v6.0.3`. No programs or
scripts are deposited.

`SHA256SUMS` holds the SHA-256 checksums of all files other than itself;
`sha256sum -c SHA256SUMS` verifies them.

| File | Contents |
| --- | --- |
| `minimal-lengths.md` | The tables of shortest polynomial and quotient lengths, their proved bounds, and the failing one-shorter candidates, for double and single precision at widths 1/16, 1/2, 2 and 4. |
| `prover-minimal.txt` | Prover output for the shortest certified fits (and some one-shorter candidates). |
| `prover-shipped.txt` | Prover output for the fits shipped by `boys` v6.0.3. |
| `prover-shorter.txt` | Prover output for every quotient split of one shorter length and for the one-shorter polynomial at each width and precision. |
| `prover-wide-poly16.txt` | Prover output for the width-4 degree-15 polynomial, which fails the 1e-14 target (1.60e-14). |
| `where-length-set.txt` | Scan output locating the intervals and orders that set the longest fit errors at each width. |
| `scan-widths.txt`, `scan-width4.txt` | Scan of the smallest fit lengths for widths up to 4 (the first also contains the single-precision candidates). |
| `scan-width4-short.txt` | Sampled errors of the width-4 polynomials with 14 and 15 coefficients. |
| `published-interval/` | Proof data at the published interval `[11.90,28.99]` with absolute requirement `5e-14`: rational and polynomial certificates, continuum bound, DCT interpolation, rational enclosure and Markov bridge. |

Conventions: `partition` names in the prover output are `uniform` (width 1/16), `narrow`
(1/2), `coarsest` (2), and `wide` (4). A quotient `[m/k]` stores `(m+1)+k` coefficients.
The double-precision target is `1e-14` relative to `F_n(x)`. In single precision the
bound is the larger of the processor and the device bound; the requirement is 3e-7. All
bounds are relative to `F_n(x)` and include the exponential, the
rounding of the stored coefficients and every arithmetic route of the library.
