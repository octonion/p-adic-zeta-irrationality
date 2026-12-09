# Hybrid arithmetic holonomy and individual $p$-adic zeta values

Christopher D. Long · Research draft · Joint audit, 8 December 2026

**The proposed proof is incomplete.** The manuscript does not establish its list of 22 irrationalities. A scalar series can vanish to higher order after the moving frame is substituted. The large-prime argument uses the order before substitution. This finding concerns this argument only. It leaves results proved independently intact.

| Prime | Target odd arguments | Numerical margins checked |
| --- | --- | ---: |
| 2 | 3 through 29 | 14 |
| 3 | 3 through 11 | 5 |
| 5 | 3, 5 | 2 |
| 7 | 3 | 1 |

All 22 numerical margins are strictly positive for the proposed arithmetic cost. The smallest is greater than 0.131799356827 at $p=5$, $s=5$. Applying that cost to an actual pivot is the open step.

- [Proof audit](AUDIT.md) traces the gap and gives two test cases.
- [Scalar determinants and contact identities](SCALAR.md) develops the later partial results, including the weight-five primitive and coefficient denominator bound.
- [Manuscript PDF](hybrid_arithmetic_holonomy.pdf) and [LaTeX source](hybrid_arithmetic_holonomy.tex) mark the open step. The [August draft](https://github.com/octonion/p-adic-zeta-irrationality/tree/b46a1770901551961710e155d775aae7c5ea39e7) remains available for comparison.
- [Companion density audit](https://github.com/octonion/p-adic-zeta-density/blob/main/AUDIT.md) covers simultaneous packets and the intrinsic curve argument.

## Reproduce the checks

Run `make verify` with Python 3.10 or newer, Make, `sha256sum` and `cmp`. The target checks the [manifest](hybrid_rational_interval_certificate_sha256.txt), reruns the [original verifier](hybrid_rational_interval_certificate.py), compares its [saved output](hybrid_rational_interval_certificate_output.txt) byte for byte and runs the [scalar algebra checks](scalar_checks.py). The original verifier uses only Python's standard library.

With both repositories checked out side by side, run `make joint` from the density checkout for the independent ball-arithmetic comparison of both manuscripts. That target also needs `uv`.

The [October research and verification code](research/2026-10/) develops the scalar and determinant approaches and audits the prime-window obstruction.
