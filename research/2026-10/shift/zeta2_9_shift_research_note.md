# A fifth-derivative Volkenborn approach to the irrationality of ζ₂(9)

**22 October 2026 — research note, partial results; no irrationality claim.**

## 1. Input and exact isolation theorem

Use the rational function in G. M. Devincenzis, *The 2-adic zeta value ζ₂(7) is irrational*, `https://github.com/gmDevi/zeta2-7-lean` (`docs/proof.md`, §§2–8). For `n∈40ℕ`, write

\[
R_n(T)=\frac{(2T+n)\prod_{m=1}^{6}\prod_{c\in C_m}(T+c+\tfrac12)}{\prod_{k=0}^n(T+k)^{a_k}},
\qquad C_m=[\eta_m n,(1-\eta_m)n-1]\cap\mathbf Z,
\quad (\eta_m)=\frac1{40}(5,7,7,9,11,13),
\]

where `a_k` is 1, 2, 3, 4 as `min(k,n−k)/n` crosses 1/20, 1/10 and 3/20, respectively. Then `deg R_n=-3`, `R_n(-n-T)=-R_n(T)`, and `max a_k=4`. Write

\[
R_n(T)=\sum_{k=0}^{n}\sum_{i=1}^{a_k}\frac{r_{i,k}}{(T+k)^i},\quad
c_i=\sum_k r_{i,k}.
\]

The degree condition gives `c₁=0`; reflection gives `r_{i,n-k}=(-1)^{i+1}r_{i,k}` and thus `c₂=c₄=0`.

For every **fixed positive odd** `j`, set

\[
S_{n,j}=\int_{\mathbf Z_2}R_n^{(j)}(t+\tfrac12-\tfrac n2)\,dt.
\]

The Volkenborn translation formula together with `J_s=∫(t+1/2)^{-s}dt=s2^{s+1} ζ₂(s+1)` yields **exactly**

\[
\boxed{S_{n,j}=\rho_{n,j}+Z_{n,j}\zeta_2(j+4),\qquad
Z_{n,j}=-(3)_j(j+3)2^{j+4}c_3,\quad \rho_{n,j}\in\mathbf Q.}
\]

Here `(i)_j=i(i+1)…(i+j−1)`, and with `d_k=k−n/2` and `H_k` the half-integers strictly between 0 and `d_k`,

\[
\rho_{n,j}=
\sum_{k=0}^n\operatorname{sgn}(d_k)
\sum_{h\in H_k}\sum_{i=1}^{a_k}
(i)_{j+1}r_{i,k}h^{-i-j-1}.
\]

For `j=5` this specializes to

\[
S_{n,5}=\rho_{n,5}-10\,321\,920\,c_3\zeta_2(9).
\]

**Proof:** Differentiate the partial fractions `j` times; translate each centered Volkenborn integral by its integer shift. The zeta part is `−Σ_i(i)_j c_iJ_{i+j}`. Only `i=3` survives by the degree/reflection identities. The rational correction is the displayed finite half-integer sum.

## 2. Transfer of analytic and 2-adic estimates

The *general-j* valuation theorem in Devincenzis' proof (`§6`, theorem V) gives, for numerator block total `N=17n/5`, `Σ_k a_k=N+4` and fixed `j`,

\[
v_2(S_{n,j})\ge 2N+4+j-\sigma_n-(j+1)\lambda_n
=\tfrac{34}{5}n-O_j(\log n),
\]

where `σ_n` is the sum of six binary digit sums and `λ_n=O(log n)`.

The same residue Cauchy argument that yields `U_*=0.70670223` for `j=3` gives for any fixed `j`:

\[
\log\max(|\rho_{n,j}|,|Z_{n,j}|)\le U_*n+O_j(\log n).
\]

The only change is the fixed powers and factorials in the finite rational correction. This is an *application of the published argument*, not a newly independent reproof of every underlying estimate.

## 3. Auxiliary-prime nonvanishing

Let `ℓ=19n/20−1` be prime. Devincenzis' local residue calculation gives `v_ℓ(r_{1,0})=4`, `r_{1,1}/r_{1,0}≡−81/224 (mod ℓ)`, and integrality of every `r_{i,k}` at `ℓ`. Only `k=0,1` (and their reflections) contribute a nonintegral term to `ρ_{n,5}`, from the half-integer `h=−ℓ/2`. Hence

\[
\ell^3\rho_{n,5}\equiv
184320\left(1-\frac{81}{224}\right)\frac{r_{1,0}}{\ell^4}
=\frac{823680}{7}\frac{r_{1,0}}{\ell^4}\not\equiv0\pmod\ell.
\]

Also `v_ℓ(Z_{n,5})≥0` for `ℓ≥37`. Thus `v_ℓ(ρ_{n,5})=−3`, proving **nonvanishing of the rational linear forms under the rationality hypothesis** along infinitely many `n=40m` for which `ℓ=38m−1` is prime (Dirichlet).

## 4. Exact finite arithmetic experiment

The companion standard-library script `zeta2_9_shift_experiment.py` constructs all relevant partial fraction residues as exact `fractions.Fraction` values, then evaluates `ρ_{n,3}`, `ρ_{n,5}`, and both zeta coefficients and their **least odd common denominator**. The numbers below use natural logarithms. They are finite computations, not asymptotic theorems.

| n | old j=3: log D/n | j=5: log D/n | extra odd denominator log/n | j=5: growth log/n |
|---:|---:|---:|---:|---:|
| 40 | 3.72907 | 5.24175 | 1.51268 | 0.93179 |
| 80 | 4.10362 | 5.98430 | 1.88068 | 0.78776 |
| 120 | 4.37793 | 6.19734 | 1.81941 | 0.74343 |
| 240 | 4.42857 | 6.35997 | 1.93140 | 0.70429 |
| 480 | 4.50694 | 6.47830 | 1.97136 | 0.69036 |

At n=40, 120, 160 and 240 (ℓ prime), exact computations confirm `v_ℓ(ρ_{n,3})=−1`, `v_ℓ(ρ_{n,5})=−3`, and `v_ℓ(Z_{n,j})=0`.

The *j=3* published asymptotic bound is `limsup log D_{n,3}/n ≤ 3.880843104676…`, and the admissible denominator bound for this unchanged `2`-adic/Archimedean profile is

\[
E_{9}<\frac{34}{5}\log2-0.70670223=4.006698\ldots.
\]

The finite experiments strongly suggest the two extra derivatives add nearly `2` to the asymptotic denominator exponent. This is **not proved**. Direct reuse of the `j=3` denominator certificate is invalid, and the indicated j=5 construction is not presently sufficient for irrationality.

## 5. Proposed repairs — separate research questions

1. **Pole/zero/contact redesign.** The derivative-5 rational correction has kernel `(t_e−t)^{-7}` instead of exponent 5. The six symmetric numerator blocks provide multiplicity 6 in the central region, so the shortfall of contact order is structural. Try adding short symmetric numerator blocks and rebalancing the pole staircase (maximum order 4) to obtain enough auxiliary-prime cancellation. Check the total 2-adic gain, Archimedean potential and primewise class levels together; none can be optimized independently.
2. **Direct third-derivative construction.** Allow poles up to 6 but impose `c₁=c₃=0` and `c₅≠0`, retaining antisymmetry. The automatic `c₃=0` obtained by twice differentiating an existing `R_n` leads exactly to the same fifth-derivative failure, so a genuinely new cancellation identity or a contact linear combination is required.
3. **Hankel/filtered-minor approach.** Move the rational corrections into a moment determinant; exploit rank deficits at odd primes and strict 2-adic determinant bounds. Requires both a proved full-minor exponent and nonvanishing, not simply entrywise estimates. This is where Fauzan, Kilani, Hippeläinen, Litsey, and our Catalan determinant technology may be useful.

**Precise current status:** exact isolation + transfer of valuation and growth estimates + auxiliary-prime nonvanishing, but the required odd-denominator estimate is missing. No irrationality theorem for ζ₂(9) is claimed.
