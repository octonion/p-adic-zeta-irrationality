# Polynomial-contact and determinant reductions for ζ₂(9)

**Christopher D. Long — research working record, 22 October 2026**

**Status:** exact reductions and finite certificates; **not a proof of irrationality**. The algebraic lemmas below are proved directly. Public methods are cited as inputs where used. Finite computations are not substituted for asymptotic estimates or infinite-subsequence nonvanishing.

## 1. Audit correction to the preceding attempt

The preceding `zeta2_9_shift_experiment.py` evaluated the rational translation correction with `prod(range(i,i+j+2))`, namely `(i)_(j+2)`. The correct factor is `(i)_(j+1)`, implemented by `prod(range(i,i+j+1))`. The written translation formula was correct, but the old numerical table was not. The old table and the inference that the extra asymptotic cost is approximately 2 are withdrawn.

For the six-block rational function of Devincenzis [D], write its partial fractions as

\[
R_n(y)=\sum_{k=0}^n\sum_{i=1}^{a_k}r_{i,k}(y+k)^{-i},\qquad c_i=\sum_k r_{i,k}.
\]

Here `40 | n`, numerator block endpoints are `(5,7,7,9,11,13)/40`, pole-layer endpoints are `(0,2,4,6)/40`, the maximal pole order is 4, and `deg R_n=-3`. Reflection and the degree bound give `c₁=c₂=c₄=0`. For fixed positive odd j,

\[
S_{n,j}=I\left(R_n^{(j)}(t+\tfrac12-\tfrac n2)\right)
=\rho_{n,j}-(3)_{j+1}2^{j+4}c_3\zeta_2(j+4),
\]

where I is the Volkenborn integral and

\[
\rho_{n,j}=\sum_k\operatorname{sgn}(k-n/2)
\sum_{h\in H_k}\sum_i(i)_{j+1}r_{i,k}h^{-i-j-1}.
\]

The corrected least-odd-denominator computations are:

| n | log Dₙ,₃ / n | log Dₙ,₅ / n |
|---:|---:|---:|
| 40 | 2.99238 | 5.37928 |
| 80 | 3.55648 | 6.05307 |
| 120 | 3.65417 | 6.26931 |
| 240 | 3.67417 | 6.35779 |
| 480 | 3.76953 | 6.48814 |

All coefficients and denominators are computed exactly; only the displayed logarithms are rounded. These are finite values, not limits. The j=3 column now agrees with the public construction's benchmark behavior.

Independent checks at n=40 reconstruct Rₙ exactly at three rational arguments. A separate Bernoulli-series computation gives

\[
v_2(S_{40,3})=261,\qquad v_2(S_{40,5})=244.
\]

At the auxiliary prime 37 the valuations of the two rational corrections are -1 and -3, respectively, and the zeta coefficients are 37-integral.

A second correction to the old prose: for j=5, terms beyond the first two can have valuation -2. Only the first two contribute to the leading residue after multiplication by ℓ³. Thus the auxiliary-prime congruence survives, but the statement that only two terms are nonintegral does not.

## 2. The basic Volkenborn coefficient identity

Use the normalization of Lai–Sprang–Zudilin [LSZ]:

\[
J_s=I((t+\tfrac12)^{-s})=s2^{s+1}\zeta_2(s+1),\qquad
\zeta_2(2r)=0.
\]

Let F be a proper rational function over Q, with only integer poles and no polynomial part, and write

\[
F(y)=\sum_a\sum_{i=1}^{h}\frac{r_{i,a}}{(y-a)^i},\qquad c_i(F)=\sum_a r_{i,a}.
\]

Translation by the integer a changes J_s by a rational number. Therefore, for positive odd j,

\[
I(F^{(j)}(t+\tfrac12))
=\rho_j(F)-\sum_{i=1}^{h}(i)_{j+1}2^{i+j+1}c_i(F)\zeta_2(i+j+1),
\quad\rho_j(F)\in\mathbf Q. \tag{2.1}
\]

All integrands are analytic on Z₂ because their poles after the half-integer shift lie outside Z₂. If `deg F≤-2`, the residue theorem at infinity gives `c₁(F)=0`.

For j=3 and h=6, only ζ₂(5), ζ₂(7), and ζ₂(9) can occur. Removing c₁ and c₃ isolates ζ₂(9), with coefficient `-860160 c₅`.

## 3. An odd-dilation projector: exact elimination with fixed coefficients

This is a second way to remove c₃, independent of the contact construction below.

For an odd integer δ>1 define

\[
\mathscr D_\delta F(y)=F(y/\delta).
\]

A direct change in the partial fractions gives the exact intertwining identity

\[
c_i(\mathscr D_\delta F)=\delta^i c_i(F). \tag{3.1}
\]

Consequently, with `Tδ=δ⁻³ Dδ`,

\[
c_3((T_\delta-1)F)=0,\qquad
c_5((T_\delta-1)F)=(\delta^2-1)c_5(F). \tag{3.2}
\]

If F has pole order at most 6 and degree at most -2, (2.1) gives

\[
\boxed{I\left(((T_\delta-1)F)'''(t+\tfrac12)\right)
=\rho_\delta(F)-860160(\delta^2-1)c_5(F)\zeta_2(9).} \tag{3.3}
\]

No ζ₂(7) remains. Pole order stays at most 6, all poles remain integers, and the coefficients of the operator are independent of the asymptotic parameter n. This is not the disguised operation F↦F''.

More generally, if unwanted summed residue orders form a finite set U, the polynomial in the dilation operator

\[
\prod_{i\in U}(\mathscr D_\delta-\delta^i)
\]

kills all their coefficient functionals, while multiplying a retained order i* by
`∏_{i∈U}(δ^{i*}−δ^i)`. This is an algebraic period-selection mechanism; it is not an irrationality theorem.

**Why odd dilation is useful at 2.** On the integration line,

\[
\frac{t+1/2}{\delta}-\frac12
=\frac{t+(1-\delta)/2}{\delta}\in\mathbf Z_2.
\]

Thus integer-valued binomial-polynomial estimates survive composition with this affine 2-adic unit map. No leading 2-adic loss is introduced merely by δ being an odd dilation.

**Why it did not finish the problem.** The integer pole locations are dilated, and the rational translation corrections acquire new odd-prime denominators. Exact finite tests of the simplest δ=3 families have strongly negative arithmetic margins. Constant elimination coefficients do not imply a free denominator estimate.

An exact elementary check uses `F=(2y+1)/(y⁶(y+1)⁶)`: its `(c₁,c₃,c₅)` are `(0,-28,-8)`; after `T₃−1` they are `(0,0,-64)`.

## 4. Polynomial-contact elimination, before integration

### Theorem 4.1 (local bilinear contact)

Let W∈Q(y) have exact sixth-order poles at m distinct integers a and no other poles. Write

\[
W(a+u)=u^{-6}h_a(u),\qquad h_a(0)\ne0,
\]

and let

\[
s_a(u)=\sqrt{h_a(u)/h_a(0)}\in1+u\mathbf Q[[u]].
\]

No algebraic coefficient extension is involved: the square root of a formal series with constant term 1 has rational coefficients. Only its first four coefficients are used.

For an integer d≥0, define the rational vector space

\[
V_d=\{P\in\mathbf Q[y]_{\le d}:
[u^2]s_a(u)P(a+u)=[u^3]s_a(u)P(a+u)=0\text{ for every }a\}.
\]

Then

\[
\dim V_d\ge d+1-2m. \tag{4.1}
\]

For every P,Q∈V_d, the coefficient of `(y−a)⁻³` in PQW vanishes at **each** pole a. In particular `c₃(PQW)=0`.

**Proof.** There are at most 2m homogeneous linear equations on d+1 polynomial coefficients. At each pole,

\[
s_aP=A_{P,a}+B_{P,a}u+O(u^4),\qquad
s_aQ=A_{Q,a}+B_{Q,a}u+O(u^4).
\]

Their product has no u³ coefficient. Since `h_aPQ=h_a(0)(s_aP)(s_aQ)`, the asserted local coefficient vanishes. Moreover,

\[
c_5(PQW)=\sum_a h_a(0)
\bigl(A_{P,a}B_{Q,a}+B_{P,a}A_{Q,a}\bigr). \tag{4.2}
\]

This bilinear form need not vanish. ∎

### Corollary 4.2 (pure target Gram matrix)

If `2d+deg W≤-2`, then for P,Q∈V_d,

\[
\boxed{\mathcal B_W(P,Q):=I((PQW)'''(t+\tfrac12))
=\rho_W(P,Q)-860160c_5(PQW)\zeta_2(9).} \tag{4.3}
\]

Indeed, c₁ vanishes by the degree condition, c₃ by Theorem 4.1, and even zeta values vanish. Thus **every matrix entry** belongs to `Q+Q ζ₂(9)`; taking a determinant never introduces ζ₂(7).

The same local-contact source works for other fixed odd derivative orders j, replacing the target by ζ₂(j+6) and its coefficient by `−(5)_(j+1)2^(j+6)c₅`. This is only an algebraic extension; the quantitative arithmetic cost changes with j.

### 4.3 A fully explicit small certificate

Take

\[
W(y)=\frac1{y^6(y+1)^6},\quad
P_1=(2y+1)(2y^2+2y+1),\quad P_2=y^4.
\]

These form an integer-coefficient basis of the rational contact space at degree 5; this statement does not assert saturation of their integer span. The target residue matrix is

\[
(c_5(P_iP_jW))_{i,j}=\begin{pmatrix}0&2\\2&-2\end{pmatrix},
\qquad\det=-4.
\]

The actual matrix of pure linear forms, with X in place of ζ₂(9), is

\[
M(X)=\begin{pmatrix}
1572864&-1720320X-1582080\\
-1720320X-1582080&1720320X+1591296
\end{pmatrix}.
\]

Its determinant is exactly

\[
-9437184(313600X^2+290080X+9). \tag{4.4}
\]

The discriminant of the inner quadratic is `2¹⁹·5²·7²·131`, hence not a rational square. In fact its 2-adic valuation is odd, so it is not a square in Q₂ either. This fixed determinant is nonzero at every rational X (and every X∈Q₂). It is a certificate of successful isolation and retained rank, **not** an irrationality proof.

### 4.4 A genuinely growing source

For every positive odd n set

\[
W_n(y)=\frac{(2y+n)(y+1/2)_n^6}
{\prod_{k=-2n}^{3n}(y+k)^6}.
\]

There are m=5n+1 exact sixth-order integer poles. The oddness of n ensures that the zero at −n/2 is not an integer pole. Also

\[
\deg W_n=-24n-5.
\]

Choose d=12n+1. Then `2d+deg W_n=-3`, and (4.1) gives

\[
\boxed{\dim V_n\ge2n.} \tag{4.5}
\]

Thus a growing matrix with at least 2n rows can be constructed, all of whose entries satisfy (4.3).

Exact computations for n=1 and n=3 give dimensions 2 and 6, respectively, with nonsingular target-coefficient matrices. At n=3 a primitive integer form of the determinant polynomial has no projective root modulo 47, hence no rational root. The complete polynomial and residue certificate are supplied. No analogous theorem for all n has been established here.

### 4.5 Global lattice accounting is essential

Individually clearing the rational nullspace vectors does **not** generally produce a basis of the saturated integer kernel. We therefore computed the saturation exactly.

If B is the integer matrix whose columns are the initially computed basis vectors, and H is the column Hermite normal form of Bᵀ, then

\[
C=BH^{-\mathsf T}
\]

is integral, and its column lattice is `span_Q(B)∩Z^(d+1)`. The identity `HNF(Cᵀ)=I` certifies saturation. The old sublattice index is `|det H|`; its Gram determinant must be divided by `(det H)²` upon passing to C.

The exact indices are supplied, rather than discarded. At n=3 their logarithm is about 2448.536. Saturation reduces the computed logarithmic coefficient norm from about 6046.732 to 1149.660, while changing the least odd coefficient denominator. Even after this exact correction, the finite quantitative estimate is insufficient. A kernel-dimension argument by itself gives no small-height integral basis.

## 5. A separate pure Hankel family and a quadratic 2-adic bound

Let W have only integer poles of order at most four. For every polynomial P with `deg PW≤-2`, (2.1) at j=5 gives

\[
\mathcal L_W(P):=I((PW)^{(5)}(t+1/2))
=\beta(P)-10321920c_3(PW)\zeta_2(9). \tag{5.1}
\]

The would-be ζ₂(7) coefficient is c₁(PW), so it vanishes by degree. No contact constraints are required in this fourth-order-pole version.

For explicit experiments use

\[
W_{n,a,r}(y)=\frac{(2y+n)(y+1/2)_n^r}
{\prod_{k=-an}^{(a+1)n}(y+k)^4},
\quad a\in\mathbf Z_{\ge0}.
\]

Let M=(2a+1)n+1 and require

\[
2K-2+1+rn-4M\le-2.
\]

Then the K-by-K Hankel determinant of (5.1) is a polynomial `Δₙ(X)∈Q[X]` of degree at most K, evaluated at X=ζ₂(9).

### Theorem 5.2 (explicit sufficient 2-adic lower bound)

Set `λ=1+floor(log₂ max(n,K−1))`. Then

\[
\boxed{v_2(\Delta_n(\zeta_2(9)))\ge
K\{4M+r v_2(n!)+5-6\lambda\}
+2\sum_{i=0}^{K-1}v_2(i!).} \tag{5.2}
\]

The same statement for the odd-dilation sixth-order-pole family uses `4M→6M` and `5−6λ→3−4λ`.

**Derivation.** Replace the monomial basis by the monic polynomials

\[
F_i(y)=\prod_{h=0}^{i-1}(y-1/2-h).
\]

At y=t+1/2 they are `i! binom(t,i)`. The basis transformation is rational triangular with determinant 1, so the determinant is exactly unchanged. This is **not** an assertion that the transformation is integral at 2.

The shifted denominator factors are half-integers and contribute 2^(4M); each numerator block contributes n! times an integer-valued binomial polynomial. Apply the Δ-calculus bound of [D, §6], or its proof from [LSZ], to the r numerator blocks and the two additional blocks of lengths i,j. It gives the entrywise lower bound

\[
4M+r v_2(n!)+v_2(i!)+v_2(j!)+5-6\lambda.
\]

Sum along each term of the determinant expansion. Both factorial sums occur once, proving (5.2). The odd-dilation assertion follows from the affine-unit observation in §3 and linearity. ∎

For fixed a,r and K/n→κ, the leading coefficient in (5.2) is

\[
\boxed{v_2\Delta_n\ge
\bigl((4(2a+1)+r)\kappa+\kappa^2\bigr)n^2-O(n\log n).} \tag{5.3}
\]

This is a genuine quadratic-scale lower bound, but its comparison with coefficient height and odd denominators has not yielded a positive asymptotic surplus.

### Finite experiments

Ten fifth-derivative Hankel prototypes have exact modular certificates excluding rational roots. A certificate clears denominators, takes the primitive integer polynomial, and finds a prime p where its leading coefficient is nonzero and all p affine values are nonzero. The leading-coefficient test excludes a projective root at infinity. Thus a rational root is impossible. These are finite certificates only.

For example, a=1,r=8 gives the following normalized finite sufficient estimates:

| n | K | (log coefficient norm + log odd denominator)/n² | proved finite 2-adic bound·log2/n² | difference |
|---:|---:|---:|---:|---:|
| 6 | 13 | 36.6000 | 24.4334 | −12.1666 |
| 8 | 17 | 38.9507 | 26.3504 | −12.6003 |
| 10 | 21 | 37.4112 | 26.0554 | −11.3558 |

A negative sufficient bound is not an impossibility result, and finite values are not asymptotic constants. It does mean that these computations do not certify irrationality.

Other finite tests included eight-block numerator redesign, outer-pole collars on the original six-block family, and the odd-dilation filter. None supplied the missing positive certified surplus. The eight-block scalar tests improved some finite denominator costs, but not enough.

## 6. A robust replacement for scalar-pivot-window claims

The relevant lesson from the determinant work of Fauzan, Lai [L], Hippeläinen [H], and the Catalan construction [C] is to estimate **all minors of the actual scalar local matrices**.

### Lemma 6.1 (allocation of local minor bounds)

Let `M=Σ_c M_c` be a K-by-K matrix over Q_ℓ. Suppose `rank M_c≤r_c`, and every m-by-m minor of M_c has valuation at least f_c(m), with f_c(0)=0. Then

\[
\boxed{v_\ell(\det M)\ge
\min_{\substack{\sum_c m_c=K\\0\le m_c\le r_c}}
\sum_c f_c(m_c).} \tag{6.1}
\]

**Proof.** Expand by multilinearity in the columns and then by Laplace expansion in the rows. Every term is a signed product of minors of sizes m_c, with row and column index partitions. A factor vanishes above its rank cap; otherwise its valuation is at least f_c(m_c). The ultrametric inequality proves the bound. ∎

Integral row/column filters preserve corresponding full-minor bounds through Cauchy–Binet. For a rectangular matrix `M∈ℓ^(−e)Mat_(r×N)(Z_ℓ)` with `rank(ℓ^e M mod ℓ)≤t`, the elementary first-layer consequence is

\[
v_\ell(\det M_I)\ge-er+(r-t)
\]

for every full r-minor. Further savings require estimates of the actual subsequent layers, not an assumed coefficientwise Cartier window.

These statements do not assert that multiplying a raw Eichler series by a modular weight factor preserves its pole locations. That earlier invalid inference is not used.

For the new ζ₂(9) matrices, the missing arithmetic theorem is a sufficiently strong family of functions f_c(m) for their real local residue-class matrices, followed by the prime sum. The general lemma is not itself that theorem.

## 7. Exact criterion still needed

Let `Δₙ(X)∈Q[X]`, `deg Δₙ=O(n)`, and let Dₙ be the least odd integer for which every coefficient lies in `Dₙ⁻¹ Z[1/2]`. If α=a/b∈Q and `Δₙ(α)≠0`, the elementary integer inequality `v₂(N)log2≤log|N|` gives

\[
v_2(\Delta_n(\alpha))\log2
\le\log\|\Delta_n\|_1+\log D_n
+\deg(\Delta_n)\log\max(|a|,b). \tag{7.1}
\]

Therefore irrationality follows if, along an infinite subsequence with nonzero specialization under rationality,

\[
v_2(\Delta_n(\zeta_2(9)))\log2\ge G n^2-o(n^2),
\]
\[
\log\|\Delta_n\|_1+\log D_n\le H n^2+o(n^2),\qquad G>H.
\]

The `O(n)` rational-evaluation height is then negligible. All estimates must concern the same determinant, including exact changes in scalar normalization and lattice index.

**What is proved here:** the corrected scalar identities; odd-dilation projectors; the bilinear contact lemma; a growing contact space; explicit finite pure-target matrices; finite modular nonvanishing certificates; and a sufficient quadratic 2-adic bound for the pure Hankel family.

**What is not proved here:** a positive uniform height–denominator–valuation comparison for a new target family; uniform nonvanishing along an infinite subsequence for the growing contact/Hankel determinants; irrationality of ζ₂(9).

## 8. Source mining and scope

- **[D]** G. M. Devincenzis, *The 2-adic zeta value ζ₂(7) is irrational*, `gmDevi/zeta2-7-lean`, especially `docs/proof.md`, §§2,3,6. The rational function, translation formula, and general derivative estimate are the relevant inputs. Repository claims and finite code are not substituted for mathematical checking.
- **[LSZ]** L. Lai, J. Sprang, W. Zudilin, *A note on the irrationality of ζ₂(5)*, arXiv:2505.05005v2. Source of the normalization, Volkenborn identities, and Δ-calculus foundations.
- **[H]** A. Hippeläinen, *On the irrationality of the 3-adic zeta value ζ₃(5)*, Hexagon 2610.00408v1, 20 October 2026. Relevant ideas: integer-valued polynomial bases, cancellation of a translation-induced pole against a numerator zero, residue-class minor bounds, auxiliary-prime nonvanishing. The source describes its AI-only checking and unrefereed status.
- **[L]** L. Lai, *The linear independence of 1, ζ(3), and ζ(4)*, arXiv:2610.06838v1, especially Lemmas 4.3–4.4. This provides a transparent version of the full-minor/rank-allocation argument descended from Fauzan's ζ(5) method.
- **[C]** `openai/math`, `preprints/Catalans-constant-is-irrational-September-24-2026/build/sections/`, especially `foundations.tex` and `odd-primes.tex`: contact cancellation before determinant formation, and integral full-minor estimates transferred by Cauchy–Binet.

No theorem asserting μ(π)=2, or an extension of that theorem, is used as an input. The useful organizational lesson from the separated-weight interpolation approach is to separate rank, source heights, local integrality, and analytic determinant estimates. It does not supply a missing ζ₂(9) estimate merely by analogy.

## 9. Reproduction

Run `python verify_shift.py`, `python polynomial_contact.py`, and `python verify_hankel.py`. `growing_contact.py` constructs the n=1,3 sources; `saturate_contact.py` certifies their saturation; `contact_2adic_bound.py` computes its sufficient local bound. `hankel_engine.py`, `dilation_filter.py`, and `collar_hankel.py` generate further finite experiments. `verify_all.py` audits the supplied certificate data and the main finite examples without rerunning the entire search.

Exact polynomial coefficients are stored as rational strings in JSON. Reported natural logarithms use ordinary floating point and are exploratory summaries, not directed-rounding inequality certificates. No numerical margin is used to claim irrationality.
