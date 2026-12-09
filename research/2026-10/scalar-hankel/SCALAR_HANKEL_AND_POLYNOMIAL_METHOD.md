# Scalar Hankel invariants and genuine denominator staircases

**Research reassessment — 22 October 2026**

**Status:** Auxiliary identities and denominator bounds are proved below. They do **not** yet prove an additional individual p-adic zeta irrationality, or repair the full 22-value theorem. Finite Smith calculations are diagnostics, not asymptotic certificates. The invariant-theory and determinant ingredients are classical; no priority claim is made for them.

## 1. What changed

The previous scalar-contact construction has a certified quantitative obstruction in 15 of the original 22 cases. Adjusting its cutoff or complex radius cannot rescue that particular bound. The old torsor-to-scalar prime-window transfer remains invalid.

The alternative developed here is to **build cancellation into actual scalar functions before estimating their coefficients**. Three ingredients fit together:

1. Taylor expansion at a lifted rational Hasse approximation gives a valid multigrade factorization on the specialized scalar series.
2. Quadratic covariants and Hankel minors produce additional scalar functions that remain affine in the single target constant.
3. A determinant assignment argument yields genuine coefficient-denominator staircases, stable under multiplication by integral series and integral changes of parameter.

The strongest explicit new construction in this analysis is a cubic primitive at weight 5. Its denominator is controlled by

\[
 L_n^5L_{\lfloor n/2\rfloor}^3L_{\lfloor n/3\rfloor},
\]

up to a fixed factor, rather than the crude \(L_n^9\). Here \(L_n=\operatorname{lcm}(1,\ldots,n)\), and \(L_0=1\).

## 2. Set-up and actual scalar coordinates

Let \(s=2r+1\ge3\), \(t=s-1=2r\), and

\[
 K(q)=\eta+J(q),\qquad
 J(q)=\sum_{n\ge1}\left(\sum_{d\mid n,\ p\nmid d}d^{-s}\right)q^n,
 \qquad\theta=q\frac{d}{dq}.
\]

The irrationality argument eventually puts \(\eta=\zeta_p(s)/2\), in the Eisenstein normalization used by the original program. For the arithmetic lemmas, \(\eta\) is an arbitrary rational number. Put \(b_\eta=\operatorname{den}(\eta)\), with \(\operatorname{den}(0)=1\).

At the genus-zero levels in the program, write

\[
 f(q)=q\prod_{n\ge1}\left(\frac{1-q^{pn}}{1-q^n}\right)^{24/(p-1)},
 \quad H=\frac{\theta f}{f},\quad
 x=-\frac{\theta H}{2H^2},\quad \delta=H^{-1}\theta=f\frac d{df}.
\]

Both \(f=q+O(q^2)\) and \(H=1+O(q)\) have integer coefficients for the levels \(p=2,3,5,7\). The inverse parameter \(q(f)\) is integral. Powers of \(H\), including negative powers, are integral series; powers of \(x\) require at most a fixed power of 2 in their denominator.

Define normalized raw moments and scalar jets by

\[
 a_j=\frac{(t-j)!}{t!}\theta^jK\quad(0\le j\le t),
\]
\[
 w_j=H^r\sum_{k=0}^j\binom jk x^{j-k}(-H^{-1})^k a_k.
 \tag{2.1}
\]

These are the actual scalar Rees–Bol coordinates, not free torsor variables. In the notation of the previous draft, \(w_j=F_{t-j}/(t!\binom tj)\).

When \(C=x^2-\delta x\) and \(V=H^{-(r+1)}\theta^sK\) are expressed as rational functions of the Hauptmodul, the scalar system is

\[
 \delta w_j=-(t-j)w_{j+1}-jCw_{j-1}
 +\mathbf1_{j=t}\frac{V}{t!}.
 \tag{2.2}
\]

Terms with an out-of-range index are omitted. Consequently polynomials in these jets are scalar holonomic functions. Any transfer of a global analytic radius still uses the original analytic continuation input; fixed rational apparent poles can be cleared by fixed polynomial factors. The new constructions do not require integrating around new cycles or selecting extra period constants.

## 3. Uniform scalar Hankel identity

For \(1\le h\le r+1\), set

\[
 \mathscr D_{s,h}=\det(w_{i+j})_{0\le i,j<h}.
\]

**Lemma 3.1 (scalarization by a Pascal congruence).**

\[
 \boxed{\mathscr D_{s,h}
 =H^{h(r-h+1)}\det(a_{i+j})_{0\le i,j<h}.}
 \tag{3.1}
\]

**Proof.** Set \(B_{ik}=\binom ik x^{i-k}(-H^{-1})^k\) for \(k\le i\). Vandermonde's binomial identity gives

\[
 (w_{i+j})=H^rB(a_{i+j})B^{\mathsf T}.
\]

Taking determinants and using \((\det B)^2=H^{-h(h-1)}\) gives (3.1). This is an identity of the specialized scalar series. No vanishing statement is lifted to a free polynomial ring. □

**Lemma 3.2 (one-period property).** Every \(\mathscr D_{s,h}\) is affine in \(\eta\).

**Proof.** Only \(a_0=K\) contains \(\eta\), and it occurs in the upper-left entry of the raw Hankel matrix. Equivalently, changing \(\eta\) changes the scalar moment matrix by the rank-one matrix

\[
 \eta H^r(1,x,\ldots,x^{h-1})^{\mathsf T}(1,x,\ldots,x^{h-1}).
\]

Every determinant is affine under a rank-one update. □

Affineness is stronger than is strictly required under a rationality hypothesis, but it preserves the single-period framework and makes elimination and coefficient arithmetic transparent.

### 3.1 A determinantal primitive in every odd weight

For the maximal size \(h=r+1\), the power of \(H\) in (3.1) disappears. The determinant has a particularly simple derivative:

\[
 \boxed{
 \theta\det(a_{i+j})_{0\le i,j\le r}
 =\frac{\theta^sK}{t!}\det(a_{i+j})_{0\le i,j<r}.}
 \tag{3.2}
\]

Equivalently, in scalar coordinates,

\[
 \boxed{\delta\mathscr D_{s,r+1}=\frac{V}{t!}\mathscr D_{s,r}.}
 \tag{3.3}
\]

**Proof.** For \(j<t\), \(\theta a_j=(t-j)a_{j+1}\). Let \(M=(a_{i+j})_{0\le i,j\le r}\), and let \(T\) have entries \(T_{i,i+1}=r-i\), all other entries zero. Then

\[
 \theta M=TM+MT^{\mathsf T}+\frac{\theta^sK}{t!}E_{rr}.
\]

The first two summands contribute \(2\operatorname{tr}(T)\det M=0\) to the derivative of the determinant. The last contributes its lower-right cofactor, proving (3.2), without assuming \(M\) invertible. Equation (3.3) follows from (3.1). □

This is a uniform determinant version of the quadratic primitive used in the public level-seven construction.

### 3.2 An elementary nonvanishing certificate

The individual germs \(\mathscr D_{s,h}\) are nonzero for **every** value of \(\eta\). This is not yet independence of a family over \(\mathbb Q(f)\).

Put \(\alpha=t-2h+2\ge0\). Since \(J=q+O(q^2)\),

\[
 A_h=\det\left(\frac{(t-i-j)!}{t!}\right)_{0\le i,j<h}
 =\frac{\prod_{j=0}^{h-1}j!(\alpha+j)!}{(t!)^h}>0.
 \tag{3.4}
\]

For \(h\ge2\), put

\[
 B_h=\frac{\prod_{j=0}^{h-2}j!(\alpha+j)!}{(t!)^{h-1}}>0.
\]

Then

\[
 \mathscr D_{s,h}=\eta B_hq^{h-1}+O(q^h)\quad(\eta\ne0),
 \qquad
 \mathscr D_{s,h}=A_hq^h+O(q^{h+1})\quad(\eta=0).
\]

For \(h=1\), nonvanishing is immediate from \(H^rK\).

**Polynomial proof of (3.4).** Reverse both rows and columns to obtain the factorial Hankel matrix \(((\alpha+i+j)!)\). Factor \((\alpha+i)!\) from row \(i\). The remaining column \(j\) is a monic polynomial of degree \(j\) in \(\alpha+i\); its determinant is the Vandermonde \(\prod_{j=0}^{h-1}j!\). Thus no p-adic positivity argument is being used.

## 4. A genuine denominator staircase

**Theorem 4.1.** For \(n\ge0\),

\[
 \boxed{
 b_\eta(t!)^h
 \left(\prod_{j=1}^hL_{\lfloor n/j\rfloor}^{s-2j+2}\right)
 [q^n]\mathscr D_{s,h}\in\mathbb Z.}
 \tag{4.1}
\]

The same assertion holds for \([f^n]\mathscr D_{s,h}(q(f))\).

**Proof.** For \(n>0\) and \(0\le j\le t\),

\[
 v_\ell([q^n]\theta^jJ)\ge-(s-j)v_\ell(n).
 \tag{4.2}
\]

This follows directly from the divisor-sum coefficient formula. In a determinant term indexed by a permutation \(\sigma\), assign coefficient indices \(n_i\) to entries \(a_{i+\sigma(i)}\). They sum to at most \(n\) after multiplication by the integral factor \(H^{h(r-h+1)}\). Ignore the at-most-one constant term \(\eta\), whose denominator is handled by \(b_\eta\). Put \(e_i=v_\ell(n_i)\) for positive \(n_i\), and zero for that possible constant term.

The pole contribution is bounded by

\[
 \sum_i(s-i-\sigma(i))e_i.
\]

If \(e_0^\downarrow\ge\cdots\ge e_{h-1}^\downarrow\) are the sorted exponents, the rearrangement inequality gives

\[
 \sum_i(s-i-\sigma(i))e_i
 \le\sum_{i=0}^{h-1}(s-2i)e_i^\downarrow.
\]

Moreover, whenever \(e_i^\downarrow>0\), at least \(i+1\) selected positive indices are at least \(\ell^{e_i^\downarrow}\). Hence

\[
 (i+1)\ell^{e_i^\downarrow}\le n,
 \qquad
 e_i^\downarrow\le v_\ell(L_{\lfloor n/(i+1)\rfloor}).
\]

This proves the primewise bound in (4.1); \((t!)^h\) clears the fixed moment-normalization factors. Determinant cancellation cannot worsen it. The bound is monotone under divisibility as \(n\) increases, so multiplication by integral series and composition with the integral series \(q(f)=f+O(f^2)\) preserve it. □

In the one-layer range \(n<\ell^2\), away from fixed denominators, this becomes

\[
 -v_\ell([f^n]\mathscr D_{s,h})
 \le b(s-b+1),\qquad
 b=\min\{h,\lfloor n/\ell\rfloor\}.
 \tag{4.3}
\]

The incremental costs are \(s,s-2,s-4,\ldots\), activated only at \(\ell,2\ell,3\ell,\ldots\). This is an actual scalar staircase, not an unsupported localization of individual Cartier pivots.

A sharper all-layer assignment bound, before replacing exponents by individual maxima, is

\[
 \max_{\substack{e_0\ge\cdots\ge e_{h-1}\ge0\\
             \sum_{i:e_i>0}\ell^{e_i}\le n}}
 \sum_{i=0}^{h-1}(s-2i)e_i.
 \tag{4.4}
\]

The logarithmic growth of the explicit clearing factor in (4.1) is

\[
 \left((s+2)\sum_{j=1}^h\frac1j-2h\right)n+o(n).
\]

This is a **coefficient-denominator growth constant**, not automatically the arithmetic type of the final large determinant.

## 5. Quadratic invariants and the explicit weight-five cubic

The quadratic identity valid in every odd weight is

\[
 \mathscr Q_s=\frac12\sum_{i=0}^{s-1}(-1)^i
                  (\theta^iK)(\theta^{s-1-i}K),
 \qquad \theta\mathscr Q_s=K\theta^sK.
 \tag{5.1}
\]

It is affine in \(\eta\), since only its two endpoint terms contain \(K\) itself. Its scalar form is

\[
 \mathscr Q_s=\frac{t!}{2}\sum_{i=0}^t(-1)^i\binom tiw_iw_{t-i},
 \qquad \delta\mathscr Q_s=VG.
\]

Here \(G=w_0=H^rK\). A two-entry version of the assignment proof gives

\[
 \boxed{2b_\eta L_n^sL_{\lfloor n/2\rfloor}[f^n]\mathscr Q_s\in\mathbb Z.}
 \tag{5.2}
\]

Its one-layer cost is \(s\) once \(\ell\le n\), and \(s+1\) once \(2\ell\le n\), rather than charging \(s+1\) everywhere.

For \(s=5\), write \(K_j=\theta^jK\). The maximal Hankel determinant gives the explicit cubic

\[
 \boxed{\mathscr C_5=
 12KK_2K_4-6KK_3^2-9K_1^2K_4+6K_1K_2K_3-2K_2^3.}
 \tag{5.3}
\]

It equals \(3456\mathscr D_{5,3}\), and

\[
 \boxed{\theta\mathscr C_5=(12KK_2-9K_1^2)K_5.}
 \tag{5.4}
\]

It is affine in \(\eta\), with leading term \(6\eta q^2\) for \(\eta\ne0\), and \(q^3\) for \(\eta=0\). It is therefore never the zero germ. A uniform denominator is

\[
 \boxed{b_\eta\,24^3\,
 L_n^5L_{\lfloor n/2\rfloor}^3L_{\lfloor n/3\rfloor}
 [f^n]\mathscr C_5\in\mathbb Z.}
 \tag{5.5}
\]

The fixed factor is deliberately nonoptimal. The important growing factor has cost \(5+3/2+1/3=41/6\), instead of 9. This does not by itself prove \(\zeta_5(5)\) irrational.

### 5.1 More quadratic scalar germs

Let \(\mathcal F(U,W)=\sum_{i=0}^tF_iU^iW^{t-i}\), where \(F_i=t!\binom tiw_{t-i}\). Its \(\eta\)-part is a pure power \(\eta t!H^r(U+xW)^t\). For even \(k=2,4,\ldots,t\), take coefficients of its self-transvectant

\[
 (\mathcal F,\mathcal F)_k=
 \sum_{j=0}^k(-1)^j\binom kj
 (\partial_U^{k-j}\partial_W^j\mathcal F)
 (\partial_U^j\partial_W^{k-j}\mathcal F).
\]

Every coefficient is affine in \(\eta\). The order-\(k\) family has \(2t-2k+1\) polynomial coordinates and a safe denominator profile, up to a fixed factor,

\[
 L_n^sL_{\lfloor n/2\rfloor}^{s-k}.
\]

The raw two-factor derivative order is at least \(k\); the assignment argument gives weights \(s,s-k\). All identities are taken on the genuine scalar packet. Polynomial independence of these formal covariants is not a substitute for functional independence after evaluation.

## 6. An exhaustive polynomial-method test at weight 5

Consider constant-coefficient polynomials \(R(w_0,\ldots,w_4)\) such that

\[
 R(w+\eta(1,x,x^2,x^3,x^4))
\]

is affine in \(\eta\) for **all independent variables** \(w,x\). This is equivalent to the nine linear differential conditions

\[
 \sum_{i+j=k}\partial_i\partial_jR=0\qquad(0\le k\le8).
\]

The homogeneous solution dimensions in degrees \(0,1,2,3\) are

\[
 1,\ 5,\ 6,\ 1.
\]

Degree 4 has no solutions; therefore neither does any higher degree, since suitable partial derivatives would give a nonzero degree-4 solution. Thus this universal polynomial class has dimension **13**. The cubic space is generated by

\[
 \det\begin{pmatrix}w_0&w_1&w_2\\w_1&w_2&w_3\\w_2&w_3&w_4\end{pmatrix}.
\]

The attached certificate forms the exact integer linear systems. Their ranks modulo 101 are respectively 9 of 15 columns, 34 of 35 columns, and 70 of 70 columns. Independent rational nullspaces give matching dimensions. This is a complete finite certificate for this restricted polynomial class, **not** a statement that all possible modular constructions have dimension 13.

This makes the weight-five experiment systematic: constant + five original jets + six quadratic covariants + one cubic. No arbitrary choice of higher universal affine polynomials has been omitted from this class.

## 7. A corrected all-grade Hasse factorization

Let \(\ell>s\) be an auxiliary prime, excluding fixed denominators and \(p\), and truncate below degree \(\ell^2\). Suppose the actual scalar series admits the rational Hasse approximation

\[
 x=a/b+\ell z,\quad a,b\in\mathbb Z_\ell[f],\quad b(0)\in\mathbb Z_\ell^\times,
\]

with coprime reductions of \(a,b\). For a polynomial source \(P(f,X)\), put

\[
 \mathcal E(P)=\sum_{k=0}^t\gamma_kH^{r-k}
  \partial_X^{[k]}P(f,x)\,\theta^kK,
 \qquad\gamma_k=(-1)^{t-k}(t-k)!.
\]

Write \(T_{s-k}=(\theta^kJ)(q(f)^\ell)\), where the derivative is taken **before** substitution. These are integral in the stated truncation, and the exact divisor-sum Frobenius identity gives

\[
 \theta^kK\equiv\ell^{k-s}T_{s-k}\pmod{\mathbb Z_\ell[[f]]}.
\]

Divided Taylor expansion now gives

\[
 \boxed{\ell^s\mathcal E(P)\equiv
 \sum_{j=0}^t\ell^jB_j\,
 \partial_X^{[j]}P(f,a/b)\pmod{\ell^s},}
 \tag{7.1}
\]

where the actual integral scalar multipliers are

\[
 B_j=\sum_{k=0}^j\gamma_kH^{r-k}\binom jk z^{j-k}T_{s-k}.
\]

This is a genuine multigrade factorization. It does not assert that the different grades are independent, and it does not reproduce the invalid narrow torsor window.

If \(\deg_fP\le D\), \(\deg_XP\le t\), and \(\delta_\ell=\max(\deg\bar a,\deg\bar b)\), the common kernel of the first \(j\) Taylor maps over the residue field is

\[
 (\bar bX-\bar a)^j\mid\bar P,
 \qquad
 k_j=(s-j)(D-j\delta_\ell+1)_+.
 \tag{7.2}
\]

Indeed, vanishing of divided derivatives is exactly multiplicity at \(X=\bar a/\bar b\). Gauss's lemma converts it to divisibility by the primitive polynomial \(\bar bX-\bar a\). Degrees add in the polynomial ring, yielding (7.2).

Integral lifts of these nested contact subspaces give the safe column-cost bound

\[
 \operatorname{length}\big((\mathcal E(M)+\mathbb Z_\ell^{N+1})/
                            \mathbb Z_\ell^{N+1}\big)
 \le\sum_{j=0}^{s-1}(s-j)(k_j-k_{j+1}).
\]

Sharper estimates must use target truncation and joint ranks of the \(B_j\), or the new invariant functions. Merely writing (7.1) does **not** improve the old insufficient rectangular contact type.

## 8. Exact experiments and what they do not show

The code retains the actual parameter \(f(q)\) in every source column. Integral unitriangular changes between finite \(q\)-jets and \(f\)-jets preserve the Smith data. No formal independent torsor coordinates are substituted.

For \(p=5,s=5,D=12,\eta=1\), form all columns \(f^kg\), \(0\le k\le D\), for each selected germ, and take the first \(m(D+1)\) coefficient rows. Define

\[
 \mathcal C_\ell=\frac{2}{m^2(D+1)}\sum_i(-\lambda_{\ell,i})_+,
\]

where \(\lambda_{\ell,i}\) are the true Smith exponents of the rational matrix. This is a normalized **single-prime** cost, not the complete arithmetic type.

| auxiliary prime | original 6 germs | 12 germs, adding all quadratic covariants | 13 germs, also adding the cubic |
|---:|---:|---:|---:|
| 17 | 1.269231 | 0.943376 | 0.910332 |
| 47 | 0.662393 | 0.780983 | 0.771962 |
| 83 | 0 | 0.389957 | 0.399636 |
| 139 | 0 | 0.090812 | 0.136550 |

All data use exact modular arithmetic; only their display is rounded. In these cases the working precision exceeded every Smith exponent, so the corresponding determinant valuation is also exact. The Smith routine was checked against an independent integer Smith normal form implementation on 168 random test matrices.

**Interpretation:** The new source reduces certain normalized local costs but creates an additional large-prime tail because it is larger. It is invalid to infer a global improvement from the first row of the table. No positive asymptotic contradiction margin has been established for this candidate. Naive repeated integration was also tested and has the same tail problem.

The invariant construction is still useful: it supplies explicit scalar functions, true denominator profiles, and a finite search space. It is not a substitute for the complete prime sum.

## 9. Proof obligations still separating this from irrationality

For a selected nonzero coefficient determinant \(\Delta_D(\eta)\), the required product-formula comparison is

\[
 v_p(\Delta_D)\log p\ge gD^2-o(D^2),\qquad
 \log|\Delta_D|\le aD^2+o(D^2),
\]
\[
 \sum_{\ell\ne p}(-v_\ell(\Delta_D))_+\log\ell\le bD^2+o(D^2),
 \qquad g>a+b.
\]

Under \(\eta\in\mathbb Q\), the fixed denominator of \(\eta\) contributes only lower-order height for a fixed finite family of affine germs. The construction must still prove:

- functional independence over \(\mathbb Q(f)\), with a zero estimate or a valid nonvanishing determinant selection;
- a **joint** asymptotic finite-place bound for the enlarged scalar lattice, respecting every source index and grade;
- analytic estimates for that same determinant, including any annular or multi-contour gain needed to beat the arithmetic cost.

The nonzero individual germs in Section 3 do not prove the first item. Finite nonzero matrices do not establish its all-degree version. The coefficient bounds in Sections 4–5 do not automatically settle the second. Nothing here licenses reinstating the original 22-value theorem.

A practical next mathematical target is a degree-allocation/assignment theorem for these true staircase profiles combined with (7.1), rather than another assertion of a narrow scalar Cartier window. Nonrectangular polynomial source degrees are a natural variable, but their analytic cost must be recomputed, not assumed unchanged.

## 10. What was mined from the other proofs

- **Yi's level-seven construction:** enlargement beyond the conventional linear packet, quadratic primitive, all-layer finite-place estimates, and a common determinant across places. We generalized the primitive algebraically, not Yi's numerical constants or his entire proof. Some individual primitive-frame source files returned 404 on retrieval; this note does not claim to have reconstructed them.
- **Hippeläinen's two proofs of the 3-adic value:** use of an actual scalar determinant, rational Hasse approximations and local Taylor maps; the Hankel construction also makes one-period isolation and nonvanishing separate proof obligations.
- **Fauzan/Catalan-style determinant arguments:** determinant-before-entrywise-estimation, rank-one period dependence, Gram/Hankel nonvanishing, and primewise assignment of denominator costs. Here the nonvanishing calculation reduces all the way to a factorial Vandermonde identity.
- **Polynomial/determinant methods:** multiplicity becomes divisibility by a primitive polynomial, and the Hilbert-function calculation is performed on the genuine source. No unproved analogy with a rational-point-counting theorem is used as a lemma.
- **Bhargava's integer-valued-polynomial viewpoint:** relevant to further optimized local bases and moment functionals, but no extra saving from it is claimed in the present calculations.

### Sources checked

1. T. Yi, *The irrationality of zeta_7(3): informal account of the formalized result*, especially sections 3.2–3.7: https://github.com/TaifengYi/zeta7-irrationality/blob/main/INFORMAL_RESULT.md . The repository says the argument is not refereed; a full build was not rerun here.
2. A. Hippeläinen, *On the irrationality of the 3-adic zeta value zeta_3(5)*, 20 October 2026, Appendix F: https://hexagonmath.org/2610.00408v1 . Its provenance reports model checks, not human expert verification.
3. S. Litsey, *Irrationality measures for G +/- 5pi^2/48 and L(2,chi_-3)*, 20 October 2026: https://hexagonmath.org/2610.00401v1 . Used as a source of determinant/assignment ideas, not as an independently audited theorem.
4. M. Bhargava, *P-orderings and polynomial functions on arbitrary subsets of Dedekind rings*, J. reine angew. Math. 490 (1997): https://doi.org/10.1515/crll.1997.490.101 .
5. D. R. Heath-Brown, *The density of rational points on curves and surfaces*, with an appendix by J.-L. Colliot-Thélène: https://arxiv.org/abs/math/0405392 . Conceptual source for local determinant/multiplicity methods, not an invoked black-box irrationality theorem.
6. The recovered 22-value reassessment and October 7 scalar-contact draft in the existing project archive.

## 11. Reproduction

`verify_transfer_identities.py` verifies the quadratic and determinant-matrix identities in every odd weight 3..29, directly checks small determinant derivatives, checks the Pascal congruence, the factorial nonvanishing constants, 369 Hankel coefficient denominators, 486 quadratic coefficient denominators, and 168 independent Smith normal forms. It requires SymPy.

`affine_polynomial_certificate.py` gives the exact weight-five dimension certificate; it also requires SymPy.

`scalar_smith.py`, `primitive_enlargement.py`, and `transvectant_packet.py` use the Python standard library. The JSONL files retain the finite test outputs. `covariant_profile.jsonl` and `cubic_profile.jsonl` provide the table above.

No submission or repository mutation has been made. No new individual irrationality is asserted.
