# Twenty-two individual p-adic zeta values: proof reconstruction and failure-mode audit

**22 October 2026 — research note, NOT a proof of 22 irrationalities**

## Scope and source documents

This reassessment uses the 24–25 August *re-audited product-digit* manuscript `hybrid_arithmetic_holonomy_22_values_reaudited.tex`, the October 7 `zeta3_5_audited_draft.tex`, the September 27 GitHub critique https://github.com/octonion/p-adic-zeta-irrationality/issues/1, and the already prepared October 22 priority/repair note. We separately verified the Rees–Bol coefficient recurrence through all odd weights 3..29 by exact integers and recomputed the hypothetical scalar-contact arithmetic costs with exact rational arithmetic.

The intended list contains the fourteen \(\zeta_2(s)\), \(s=3,5,\dots,29\); five \(\zeta_3(s)\), \(s=3,5,7,9,11\); and \(\zeta_5(3),\zeta_5(5),\zeta_7(3)\).

**Conclusion upfront:** No full proof of the 22 individual irrationalities is established. The large-prime torsor Cartier argument lacks a valid specialization step, and the corrected scalar-contact bounds, though demonstrably useful, do not produce a positive contradiction for the higher weights.

## 1. Precise obstruction: torsor-valued cancellation is not specialized scalar cancellation

In the manuscript's Section 5.4, the scalar Bost pivot \(F_\lambda(f)\) is asserted to equal
\[
 H_\lambda(f,u)+\sum_{e=1}^s Q_{e,\lambda}(f,u)R_e(f)
\]
on a *free* integral torsor chart with independent fibre coordinate \(u\), and the proof of Proposition 5.10 takes the vanishing of scalar coefficients \([f^k]F_\lambda=0\) to imply vanishing of pole-grade coefficients in the free algebra \(A_\ell/\ell A_\ell\). This is not justified. The raw functions \(R_e(f)\) are frozen functions of the selected analytic section; their coefficients do not transform as independent torsor coordinates vary. The scalar formula may be valid after specialization \(u=u_\sigma(f)\), but specialization is not injective modulo \(\ell\). In fact, the manuscript itself supplies a Hasse relation
\[
 \bar b_\ell(f)\bar u_\sigma(f)-\bar a_\ell(f)=0
\]
with \(\bar b_\ell(0)\ne0\). Thus the nonzero polynomial \(\bar b_\ell(f)u-\bar a_\ell(f)\) lies in the specialization kernel.

This makes the formal `no-backflow` lemma (itself correct under its stated hypotheses) inapplicable to the observed scalar-pivot cancellation.

**Finite-field counterexample to the illicit passage:** over \(\mathbf F_5\), take
\[
 \Gamma(f,u,z)=u^3z-fz^2,\quad u(f)=f^2,\quad z=f^5,
 \quad \Delta(f)=f^6.
\]
Then \(\deg_f\Gamma=1<5\) and
\[
 \Gamma(f,f^2,f^5)=0,
 \qquad
 \Delta(f)(\partial_z\Gamma)(f,f^2,f^5)=-f^{12}\ne0.
\]
So for \(n=13\), the specialized \(\Gamma\) vanishes to order \(n\), but its first Taylor correction does **not** vanish to order \(n+1\). The actual formal lemma does not fail: its hypothesis \(\Gamma(f,u,f^5)\in f^n\mathbf F_5[u][[f]]\) is false. This example isolates the missing implication without asserting that the exact modular coefficient matrices equal these toy polynomials. `rank_window_diagnostic.py` reproduces this counterexample.

A second way to see the difficulty: if \(1,R_1,\dots,R_s\) are independent over the coefficient field \(\mathbf Q(f)\), an identity in which \(F(f)\) is independent of free \(u\) and \(H,Q_e\in\mathbf Q(f)[u]\) forces each \(H,Q_e\) to be \(u\)-independent, by comparing positive powers of \(u\). Thus a nonconstant unipotent multiplier cannot simultaneously be treated as a truly free-coordinate identity with frozen raw \(R_e\) *without additional compensating transformations*. This is precisely the geometric bridge still missing.

## 2. Exact general Rees–Bol coefficients (proved algebraically)

For \(D=q\,d/dq-X^2\partial_X\) and \(\delta_k=D+kX\), let \(\mathcal K_j=\delta_{1-s+2(j-1)}\cdots\delta_{1-s}K\) and
\[
 \mathcal K_j=\sum_{h=0}^j c_{j,h}X^hD^{j-h}K.
\]
The displayed recurrence in the August manuscript is
\[
 c_{j+1,h}=c_{j,h}+(2j+2-s-h)c_{j,h-1}.
\]
It has the **closed-form solution**
\[
 \boxed{c_{j,h}=(-1)^h\binom jh(s-j)^{\overline h}}
 \quad(0\le h\le j\le s),
\]
where \((a)^{\overline h}=a(a+1)\cdots(a+h-1)\). This follows by substitution into the recurrence; it includes the terminal Bol identity \(\mathcal K_s=D^sK\) because \((s-s)^{\overline h}=0\) for \(h>0\).

For a local packet \(\sum_{j=0}^{s-1}P_j\mathcal K_j\), set
\[
 q_k(f,x)=\sum_{j=k}^{s-1}c_{j,j-k}x^{j-k}P_j(f),\qquad
 q_0(f,x)=\sum_{j=0}^{s-1}c_{j,j}P_j(f)x^j.
\]
The coefficient formula yields the exact identity
\[
 \boxed{q_k(f,x)=\frac{(-1)^k}{(s-1)_{\underline{k}}}\partial_x^{[k]}q_0(f,x)}
 \quad(0\le k\le s-1),
\]
where \((s-1)_{\underline{k}}=(s-1)(s-2)\cdots(s-k)\) and \(\partial_x^{[k]}=(1/k!)\partial_x^k\).

For auxiliary primes \(\ell>s\) all normalization factors are units. Hence the **entire local depth packet**, not merely its deepest row, is governed by successive divided derivatives of one polynomial. `verify_jet_identity.py` independently verifies this exact identity for every odd \(3\le s\le29\). This is a uniform extension of the algebraic observation underlying our Oct 7 \(\zeta_3(5)\) scalar packet, not a claimed new irrationality.

## 3. Exact local contact lemma (proved algebraically)

Let \(R=\mathbf Z_\ell\), \(u(f)\in R[[f]]\), \(\Phi(f,X)=b(f)X-a(f)\in R[f,X]\), \(\deg_f a,\deg_f b\le\delta\), and suppose \(\Phi(f,u(f))\in\ell R[[f]]\), \(b(0)\in R^\times\). Put
\[
 W_{D,t}=\{P\in R[f,X]:\deg_f P\le D,\deg_XP\le t\},
 \qquad K_j=\Phi^jW_{D-j\delta,t-j}
\]
(with zero interpretation for negative degree budgets). Then
\[
 \operatorname{rank}_R K_j=(t-j+1)(D-j\delta+1)_+.
\]
The \(K_j\) form a nested saturated flag of free \(R\)-modules. Saturation follows because reduction of multiplication by \(\Phi^j\) is injective over the integral domain \(\mathbf F_\ell[f,X]\); equivalently its maximal minors include a unit, so no elementary divisor is divisible by \(\ell\).

For \(P\in K_j\), divided derivatives satisfy
\[
 \partial_X^{[k]}P(f,u(f))\in\ell^{(j-k)_+}R[[f]].
\]
If the actual scalar evaluation packet obeys the uniform Rees–Bol jet identity of Section 2 with raw depth \(s-k\), and the raw rows have denominators at most \(\ell^{(s-k)a}\) through degree \(N\), \(a=\lfloor\log_\ell N\rfloor\ge1\), then the whole packet on \(K_j\) has denominator at most
\[
 \boxed{\ell^{sa-j}}.
\]
Indeed for \(k\le j\), the exponent after cancellation is at most \((s-k)a-(j-k)\le sa-j\), and for \(k>j\) it is at most \((s-k)a\le sa-j\). Thus the contact savings genuinely propagate across all rows. This result is **conditional in the 22-value geometric application** on realizing the *actual global source* as such an integral scalar polynomial packet uniformly in \(D\) and \(\ell\); the abstract polynomial claim is rigorous.

For \(t=s-1\), the contact ranks are
\[
 k_j=(s-j)(D-j\delta+1)_+,\qquad j=1,\dots,s-1.
\]
These yield the more economical contact-index cost \(sa\cdot s(D+1)-\sum_{j=1}^{s-1}k_j\), the structure already used at \((p,s)=(3,5)\) in the Oct 7 draft.

## 4. Scalar highest-pole residue lemma (proved under explicit source hypotheses)

Assume the actual *specialized scalar* evaluation is
\[
 F_\lambda(f)=H_\lambda(f)+\sum_{e=1}^s Q_{e,\lambda}(f,u(f))R_e(f)
\]
with the first term integral, \(Q_e\) integral, the genuine deepest multiplier satisfying \(g(f)Q_{s,\lambda}(f,X)\in W_{D+C,s-1}\) for a fixed polynomial \(g\) with \(g(0)\) an \(\ell\)-unit, and \(u(f)\equiv a_\ell(f)/b_\ell(f)\pmod\ell\). Suppose \(\ell>s\), \(N<\ell^2\), and the Dwork relation for raw rows holds. Then
\[
 \ell^s g(f)b_\ell(f)^{s-1}F_\lambda(f)
 \equiv P_\lambda(f)R_s(f^\ell)\pmod\ell\quad\bmod f^{N+1},
\]
where \(P_\lambda\in\mathbf F_\ell[f]\) and
\(\deg P_\lambda\le D+C+(s-1)\delta_\ell\).

Proof: multiplying by \(\ell^s\) kills every depth \(e<s\) modulo \(\ell\). Dwork leaves the depth-\(s\) term at \(f^\ell\), and the denominator \(b^{s-1}\) clears the Hasse rational function. All factors are integral through \(N\), and \(g,b\) have invertible constant terms.

**Corollary 1 (corrected highest-grade window).** If \(F_\lambda\) is a rational Bost pivot of order \(n\le N\) with \(v_\ell([f^n]F_\lambda)=-s\), then
\[
 \boxed{n=j+\ell r,\quad r\ge1,\quad0\le j\le D+C+(s-1)\delta_\ell.}
\]
The old degree-\(D\) window is **not** implied. The fixed multiplier \(b^{s-1}g\) preserves the leading nonzero coefficient because its constant is a unit.

**Corollary 2 (full-minor rank bound).** For any finite \(N<\ell^2\), the reduction of the highest-pole scalar jet map \(\lambda\mapsto\ell^sF_\lambda\bmod\ell, f^{N+1}\) has rank at most
\[
 \rho\le\min\{D+C+(s-1)\delta_\ell+1,\ (N-\ell+1)_+\}.
\]
Thus its source kernel has dimension at least \(sD-\rho-O(1)\) if the positive source has rank \(sD+O(1)\). This is a genuine highest-pole rank statement on the scalar specialization; it makes **no** forbidden step to a free torsor. For a matrix \(T\in\ell^{-s}\operatorname{Mat}_{r\times n}(R)\) with \(\operatorname{rank}_{\mathbf F_\ell}(\ell^sT)\le\rho\), every \(r\times r\) minor satisfies
\[
 v_\ell(\det T_I)\ge -sr+(r-\rho).
\]
This last full-minor inequality follows immediately from Smith normal form. It avoids selecting scalar pivots, but is weaker than the missing full multigrade finite-place estimate; no 22-value theorem follows from it.

When \(\delta_\ell\lesssim(p+1)\ell/12\), the polynomial-width addition is \(\alpha\ell\) with \(\alpha=(s-1)(p+1)/12\). In particular \(\alpha=7\) for \((p,s)=(2,29)\), \(\alpha=2\) for \((5,5)\), and \(\alpha=4/3\) for \((7,3)\). The old Cartier window of width \(D+O(1)\) cannot be asserted from this residue analysis alone.

## 5. Recomputed arithmetic-cost screen for all 22

Under the **stronger, still conditional geometric hypothesis** that the polynomial source of Section 3 is the actual global scalar source and the full contact-flag finite-jet tail lemma holds, the primewise contacts yield the candidate type
\[
 \tau_{p,s}(\xi)=\frac{2}{(s+1)^2}[S_{p,s}(\xi)+L_{p,s}(\xi)],\quad m=s+1,\ h=(p+1)/12,
\]
\[
 S_{p,s}(\xi)=s^2\xi-\sum_{j=1}^{s-1}(s-j)\int_0^\xi(1-jhx)_+dx,
\]
\[
 L_{p,s}(\xi)=\int_\xi^m\sum_{a=1}^s\min\{m-x,\ s-(a-1)(1-(m-a)hx)_+\}\,dx.
\]
These are the natural extensions of our Oct 7 \(p=3,s=5\) estimates, **not validated 22-value estimates**. The arithmetic integrals in `conditional_22_screen.py` are evaluated as exact rational numbers. The complex collision energy is evaluated numerically, without directed interval rounding, so its reported margins are reconnaissance only.

A useful exact structural identity is
\[
 \frac{d}{d\xi}(S+L)=\sum_a\bigl[c_a(\xi)-\min\{m-\xi,c_a(\xi)\}\bigr]\ge0.
\]
For \(0<\xi\le1\), \(c_a(\xi)\le s\le m-\xi\), so \(S+L\) is constant there. Hence adjusting \(\xi\) cannot reduce the arithmetic type below its \(\xi=1\) value **inside this model**.

The numerical optimized contradiction margin \(M=s\Lambda_p(Y)-(s+1)\tau-C_p(Y)\) is:

| Family | Target | Margin under this conditional model |
|---|---|---:|
| 2-adic | \(s=3\) | +8.853 |
| 2-adic | \(s=5\) | +7.411 |
| 2-adic | \(s=7\) | −1.851 |
| 2-adic | \(s=9\) | −19.081 |
| 2-adic | \(s=11\) | −44.325 |
| 2-adic | \(s=13,15,\dots,29\) | increasingly negative (down to −632.061 at 29) |
| 3-adic | \(s=3,5\) | +5.146, +0.349 |
| 3-adic | \(s=7,9,11\) | −12.395, −33.133, −61.873 |
| 5-adic | \(s=3,5\) | +1.241, −7.101 |
| 7-adic | \(s=3\) | −0.964 |

This demonstrates a specific limitation: **generalizing the October 7 contact flag and keeping the same analytic templates is not enough to recover the 22-value theorem**. It does not rule out larger packets, better radii, other invariant functions, or more powerful determinant-level arithmetic.

## 6. Certified no-go for the existing numerical bounds in 15 cases

There is a stronger statement than the approximate radius optimization above. For the modular Jensen energy used by the manuscript,
\[
 M_{p,s}(\xi,Y)=s\bigl(B_p-2\pi Y\bigr)-(s+1)\tau_{p,s}(\xi)-C_p(Y),
 \qquad B_p=\frac{12\log p}{p-1},
\]
where \(Y>0\), \(C_p(Y)\ge0\), and we showed \(\tau_{p,s}(\xi)\ge\tau_{p,s}(1)\) inside this scalar-contact arithmetic model. Hence
\[
 \boxed{M_{p,s}(\xi,Y)\le sB_p-(s+1)\tau_{p,s}(1).}
\]
We verified **in exact rational arithmetic** that this upper bound is strictly negative for **15 of the original 22 parameter pairs**:

- \(p=2\), every odd \(s=9,11,\ldots,29\) (11 cases);
- \(p=3\), \(s=7,9,11\) (3 cases);
- \(p=5\), \(s=5\) (1 case).

The rational certificate uses \(\log2<7/10\), \(\log3<11/10\), \(\log5<161/100\), themselves verified by positive rational Taylor truncations of \(e^x\). For example, at the first new weight \((p,s)=(2,9)\):
\[
 \tau_{2,9}(1)=\frac{5765939}{693000},\qquad
 M_{2,9}(\xi,Y)\le 9\cdot\frac{84}{10}-10\cdot\frac{5765939}{693000}
 =-\frac{526859}{69300}<0.
\]
And at \((p,s)=(5,5)\),
\[
 \tau_{5,5}(1)=\frac{977}{216},\qquad
 M_{5,5}(\xi,Y)\le 5\cdot\frac{483}{100}-6\cdot\frac{977}{216}
 =-\frac{269}{90}<0.
\]
These are **rigorous obstructions to deriving the desired contradiction using this particular contact-cost estimate and analytic template**, assuming that the model correctly describes the source. They are *not* lower bounds on the true arithmetic cost, and they do **not** rule out better determinant estimates, new packets, other analytic templates or the truth of the irrationalities.

Run `rigorous_model_barrier.py` to reproduce every exact rational inequality. This is a useful stopping criterion: changing the cutoff or rerunning the same archimedean optimization cannot fix these 15 cases.

## 7. The next proof gate

The required new theorem is an **actual-scalar, multigrade local finite-jet determinant estimate** that incorporates the Frobenius structure *after specialization*, with all source indices and every graded pole capacity charged in the same lattice. The first grade is controlled by Section 4, but grades \(s-1,\dots,1\) remain open. A constructive route is to derive the lattice of local Frobenius defects as a filtered map of the actual scalar jet module, calculate its Smith polygon, and seek a Cauchy–Binet majorization using Hasse-contact adapted bases. At no step may zero scalar coefficients be reinterpreted as zero coefficient-ring polynomials before specialization.

The first diagnostic should reproduce the existing \(\zeta_2(7)\), \(\zeta_7(3)\) or \(\zeta_3(5)\) cases from those stronger local estimates, then test \(\zeta_5(5)\), \(\zeta_3(7)\), and \(\zeta_2(9)\). Jumping immediately to \(s=29\) is premature: in the present conditional model that case is missing a normalized arithmetic-type saving of roughly 21.07, not a small numerical improvement.

## Reproducible work and status

- `verify_jet_identity.py`: exact recurrence and derivative-identity assertions for odd weights 3..29; **PASS**.
- `rank_window_diagnostic.py`: exact finite-field specialization counterexample and 22 top-grade rank-capacity coefficients; **PASS**.
- `conditional_22_screen.py`: exact Fraction arithmetic-type integrals and floating analytic-radius screening for all 22 values; **EXECUTED**, not a formal numeric certificate.
- `rigorous_model_barrier.py`: exact rational proof that 15 of the 22 pairs fail even the maximally favorable upper bound of the conditional current cost-and-energy inequalities; **PASS**.

No proof of an additional individual irrationality is asserted; no existing publication or repository was changed.
