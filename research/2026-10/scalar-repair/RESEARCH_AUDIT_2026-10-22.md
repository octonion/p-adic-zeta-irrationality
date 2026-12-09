# Individual p-adic zeta irrationality: priority, audit and repair program

**Date:** 22 October 2026  
**Scope:** Kubota–Leopoldt values \(\zeta_p(s)=L_p(s,\omega^{1-s})\) at odd integers \(s\ge3\).  
**Status:** A working research assessment, **not** a proof of any new irrationality. Public preprints and formalizations cited below are not equivalent to refereed publication. Priority dates attached to manuscripts are not necessarily verifiable dates of first public appearance.

## 1. Executive decision

1. **Do not submit \(\zeta_5(3)\) as a newly solved individual-value problem.** Shiva Kintali's *Irrationality of the 5-adic zeta value \(\zeta_5(3)\)*, dated **15 August 2026**, already claims it. The manuscript was accessed by the October 20 Hexagon preprint on October 4; Kintali's website currently marks it **Submitted to a Journal**. Its four-germ scalar arithmetic-holonomy proof is substantially the same architecture as our independently drafted August 21/September 6 scalar proof, including the critical \(45/16\) row cost, modular continuation, monodromy and Jensen energy. A different complex radius is not enough by itself to make the theorem a new priority claim. **Our seven-page proof is worth retaining as a short independent proof candidate**, subject to review and transparent attribution, not immediate submission as a first proof.
2. **The 22-value and density-one manuscripts must not be represented as proved.** Their large-prime torsor-to-scalar denominator-window transfer remains invalid/unproved. The September 6 partial repair saves the scalar \(\zeta_5(3)\) argument without claiming the other 18 individually.
3. **Fresh individual targets not found in the public proof claims surveyed:** \(\zeta_2(9)\), \(\zeta_2(11)\), \(\zeta_3(7)\), \(\zeta_3(9)\), \(\zeta_5(5)\), and \(\zeta_7(5)\). Absence of a search hit is **not** an exhaustive priority certificate. The strongest immediate mathematical targets are \(\zeta_2(9)\), \(\zeta_5(5)\), \(\zeta_3(7)\), requiring genuinely better arithmetic structures than the current single-packet contact-lattice ansatz.
4. **Publication gate:** independent mathematical audit, precise bibliographic priority and originality statement, independently executed exact certificates, and external specialist assessment before submitting a stronger theorem.

## 2. Public proof-claim ledger as of 22 October

| Individual value | Source and date | Nature/status |
|---|---|---|
| \(\zeta_2(3)\), \(\zeta_3(3)\) | F. Calegari, IMRN (2005); F. Beukers, Acta Math. Sin. (2008) | Published |
| \(\zeta_2(5)\) | Calegari–Dimitrov–Tang, arithmetic holonomy; Lai–Sprang–Zudilin, IMRN (2026) | Published / independent proofs |
| \(\zeta_5(3)\) | S. Kintali, dated 15 Aug 2026, 27-page public PDF; C. D. Long, independent draft 21 Aug / repair 6 Sep 2026 | Public preprint claims; Kintali says journal submitted; not verified refereed |
| \(\zeta_7(3)\) | T. Yi, 15 Sep 2026, determinant construction and Lean; Palomar registration 19 Sep | Public formal proof claim with registered kernel check; distinct issues of mathematical definitions and independent human review remain |
| \(\zeta_2(7)\) | I. Kilani, Sept 25/30 2026 Volkenborn-Hankel preprint; G. M. Devincenzis, Palomar registration Sep 30 with Lean proof | Two public claims; formal statement uses a Volkenborn normalization with a separately cited identification |
| \(\zeta_3(5)\) | C. D. Long higher-Hasse-contact draft Oct 7; I. Kilani Oct 7 Zenodo/Lean; A. Hippeläinen Hexagon 2610.00408v1 Oct 20, two proofs | Multiple independent, unrefereed claims; Hexagon says no human expert checked the AI-produced proofs |

These six columns describe **seven specified values**, not seven independently refereed theorems: 3 classical published cases and 4 more recently claimed individual cases. Also known are many simultaneous results that do not identify a prescribed individual value.

**Important simultaneous results:** Sprang (Ball–Rivoal type rational-span growth), Lai (at least one among \(\zeta_2(7),\zeta_2(9),\zeta_2(11),\zeta_2(13)\)), Lai–Sprang (\(\gg_p\sqrt{s/\log s}\) individual irrationals in the initial interval, without naming them), Lai–Lupu–Sprang (at least one for each \(p\ge5\) in a bounded initial odd interval). Separate Lean registrations improve some finite *alternatives* (\(\{7,9,11\}\), \(\{7,9\}\) at \(p=2\)), but do **not** individually prove \(\zeta_2(9)\).

**Prior-art links:**

- Kintali: https://shivakintali.github.io/papers/Zeta-5-3.pdf ; author page: https://shivakintali.github.io/
- Yi, \(\zeta_7(3)\): https://github.com/TaifengYi/zeta7-irrationality ; formal registration: https://palomar-registry.org/entry?id=PALOMAR-2026-09-19-000004&version=1
- Kilani, \(\zeta_2(7)\): https://zenodo.org/records/23058762 ; independent Lean registration: https://palomar-registry.org/entry?id=PALOMAR-2026-09-30-000018&version=1
- Kilani, \(\zeta_3(5)\): https://zenodo.org/records/23203596
- Hippeläinen: https://hexagonmath.org/2610.00408v1 ; PDF https://hexagonmath.org/pdf/2610.00408v1 ; computation code: https://github.com/ahippelainen/zeta-3-5-irrational-public
- Calegari: https://arxiv.org/abs/math/0408214 ; Beukers: https://arxiv.org/abs/math/0603277
- CDT holonomy: https://arxiv.org/abs/2510.04156 ; alternate \(\zeta_2(5)\): https://arxiv.org/abs/2505.05005
- Lai individual alternative: https://arxiv.org/abs/2304.00816 ; Lai–Sprang: https://arxiv.org/abs/2306.10393 ; Lai–Lupu–Sprang: https://doi.org/10.1007/s40687-025-00559-x
- Existing Long public claims: https://github.com/octonion/p-adic-zeta-irrationality and https://github.com/octonion/p-adic-zeta-density

## 3. The \(\zeta_5(3)\) proof: overlap, comparison, and outstanding audit gates

Both proofs use the Hauptmodul
\[
 f_5(q)=q\prod_{n\ge1}(1+q^n+\cdots+q^{4n})^6,
 \qquad A(q)=\frac{5E_2(5\tau)-E_2(\tau)}4,
\]
with \(G(x)=A(q(x))(\zeta_5(3)/2+\sum_{n\ge1}\sum_{d\mid n,5\nmid d}d^{-3}q^n)\). Rationality yields four rational holonomic independent germs \(1,G,\Theta G,\Theta^2G\). The nonconstant rows share the genuine (ordinary) LCM cap \(L_n^3\), giving \(\tau=45/16\). Analytic continuation gives a strict 5-adic disk of radius \(125\).

Our scalar paper takes \(Y=1/10\), \(r=e^{-\pi/5}\), and claims the exact holonomy contradiction margin
\[
\Delta_{\mathrm{Long}}=9\log5-\frac{45}{4}-\frac{3\pi}{5}
-\frac{16\pi^2}{75}+\frac{4\pi\sqrt3}{25}
=0.115093709019722\ldots>0.
\]
The archived exact rational interval certificate was executed afresh in this assessment and reports PASS. Kintali takes \(r=1/2\) and the same capping parameter; substitution into Kintali's displayed Jensen formula gives a (different-witness) strict margin of approximately **0.09703118**. Thus our complex witness has a slightly larger numerical margin, but neither that difference nor the shorter presentation changes the overlap in the core mathematical method.

**Unfinished independent mathematical audit, not paper-ready:**

- Verify the precise hypotheses and local conventions of the *published* scalar CDT theorem, especially its zero estimate, rowwise cap, positivity prerequisite, and open-disk exhaustion; do not use a vector-bundle or torsor theorem tacitly.
- Recompute and prove the modular differential equation \( (\partial_x^3+2S\partial_x+S')(xG)=(1+13x)/(xQ(x))\), and check analytic apparent poles and rational-system holonomicity.
- Prove irreducible Eichler monodromy and the cusp-zero obstruction without assuming the claim about moderate growth of a hypothetical modular primitive.
- Independently verify the 5-adic geometry, Buzzard continuation of a unit-slope modular eigenform and multiplication by the weight-two factor, including boundary and orbifold subtleties.
- Reprove the complex Jensen collision sum with correct coset multiplicities and the real-energy normalizations.
- Explain chronological and mathematical overlap with Kintali fully. If a short alternative proof is published, title and abstract must plainly acknowledge the existing preprint and avoid any priority claim.

## 4. Mathematical source of the 22-value defect

Let \(p\ne\ell\) be primes, \(s\ge3\) odd, \(J(q)=\sum_{n\ge1}\sum_{d\mid n,p\nmid d}d^{-s}q^n\), and \(H=A(J+\eta)\) where \(A(q)=1+a_1q+\cdots\in\mathbb Z_{(\ell)}[[q]]\). Assume \(\eta\) is \(\ell\)-integral. The \(\ell\)-denominators of \(J\) below degree \(2\ell\) occur only at \(n=\ell\), and its coefficient is \(1+\ell^{-s}\). Thus
\[
\ell^s[q^{\ell+1}]H\equiv a_1\pmod\ell.
\]
As \([q^{\ell+1}]H(q^\ell)=0\), if \(a_1\not\equiv0\pmod\ell\) then
\[
 v_\ell\!\left([q^{\ell+1}](H(q)-\ell^{-s}H(q^\ell))\right)=-s.
\]
For the standard level \(p\) factor \(A=(pE_2(p\tau)-E_2)/(p-1)\), the first coefficient is \(a_1=24/(p-1)\) (integral for genus-zero \(p\in\{2,3,5,7,13\}\)). Except finitely many auxiliary primes the full \(\ell^{-s}\) pole survives at degree \(\ell+1\). This invalidates naive transfer of raw-row short Cartier windows to the **actual scalar source**. It does not contradict every possible determinant/lattice method.

**Valid fallback:** The September 6 note uses the real scalar \(L_n^s\) cap on all positive rows. For \(m=s+1\),
\[
\tau_{\rm LCM}(s)=s\left(1-\frac1{(s+1)^2}\right).
\]
Only the classical three values and the \(\zeta_5(3)\) scalar argument close under that unrefined fallback; neither the former 22 individual theorem nor the related density-one claims follow.

## 5. Actual repair attempt: screening generalized higher-Hasse contact

The October 7 \(\zeta_3(5)\) draft avoids the false scalar prime window. It makes an explicit scalar packet; the auxiliary-prime Hasse relation \(x\equiv a_\ell(f)/b_\ell(f)\pmod\ell\) creates powers of \(\Phi_\ell=b_\ell X-a_\ell\) of contact order \(j\), yielding an adapted **saturated contact flag** in the actual coefficient source. The finite denominator-module length bounds the sum of negative scalar-pivot valuations, without assigning each pivot a fake Cartier location. This proof is not externally refereed.

**Screening assumption (unproved beyond the original \((p,s)=(3,5)\)):** suppose the construction exists uniformly at the indicated genus-zero level with source contact degree \(\deg\Phi_\ell\le h_p\ell+O(1)\), where \(h_p=(p+1)/12\). Put \(m=s+1\), \(x=\ell/D\),
\[
 k_j(x)=(s-j)(1-jh_px)_+\ (1\le j<s),\qquad
 c_a(x)=s-(a-1)(1-(m-a)h_px)_+\ (1\le a\le s).
\]
The hypothetical source-index and scalar-tail costs are
\[
 S_{p,s}(\xi)=s^2\xi-\sum_{j=1}^{s-1}(s-j)
 \int_0^\xi(1-jh_px)_+\,dx,
\]
\[
 L_{p,s}(\xi)=\int_\xi^m\sum_{a=1}^s\min\{m-x,c_a(x)\}\,dx,
 \qquad \tau=\frac{2(S+L)}{m^2}.
\]
These equations are *conditional screening equations*, not a proof of an arithmetic holonomy theorem at other \((p,s)\).

**An exact useful observation:** \(S'_{p,s}(\xi)=\sum_ac_a(\xi)\). Therefore
\[
 (S+L)'=\sum_a\big(c_a(\xi)-\min\{m-\xi,c_a(\xi)\}\big)\ge0.
\]
For \(0<\xi\le1\), every \(c_a(\xi)\le s\le m-\xi\), so the derivative vanishes identically. Thus **this ansatz already attains its best arithmetic type for \(\xi\le1\)**; tuning the cutoff cannot repair a negative contradiction margin. In applications insisting on \(\xi>1\), this optimum is approached as \(\xi\downarrow1\).

For genus-zero standard disks let \(B_p=12\log p/(p-1)\). The modular Jensen formula gives
\[
 C_p(Y)=4\pi\sum_{\substack{c\ge1,\ p\mid c\\ cY<1}}
 \frac{\varphi(c)}{c^2}\left(\arccos(cY)-cY\sqrt{1-c^2Y^2}\right).
\]
The *hypothetical* contradiction margin is \(M_{p,s}(Y)=s(B_p-2\pi Y)-m\tau-C_p(Y)\). Positive margin would be necessary (not sufficient); no such positive margin is seen for the targets below.

| Target | Exact lowest modeled \(\tau\) | Best numerical margin \(M\) on scanned \(Y\) | Additional \(\tau\) saving required (approx.) |
|---|---:|---:|---:|
| \(\zeta_3(5)\) control | \(13289/3024\) | +0.34928 | none; matches Oct 7 proof's scale |
| \(\zeta_2(7)\) (now public claim) | \(169091/26880\) | −1.85054 | >0.2313 |
| \(\zeta_2(9)\) | \(5765939/693000\) | −19.08059 | >1.9081 |
| \(\zeta_2(11)\) | \(10335869/997920\) | −44.32533 | >3.6937 |
| \(\zeta_3(7)\) | \(320119/49920\) | −12.39518 | >1.5494 |
| \(\zeta_3(9)\) | \(44230211/5236000\) | −33.13320 | >3.3133 |
| \(\zeta_5(5)\) | \(977/216\) | −7.10120 | >1.1835 |
| \(\zeta_7(3)\) (now public claim) | \(1159/448\) | −0.96422 | >0.2411 |

The \(\tau\) entries are evaluated **exactly** using fractional arithmetic on piecewise-linear integrands. The \(Y\) choices and margins are *numerical exploratory optimizations*, not a certified bound over every \(Y\). No conclusions of impossibility for another method or analytic template are warranted.

**Reproducibility:** `contact_screening.py`, Python standard library, prints the exact modeled types and approximate margins. The standalone \(\zeta_5(3)\) exact interval certificate is `zeta5_3_repair_certificate.py`.

## 6. What to extract from each public method

| Method | Papers | Transferable mechanism | Priority target / proof gate |
|---|---|---|---|
| Classical Padé and modular overconvergence | Calegari 2005; Beukers 2008 | Apéry-like rational approximants, exact \(p\)-adic radius and differential equations | \(\zeta_{11}(3)\), \(\zeta_{13}(3)\), genus and radius obstacles |
| Published scalar arithmetic holonomy | CDT; Kintali 5,3 | scalar norms, rowwise LCM cap, modular Jensen collision energy | Independently certify all source interfaces; seek shorter/stronger corollary, not reannounce 5,3 |
| Apéry approximations with measures | Lai–Sprang–Zudilin 2,5 | directly effective irrationality measure; one-value isolation | Design low-order \(\zeta_2(9)\) linear form instead of broad packets |
| Volkenborn integrals / elimination | Sprang; Lai; Lai–Sprang; Lai–Lupu–Sprang | parity symmetry, rational functions with tailored pole order, generalized rational span, prime-local nonvanishing | \(\zeta_2(9)\), \(\zeta_3(7)\) |
| Hankel determinants | Kilani 2,7 and 3,5; Hippeläinen 3,5 | Gram determinants, triangular integer-valued basis, local zero–pole cancellation, Wilson auxiliary-prime block | \(\zeta_3(7)\), \(\zeta_5(5)\); isolate exactly one higher zeta value |
| Seven-germ determinant | Yi 7,3 | quadratic primitives and secondary germs improve annular saving; Cartier carries/joint ranks; multi-circle archimedean energy | Generalize to higher weights, especially \(\zeta_5(5)\) and genus-zero \(\zeta_{13}(3)\) |
| Second modular proof | Hippeläinen Appendix F | actual scalar determinant and simple dimension bound (Remark F.46: weaker bound **still** yields positive margin ~0.70) | Strip unnecessary layer theorem; benchmark against our higher-Hasse-contact proof |
| Our repaired higher contact | Long 3,5 (Oct 7) | genuine saturated scalar source flag, finite denominator module, prime integrals | Combine with Yi's additional primitive germs, NOT mere cutoff/radius tuning |

## 7. Concrete open proof obligations / triage

**A. Correct the public status (urgent).** The 22-value and density-one READMEs publicly state unproved claims. Add a prominent `Status and known gap` notice without deleting archived drafts or numeric certificates. The 22-value issue at https://github.com/octonion/p-adic-zeta-irrationality/issues/1 is a strong, reproducible counter-observation. Archive a dated corrective note to facilitate proper citations.

**B. \(\zeta_5(3)\) independent audit (useful, not priority claim).** Cross-check the *full* short scalar proof against Kintali's longer one, theorem by theorem and constant by constant. Independent proof audit has **not** been completed in this memorandum. If both survive, prepare a short attributed companion note only if its exposition or method has publication value; Kintali's priority must be acknowledged. No journal or arXiv submission has been made.

**C. \(\zeta_2(9)\) (strongest fresh explicit individual target).** Start from the fully specified Volkenborn constructions used for 2,7, increase pole depth and impose parity cancellations. Seek \(S_n=\rho_n+Z_n\zeta_2(9)\) with *both* \(\zeta_2(5)\) and \(\zeta_2(7)\) coefficients eliminated. Then prove a strict auxiliary-prime nonvanishing and a certified positive asymptotic gain. The existing contact screen shows the present scalar holonomy packet falls short by ~19.08 in its normalized inequality.

**D. \(\zeta_3(7)\).** Try the higher-order version of Hippeläinen/Kilani with an integer-valued basis on \(3^{-1}\mathbb Z_3^\times\), pole-zero cancellation at primes comparable to \(n\), and Wilson-type nonvanishing. Alternatively enlarge the modular scalar packet using Yi's primitive mechanism. The degree-\(s\) contact improvement alone is ~12.40 short in the margin.

**E. \(\zeta_5(5)\).** Compare a Volkenborn-Hankel route (single-value isolation) against a Yi-type enriched scalar packet on \(X_0(5)\). Improve the modeled \(\tau\) by >1.18 or change the geometry/energy sufficiently; simply porting \(\zeta_3(5)\)'s contact flag is not competitive.

**F. Broad theorem repair.** Rebuild a statement on **actual scalar source lattices** using (i) saturated Hasse-contact modules, (ii) finite coefficient-jet denominator modules, (iii) joint filtrations and nonrectangular rank profiles, and (iv) signed determinant valuations where advantageous. Establish source-index and finite local-height bounds on the *same lattice*, then reconcile exactly with scalar CDT/Bost norms. Every claim of density one must be re-derived from this repaired theorem; the earlier numerical certificate alone is insufficient.

**G. Referee gates:** No paper is submission-ready merely because a numerical certificate is exact, a draft is labeled “audited,” or a separate paper states a theorem. An external audit must check theorem interfaces, algebraic identities, local estimates, nonvanishing/functional independence, limit interchanges, and the precise p-adic zeta normalization. For Lean papers, distinguish kernel soundness for a formal statement from correct identification with the standard \(\zeta_p(s)\).

## 8. Submission decisions today

- **Submitted this session:** none.
- **Our \(\zeta_5(3)\) proof:** preserved for a shorter independently audited *alternative* proof, not a first-proof publication.
- **New individual proofs obtained by this audit:** none. A rigorous local obstruction and an exact conditional screening calculation were added, which identify what needs improvement.
- **Recommended immediate next experiment:** construct one explicit rational-function family for \(\zeta_2(9)\) and check its coefficient elimination and auxiliary-prime nonvanishing symbolically before any asymptotic optimization.
