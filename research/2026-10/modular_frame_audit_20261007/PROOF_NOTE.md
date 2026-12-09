# Actual modular frame audit: Kummer character separation

Date: 7 October 2026.

**Status.** This note does not prove any new p-adic zeta irrationality or
transcendence assertion. It proves an exact obstruction to the proposed
common-multiplier transfer of the raw cross-weight Frobenius theorem, in the
explicit Legendre model already used by the project. It does not disprove
finite-jet determinant savings, the scalar-pivot window for the distinguished
zeta leaf, or the desired density theorem.

## 1. Explicit model and convention

Let q be the width-two nome and let t=lambda/16. Set

\[
h(t)=\sum_{n\ge0}\binom{2n}{n}^{2}t^n,
\quad a=t(1-16t),\quad \Theta=q\,d/dq.
\]

The model has

\[
a h''+a'h'-4h=0,\qquad \Theta t=a h^2,
\]

and algebraic connection frame alpha,beta with

\[
\nabla_{\partial_t}\alpha=\beta/a,
\qquad \nabla_{\partial_t}\beta=4\alpha.
\]

The actual Tate frame is

\[
\omega=\alpha/h,\qquad v=h\beta-a h'\alpha.
\]

Direct differentiation gives nabla_Theta omega=v and nabla_Theta v=0.
In the q coordinate, h(q)=theta_3(q)^2=1+4q+4q^2+O(q^3).

These are the model and conventions in the user's 5 September 2026
`README(20260905-092616).md`, sections 1 and 2. The hypergeometric and theta
normalizations also follow from NIST DLMF 19.5.1 and 20.9.1--20.9.2.

## 2. Hasse identity and minimal Kummer degree

Let ell>=5 be prime and d=(ell-1)/2. Reduce over F_ell and write

\[
H_\ell(t)=\sum_{n=0}^{d}\binom{2n}{n}^{2}t^n.
\]

Lucas' congruence, or its direct binomial-digit proof, yields

\[
\bar h(t)=H_\ell(t)\bar h(t^\ell),
\qquad \bar h^{\ell-1}=H_\ell^{-1}.
\]

Indeed, for 0<=r<ell the coefficient c_{ell n+r} is c_n c_r modulo ell;
when r>d both sides are zero because of the lowest-digit carry.

The polynomial H_ell is squarefree. It satisfies the same differential
equation modulo ell, has H_ell(0)=1, and

\[
H_\ell(1/16)=\sum_{n=0}^{d}\binom dn^2
=\binom{\ell-1}{d}=(-1)^d\ne0.
\]

A multiple root alpha away from 0,1/16, of multiplicity r between 2 and d,
would give a nonzero lowest term
`a(alpha) r(r-1) c (t-alpha)^(r-2)` in the differential equation, a
contradiction. Both excluded points are already nonroots.

Put u=bar h^2 and K=F_ell(t). Then

\[
u^d=H_\ell^{-1},\qquad [K(u):K]=d.
\]

To prove the degree, pass to algebraically closed constants and use a simple
root of H_ell. The base valuation of H_ell^{-1} is -1, so the value of u is
-1/d. Every field containing u has ramification index divisible by d at this
place. Its degree is at least d, while the displayed equation has degree d.
This proves geometric irreducibility as well. Since mu_d is in F_ell,
K(u)/K is cyclic Kummer with basis 1,u,...,u^(d-1).

## 3. Exact BGG character formula

For odd s>=3 write n=s-1. Set

\[
K_s(q)=\eta_s+\sum_{r\ge1}\sigma_{-s}^{(2)}(r)q^{2r}
\]

and use the project's BGG convention

\[
S_s=\sum_{j=0}^{n}(-1)^j\frac{n!}{(n-j)!}
\Theta^{n-j}K_s\,\omega^{n-j}v^j.
\]

Let F_{s,i} be the alpha^(n-i) beta^i coordinate. Expanding gives

\[
F_{s,i}=\sum_{j=i}^{n}(-1)^i\frac{n!}{(n-j)!}\binom ji
h^{3i-j-n}(\Theta h)^{j-i}\Theta^{n-j}K_s.
\]

Depth e corresponds to j=e-1, since n-j=s-e. Differentiation of the Hasse
identity gives bar h'/bar h=H'_ell/H_ell. Thus, with

\[
X_\ell=a H'_\ell/H_\ell,
\]

the multiplier of the raw depth-e row in F_{s,i} reduces to

\[
\boxed{
\bar A_{s,e,i}
=(-1)^i\frac{(s-1)!}{(s-e)!}\binom{e-1}{i}
 u^{\,e-(s+1)/2}X_\ell^{e-1-i}}
\]

for i<=e-1, and is zero otherwise. All factorials are units for ell>s.
The width-two derivative convention introduces only the corresponding
powers of 2 when compared with width-one raw rows.

Hence contraction by any rational algebraic covector gives

\[
\bar A_{s,e,\lambda}\in u^{\,e-(s+1)/2}K.
\]

Fix e and distinct odd weights below ell. Their exponents
`e-(s+1)/2` are distinct modulo d. Therefore

\[
\sum_s\bar A_{s,e,\lambda_s}=0
\quad\Longrightarrow\quad
\bar A_{s,e,\lambda_s}=0\text{ for every }s.
\]

This is exact formal/rational character separation, not a claim about all
truncated jets or the complete scalar determinant. Different depths can
have the same character. For primes sufficiently large compared with the
packet, the equal-character diagonals obey `2e-s = constant`.

For adjacent odd weights at the same depth, nonzero multipliers differ in
character by u. Rational common-multiplier alignment is impossible on K.
Adjoining the necessary u has degree d=(ell-1)/2; it is not a fixed cover as
ell varies. A varying cover alone does not establish any particular height
cost; it simply cannot be treated under a fixed-cover error estimate.

## 4. Exact native source example

Normalize the top coordinates by their fixed factorials:

\[
G_3=h^2K_3,\qquad G_5=h^4K_5.
\]

For ell>=7, with eta_3,eta_5 ell-integral, consider the genuine integral
source combination

\[
Z_\ell=\ell^2G_5-G_3.
\]

Below q^(4ell), the only possible nonintegral raw term is ell^(-s)q^(2ell).
Thus

\[
Z_\ell\equiv\ell^{-3}q^{2\ell}(h^4-h^2)
\pmod{\mathbb Z_\ell[[q]]+q^{4\ell}\mathbb Q_\ell[[q]]}.
\]

Since `h^4-h^2=8q+O(q^2)`, its first nonintegral coefficient is at q^(2ell+1),
and that coefficient has valuation -3. This holds for all ell-integral
constants, not merely eta_s=0. It is a coefficient-pole calculation, NOT a
negative scalar-pivot calculation: the earlier regular coefficients need
not vanish. The scaling ell^2 is displayed and is not a free lattice move.

## 5. Consequences and unresolved goal

The raw cross-weight cancellation theorem is not contradicted. Its
common-multiplier hypothesis fails in this actual frame, and cannot be
replaced by formal integrality, even modulo ell. A formal power-series gauge
is not necessarily a constant integral source basis change preserving the
finite-dimensional source.

The desired invariant is still

\[
P_\ell(L_D)=\sum_i(d_{i-1}-d_i)_+.
\]

Nothing in this note bounds its required aggregate D^2 loss for the actual
zeta packets. Exact character separation does not rule out finite-jet
cancellations, interactions between different pole grades, or savings using
the special p-adic continuation selecting eta_s=zeta_2(s)/2. Those issues
must be estimated rather than assumed.

## Reproduction

Run `python check_modular_frame.py`. It uses only the Python standard
library. The retained run checks 314 identities/cases: 24 Lucas/Hasse series
identities, 24 squarefreeness checks, 245 native BGG multiplier formulas, and
21 native source pole-onset examples. These checks supplement the proofs;
they certify no irrationality theorem.
