# Cross-weight Frobenius cancellation and the scalar-transfer obstruction

Research note, 7 October 2026.

## Scope

The raw identities and the common-multiplier scalar determinant theorem below
are proved. They do not prove that the Eisenstein--Eichler source in the
multiweight irrationality manuscript admits the common-multiplier realization.
An explicit integral-unit counterexample shows why that realization cannot be
silently inferred from formal integrality. No irrationality or transcendence
claim is established by this note.

## 1. Align depths before combining weights

Fix distinct primes p and ell and set O=Z_ell. For s>=e>=1 define

    R_(s,e)(q) = sum_(n>=1) n^(s-e) sigma_(-s)^(p)(n) q^n,
    sigma_(-s)^(p)(n) = sum_(d|n, p does not divide d) d^(-s).

Then

    [q^n]R_(s,e) = n^(-e) sum_(a|n, p does not divide n/a) a^s,
    R_(s,e)(q) - ell^(-e) R_(s,e)(q^ell) is in O[[q]].

For the second identity, at a multiple n of ell the coefficient remaining is
n^(s-e) times the sum over divisors d prime to both p and ell; it is integral.
The case ell not dividing n is immediate. This argument works for every depth
e<=s, without a factorial or a restriction ell>s.

## 2. Newton cross-weight theorem

Fix an odd s0>=3 and k>=1, and use weights s0,s0+2,...,s0+2(k-1).
Define

    P_j(X) = product_(a=1)^j (X-a^2) = sum_(i=0)^j c_(j,i) X^i,
    B_(j,e) = sum_(i=0)^j c_(j,i) R_(s0+2i,e),

for 0<=j<k and 1<=e<=s0. The empty product is 1.

For every positive n,

    [q^n]B_(j,e)
      = n^(-e) sum_(a|n, p does not divide n/a) a^s0 P_j(a^2).

Consequently the first j coefficients vanish exactly, and

    [q^(j+1)]B_(j,e)
      = (j+1)^(s0-e) product_(a=1)^j ((j+1)^2-a^2).

Every proper divisor of j+1 is among 1,...,j, so only a=j+1 survives. The
answer is independent of p. Since all differences factor into integers at
most 2j+1, this coefficient is an ell-adic unit if ell>2j+1.

The same Frobenius equation holds for B_(j,e). It follows that B_(j,e) has
integral coefficients in every degree below (j+1)ell, and its coefficient in
exact degree (j+1)ell has valuation -e if ell>2j+1. This is an exact pole
onset statement, not just a leading-grade congruence. The weight change is
unitriangular over Z and is simultaneous for all e<=s0.

Examples:

    B_(1,e) = R_(s0+2,e)-R_(s0,e),
    B_(2,e) = R_(s0+4,e)-5R_(s0+2,e)+4R_(s0,e).

## 3. Arbitrary distinct weights and sharp rank

For any distinct s1<...<sk and e<=s1, the first-k coefficient matrix is

    diag(r^(-e)) * T_p * (a^s_i)_(1<=a,i<=k),

where (T_p)_(r,a)=1 if a divides r and p does not divide r/a, and is 0
otherwise. T_p is lower unitriangular. Its determinant is therefore
independent of p and is a nonzero generalized Vandermonde determinant times
product(r^(-e)). Nonvanishing follows from Rolle induction: a linear
combination of k distinct positive real powers has at most k-1 distinct
positive zeros unless it is zero.

For consecutive odd weights this specializes to

    det = product_(r=1)^k r^(s0-e)
          * product_(1<=u<r<=k)(r^2-u^2).

A rational unitriangular Newton basis for arbitrary weights is obtained by
killing coefficients 1,...,j with a combination of the first j+1 weights,
normalized to give coefficient 1 on the last weight. Its first surviving
coefficient is nonzero. Outside a fixed finite set of primes (depending on
the packet), the same pole-onset theorem follows. At K retained Frobenius
coefficient modes, the raw cross-weight rank is exactly min(K,k), outside a
fixed finite set. There is no further universal collapse of this raw rank.

## 4. Common-multiplier scalar determinant theorem

Use the consecutive odd weights of section 2. Fix e<=s0, ell>2k, D<ell,
and N<ell^2. Let q(z) be in z+z^2 O[[z]]. For 0<=t<=D, let

    h_t(z)=z^t u_t(z),  u_t in O[[z]],  u_t(0) in O^*.

Take an O-free presentation of scalar columns

    F_(i,t)(z)=h_t(z) R_(s0+2i,e)(q(z)) + I_(i,t)(z),

where every I_(i,t) is integral. Arbitrary additional integral columns are
also allowed. It is essential that h_t does not depend on i.

For the scalar jet map E_N define

    C_N = (E_N(L)+O^(N+1))/O^(N+1),
    W = sum_(j=1)^k min(D+1, max(0,N-j ell+1)).

Then

    C_N is isomorphic to (O/ell^e O)^W.

Proof: apply the unitriangular weight transformation for each t. A transformed
column has its first nonintegral coefficient in degree (j+1)ell+t, with
valuation -e. Integral substitution and the common integral multiplier
preserve this fact. All coefficients through N have valuation >=-e, by
N<ell^2 and the raw integration-depth formula. Columns whose pole onset is
beyond N are integral. The W active columns have distinct onsets because
D<ell. Scale them by ell^e and select their onset rows. Modulo ell this
square matrix is triangular with unit diagonal, so it has an O-integral
left inverse. Therefore its image modulo ell^e is free of rank W over
O/ell^e, which proves the assertion.

Let P_ell(L) be the total positive loss of the actual saturated scalar pivot
coefficients. Then

    P_ell(L) <= e W.

Indeed, for J={v in L:E_N(v) is integral}, length(L/J)=length(C_N). On each
nonzero rank-one piece of the scalar vanishing filtration the inclusion
J -> L has index ell^t_i, with sum t_i=length(L/J). Its leading coefficient
has valuation v(c_i)+t_i>=0. Hence sum max(0,-v(c_i))<=sum t_i. If E_N has
a kernel, use the quotient by that kernel; it is contained in J. The exact
formula for C_N is not an equality for the scalar profile loss.

## 5. Prime-scale coefficient

For a fixed packet, N_D/D -> mu and ell>xi D, xi>1, prime-number-theorem
summation gives

    limsup D^(-2) sum P_ell(L_D) log ell <= e I_(mu,k)(xi),

    I_(mu,k)(xi)
      = sum_(j=1)^k { (mu-j xi)_+^2-(mu-j xi-1)_+^2 }/(2j).

This is the integral from xi to mu of
sum_(j=1)^k min(1,(mu-jx)_+). It remains effective for ell comparable to
mu D and has no Hasse cutoff. This is a result for the common-multiplier
source; mu is not an identification of that source with the modular source.

## 6. Unequal-unit obstruction

Let U(q)=1+q and j>=1. Consider instead

    T_(j,e)=sum_(i=0)^j c_(j,i) U(q)^i R_(s0+2i,e)(q).

Through degrees <2ell, all raw rows have the same pole part ell^(-e) q^ell.
Thus in this range, modulo integral series,

    T_(j,e) = ell^(-e) q^ell P_j(U(q)).

Now P_j(1)=0 and P'_j(1)=product_(a=2)^j(1-a^2), an ell-adic unit for
ell>2k. Hence the first pole is at ell+1 and has depth e, not at
(j+1)ell. For j=1 this is

    (1+q)R_(s0+2,e)-R_(s0,e).

All multipliers are fixed integral units. More generally U=1+cq^r+...
with unit c gives onset ell+r for sufficiently large ell. Thus formal
integrality alone does not justify common-multiplier transfer. This
counterexample invalidates that transfer, not every possible theorem
using the full modular differential relations.

## 7. A transfer defect that must be retained

If the actual scalar matrix is A=A0+E in the same integral source basis,
where A0 is a common-multiplier model, then in the quotient by integral jets

    C(A) is contained in C(A0)+C(E),

and consequently

    P_ell(A) <= e W + length(C(E)).

The global sum of length(C(E)) log ell is a genuine additional arithmetic
cost. An assertion that it is o(D^2), or below a required margin, needs its
own proof for the actual modular multipliers. The present note provides
neither source alignment nor that small-defect theorem.

## Verification

Run `python cross_weight_frobenius.py`. It uses exact Fraction arithmetic,
checks the determinant identities, Frobenius differences and sharp pole
onsets, verifies finite scalar matrices after q=z+z^2, computes saturated
scalar pivot losses, and verifies the unequal-unit obstruction. The JSON
output records the finite checks. These are regression tests, not universal
or proof-assistant verification.
