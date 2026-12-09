# Sharp exterior collision bounds and the modular obstruction

7 October 2026

## Status and scope

This note proves an exact rank formula for the rational-shear collision
module in the actual Legendre/Hasse frame. It also gives a precise
coefficient-jet realization of that rank. It does not prove the required
aggregate bound for the actual scalar Bost-pivot losses, any of the pending
14/22-value irrationality claims, a many-values/density-one assertion, or a
transcendence assertion.

The preceding proposal incorrectly transferred a character count for an
exterior power at one formal point to a determinant of coefficients taken
at different orders. Its prime-sum normalization also omitted the length of
the moving auxiliary-prime interval. Both issues are addressed below.

## 1. The valid rank-one collision identity

Let R be a commutative ring, V a free R-module, and index source columns by
(a,i), with 0 <= a <= D. Suppose

    v_(a,i) = v^0_(a,i) + c_i z_a.

In the multilinear expansion of any exterior product of these columns, a
term with two correction choices with the same a is zero. Indeed those
factors are proportional to the same vector z_a. Thus at most one correction
per degree block survives. Over a field the correction matrix has rank at
most D+1.

This is a bound of D+1, not a bound independent of D. It is sharp.

For example set M=D+1 and consider the elementary SL_2 shear

    U(q) = [[1, z q^M], [0, 1]].

On Sym^n, the image of the last monomial basis vector has coordinates
binom(n,j) z^j q^(Mj), 0 <= j <= n. Multiplication by q^a, 0 <= a <= D,
gives distinct monomials. Their coefficient matrix in the first
(n+1)(D+1) orders is diagonal up to ordering. Its determinant is

    z^((D+1)n(n+1)/2) product_(j=0)^n binom(n,j)^(D+1).

In characteristic zero, or characteristic greater than n, every one of the
n(D+1) nonconstant correction directions survives. Nevertheless det
Sym^n(U(q))=1 pointwise. This is an algebraic test of the proposed inference,
not a model for the distinguished zeta leaf.

## 2. Sharp rational-shear theorem

Let k be a field. Take coprime A,B in k[t], B(0) != 0, and assume d=deg B>=1.
Set

    chi=A/B, delta=max(deg A,deg B), c=max(0,deg A-deg B),
    V_(D,n)=sum_(j=0)^n k[t]_(<=D) chi^j.

Assume n>=1 and D>=0. Define the collision space by its actual image
modulo polynomials:

    C_(D,n) = image(V_(D,n) -> k(t)/k[t]).

Then

    dim V_(D,n) = (n+1)(D+1) - n(D-delta+1)_+
                 = D+1+n min(D+1,delta),                         (1)

    dim C_(D,n) = n min(D+1,d).                                 (2)

Since every polynomial part of an element of V_(D,n) has degree at most
D+nc, the quotient in (2) is unchanged if one quotients out only the
polynomials of degree at most D+nc.

### Proof of (1)

The kernel of evaluation

    k[t,X]_(deg_t<=D, deg_X<=n) -> k(t), X -> A/B

is the intersection with the principal ideal (BX-A). To see polynomial
rather than just rational divisibility, eliminate the top power of X.
If P_n A^n+P_(n-1)A^(n-1)B+...+P_0B^n=0, coprimality implies B divides
P_n. Subtract the appropriate polynomial multiple of X^(n-1)(BX-A) and
induct.

For a nonzero Q, both separate degrees add under multiplication:

    deg_t((BX-A)Q)=delta+deg_t Q,
    deg_X((BX-A)Q)=1+deg_X Q.

Thus the kernel is exactly (BX-A) times the rectangle of Q with
0 <= deg_X Q <= n-1 and deg_t Q <= D-delta. Its dimension is
n(D-delta+1)_+. Subtract this from the source dimension.

### Proof of (2)

After a common denominator is chosen, every pole part is represented by a
proper rational function with denominator B^n. That target has dimension nd.
There are only n(D+1) possible nonconstant source coefficients, so the rank
is at most n min(D+1,d).

If D<d, suppose sum_(j=1)^n P_j(A/B)^j is polynomial. Multiply by B^n and
reduce modulo B. This gives P_n A^n=0 mod B. Coprimality and deg P_n<d
force P_n=0. Repeating proves P_j=0 for every j. The rank is n(D+1).

If D>=d-1, restrict all coefficients to degree at most d-1. The same
argument proves that the resulting nd directions are independent. They
therefore fill the target of dimension nd. This proves (2) in all cases.

## 3. Finite-jet and exterior realization

Every F in V_(D,n) has the form

    F=R(t)/B(t)^n,  deg R <= D+n delta.

Consequently the first N+1 coefficients determine F if

    N >= D+n delta.                                            (3)

Indeed B(0) is a unit, and a numerator of that degree cannot vanish to
order greater than N unless it is zero.

Let J_N be the matrix with columns t^a chi^j, 0<=a<=D, 0<=j<=n, and rows
of coefficients of t^0,...,t^N. Its rank is exactly (1). Thus its r-th
exterior power is nonzero precisely for r no larger than (1).

There is also a finite matrix for C_(D,n). Discard coefficient rows through
D+nc, and retain rows

    D+nc+1,...,D+n delta.

The resulting tail matrix has exactly nd rows and rank exactly (2).
If the tail vanishes, subtract the Taylor polynomial through D+nc;
its numerator over B^n has degree at most D+n delta and vanishes through
that degree, so it is zero. Thus this finite-tail kernel is exactly the
polynomial kernel used in (2).

Over k=F_ell, nonzero full-rank minors are ell-units in any integral lift
of this matrix. This statement concerns the rational-shear jet map. It
must not be read as an identity for the scalar zeta-pivot profile.

The cutoff (3) is a sufficient cutoff. It may exceed the actual pivot
range used by the zeta argument. No unproved replacement of (3) by the
source dimension is made here.

## 4. The actual Hasse shear

Use the project's Legendre coordinate t=lambda/16 and

    h(t)=sum_(a>=0) binom(2a,a)^2 t^a,
    a(t)=t(1-16t).

The Tate-to-algebraic matrix is

    G = [[h^(-1), -a h'], [0,h]]
      = [[1,chi],[0,1]] diag(h^(-1),h),
    chi=-a h'/h.

For an odd auxiliary prime ell>=5 put d=(ell-1)/2 and

    H_ell(t)=sum_(a=0)^d binom(2a,a)^2 t^a mod ell.

The coefficient digit identity gives h=H_ell h(t^ell) modulo ell.
Differentiating yields

    chi_ell=-a H_ell'/H_ell.                                   (4)

Here H_ell has degree d and is squarefree. A proof uses its equation

    t(1-16t)H''+(1-32t)H'-4H=0.

It is nonzero at 0 and 1/16; its value at 1/16 is (-1)^d by the binomial
summation identity. A multiple root elsewhere of multiplicity r between
2 and d would give a nonzero lowest term with coefficient
alpha(1-16alpha)r(r-1), a contradiction. Therefore gcd(H_ell,aH_ell')=1.
The numerator in (4) has degree d+1, with nonzero leading coefficient.
Thus delta=d+1 and c=1.

In weight s put n=s-1. The last monomial column of Sym^n of the unipotent
factor has entries binom(n,j) chi_ell^j. For ell>s these binomial factors
are units. Its degree-D source therefore has the exact collision rank

    (s-1) min(D+1,(ell-1)/2).                                 (5)

The quotient in (5) already allows all polynomial corrections through
D+s-1. Thus it even grants a fixed degree buffer favorable to the proposed
repair. For ell>2D+1, (5) equals (s-1)(D+1): no nonconstant correction
direction has been lost.

The deepest BGG coefficient is, up to factorial units, the column of
v^(s-1) with v=h(beta+chi alpha). It adds one common scalar unit h^(s-1)
to these functions. Common-unit multiplication is an invertible lower
triangular operation on the full initial jet space. It does not supply
extra coefficient-rank cancellation.

If distinct weight blocks are kept marked, their collision dimensions
add. For ell larger than the fixed weights, the factors
u^((s-1)/2), u=bar h^2, have distinct Kummer characters over F_ell(t).
They cannot cancel as exact rational-function identities either. Hence
the full marked collision module has rank

    (D+1) sum_s (s-1)

in the range ell>2D+1. Its ratio to mD, m=1+sum_s s, tends toward one
for many distinct weights (after the indicated fixed-packet limit).
This is a statement about that marked, untruncated collision module; it
is not a lower bound on the actual positive scalar-pivot loss.

## 5. Pointwise wedges versus coefficient determinants

For scalar functions f_1,...,f_r and orders n_1,...,n_r,

    det([t^(n_i)]f_j(t))
      = [t_1^(n_1)...t_r^(n_r)] det(f_j(t_i)).                  (6)

Thus frame changes appear at independent variables t_i. The identity
wedge^s T(t)=1 is at one common t. In (6) the correct object before
alternation is the tensor product of the different T(t_i), not the
single-point exterior power.

For example diag(u^(-1),1,u) has determinant one, but

    det(u(t_i)^(-1),1,u(t_i))_(i=1,2,3)
      = (u(t_1)u(t_2)u(t_3))^(-1)
        product_(i<j)(u(t_j)-u(t_i)).

It is not the constant 1 or a Kummer-free expression over the independent
base variables. Invariance under a simultaneous diagonal character is
not invariance under the independent characters at the different points.

In the native unipotent factor one has the exact collision identity

    det(chi(t_i)^(j-1))_(i,j=1)^r
       = product_(i<j)(chi(t_j)-chi(t_i)).                     (7)

Each difference contains t_j-t_i. However chi_ell(0)=0 and
chi_ell'(0)=-4, so the quotient by product_(i<j)(t_j-t_i) is a unit
at the diagonal origin. Equivalently,

    det([t^i]chi_ell(t)^j)_(0<=i,j<r)
       = (-4)^(r(r-1)/2),                                    (8)

an ell-unit. Geometric collision vanishing is not extra ell-adic
divisibility of the coefficient determinant.

## 6. A rank count is not the positive scalar-pivot loss

The invariant for the original source is

    P_ell(L)=sum_i(d_(i-1)-d_i)_+,

where d_i is the valuation of the maximal-minor ideal of the first i
rational pivot rows. An integral rank-one perturbation can change this
quantity even if it introduces no new entry denominators:

    A0=[[1,0],[ell^(-a),1]],  A1=[[1,1],[ell^(-a),1]].

Their difference is integral of rank one, but P_ell(A0)=0 and
P_ell(A1)=a. Thus (5) must not be converted to a claimed pivot loss
without a simultaneous filtered argument including the regular part.

## 7. Correct prime-sum normalization

Suppose a genuine bound on an additional local arithmetic cost has been
proved in the form delta_(ell,D)<=D c_S(ell/D)+o(D), uniformly enough for
prime summation on xi D<ell<=mD. Its normalized contribution is bounded by

    (2/m^2) integral_xi^m c_S(x) dx.                          (9)

For a constant cap C(S), this is 2(m-xi)C(S)/m^2. Therefore C(S)=o(m^2)
is not sufficient. A uniform cap over an interval of length comparable to
m would need C(S)=o(m), or a more favorable x-dependent integral.
For instance C(S)=m is o(m^2) but produces a nonzero limiting bound near 2.

One must first obtain such a bound for the actual scalar profile, not
substitute the rank of a rational-function collision space for it.

## 8. Exact finite checks

Run `python check_exterior_collision.py`.

The retained run performs 476 checks: 8 Hasse coprimality checks; 176 full
jet rank checks; 176 polynomial-tail rank checks; 31 native confluent
Vandermonde checks; 72 symmetric-shear examples; 6 filtered-pivot
perturbation examples; and 7 shorter native initial-jet determinants.

For the rescaled native period functions t^a chi_ell^j, ordered by j then a,
some square initial-jet determinants are:

| s | D | ell | number of initial jets | determinant mod ell |
|---|---|---|---|---|
|3|4|101|15|74|
|5|4|101|25|11|
|7|4|101|35|22|
|3|20|101|63|59|
|3|4|13|15|6|
|7|4|13|35|6|
|5|10|101|55|79|

These individual shorter-cutoff tests do not establish a uniform
short-cutoff theorem. None computes the complete distinguished zeta leaf.

## Source interfaces

The model is the user's `README(20260905-092616).md`, sections 1-2.
The scalar-profile invariant and error-budget requirements are from
`multiweight_arithmetic_holonomy_all_primes_post_audit.tex`, Appendix D.
The rank-one alternation mechanism is the one used in Section 3 of
OpenAI's Heisenberg manuscript; its expectation identity additionally
requires its specified independent-product law and is not invoked here.

The original zeta scalar-profile asymptotic remains unproved by this note.
The result rules out the proposed automatic low-rank repair, not the
irrationality goal or every possible aggregate cancellation mechanism.
