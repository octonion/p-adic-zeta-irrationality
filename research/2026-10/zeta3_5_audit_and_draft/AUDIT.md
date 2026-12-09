# Audit of the zeta_3(5) Hasse-contact argument

Date: 7 October 2026

## Verdict and scope

The proof survives this audit after a substantive explicit-scalar rewrite.
The prior outline by itself was not a completed proof: it left unspecified
formal-integral and analytic comparison interfaces, called (F) and (N).
The attached draft replaces those interfaces by concrete scalar functions,
polynomial coefficient lattices, and the published scalar holonomy source
norms. It does not invoke the disputed scalar Cartier window (W).

This is a research proof and audit produced in the present workflow, not an
independent referee assessment. The finite verifiers are not a formalization
of the proof. No claim is made that a new 22-value or many-values argument
has thereby been established.

## 1. Native scalar realization

The audit works on X_0(3), with

    f = q product_(n>=1) (1+q^n+q^(2n))^12,
    H = (3 E_2(3 tau) - E_2(tau))/2,
    x = -(theta H)/(2 H^2),
    delta = H^(-1) theta.

Under the hypothetical rationality assumption eta = zeta_3(5)/2 in Q,
K = eta + J is the negative-weight Eisenstein germ. Five explicitly given
scalar functions F_i, together with 1, replace an unspecified vector-bundle
source. The integral coefficient source is exactly Z[f]_(<=D)^6.

The contraction of the five F_i with a covector is expressed through the
divided X-derivatives of one polynomial P_lambda(f,X). This was derived
symbolically and tested against the native level-three Fourier series.
The scalar realization does not claim that Tate frame entries are rational
functions in characteristic zero.

## 2. Rational differential system and independence

The functions satisfy an explicit rational first-order system with

    C(f) = 6 f/(1+27f)^2,
    V(f) = f(1+39f)/(1+27f)^2.

The modular identities defining C, V, and x are proved by modularity, the
valence formula, pole bounds, and the necessary initial coefficients.
The differential system is also checked exactly in a formal differential
polynomial ring.

Functional independence is proved by affine monodromy. The homogeneous
part is the irreducible fourth symmetric power of the uniformizing
rank-two system. If the affine monodromy difference span vanished, K
would be a weight-minus-four modular function. Applying Bol's identity
after the Fricke involution would make a fifth Euler derivative have
constant term -13/243, which is impossible for a periodic holomorphic
function's Laurent expansion. This argument does not assume a cusp growth
bound that has not been proved.

## 3. Higher Hasse contact

The exact identity

    x = -E_2/(12H) + (1-81f)/(12(1+27f))

and the usual Eisenstein congruences make x rational modulo each good
auxiliary prime ell. The reduced numerator and denominator have degree
at most ell/3 + O(1), with a denominator nonzero at the Tate cusp.

For a lifted relation Phi = b(f)X-a(f), specialization gives Phi in
ell Z_ell[[q]]. If P = Phi^j Q, divided differentiation proves

    partial_X^[k] P(f,x) in ell^max(j-k,0) Z_ell[[q]].

For weight five this simultaneously reduces the entire contraction's
maximum pole depth by j. No modulo-ell^2 rationalization of x is assumed.

The contact spaces are literal polynomial submodules with rank

    (5-j) max(D-j*degree(Phi)+1, 0).

They form a nested saturated flag; one integral basis can be adapted to
all of them. This justifies the simultaneous, rather than separately
optimized, pole-depth savings.

## 4. Actual scalar denominator module

The arithmetic proof uses the finite denominator module of the actual
scalar coefficient map. The sum of positive scalar-pivot losses is at
most its length, by intersecting the integral-jet preimage with the
saturated vanishing filtration. It is not identified with the valuation
of a final determinant, nor are scalar-pivot grades identified with Smith
grades individually.

A basis adapted to the contact flag gives a quotient of a direct sum of
cyclic modules with the claimed pole exponents. The finite coefficient
support gives a second bound on each genuine torsion-module grade. Their
minimum is the large-prime tail bound used in the proof.

Every small-prime lattice index is included. Choosing large integral
coefficients in a local adapted basis creates no additional hidden term:
the archimedean norm is held fixed, and the covolume change is exactly the
finite index. The local lattices assemble to one global lattice. Remaining
proper-prime-power losses and fixed exceptional-prime losses are o(D^2).

## 5. Continuation and norms

Calegari's Eisenstein-family theorem, together with Buzzard's continuation
theorem and the explicit level-three geometry, extends G = H^2 K to the
open disc |f|_3 < 3^6. The explicit rational system expresses all F_i in
terms of G and its derivatives. Multiplying every function, including 1,
by (1+27f)^4 clears the possible poles. This factor and its inverse are
integral formal series with constant term one; scalar pivot leading
coefficients and finite denominator-module lengths are unchanged.

At infinity the Fourier series and the explicit elliptic-point pole
bounds give holomorphic pullbacks on the stated closed modular templates.

The norm comparison is proved in the scalar coefficient source used in
Calegari--Dimitrov--Tang, Section 2.3. Its archimedean source metric and
local-height estimate are retained; the 3-adic estimate is the direct
maximum-principle estimate with coefficient norm R^(-j) on f^(-j).
Auxiliary-prime lattice indices modify the source degree exactly. Thus
there is no unspecified vector-bundle comparison or new denominator
capping pattern imported as if it were an existing theorem.

## 6. Arithmetic and analytic margin

The audit independently reconstructed the contact integrals and the
piecewise-affine large-prime integrand. At xi = 1001/1000 it obtains

    S = 10987801/600000,
    L = 2553103993/42000000,
    tau = (S+L)/18 = 3322250063/756000000.

The Jensen/coset computation is included in the draft and fixes the energy
normalization. At Y = 1/10 it has exactly three layers, c = 3,6,9.
The limiting-radius margin exceeds 0.34631828. The strict closed-disc
radius R = 3^(599/100) already gives a margin exceeding 0.2913876670.
Both inequalities were recomputed with exact outward-rounded integer
intervals, not floating point.

## 7. Rerun record and limitations

The final driver reran all tests and matched the archived JSON outputs:

- Five symbolic differential equations and fifteen exact contraction
  coefficient identities.
- Three modular rational identities tested through eighty coefficients.
  The finite tests supplement the valence proofs; they do not prove them.
- 108 native contact cases: four contact orders, nine primes, and three
  integral constants at each prime.
- Eight native scalar denominator matrices. The four lengths, each
  repeated for eta = 0 and eta = 1, are 131,235,429,534; their upper
  bounds are 134,238,432,538.
- Exact reconstruction of S, L, tau and both positive real margins.

The final LaTeX compile has no warnings, undefined references, or overfull
boxes. All fourteen rendered pages were inspected for layout.

The proof still depends on the cited external Eisenstein-family,
continuation, zero-estimate, and scalar Bost--Charles/CDT results. Their
relevant statements and normalizations were checked; the entire external
literature was not reproved or formally audited here. Independent specialist
review remains appropriate before publication.
