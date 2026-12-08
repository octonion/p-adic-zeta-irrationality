# Joint proof audit · 8 December 2026

The August single-weight argument uses a small-prime Hasse kernel and a large-prime estimate on scalar pivots. The October reassessment separated these two steps. The same distinction matters for the [multiweight extension](https://github.com/octonion/p-adic-zeta-density/blob/main/AUDIT.md).

## Where the prime window is lost

In “Torsor Cartier strictness” the pivot is evaluated on a moving frame. Put $N=n+C$ and write the evaluation as $u=u(f)$. The attempted proof needs every positive pole symbol to have the following property in the **free** coefficient algebra.

```math
\Pi_b(f)\in f^N A[[f]].
```

Vanishing of the earlier scalar coefficients only tests the evaluated series. Even an integral unit can specialize a nonzero constant polynomial in the frame variables to a series of large order. Take $\ell=7$, $D=2$ and $C=0$.

```math
\Gamma(f,u,z)=(u-1)z,\qquad z=f^7,\qquad u(f)=1+f^4.
```

The free order is 7. Evaluation gives $f^{11}$. Dividing by 7 gives a scalar coefficient of valuation $-1$ at order 11, yet the interval $[9,11]$ contains no multiple of 7. The degree in $f$ before evaluation is zero, the degree in $z$ is one and there is no constant block. The same mechanism works with $u=1+f^{D+1}$ and $\ell>D+1$.

This example refutes the inference from these formal properties alone. It does not construct a genuine modular source or disprove the proposed modular window. A proof using special properties of the modular frame would need to establish them for the entire pivot lattice.

## A weighted series at level two

[keithadler's issue #1](https://github.com/octonion/p-adic-zeta-irrationality/issues/1) reports a discrepancy between raw and weighted series. The [exact coefficient test](scalar_checks.py) independently reconstructs the following example. Take the manuscript's $J=J_{2,5}$, a **test** constant $\eta$, and

```math
E=-\frac{7}{240}+\sum_{n\ge1}\left(\sum_{\substack{d\mid n\\2\nmid d}}d^3\right)q^n,\qquad H=E(\eta+J).
```

For $A=J,H$ form $A(q)-17^{-5}A(q^{17})$. The raw difference is integral at 17 through degree 60. For the weighted difference and $\eta=1$ every coefficient from degree 17 through 60 has valuation $-5$. With $\eta=0$ the exceptions in that interval are 17, 34 and 51.

At degree 18 there is no contribution from the substituted series. The only nonintegral product is the linear coefficient of $E$, which is 1, times $[q^{17}]J=1+17^{-5}$. This explains the pole without numerical approximations. Neither test constant is being identified with the zeta value. This is a coefficient test, not a pivot construction. The separate pivot searches reported in the issue have no attached scripts and are not used as certificates here.


## A separate issue with lower digits

Even before substitution, grouping contributions of the same formal weight requires care. At a single monomial, use canonical base-seven digits in the three numerators.

```math
\frac{42}{7^3}+\frac{1}{7^2}+\frac{6}{7}=1.
```

The separate digit sums at grades 3, 2, 1 reduce to 0, 0, 6. The sum at grade 2 is 7 before reduction and carries 1 into grade 1. Subtract an integral 1 and even the total coefficient vanishes. This tests a rule for combining digits, without assuming these are modular rows. Digitizing the full product in each row still leaves additions across rows. The proof needs a compatible filtration or a carry argument for the combined expression.

## Consequences

- The short-block Taylor calculation works in the free algebra under its degree and vanishing hypotheses. Evaluating first loses the short-degree hypothesis. Keeping the frame free loses the required vanishing.
- Truncation below the next prime power bounds the possible pole depth by $s$ under the stated integrality assumptions. This bound alone does not restrict which primes contribute at a given pivot.
- The small-prime rank calculation on a genuine source does not settle the large-prime estimate. The hybrid finite-place cost, its use in slopes and the list of individual values therefore remain conditional. The audit does not certify every separate geometric or continuation input.

## Numerical scope

The original program constructs rational witnesses, sums precisely the active collision layers and encloses the transcendental terms at scale $10^{90}$. Its hashes and output reproduce. The independent [joint check](https://github.com/octonion/p-adic-zeta-density/blob/main/joint_check.py) recomputes the rational costs, uses 400-bit real balls for the margins and compares both tables. For each row it tests the expression

```math
s\left(\frac{12\log p}{p-1}-2\pi Y\right)-(s+1)\tau_{p,s}(\xi)-C_p(Y).
```

The intervals certify the sign of this expression. To obtain a contradiction from rationality one still needs a proof that rationality forces it to be nonpositive.

## What a repair must supply

A scalar proof must control the evaluated coefficients at all relevant grades, with uniform dependence on the source degree and compatible integral lattices. A determinant approach could instead bound the full minors directly. It must use one construction for the denominator estimate, nonvanishing, analytic growth and continuation. The [later algebraic results](SCALAR.md) address parts of that problem. No alternative global estimate is assumed here.
