# Scalar calculations after the August draft

These results come from the subsequent work on individual values and scalar determinants. They avoid lifting a scalar cancellation to an independent frame. They give no new irrationality conclusion here.

## A Hankel primitive

Write $s=2r+1$, $t=2r$, $\theta=q(d/dq)$ and let $\eta$ be a constant. For $1\le h\le r+1$ set

```math
K=\eta+\sum_{n\ge1}\left(\sum_{\substack{d\mid n\\p\nmid d}}d^{-s}\right)q^n,\qquad
a_j=\frac{(t-j)!}{t!}\theta^j K,\qquad
D_h=\det(a_{i+j})_{0\le i,j\le h-1}.
```

Only the top left entry contains $\eta$, so every determinant is affine in this constant. At maximal size,

```math
\theta D_{r+1}=\frac{\theta^s K}{t!}\,D_r.
```

Indeed, let $M$ be the maximal matrix and let $T$ have entries $T_{i,i+1}=r-i$ on the superdiagonal and zero elsewhere. Since $\theta a_j=(t-j)a_{j+1}$ for $j<t$,

```math
\theta M=TM+MT^{\mathsf T}+\frac{\theta^s K}{t!}E_{rr}.
```

The first two terms differentiate the determinant by row and column additions and contribute zero. The last contributes the lower right cofactor. This proof works even for a singular matrix.

For weight five put $K_j=\theta^jK$. Expansion gives

```math
3456D_3=12KK_2K_4-6KK_3^2-9K_1^2K_4+6K_1K_2K_3-2K_2^3.
```

```math
3456\theta D_3=(12KK_2-9K_1^2)K_5.
```

## Nonvanishing and change of coordinates

At $\eta=0$ the coefficient of $q^h$ is the following nonzero rational number, with $\alpha=t-2h+2$.

```math
\det\left(\frac{(t-i-j)!}{t!}\right)_{0\le i,j\le h-1}
=\frac{\prod_{j=0}^{h-1}j!(\alpha+j)!}{(t!)^h}.
```

Reverse both index orders. Extract $(\alpha+i)!$ from each row of the numerator matrix. The remaining columns are monic polynomials of consecutive degrees evaluated at consecutive integers, giving the Vandermonde product. For nonzero $\eta$ the coefficient of $q^{h-1}$ is $\eta$ times the analogous cofactor with size $h-1$ and factorial parameter $t-2$ in the numerator. Its denominator is $(t!)^{h-1}$. The empty cofactor is 1.

For a unit $H$ and a scalar $x$ define

```math
w_j=H^r\sum_{k=0}^j\binom jk x^{j-k}(-H^{-1})^k a_k.
```

The new matrix is $H^r P M_h P^{\mathsf T}$ with $M_h=(a_{i+j})$ and $P_{ik}=\binom ik x^{i-k}(-H^{-1})^k$ for $k\le i$, zero otherwise. Binomial convolution gives the entries. Taking the triangular determinant gives

```math
\det(w_{i+j})_{0\le i,j\le h-1}=H^{h(r-h+1)}D_h.
```

## A nested denominator bound

For rational $\eta$ of denominator $b$, write $L_n=\mathrm{lcm}(1,\ldots,n)$ with $L_0=1$. Then

```math
b(t!)^h\left(\prod_{j=1}^{h}L_{\lfloor n/j\rfloor}^{\,s-2j+2}\right)[q^n]D_h\in\mathbb Z.
```

For a positive index $m$, each divisor in $K$ divides $m$. Differentiating $j$ times multiplies that coefficient by $m^j$, so the possible pole depth at $\ell$ is at most $(s-j)v_\ell(m)$ before factorial normalization. For a permutation term choose indices $m_i$ summing to $n$. Put $e_i=v_\ell(m_i)$ for positive indices and assign zero to the possible constant entry, already covered by $b$. Sorting in decreasing order and applying rearrangement separately to the two index lists gives

```math
\sum_i(s-i-\sigma(i))e_i\le\sum_{i=0}^{h-1}(s-2i)e_i^\downarrow.
```

When $e_i^\downarrow>0$, at least $i+1$ indices are at least $\ell^{e_i^\downarrow}$. Thus $(i+1)\ell^{e_i^\downarrow}\le n$. This proves the bound prime by prime. The factors are nested in $n$, so multiplication by an integral series and composition with an integral series of zero constant term preserve it. At weight five and size three the growing factor is $L_n^5L_{\lfloor n/2\rfloor}^3L_{\lfloor n/3\rfloor}$.

## Contact and minors

For the Rees–Bol coefficients $c_{j,h}=(-1)^h\binom jh(s-j)^{\overline h}$, the bar denotes a rising factorial. For a linear combination with multipliers $P_j$ independent of $X$, collect the coefficient of the derivative of order $k$ as follows. The bracket denotes a Hasse derivative, and the underline a falling factorial.

```math
q_k=\sum_{j=k}^{s-1}P_j c_{j,j-k}X^{j-k}
=\frac{(-1)^k}{(s-1)_{\underline k}}\partial_X^{[k]}q_0.
```

Comparing coefficients proves the identity. If $q_0=\Phi^a Q$ over an integral local ring, $\ell>s$ and the evaluated $\Phi$ is divisible by $\ell$, the product rule leaves at least $\max(a-k,0)$ undifferentiated copies of $\Phi$. This is a local divisibility statement. Realizing the required multipliers in the global source remains a separate problem for the filtered construction at weight five.

For a scalar matrix $M=\sum_c M_c$ of size $N$, suppose the summands have ranks at most $r_c$ and every minor of order $j$ in the corresponding summand has valuation at least $f_c(j)$, with $f_c(0)=0$. Then

```math
v_\ell(\det M)\ge
\min_{\substack{\sum_c j_c=N\\0\le j_c\le r_c}}\sum_c f_c(j_c).
```

Expand by columns, grouping choices by summand, then expand by complementary rows. Each surviving product satisfies the rank caps and the valuation bound. An empty feasible set forces zero determinant. In particular if $\ell^s M$ is integral of rank $\rho$ modulo $\ell$, each minor of order $j$ of $M$ has valuation at least $-sj+\max(0,j-\rho)$ by integral row reduction of its scaled submatrix.

## A separate weight-nine filter

For a proper rational function $F$ with integer poles, let $c_i(F)$ sum its partial-fraction coefficients of order $i$. For odd $\delta>1$ put $TF(y)=\delta^{-3}F(y/\delta)$. Each pole moves from $a$ to $\delta a$ and its coefficient of order $i$ is multiplied by $\delta^{i-3}$. Hence

```math
c_3((T-1)F)=0,\qquad c_5((T-1)F)=(\delta^2-1)c_5(F).
```

This isolates the fifth-order coefficient from the third when the former is nonzero. In the translation calculation, differentiating a pole of order $i$ a total of $j+1$ times gives the rising factor $i^{\overline{j+1}}$ up to sign. Earlier experiments using one extra factor are excluded. No numerical denominator rates from those experiments are used.

The [regression checks](scalar_checks.py) cover the two audit examples, polynomial coefficients, factorial determinants, binomial convolution and the cubic derivative. The general proofs above are algebraic. Nonvanishing of one germ and its coefficient denominators do not establish simultaneous independence, growth or a positive global determinant margin.
