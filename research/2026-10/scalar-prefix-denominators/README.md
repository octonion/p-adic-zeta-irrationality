# Prefix bounds for scalar pivot denominators

The October 7 discussion of scalar Frobenius evaluations recorded the following conditional calculation for packets of several weights. It assumes the indicated integral normalization, block ranks and pole-depth bounds. Applying the scaling and slope formulas additionally requires the asymptotic hypotheses stated in the scalar framework. The [fixed-weight manuscript and audit](../zeta3_5_audit_and_draft/) give the separate specialization. The [exact finite check](verify.py) compares the pivot filtration with the denominator module on two-column lattices.

Fix a packet $\mathcal S$, a good auxiliary prime $\ell$, and the actual integral source lattice $L_D$. Let
$$
n_1<\cdots<n_r
$$
be its actual scalar pivot orders and
$$
a_{\ell,i}=\max\{0,-v_\ell(c_i)\}
$$
the denominator depth of the primitive coefficient at $n_i$.

Recall that the exact determinantal profile satisfies
$$
v_\ell(c_i)=d_i-d_{i-1}.
$$
Write
$$
r_{D,s}=sD+O_{p,\mathcal S}(1)
$$
for the positive-source rank of the weight-$s$ block, and put
$$
\kappa_{b,D}
=
\sum_{\substack{s\in\mathcal S\\s\ge b}}r_{D,s},
\qquad
\kappa_b=\sum_{\substack{s\in\mathcal S\\s\ge b}}s.
$$

After the fixed normalization allowed by $F$, all coefficient rows before $\ell-O(1)$ are integral and a weight-$s$ block has $\ell$-pole depth at most $s$. The bound assumes these uniform estimates on the chosen lattice.

Define
$$
A_{\ell,D}(N)
=
\sum_{\substack{i\\n_i\le N}}a_{\ell,i}.
$$

### Theorem
There is a packet-dependent constant $C$, independent of $D,\ell,N$, such that
$$
\boxed{
A_{\ell,D}(N)
\le
\sum_{b=1}^{s_*}
\min\!\left\{
(N-\ell+C+1)_+,\,
\kappa_{b,D}
\right\}.
}
\tag{1}
$$

No scalar Cartier-window hypothesis $W$ is used.

### Proof

Take the finite scalar coefficient map
$$
E_N:L_D\longrightarrow\mathbf Q_\ell^{N+1}
$$
and its denominator module
$$
C_N=
\frac{E_N(L_D)+\mathbf Z_\ell^{N+1}}
     {\mathbf Z_\ell^{N+1}}.
$$

Let
$$
J_N=\{\lambda\in L_D:E_N(\lambda)\in\mathbf Z_\ell^{N+1}\}.
$$
Intersect $J_N$ with the saturated scalar vanishing filtration.

If the $i$-th pivot has $n_i\le N$, let $\ell^{t_i}$ be the index induced by $J_N$ on that rank-one pivot quotient. Since every jet of $J_N$ through $N$ is integral,
$$
v_\ell(c_i)+t_i\ge0,
$$
so
$$
a_{\ell,i}\le t_i.
$$
Therefore
$$
A_{\ell,D}(N)
\le\sum_{n_i\le N}t_i
\le\operatorname{length}_{\mathbf Z_\ell}(L_D/J_N)
=\operatorname{length}C_N.
\tag{2}
$$

Now put
$$
T=(N-\ell+C+1)_+.
$$
Only those $T$ tail coefficient rows can contribute to $C_N$.

Moreover the grade-$b$ layer
$$
\frac{\ell^{\,b-1}C_N}{\ell^bC_N}
$$
can only receive contributions from blocks with $s\ge b$. Its dimension is therefore at most
$$
\kappa_{b,D}.
$$
It is also at most $T$, because $C_N$ is supported on $T$ scalar coefficient positions. Thus
$$
\dim_{\mathbf F_\ell}
\frac{\ell^{b-1}C_N}{\ell^bC_N}
\le\min(T,\kappa_{b,D}).
$$
Summing over $b$ and using (2) proves (1). $\square$

This is genuinely about the **actual scalar pivots**, rather than the torsor coefficient system.

## 2. Scaling limit

Take
$$
\ell=xD+o(D),\qquad N=tD+o(D).
$$
Then (1) gives
$$
\boxed{
\limsup_{D\to\infty}
\frac{A_{\ell,D}(tD)}D
\le
F_{\mathcal S}(t,x)
:=
\sum_{b=1}^{s_*}
\min\{(t-x)_+,\kappa_b\}.
}
\tag{3}
$$

This is the desired joint position/denominator envelope.

For $t=m$, prime-number-theorem summation gives
$$
\mathscr A_D^{\rm large}
\le
L_{\rm joint}(\mathcal S,\xi)D^2+o(D^2),
\tag{4}
$$
where
$$
\boxed{
L_{\rm joint}
=
\int_\xi^mF_{\mathcal S}(m,x)\,dx
=
\frac12\sum_{b=1}^{s_*}
\left[
(m-\xi)^2-(m-\xi-\kappa_b)_+^2
\right].
}
\tag{5}
$$

This is therefore a fully window-free large-prime theorem under $F$.

## 3. Feeding it directly into Bost

The scalar capacitary estimate is pivotwise:
$$
\widehat{\deg}G_{D,n}
\le
B_p'D-n\Lambda_p^\circ+\delta_{D,n}
+O_{p,\mathcal S}(\log D).
\tag{6}
$$
That is explicitly established in the post-audit framework.

Summing (6),
$$
\sum_n\widehat{\deg}G_{D,n}
\le
B_p'mD^2
-\Lambda_p^\circ\sum_nn
+\sum_n\delta_{D,n}
+o(D^2).
\tag{7}
$$

Here is the important conclusion:

$$
\boxed{\text{the coefficient of $n$ is the same for every pivot.}}
$$

Consequently, once we sum (6), the arithmetic positions enter only through
$$
\sum_n n,
$$
while the denominators enter only through
$$
\sum_n\delta_{D,n}.
$$

The joint correlation between *which* pivot carries *which* denominator disappears.

The universal lower bound remains
$$
\sum_nn
\ge
\frac{m^2}{2}D^2+o(D^2),
\tag{8}
$$
because the $mD+O(1)$ pivot orders are distinct nonnegative integers.

Hence direct substitution of (4) produces
$$
\boxed{
\tau_{\rm joint}
=
\frac{2}{m^2}
\left(
S_{\rm small}
+
L_{\rm joint}
\right)
}
\tag{9}
$$
and rationality forces
$$
\tau_{\rm joint}
\ge
\Lambda-\frac{\mathscr H}{m}.
\tag{10}
$$

The sum of ordinary slopes uses only the total pivot order and total height. A profile bound at earlier prefixes does not itself improve this unweighted sum. The multivalue application remains open.
