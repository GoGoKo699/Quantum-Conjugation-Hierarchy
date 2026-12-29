# Optimal joint fidelity after retaining only a classical record

Suppose the processor can query a device now, but must prepare the requested outputs later from a classical record alone. It can measure its entire workspace jointly and record as much classical information as it wants. Even if it prepares entangled outputs from this record, its limiting fidelity depends only on the **total** number of outputs.

## The curve

Use the [prescribed-column model](unequal.md) with $`v=Ux`$, $`k=m+n`$ and target $`\xi(v)=v^{\otimes m}\otimes\bar v^{\otimes n}`$. Allow any adaptive protocol with at most $`Q`$ calls on each branch. It must produce a classical outcome law $`p_U(dy)`$, after which its final state has the form

```math
\rho(U)=\int \rho_y\,p_U(dy).
```

The decoder $`y\mapsto\rho_y`$ is a measurable family of fixed density matrices. It has no further queries and no surviving quantum information about the device, even in correlations unlocked by $`y`$. This is a restriction on how the classical law is obtained and how it is used. The encoder can keep quantum memory through the last call.

Let $`F_{\mathrm{cl}}^\star`$ be the supremum of the Haar mean joint squared overlap in this model, including failures. The worst-device optimum is the same. Apply the [left randomization](unequal.md) and store the random multiplier as part of the record.

**Theorem.** As $`D,k\to\infty`$ at arbitrary relative rates, uniformly over all nonnegative splits $`m+n=k`$,

```math
\boxed{\quad \frac{Q}{D\sqrt k}\to C
\quad\Longrightarrow\quad F_{\mathrm{cl}}^\star\to
\begin{cases}
0 & C=0,\\
\exp(-1/C^2) & 0\lt C\lt \infty,\\
1 & C=\infty .
\end{cases}\quad}
```

Thus the minimum cost for fixed joint fidelity $`0\lt \alpha\lt 1`$ is

```math
Q_{\mathrm{cl}}(\alpha)=(1+o(1))\frac{D\sqrt k}{\sqrt{\log(1/\alpha)}}.
```

In the [unrestricted model](README.md) one can produce $`k`$ copies of each kind and discard the surplus for $`(2+o(1))\sqrt{Dk}`$ calls at fixed fidelity. The separation in query cost is at least of order $`\sqrt D`$. For some splits it is larger. This comparison uses only the balanced construction. For $`k/D\to\infty`$, the [surviving-memory theorem](memory.md) gives the sharp number of qubits needed between the queries and decoding at a fixed multiple of $`\sqrt{Dk}`$.

We prove the interior formula. Monotonicity in $`Q`$ gives both endpoints and inversion gives the cost. The key distinction is between a cap about one estimate and the distance between two independent draws from the same posterior. The second will control the best entangled decoder.

## 1. What a record can reveal

Condition on any record event of positive prior probability. Its likelihood is a polynomial of total degree at most $`2Q`$ in $`U,\bar U`$. To see this, keep unnormalized branches, purify measurements and pad shorter histories with bypasses. Each query increases the amplitude degree by at most one, even with direction controlled by the recorded history. A final event probability is a quadratic form on the coefficient vectors of finitely many monomials. This argument also permits a continuous record by using the event effect on the enlarged space.

Relabel $`x`$ as the first basis vector. Average out the other columns in reverse order. Given earlier columns $`w_i`$, the next column $`w`$ is uniform on the unit sphere in the range of $`P=I-\sum_i w_i w_i^*`$ of dimension $`d`$. Unbalanced moments vanish. The [symmetric tensor moment](../../learning/bridge.md) gives

```math
\mathbb E\prod_{i=1}^j w_{a_i}\overline{w_{b_i}}=
\frac{\sum_{\pi\in S_j}\prod_{i=1}^j P_{a_i b_{\pi(i)}}}
{d(d+1)\cdots(d+j-1)} .
```

Substitution never increases total degree. Average the phase of the first column, since the target projector depends only on its ray. Normalize by the event probability. The posterior ray density relative to Haar measure is nonnegative and has bidegree at most $`(Q,Q)`$.

Fix any unit vector $`w`$. Put $`s=|\langle w,v\rangle|^2`$. Under the prior its distribution is

```math
d\nu(s)=(D-1)(1-s)^{D-2}\,ds,\qquad 0\le s\le1 .
```

Under the posterior it is $`f(s)d\nu(s)`$ with $`f\ge0`$, $`\int f\,d\nu=1`$ and $`\deg f\le Q`$. Indeed write $`v=e^{i\theta}\sqrt{s}\,w+\sqrt{1-s}\,u`$ with $`u`$ uniform in the perpendicular unit sphere. Averaging the phase and $`u`$ in each monomial leaves terms $`s^a(1-s)^b`$ with $`a+b\le Q`$. The restriction holds for every cap center and event regardless of its probability.

## 2. A sharp cap bound from positive quadrature

Take $`D\ge4`$. Let $`p_j`$ be the real orthonormal polynomials for $`\nu`$ with $`p_j(1)\gt 0`$. With $`A=D-2`$, $`M_j=2j+A`$, multiplication by $`s`$ has diagonal $`b_j`$ and entry $`a_j`$ between $`j-1`$ and $`j`$,

```math
b_j=\frac12\left(1-\frac{A^2}{M_j(M_j+2)}\right),
\qquad a_j=\frac{1-A^2/M_j^2}{4\sqrt{1-M_j^{-2}}}.
```

Here $`a_0=0`$. These are the [Jacobi coefficients](https://dlmf.nist.gov/3.5.E33_1) for parameters $`(A,0)`$ after $`s=(1+x)/2`$ and orthonormalization. Uniformly in $`j\ge0`$ the full row deficit satisfies

```math
\begin{aligned}
d_j&=1-b_j-a_j-a_{j+1}\\
&=\frac{A^2}{4}\left(\frac1{M_j}+\frac1{M_j+2}\right)^2+O(M_j^{-2})\\
&=(1+O(D^{-1}))\frac{A^2}{M_j^2}.
\end{aligned}
```

Indeed replacing the two inverse square roots by one costs $`O(M_j^{-2})`$ since $`M_j\ge A`$. We use the full row even at a truncation.

Write $`R=D^2/Q^2`$, so $`kR\to1/C^2`$. Put $`l=\lceil\sqrt{Dk}\rceil`$, $`N=\lceil(Q+2l+1)/2\rceil`$. Then $`N\sim Q/2`$ and $`N/D\to\infty`$. The largest eigenvalue $`\lambda`$ of the first $`N`$ rows and columns is at most their maximum row sum, hence

```math
\lambda\le1-\min_{j\lt N}d_j\le1-(1-o(1))R .
```

The spectral measure at coordinate zero gives a positive quadrature on $`[0,\lambda]`$ exact through degree $`2N-1`$. Indeed the matrix is a compression of multiplication by $`s`$, and a walk from zero back to zero needs at least $`2N`$ steps to visit the first omitted coordinate. Thus all lower moments agree. This is the [Gauss quadrature rule](https://dlmf.nist.gov/3.5#vi).

Apply it to $`f(s)T_l(2s/\lambda-1)^2`$ with $`T_l`$ the Chebyshev polynomial of the first kind. The degree is at most $`2N-1`$. On the nodes the square is at most one. Positivity and exactness for $`f`$ itself give

```math
\int f(s)T_l(2s/\lambda-1)^2\,d\nu(s)\le1 .
```

For fixed $`0\lt \delta\lt 1`$, on $`1-s\le(1-\delta)R`$ the argument is at least $`1+\delta R`$ eventually. Since $`T_l(\cosh u)=\cosh(lu)`$ and $`l\sqrt R\sim\sqrt D/C`$, the square diverges uniformly there. For every conditional law $`\mu`$ of Section 1 we obtain

```math
c_{1-\delta}:=\sup_w \mu\{v:1-|\langle v,w\rangle|^2\le(1-\delta)R\}=o(1)
```

uniformly even over the choice of event.


## 3. From one estimate to arbitrary entangled preparations

Let $`v,w`$ be independent draws from $`\mu`$. Put $`\Delta(v,w)=1-|\langle v,w\rangle|^2`$ and $`p(b)=\Pr\{\Delta(v,w)\le bR\}`$. We claim

```math
p(2-\delta)=o(1)\qquad(0\lt \delta\lt 1).
```

Here is why the factor two appears. Fix $`t=\lceil8/\delta\rceil`$ and $`\eta=\delta/4`$. Draw $`t`$ independent centers from $`\mu`$. The expected mass of the intersection of their $`bR`$ caps is at least $`p(b)^t`$ by Jensen's inequality applied to the mass of a cap around an independent point. With probability at most $`\binom t2p(b-\eta)`$ some two centers have $`\Delta\le(b-\eta)R`$.

For the remaining tuples suppose the intersection is nonempty. Let $`M`$ be the mean of their rank-one projectors, with top eigenvalues $`\lambda_1\ge\lambda_2`$ and top unit eigenvector $`u`$. Pair separation and a point $`z`$ in the intersection give

```math
\begin{aligned}
1-\lambda_1 &\ge (1-\mathrm{tr}\,M^2)/2
\ge(1-1/t)(b-\eta)R/2,\\
\lambda_1 &\ge \langle z,Mz\rangle\ge1-bR,\qquad
\lambda_1-\lambda_2\ge1-2bR .
\end{aligned}
```

The first inequality uses $`\mathrm{tr}\,M^2\ge\lambda_1^2`$. Every such $`z`$ satisfies

```math
\Delta(z,u)\le
\frac{\lambda_1-\langle z,Mz\rangle}{\lambda_1-\lambda_2}
\le \frac{b-(1-1/t)(b-\eta)/2}{1-2bR}\,R
\le(1-\delta/8)R
```

eventually for $`1-\delta/8\le b\le2-\delta`$. Indeed the numerator is at most $`1-\delta/4`$. The intersection is therefore inside a single cap of vanishing mass. Consequently

```math
p(b)^t\le \binom t2p(b-\eta)+c_{1-\delta/8}.
```

For $`b\le1-\delta/8`$ we already have $`p(b)\le c_{1-\delta/8}`$. A finite number of steps of size $`\eta`$ proves the claim uniformly.

For this event let $`H=\int|\xi(v)\rangle\langle\xi(v)|\,d\mu(v)`$. For any fixed conditional decoder, even entangled, the squared conditional success probability satisfies

```math
(\mathrm{tr}\,\rho_y H)^2\le\|H\|^2
\le\mathrm{tr}\,H^2=\mathbb E(1-\Delta(v,w))^k
\le p(2-\delta)+(1-(2-\delta)R)^k .
```

In the equality each output contributes the same absolute inner product. This explains the independence of the split. Take square roots, average over a finite record partition and send $`\delta`$ down to zero after the dimension limit. The upper bound is $`\exp(-1/C^2)`$. At each finite dimension an arbitrary measurable decoder admits uniform trace-norm approximation by finitely many fixed states, by compactness. This extends the bound to arbitrary records without conditioning on events of probability zero.

### A finite bound at smaller budgets

The same posterior argument gives an explicit estimate for $`D\ge2`$ at any $`Q`$. Let $`d=\binom{D+Q-1}{Q}`$ and take $`0\lt r\lt 1`$. For the full ray density $`g`$ of Section 1,

```math
F_{\mathrm{cl}}^\star\le d^2 r^{D-1}+(1-r)^{k/2}.
```

Indeed homogenizing $`g`$ to bidegree $`(Q,Q)`$ with $`\|v\|^2=1`$ puts it in an invariant space of dimension at most $`d^2`$. The sum of squared absolute values of an orthonormal basis is constant by transitivity and integrates to the dimension. Thus $`\|g\|_\infty\le d\|g\|_2\le d\sqrt{\|g\|_\infty}`$. The norm of $`H`$ is the norm of the Gram integral operator with kernel $`\langle\xi(v),\xi(w)\rangle`$ and measure $`\mu`$ since these are $`TT^*`$ and $`T^*T`$ for $`Tf=\int\xi(v)f(v)\,d\mu(v)`$. The maximum absolute row integral bounds that norm by the Schur test. Inside the cap $`\Delta\le r`$ the posterior mass is at most $`d^2 r^{D-1}`$. Outside it the kernel modulus is at most $`(1-r)^{k/2}`$.

With $`b=e(1+Q/(D-1))`$, use $`d\le b^{D-1}`$ and $`r=1/(2b^2)`$. The bound becomes $`2^{1-D}+\exp(-k/(4b^2))`$. At $`Q=O(\sqrt{Dk})`$ it decays exponentially in $`\min(D,k)`$.

## 4. Attaining the curve with one ray estimate

Fix $`0\lt \eta\lt 1`$. Put $`P=\lfloor(1-\eta)Q/2\rfloor`$ and $`W=\lfloor P/\sqrt D\rfloor`$. We have $`P/D\to\infty`$ and $`1\ll W\ll P`$. In the harmonic spaces of [Part II](harmonics.md) write $`h_j(v)=\phi_{j,j}(U)`$ for the normalized invariant vector transported to $`v`$. Its stabilizer invariance and zero central weight make it a function of the ray alone. Let $`d'_j`$ be the dimension of the irreducible space with signature $`(j,0,\ldots,0,-j)`$.

**Preparation.** Make the direct sum $`\bigoplus_{j=0}^P u_j h_j(v)`$ with real amplitudes

```math
u_{P-W+t}=\sqrt{\frac{2}{W+1}}\sin\frac{\pi t}{W+1},
\qquad 1\le t\le W,
```

and zeros elsewhere. This fits the query budget. For fixed $`0\lt \epsilon\lt \min(\eta,1/2)`$, reaching level $`\lceil c_\epsilon D\rceil`$ costs $`O_\epsilon(D)`$ queries by successive rotations. Beyond this level all available sines are at least $`1-\epsilon`$ for large enough $`c_\epsilon`$, since their squares are $`1-(D-2)^2/(D+2j)^2`$. The [exact movement lemma](transport.md) reaches each required destination in at most

```math
2P/(1-\epsilon)+O_\epsilon(D+\sqrt P)\lt Q
```

calls eventually. Prepare the known destination amplitudes first. Control the exact movements by this label with coherent padding. Every step has the same order of adjoint and forward slots. The final level determines the destination, so the extra label can be erased and known phases corrected. This uses Sections 3–4 of Part II.

**Measurement.** Use the covariant measurement with density $`|e(w)\rangle\langle e(w)|`$ against Haar rays, where $`e(w)=\bigoplus_{j=0}^P\sqrt{d'_j}\,h_j(w)`$. Schur orthogonality for the inequivalent irreducibles gives the identity upon integration. Moreover

```math
\sqrt{d'_j}\langle h_j(w),h_j(v)\rangle=p_j(s),\qquad
s=|\langle w,v\rangle|^2 .
```

Indeed the left sides are orthonormal as functions of $`w`$ at fixed $`v`$, and positive at $`w=v`$. For every $`r`$, the balanced product decomposition in Part II, Section 2 expresses $`s^r`$ as a linear combination of these functions through $`j=r`$ by taking the inner product of the two decompositions at $`w`$ and $`v`$. The two spans have the same dimension $`r+1`$, so they coincide. This identifies the normalized polynomials including their signs.

Store only $`w`$ and prepare $`\xi(w)`$. The distribution of $`s`$ is $`(\sum_j u_{j} p_{j}(s))^2d\nu(s)`$ and the score is $`\mathbb E s^k`$. If finite outcomes are desired, match the integrals of the measurement effect and its tensor product with $`(|w\rangle\langle w|)^{\otimes k}`$ by a finite convex combination. This preserves normalization and every device's score.

**Error.** Extend $`u`$ by zero above $`P`$. The full recurrence of Section 2 gives

```math
1-\mathbb E s=
\sum_{j\ge0}d_j u_j^2+
\sum_{j\ge1}a_j(u_j-u_{j-1})^2 .
```

This includes the edge from $`P`$ to $`P+1`$. Throughout the support, $`d_j=(1+o(1))D^2/(4P^2)`$. The unweighted sum of squared differences is $`2-2\cos(\pi/(W+1))=O(D/P^2)`$, and $`a_j`$ is bounded. Therefore $`k(1-\mathbb E s)\to 1/((1-\eta)^2 C^2)`$. Jensen's inequality now yields

```math
\liminf F_{\mathrm{cl}}^\star
\ge\lim (\mathbb E s)^k=\exp\left(-\frac1{(1-\eta)^2 C^2}\right).
```

Send $`\eta`$ down to zero. The product decoder attains the upper limit for every split, even though the converse allowed arbitrary conditional preparations.

[Unrestricted batches](unequal.md) · [Related work](../../references/README.md) · [Verification](../../verification/README.md)
