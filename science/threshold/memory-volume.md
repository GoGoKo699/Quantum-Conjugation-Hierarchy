# How much volume can a decoder cover?

[Theorem and construction](memory.md) · [Query lower bound](memory-converse.md)

On a set $`S`$ of volume $`V`$ a fixed rank-$`M`$ range has squared overlap at least $`\delta`$ with every target. The [query lower bound (15)](memory-converse.md#the-minimum-possible-support) forces $`V`$ to be large. Here we show that too few qubits would force $`V`$ to be smaller, even if the range couples all of the coordinates and both orientations.

## 6. A bound for any decoder range

We give the argument for the paired coherent states in [equation (2)](memory.md#21-a-common-chart-for-both-groups). It includes the endpoints $`a=0,1`$. Write $`\nu_j`$ for Lebesgue measure divided by $`\pi^j`$ on $`\mathbb C^j`$. In this section $`\alpha_0\in[0,1]`$ denotes a generic direct fraction, subsequently chosen as $`a_D`$. Write $`P(z)=|\psi_{\alpha_0}(z)\rangle\langle\psi_{\alpha_0}(z)|`$ for one coordinate, and let $`P^{(j)}(z)`$ be its product on $`j`$ coordinates.

For $`1\lt r\lt p\lt \infty`$ and $`\tau\ge0`$ consider the positive preparation map

```math
T_{\tau,j} f=\int e^{-\tau|z|^2} f(z)P^{(j)}(z)\,d\nu_j(z).
```

Let $`K_\tau`$ be its one-coordinate $`L^r\to S^p`$ norm on nonnegative inputs, where $`S^p`$ denotes the Schatten norm. It is sufficient to start on $`L^1\cap L^r`$ at $`\tau=0`$. We will prove that the sharp constant in $`j`$ coordinates is $`K_\tau^j`$ and that the one-coordinate supremum is obtained or approached by circular Gaussians. This avoids assuming any general multimode optimizer conjecture.

### 6.1. Product inequality

Use the positive block argument in [King, Lemma 2, equations (19)–(24)](https://arxiv.org/pdf/quant-ph/0212057). For positive matrices $`A_i,B_i`$ let $`\beta_i=\|B_i\|_{S^p}`$ and omit zero terms. Then

```math
\left\|\sum_i A_i\otimes B_i\right\|_{S^p}
\le\left\|\sum_i\beta_i A_i\right\|_{S^p}.
\qquad\text{(16)}
```

Indeed take a block row $`R`$ with blocks $`(\beta_i A_i)^{1/2}`$, put $`F=R\otimes I`$ and $`H_0=\mathrm{diag}(I\otimes B_i/\beta_i)`$. The trace Lieb–Thirring inequality gives

```math
\mathrm{Tr}(F H_0 F^\dagger)^p
\le\mathrm{Tr}[(F^\dagger F)^p H_0^p]
=\mathrm{Tr}(R R^\dagger)^p .
```

The equality uses $`\mathrm{Tr}(B_i/\beta_i)^p=1`$ on each diagonal block. Finite-rank compression and passage to the limit suffice for trace-class inputs.

For $`f(z_1,z')\ge0`$ put $`g(z_1)=\|f(z_1,\cdot)\|_r`$. Applying (16) to a step function on disjoint first-coordinate cells, with $`A_i`$ the one-coordinate map of the cell indicator and $`B_i`$ the remaining map of the conditional function, gives by induction

```math
\|T_{\tau,j} f\|_{S^p}\le K_\tau^{j-1}\|T_{\tau,1} g\|_{S^p}
\le K_\tau^j\|f\|_r .
\qquad\text{(17)}
```

Here one uses monotonicity of the Schatten norm on positive operators in the positive order. Approximate by nonnegative step functions on product partitions. For $`\tau\gt 0`$ Hölder bounds the trace norm of the output by a finite multiple of $`\|f\|_r`$, and $`g`$ depends continuously in $`L^r`$ on $`f`$. For $`\tau=0`$ the assertion follows by taking $`\tau\downarrow0`$ after the bound below. Products of one-coordinate tests give the reverse norm inequality.

### 6.2. A Gaussian maximizer by rotation and averaging

Fix $`\tau\gt 0`$. The one-coordinate map is compact from $`L^r`$ to trace class. Its operator-valued kernel belongs to $`L^{r'}(S^1)`$, with $`r'=r/(r-1)`$, and simple-function approximation gives finite-rank maps converging in norm. Hence a nonnegative unit maximizer exists by weak compactness. Every sequence of such maximizers has a strongly converging subsequence in $`L^r`$. Indeed any weak subsequential limit has the same nonzero output norm and must have input norm one. Uniform convexity upgrades weak convergence to norm convergence.

For a unit maximizer $`f`$, the density $`f^r`$ relative to $`\nu_1`$ has finite second moment. To see it, choose a positive norming dual operator $`B`$ of Schatten norm $`\|B\|_{S^{p'}}=1`$ for $`T_{\tau,1}f`$. Equality in Hölder gives

```math
f(z)^{r-1}=K_\tau^{-1}e^{-\tau|z|^2}\mathrm{Tr}(B P(z))
\le K_\tau^{-1}e^{-\tau|z|^2}.
```

Take independent $`Z_1,Z_2`$ whose densities are the $`r`$th powers of two unit maximizers. For any complex unitary mixing of the two scalar coordinates, the rotated joint density again has an $`r`$th root maximizing (17) for $`j=2`$. The proof is exact. The damping and input measure are invariant. On the output, the mixing is implemented by the passive unitary on the direct modes and its conjugate on the conjugate modes. This follows directly from the coherent-state inner products or from the symmetric tensor action on each particle sector.

Equality in (17) now forces the $`r`$th root of the **first marginal** of the rotated density to be a one-coordinate maximizer. Start with two independent copies and take their normalized difference to center the law. Then take $`(Z_1+iZ_2)/\sqrt2`$ for independent copies of this centered law to make its real covariance isotropic. It has positive variance because it has a density. Repeated normalized sums of independent copies converge weakly to a circular Gaussian by the ordinary two-dimensional central limit theorem. Along a subsequence the maximizing roots converge strongly in $`L^r`$, hence their powers converge in $`L^1`$. The Gaussian root is therefore a maximizer.

This rotation argument is in the tradition of E. H. Lieb’s *Gaussian kernels have only Gaussian maximizers* (Inventiones Mathematicae, 1990). The positive block bound above supplies the step for these operator-valued outputs. No uniqueness claim is needed.

Let $`f_s(z)=s^{-1}\exp(-|z|^2/s)`$ for $`s\gt 0`$. Every circular Gaussian root from this proof is proportional to some $`f_s`$. On each Gaussian input the damped output is bounded in positive order by the undamped one. Hence for general nonnegative integrable $`f`$ in $`L^r`$, passing to the limit $`\tau\downarrow0`$ by trace-norm convergence gives

```math
\|T_{0,j}f\|_{S^p}\le K_0^j\|f\|_r,\qquad
K_0=\sup_{s\gt 0}\frac{\|T_{0,1} f_s\|_{S^p}}{\|f_s\|_r}.
\qquad\text{(18)}
```

Finiteness in the regime used next follows from the scalar calculation. The proof establishes the formula even when the optimal Gaussian parameters of the regularized problem depend on $`\tau`$.

### 6.3. The exact volume exponent

For $`s\gt 0`$, pairing the integration variables $`l`$ and $`1-l`$ in $`G(u)=1+\int_0^1\log(u+l)\,dl`$ gives

```math
\mathcal H_a(s)=2+\int_0^1\log\!\big[l(1-l)+s(a(1-l)+bl)\big]\,dl.
\qquad\text{(19)}
```

Indeed $`(u+l)(v_*+1-l)=l(1-l)+as(1-l)+bs l`$. Thus $`\mathcal H_a(e^y)`$ is strictly convex with derivative strictly between zero and one, including for a pure target. It is strictly increasing. The function and its derivative are continuous in $`a`$ at fixed $`s\gt 0`$, by the explicit occupations and bounded convergence for the derivative.

For each direct fraction $`\alpha_0`$ fix a test scale $`s_0\gt 0`$, and choose

```math
\lambda=\frac{1}{s_0\mathcal H_{\alpha_0}'(s_0)}\gt 1,\qquad
1/r'=\epsilon,\quad 1/p'=\lambda\epsilon,\qquad 0\lt \epsilon\lt 1/\lambda .
```

Then $`1\lt r\lt p`$. The [Gaussian diagonalization in Section 2.3](memory.md#23-why-two-occupations-determine-the-memory) and direct integration give, with occupations evaluated at $`\alpha_0,s`$,

```math
\frac{\log K_0}{\epsilon}
=\frac{\log r}{r-1}
+\sup_{s\gt 0}\big[\log s-\lambda\{G_p(u(s))+G_p(v_*(s))\}\big],
\qquad G_p(x)=\frac{\log((1+x)^p-x^p)}{p-1}.
```

This supremum is finite for all $`1\lt r\lt p\lt \infty`$, using $`\lambda=(1/p')/(1/r')\gt 1`$ in the general case. Indeed $`G_p(x)\ge\log(1+x)`$ since $`1-(x/(1+x))^p\ge1/(1+x)`$. Also $`(1+u)(1+v_*)=1+(s+u+v_*)/2\ge1+s/2`$. Thus the expression inside the supremum tends to $`-\infty`$ both at zero and at infinity.

The comparison with ordinary entropy is uniform, since Jensen’s inequality gives

```math
G_p(x)=\frac{\log p+\log\int_0^1(x+l)^{p-1}\,dl}{p-1}
\ge G(x)-1+\frac{\log p}{p-1}.
```

The supporting line from (19) makes $`s_0`$ the maximizer of $`\log s-\lambda\mathcal H_{\alpha_0}(s)`$. Consequently

```math
\frac{\log K_0}{\epsilon}\le
1+\log s_0-\lambda\mathcal H_{\alpha_0}(s_0)
+2\lambda\left(1-\frac{\log p}{p-1}\right).
\qquad\text{(20)}
```

This used $`\log r/(r-1)\le1`$. The last error tends to zero uniformly in the fraction. Indeed $`\alpha_0(1-l)+(1-\alpha_0)l\ge l(1-l)`$ in (19), so $`1\lt \lambda\le1+1/s_0`$.

Let $`B`$ be a positive contraction of rank at most $`M`$ whose overlap with $`\psi_{a_D}(z)`$ is at least $`\delta'\gt 0`$ on $`S`$. Use $`\alpha_0=a_D`$. By Hölder for traces and (18),

```math
\delta' V\le \mathrm{Tr}\, B\,T_{0,d}\mathbf{1}_S
\le M^{\lambda\epsilon} K_0^d V^{1-\epsilon}.
```

Let $`J`$ denote the embedding from (2). In (14) take $`B=JPJ^\dagger`$ in the local coordinates. By (2), $`\delta'=\delta/2`$ works for all sufficiently large $`D`$. An explicit finite bound makes the order of limits clear. Set $`L=\log(1/\delta')`$ and use $`\log p/(p-1)\ge1/p=1-\lambda\epsilon`$ in (20). Taking logarithms gives

```math
\begin{aligned}
\log V\le{}&d(1+\log s_0)+\lambda(\log M-d\mathcal H_{a_D}(s_0))\\
 &+2\lambda^2d\epsilon+L/\epsilon .
\end{aligned}
```

For fixed $`L\gt 0`$ and $`d\gt L/2`$, choose $`\epsilon=\sqrt{L/(2d)}/\lambda`$. The error is $`2\lambda\sqrt{2dL}=o(d)`$ uniformly in the fraction. Thus

```math
\limsup \frac{\log M}{d}\le\mathcal H_a(s_0)
\quad\Longrightarrow\quad
\limsup\frac{\log V}{d}\le1+\log s_0 .
\qquad\text{(21)}
```

The [strict rank hypothesis (5)](memory-converse.md#3-what-a-successful-processor-must-supply) permits choosing $`s_0\lt t(a,C_2)`$ close enough to $`t(a,C_2)`$ to satisfy this premise. Equations (15) and (21) contradict one another. Thus no subsequence of processors can retain a positive mean joint score at a strictly lower rate. The proof never assumes a product decoder, separate storage of the two groups or a physical estimate of the ray by the original encoder.

[Query boundary and reversal](memory.md#the-query-boundary) · [Operator checks](../../verification/memory_operators.py) · [Literature](../../references/README.md#surviving-quantum-memory) · [Proof map](README.md)
