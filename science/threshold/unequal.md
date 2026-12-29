# Sharing queries between direct and conjugate copies

At a budget of about $`2D`$ queries and equal value per output, one can produce about $`5D/2`$ outputs. The best direct-only and balanced choices each give about $`2D`$. These are leading asymptotics at fixed joint fidelity in $`(0,1)`$.

[Threshold guide](README.md) · [Dimension-scale converse](potential.md) · [Construction](unbalanced.md) · [Fixed conjugate count](fixed.md) · [Classical records](classical.md)

## Model and main result

Fix a basis vector $`x`$ and put $`v=Ux`$ for a single unknown $`D`$-dimensional unitary. The target is

```math
v^{\otimes m}\otimes\bar v^{\otimes n}.
```

The bar denotes entrywise conjugation in the fixed basis. Each query calls $`U`$ or $`U^\dagger`$ with optional coherent bypass. There is no conjugate oracle. A direction can depend on earlier measured outcomes. The budget $`Q`$ is the maximum number of calls on any branch. Known exact gates and private memory are free. In asymptotic expressions $`a\gg b`$ means $`a/b\to\infty`$. The score is the squared overlap with the entire target on the same device, averaged over Haar $`U`$ and all outcomes, with failures included. Let $`F^\star=F^\star_{m,n}`$ be the supremum over processors. Arbitrary correlations, including correlations with discarded registers, are allowed.

**Threshold theorem.** Let $`D\to\infty`$. Allow any nonnegative integer $`m`$ when $`n\to\infty`$. The theorem also holds for $`n=0`$ with $`m\to\infty`$, and for bounded positive $`n`$ when $`m/\sqrt D\to\infty`$. Define

```math
\boxed{B_D(m,n)=
\begin{cases}
2\sqrt{Dn}, & m\le n,\\
\sqrt{(m-n)^2+4Dn}, & n\le m\le n+2D,\\
2\sqrt{D(m-D)}, & m\ge n+2D .
\end{cases}}
```

Equivalently,

```math
B_D(m,n)^2=\min_{b\ge n}\big[(m-b)_+^2+4Db\big].
```

Here $`u_+=\max(u,0)`$ and the minimizing choice $`b=\max(n,m-2D)`$ is an integer. It can be read as the number of conjugates to generate before discarding any surplus. The statement for the optimum score is

```math
\limsup Q/B_D\lt 1 \ \Longrightarrow\ F^\star\to0,\qquad
\liminf Q/B_D\gt 1 \ \Longrightarrow\ F^\star\to1 .
```

Thus for **every fixed joint fidelity** $`0\lt \alpha\lt 1`$ the minimum budget is $`(1+o(1))B_D(m,n)`$. This is a leading threshold. A sequence with $`Q/B_D\to1`$ need not have a unique limiting score. Diagonalizing the two strict-margin statements with slowly vanishing margins gives different limits at that ratio.

The same result holds with a worst-device guarantee. In fact at finite parameters, simulate any mean-score algorithm on $`VU`$ with an independent known Haar unitary $`V`$, then undo $`V`$ on the direct outputs and $`\bar V`$ on the conjugate outputs. Each call still costs one query and the randomized score is constant in $`U`$. Only finitely many moments of $`V`$ are needed for the score, so a finite convex combination suffices as in the baseline theorem statement. This comparison concerns one prescribed column. The input is fixed in advance.

### What can be shared

- If $`n\ge m`$, the direct batch adds no leading cost at any ratio of $`n`$ to $`D`$ when $`n`$ grows.
- If $`m\ge n+2D`$, the conjugate batch adds no leading cost over the direct-only optimum. One can deliberately produce $`m-2D`$ conjugates and discard whatever is unnecessary.
- If $`M=\max\{m,n\}\gg D`$, then $`B_D(m,n)\sim 2\sqrt{DM}`$ for every split. Either batch may be absent.
- For $`m,n=o(D)`$ with $`n\to\infty`$, $`B_D(m,n)\sim\sqrt{m^2+4Dn}`$. The crossover occurs at $`m`$ of order $`\sqrt{Dn}`$. For example, $`m\sim2\sqrt{Dn}`$ gives a joint cost of $`2\sqrt{2Dn}`$, whereas generating the two batches in separate runs costs about $`4\sqrt{Dn}`$ at fixed fidelity.
- Direct copies alone cost $`m`$ to leading order up to $`2D`$ and $`2\sqrt{D(m-D)}`$ thereafter. At exact fidelity the direct cost is $`m`$ for $`D\ge2`$. On a real plane rotation the all-$`x`$ probability of an exact product has frequency $`2(m+n)`$, while a $`Q`$-call strategy has frequencies at most $`2Q`$. This also gives the joint exact lower bound $`m+n`$.

### The optimal split for a fixed budget

Let $`Q/D\to t\in(0,\infty)`$ and fix a desired joint fidelity in $`(0,1)`$. If one is free to choose the mix, the largest achievable total count, divided by $`D`$, tends to

```math
\boxed{\ \lim\frac{\max(m+n)}{D}=
\begin{cases} t,&0\lt t\le1,\\ (t^2+1)/2,&t\ge1.\end{cases}\ }
```

For $`t\gt 1`$ an optimal limiting mix has $`m/D=(t^2+3)/4`$ and $`n/D=(t^2-1)/4`$. In this range every asymptotically optimal split satisfies $`m-n=D+o(D)`$. This is a leading-order statement. At $`Q\sim2D`$ the limiting mix is $`7D/4`$ direct and $`3D/4`$ conjugate, for $`5D/2`$ outputs. The best balanced and best direct-only choices both give $`2D`$. The gain in total count is 25 percent. This comparison values each type of output equally.

To verify the optimization, put $`a=m/D`$ and $`b=n/D`$. One can enlarge the direct count to the conjugate count if $`a\lt b`$ or enlarge the conjugate count to $`a-2`$ if $`a\gt b+2`$. Neither change raises the leading cost. In the remaining strip let $`z=a-b\in[0,2]`$. Then $`z^2+4b\le t^2`$, so $`a+b\le z+(t^2-z^2)/2`$. This is maximized at $`z=\min(t,1)`$. The dense converse rules out unbounded $`a`$ or $`b`$ for bounded $`t`$. The upper bound follows by subsequences and the dimension-scale converse, including when one count is bounded. For attainability approach the point from budgets $`t'\lt t`$ and then take $`t'\uparrow t`$. This last qualification applies to all quoted counts at a boundary.

More generally, give a conjugate output weight $`\rho\gt 0`$ relative to one direct output. In the same strip the normalized value is bounded by $`z+(1+\rho)(t^2-z^2)/4`$. Completing the square gives the unique optimizing excess $`z=\min\{t,2/(1+\rho)\}`$. For equal weights the mixed optimum gains a positive multiple of $`D`$ over the query count precisely at $`t\gt 1`$. For direct copies alone the corresponding condition is $`t\gt 2`$. The [sample benchmark](../../references/README.md#direct-and-conjugate-outputs-from-samples) explains why smaller gains are possible below both thresholds.

When the number $`n\ge1`$ of conjugates is fixed, there is a finer distinction. [Section 5](fixed.md) shows that if $`\sqrt D\ll m\ll D`$ in the sense $`m/\sqrt D\to\infty`$ and $`m/D\to0`$, the excess over $`m`$ is of order $`D/m`$. If $`m/\sqrt D\to s`$ and $`Q/\sqrt D\to t`$ are finite, the joint score vanishes for $`t\le s`$ and is bounded away from zero for $`t\gt s`$. A complete formula for the intermediate scores remains open.

### Proof route

Section 1 proves the dense threshold by conjugating a spectral estimate, then derives a joint bound for sparse batches. [Sections 2 and 3](potential.md) handle the dimension scale. They give a constraint on every adaptive algorithm and show why an unobserved environment cannot evade it. [Section 4](unbalanced.md) implements unequal output counts through blocks with different numbers of forward and adjoint calls. The optimization of extra copies closes the proof. [Section 5](fixed.md) gives separate bounds and a counterexample when the number of conjugates stays fixed.

For completeness, take subsequences along which $`\max(m,n)/D`$ converges in $`[0,\infty]`$. The two endpoints use Section 1. For a finite positive limit take further subsequences with both $`m/D`$ and $`n/D`$ convergent and apply Sections 2–3. Section 4 supplies the bounds in the other direction. This covers oscillating relative growth as well.

## 1. Dense and sparse limits

Write $`P_{m,n}`$ for the pointwise projector onto $`v^{\otimes m}\otimes\bar v^{\otimes n}`$, with identity on all other registers. In the Haar $`L^2`$ norm the score of a purified algorithm is $`\|P_{m,n}\Psi\|^2`$. Each marginal projector bounds the joint projector from above. The arguments below use the derivative estimates of [Part I](derivatives.md) and the branching blocks of [Part IV](chain.md).

### 1.1. Why the direct batch has the same dense threshold

Use the right derivatives of Part I. For Hermitian $`H`$, $`D_H`$ acts by differentiating $`Z(Ue^{itH})`$ at zero and dividing by $`i`$. Extend complex linearly to $`D_{ij}=D_{E_{ij}}`$. On the polynomial space of degree at most $`Q`$ put

```math
X=D_{xx},\qquad S=\sum_j D_{jj},\qquad
A=\sum_{i\ne x}D_{ix}D_{xi},\qquad
A'=\sum_{i\ne x}D_{xi}D_{ix}.
```

They commute and $`A'-A=DX-S`$ by the matrix-unit commutators. In particular $`\|S\|\le Q`$ and $`\|A'-A\|\le (D-1)Q`$ by summing the single-factor bounds. Pointwise complex conjugation $`C`$ in fixed bases preserves this polynomial space and satisfies $`CD_{ij}C=-D_{ji}`$. Thus $`CAC=A'`$ and $`CP_{m,0}C=P_{0,m}`$. For each fixed $`\eta\lt 1`$ in $`(0,1)`$, Part I, (5), gives

```math
\big\|P_{m,0}\mathbf 1_{\{A'\lt \eta m(D-1)\}}\big\|^2
\le \frac{m+\sqrt{m(\eta m(D-1)+DQ)}}{(1-\eta)m(D-1)}.
\qquad\text{(1.1)}
```

The operator norm here has domain restricted to degree at most $`Q`$. This step conjugates a general low-spectrum function. It requires no physical channel for conjugating a processor.

Suppose $`m/D\to\infty`$ and $`\limsup Q/\sqrt{mD}\lt 2`$. Take $`0\lt \eta_0\lt \eta\lt 1`$ with $`\limsup Q/\sqrt{mD}\lt 2\sqrt{\eta_0}`$. By Part I, (4), the norm of $`\Psi`$ on $`A\ge\eta_0 m(D-1)`$ tends to zero. Indeed the spectral step bound $`D+2Q`$ is $`o(mD)`$, so the fixed derivative orders in (4) apply, followed by their large-order limit. On the remaining subspace $`A'\lt \eta m(D-1)`$ eventually, since $`Q=o(m)`$. Equation (1.1) tends to zero. This proves the direct strong converse.

For $`M=\max(m,n)`$ with $`M/D\to\infty`$, take the marginal containing $`M`$ outputs. The direct argument or Part I for the conjugate marginal gives vanishing joint score below $`2\sqrt{DM}`$ by any fixed relative margin. Above this budget by any fixed relative margin, the [paired construction](harmonics.md) for $`M`$ of each kind and discarding the surplus gives joint score tending to one. This covers a missing batch as well. If $`n\ge m`$ and $`n\to\infty`$, the conjugate marginal and the same construction already give the threshold $`2\sqrt{Dn}`$ at every batch ratio.

### 1.2. A sparse charge bound

Suppose $`1\le m=o(D)`$ and $`Q=O(m)`$. For each fixed $`0\lt \epsilon\lt 1`$,

```math
\big\|P_{m,0}\mathbf 1_{\{X\lt (1-\epsilon)m\}}\Psi\big\|=o(1).
\qquad\text{(1.2)}
```

Indeed Part I, (2), at derivative order one gives $`\langle\Psi,A\Psi\rangle\le e^2Q^2/4`$ (also valid at $`Q=0`$). Thus the component on $`A\gt \epsilon mD/4`$ has vanishing norm. On its complement with $`X\lt (1-\epsilon)m`$ one has

```math
A'\le \epsilon mD/4+(1-\epsilon)mD+Q \lt  (1-\epsilon/2)m(D-1)
```

eventually. Apply (1.1). Since $`X\le Q`$, this alone proves vanishing score for $`Q\le(1-\epsilon)m`$ by using $`\epsilon/2`$ in (1.2).

In particular for $`n=0`$ the direct threshold is $`m`$ in this range, attained exactly by $`m`$ forward calls. If $`m=o(D)`$, $`m\gg\sqrt D`$ and $`n`$ is bounded, an additional $`O_n(\sqrt D)`$ calls give exact conjugates. Each can be made by applying $`U^\dagger`$ to one half of a normalized maximally entangled pair and projecting that half onto $`x`$, with known probability $`1/D`$. Exact amplitude amplification is available by attenuating the success amplitude to $`\sin(\pi/(4b+2))\le1/\sqrt D`$ for $`b=O(\sqrt D)`$ iterations. Under the same restriction $`m=o(D)`$, the budget is also $`(1+o(1))m`$ for $`n\to\infty`$ and $`\sqrt{Dn}=o(m)`$, using the sparse exact construction for the conjugates.

### 1.3. A simultaneous constraint on sparse direct and conjugate progress

Let $`n\to\infty`$, $`m,n=o(D)`$. We prove vanishing joint score whenever

```math
\limsup \frac{Q}{\sqrt{m^2+4Dn}}\lt 1.
\qquad\text{(1.3)}
```

Pass to subsequences on which $`m/\sqrt{Dn}`$ converges in $`[0,\infty]`$. At zero this follows from Part I, and at infinity from (1.2). In the remaining case $`m/\sqrt{Dn}\to c\in(0,\infty)`$ and $`Q=O(m)=o(D)`$.

In the coefficient basis of Part IV let $`\lambda`$ be the unitary-group signature and $`\mu`$ its right stabilizer type. Write $`s(\lambda)=\sum_i\lambda_i`$ and $`n_-(\lambda)=\sum_i(-\lambda_i)_+`$. Define two commuting labels

```math
h=n_-(\lambda)-n_-(\mu),\qquad
Y=s(\lambda)+2n_-(\mu)=X+\|\mu\|_1.
```

Here $`X=s(\lambda)-s(\mu)`$, so $`Y\ge X`$. Take $`N=Q+2n+2`$, $`\Delta=D-2N\gt 0`$ eventually. For fixed $`\beta\gt 0`$ set $`W(0)=0`$ and

```math
w_j=W(j)-W(j-1)=\mathrm{arsinh}(\beta\sqrt{n/j}),\qquad j\ge1.
```

For $`r\ge0`$ use the diagonal weight $`\mathcal W=\exp(rY+W(h))`$. We claim

```math
\|\mathcal W\Psi\|\le
\exp\left[Q\mathrm{arsinh}
\sqrt{\sinh^2 r+\beta^2 n/\Delta}\right].
\qquad\text{(1.4)}
```

To check this, take a forward block in Part IV, Sections 2 and 3, with source signature $`\nu`$ and total right type $`\mu`$. All output columns have $`Y_{\mathrm{out}}=s(\nu)+1+2n_-(\mu)`$. In a two-level block the upper input rows have right type $`\mu`$ or $`\mu-e_j`$ with $`\mu_j\gt 0`$, hence $`Y_{\mathrm{in}}=Y_{\mathrm{out}}-1`$. Lower input rows have type $`\mu-e_j`$ with $`\mu_j\le0`$, hence $`Y_{\mathrm{in}}=Y_{\mathrm{out}}+1`$. Therefore the changes of bases within each level used in the cosine–sine decomposition preserve the weights. A one-dimensional block without the $`x`$ row preserves the level and changes $`Y`$ by $`\pm1`$.

In a rotation between levels $`j,j-1`$, ordered high then low, let $`u`$ be the sine and $`v_0`$ the cosine. The bound in Part IV, (4), is $`|u|\le\sqrt{j/\Delta}`$. Conjugation by the weight gives, up to phases,

```math
\begin{pmatrix}
e^r v_0 & -e^{w_j-r}u\\
e^{r-w_j}u & e^{-r}v_0
\end{pmatrix}.
```

Its determinant is one. The logarithm of its largest singular value, also that of the inverse, is

```math
\mathrm{arsinh}\,\sqrt{v_0^2\sinh^2 r+u^2\sinh^2(w_j-r)}
\le \mathrm{arsinh}\,\sqrt{\sinh^2 r+\beta^2n/\Delta}.
```

Indeed $`|\sinh(w_j-r)|\le\max(\sinh w_j,\sinh r)`$. The bound covers single rows, adjoints, bypass and direct sums of query directions. Known physical operations commute with the weights and the initial weight is one, proving (1.4).

On the target side, Part IV, Section 4, bounds the operator norm of $`P_{0,n}`$ restricted to degree at most $`Q`$ and $`h\lt (1-\epsilon)n`$ by

```math
\sqrt{\Pr\{\mathrm{Bin}(n,2N/D)\ge n-\lceil(1-\epsilon)n\rceil+1\}}=o(1).
```

Indeed (6) there applies to any unit vector on this subspace, since the normalized contraction with the target has degree at most $`Q+n`$. The probability vanishes already by Markov's inequality. Split the final state first at $`X=(1-\epsilon)m`$ and then, on the upper part, at $`h=(1-\epsilon)n`$. These projections commute. The first low part contributes $`o(1)`$ to the joint test norm by (1.2), and the second by the preceding bound. On the remaining part both $`Y\ge(1-\epsilon)m`$ and $`h\ge(1-\epsilon)n`$. Hence

```math
\begin{aligned}
\|P_{m,n}\Psi\|
&\le o(1)+\exp\bigl[
Q\mathrm{arsinh}\,\sqrt{\sinh^2r+\beta^2n/\Delta}\\
&\qquad-r(1-\epsilon)m-(1-\epsilon)W(n)\bigr].
\end{aligned}
\qquad\text{(1.5)}
```

We used the decreasing increments of $`W`$. Choose $`r=a\beta\sqrt{n/D}`$ with $`a\ge0`$ fixed. Put $`C_0=\limsup Q/\sqrt{Dn}`$. After division by $`n`$ the exponent has limsup at most

```math
\beta C_0\sqrt{1+a^2}-(1-\epsilon)\left(a\beta c+
\int_0^1\mathrm{arsinh}(\beta/\sqrt t)\,dt\right).
```

The Riemann sum converges by monotonicity and integrability at zero. The integral divided by $`\beta`$ tends to $`2`$ as $`\beta\downarrow0`$ by domination by $`t^{-1/2}`$. Set $`a=c/2`$. Since $`C_0\lt \sqrt{c^2+4}`$, first choosing small fixed $`\epsilon`$ and then small fixed $`\beta`$ makes the displayed bound strictly negative. This proves (1.3), including the full crossover $`m\asymp\sqrt{Dn}`$. When $`n`$ stays positive and bounded with $`m=O(\sqrt D)`$, this last large-$`n`$ argument gives no step-function law.

[Continue to the dimension-scale converse](potential.md) · [Verification](../../verification/README.md)
