# Part IV. Sparse converse and finite chains

Consider the target $`z=\bar Ux`$ with a known real basis vector $`x`$. One Haar draw $`U\in\mathrm U(D)`$ is reused. A query is $`U`$ or $`U^\dagger`$ with optional bypass. We allow memory, classical adaptation, and arbitrary known gates. All outcomes count toward the mean joint overlap with $`z^{\otimes k}`$. Write $`F^\star`$ for the optimum. The converse even permits a coherent choice of query direction.

At $`k\to\infty`$, $`k=o(D)`$, $`Q/\sqrt{Dk}\to C\in(0,2)`$ we obtain

```math
\limsup\frac{1}{k}\log F^\star\le\log(C^2/4)+1-C^2/4.
```

At $`C=0`$ the limsup is $`-\infty`$. At $`k=1`$, $`Q/\sqrt D\to t`$, the optimum converges to $`\sin^2(\min\{t,\pi/2\})`$. For arbitrary fixed $`k`$ we give a finite-dimensional control bound. The fixed-count and fixed-ratio limiting conclusions also hold for $`z=U^s\bar Ux`$ and fixed integer $`s\ge0`$ by applying or undoing the direct suffix at a cost of $`sk`$ queries. Additional conjugated letters require a separate argument.

## 1. Haar coefficient space and progress

Let $`x=e_D`$ after a real permutation, $`G=\mathrm U(D)`$, $`K=\mathrm U(D-1)`$ fixing $`x`$, $`V=\mathbb C^D`$ and $`V'=x^\perp`$. Let $`V_\lambda`$ denote the irreducible representation of $`G`$ of signature $`\lambda_1\ge\dots\ge\lambda_D`$ in $`\mathbb Z^D`$, and $`d_\lambda=\dim V_\lambda`$ on this page. Use the same notation with $`D-1`$ entries for $`K`$. We use the standard unitary branching and one-box tensor rules [1,2]

```math
V_\lambda|_K=\bigoplus_{\lambda\succ\mu}V_\mu,\qquad
\lambda\succ\mu\Leftrightarrow\lambda_j\ge\mu_j\ge\lambda_{j+1}\quad(1\le j\lt D),
```

```math
V_\nu\otimes V=\bigoplus_i V_{\nu+e_i},\qquad
V_\nu\otimes\bar V=\bigoplus_i V_{\nu-e_i}.
```

Only dominant results occur and all multiplicities displayed are one. For signed signatures these facts follow from the partition rules by twisting by a large determinant power. For the dual tensor rule one can equally use reciprocity on the direct rule. In the partition case the branching rule follows by removing all boxes labelled $`D`$ in semistandard tableaux, a horizontal strip, and the direct rule is the one-box Pieri identity.

Use the orthonormal coefficient functions $`|\lambda,a,b\rangle(U)=\sqrt{d_\lambda}\,\pi_\lambda(U)_{ab}`$ in Haar $`L^2(G)`$. Schur orthogonality follows by averaging matrix units and using Schur's lemma. The tensor rules show that polynomials of degree at most $`n`$ in entries of $`U,\bar U`$ use only $`\|\lambda\|_1\le n`$. This finite span suffices. Take the **right index** $`b`$ in a basis adapted to $`K`$ and denote its type by $`\mu`$. Define

```math
n_-(\lambda)=\sum_i(-\lambda_i)_+,\quad s(\lambda)=\sum_i\lambda_i,\qquad
m(\lambda,\mu)=n_-(\lambda)-n_-(\mu).
```

Interlacing makes $`m`$ a nonnegative integer. In particular $`\|\mu\|_1\le\|\lambda\|_1`$ by bounding positive and negative parts separately. Let $`P_m`$ be the corresponding orthogonal level projector, extended by the identity on physical registers. A purified algorithm starts at level zero. Known physical isometries commute with the level decomposition. A query multiplies the Haar wavefunction pointwise by the query matrix. The state after $`q`$ calls has polynomial degree at most $`q`$, since each call multiplies amplitudes by entries of $`U,\bar U`$ or constants. Purifying measurements, storing histories and padding with bypass calls covers classical adaptation without normalizing any branch.

For finite estimates set $`N=Q+2k+2`$, $`\Delta=D-2N`$, and assume $`D\gt 2N`$. In applications $`N=o(D)`$. The slack in $`N`$ permits whole branching blocks adjacent to degree cutoffs.

## 2. Multiplication as a change of bases

Let $`W=V`$ or $`\bar V`$, with matrix $`W(U)=U`$ or $`\bar U`$. The second choice will be used solely in the overlap test. For $`V_\nu\otimes W`$, let $`C_\lambda^\nu`$ be the coisometry onto $`V_\lambda`$ in a unitary Clebsch–Gordan transform. Multiplying coefficient functions and retaining the physical output index gives

```math
|\nu,a,b\rangle|j\rangle
\longmapsto \sum_{\lambda,B}(C_\lambda^\nu)_{B;b,j}
\sum_{A,i}\sqrt{d_\nu/d_\lambda}\,
\overline{(C_\lambda^\nu)_{A;a,i}}\,
|\lambda,A,B\rangle|i\rangle .
\qquad\text{(1)}
```

Indeed $`\pi_\nu(U)\otimes W(U)=\sum_\lambda(C_\lambda^\nu)^\dagger\pi_\lambda(U) C_\lambda^\nu`$. For each fixed $`(\lambda,B)`$ the inner vectors indexed by $`(\nu,a)`$ are orthonormal. The partial trace over $`W`$ of $`(C_\lambda^{\nu'})^\dagger C_\lambda^\nu`$ intertwines $`V_\nu`$ and $`V_{\nu'}`$. It vanishes for unequal signatures, and for equal ones is $`d_\lambda I/d_\nu`$ by taking its trace. They span since $`\sum_{\nu:\ V_\lambda\subset V_\nu\otimes W}d_\nu=Dd_\lambda`$ by reciprocity. Thus the left change of basis preserves the output level. All changes of level are controlled by the right transform on $`V_\nu\otimes W`$. Distinct source $`\nu`$ cannot interfere in a level norm after (1), even with a spectator entangled with the query. This also gives the inverse decomposition needed for $`U^\dagger`$.

## 3. Each query decomposes into rotations between adjacent levels

Use $`W=V`$ in (1). Fix $`\nu`$ and the **total** right $`K`$-type $`\mu`$ in $`V_\nu\otimes V`$. The input $`K`$-type in $`V_\nu`$ alone will be called $`\beta`$. By Schur's lemma the transform is a unitary on the multiplicity space tensored with the identity on $`V_\mu`$. Its two bases are as follows.

* On the input side there is an $`x`$ row with $`\beta=\mu`$ if $`\nu\succ\mu`$. There is a $`V'`$ row for each $`j`$ such that $`\beta=\mu-e_j`$ is dominant and $`\nu\succ\beta`$. It is the summand of type $`\mu`$ in $`V_\beta\otimes V'`$.
* On the output side there is a column for each dominant $`\lambda=\nu+e_i`$ with $`\lambda\succ\mu`$.

If there is no $`x`$ row and the block is nonempty, some $`V'`$ row exists. Its $`\beta=\mu-e_j`$ interlaces $`\nu`$. Accordingly $`\mu`$ can fail to interlace only because $`\mu_j=\nu_j+1`$. There is exactly one such row, and only $`i=j`$ can repair the violation on the output. This one-dimensional change preserves the level since $`\beta_j=\nu_j`$ and $`\mu_j=\lambda_j`$.

Now assume $`\nu\succ\mu`$. Then column $`1`$ always occurs. The remaining columns $`i=j+1`$ and the $`V'`$ rows $`j`$ are both indexed by

```math
\mu_j\gt \nu_{j+1}.
\qquad\text{(2)}
```

Indeed this implies $`\mu_j-1\ge\nu_{j+1}\ge\mu_{j+1}`$ when $`j\lt D-1`$, and $`\nu_j\ge\mu_j\gt \nu_{j+1}`$, verifying dominance in both directions. Equalities produce neither a row nor a column. Put $`h=n_-(\nu)-n_-(\mu)`$. The input $`x`$ row and output column $`1`$ have level $`h`$, since $`\nu_1\ge0`$ at these degrees. A $`V'`$ row $`j`$ has level $`h-1`$ exactly when $`\mu_j\le0`$ and otherwise level $`h`$. A column $`j+1`$ has level $`h-1`$ exactly when $`\nu_{j+1}\lt 0`$ and otherwise level $`h`$. The two tests agree on (2). Indeed $`\nu`$ has a nonempty zero region, so $`\nu_{j+1}\lt 0`$ implies $`\nu_j\le0`$, and the opposite implication follows from (2). A zero $`\mu_j`$ with negative $`\nu_{j+1}`$ belongs on the lower level. Both bases have equal numbers of vectors at each level. If $`h=0`$ there are no lower vectors, also clear from (3) below.

Let $`E_{ij}`$ be matrix units and $`d\pi`$ the complexified Lie algebra action. On $`V_\nu\otimes V`$ use the Hermitian coupling

```math
T=\sum_{i,j=1}^{D}d\pi_\nu(E_{ji})\otimes E_{ij}.
```

In dimension $`d`$ the quadratic Casimir $`\sum E_{ij}E_{ji}`$ acts on signature $`\eta`$ by $`c_d(\eta)=\sum_i\eta_i(\eta_i+d+1-2i)`$. Indeed it commutes with the generators by the matrix-unit commutators, and its value on a highest weight vector is $`\sum_i\eta_i^2+\sum_{i\lt j}(\eta_i-\eta_j)`$. The cross term in the tensor Casimir is $`2T`$. Consequently the **column** eigenvalues of $`T`$ are

```math
t_i=(c_D(\nu+e_i)-c_D(\nu)-D)/2=\nu_i+1-i.
```

The compression to $`V_\nu\otimes V'`$ is the analogous $`(D-1)`$-dimensional coupling, diagonal in the $`V'`$ rows with eigenvalues $`(\mu-e_j)_j+1-j=\mu_j-j`$. Traces below are on the multiplicity space, suppressing the common $`V_\mu`$ factor.

Let $`L`$ project onto the level $`h-1`$ columns, and $`P`$ onto the level $`h-1`$ rows, in the same multiplicity space. They have equal rank. Every eigenvalue on $`L`$ is at most $`-D+N-1`$, since $`\nu_i\lt 0`$ implies $`i\ge D-N+1`$. Every eigenvalue on $`I-L`$ is at least $`-N`$, since an addable index with $`\nu_i\ge0`$ has $`i\le N+1`$. Here $`\|\nu\|_1\le N`$, including the reverse blocks reached from the degree-$`Q`$ subspace. Using the compressed spectrum,

```math
\mathop{\mathrm{tr}}(TP)-\mathop{\mathrm{tr}}(TL)
=\sum_{j:\mu_j\le0,\ \mu_j\gt \nu_{j+1}}(\mu_j-\nu_{j+1})=h.
\qquad\text{(3)}
```

The sum counts the entire loss of negative mass from $`\nu`$ to $`\mu`$. Indices with $`\mu_j\gt 0`$ have $`\nu_{j+1}\ge0`$, and $`\nu_1\ge0`$. In the column eigenbasis, the weight lost by $`P`$ on $`L`$ equals the weight gained off $`L`$, namely $`\mathop{\mathrm{tr}}(P(I-L))`$. The spectral gap gives

```math
\Delta\,\mathop{\mathrm{tr}}(P(I-L))\le h,\qquad
\max\{\|(I-L)P\|,\|L(I-P)\|\}\le\sqrt{h/\Delta}.
\qquad\text{(4)}
```

Here the operator norms are bounded by the Hilbert–Schmidt norms, whose squares agree by equal ranks. This holds in both query directions.

By the cosine–sine decomposition, up to level-preserving unitaries each block is an orthogonal sum of real plane rotations between levels $`h-1,h`$ and identities. To see this directly, diagonalize $`PLP`$ on the range of $`P`$. For a unit eigenvector of eigenvalue $`\cos^2\theta`$ strictly between zero and one, normalize its projections on $`L`$ and $`I-L`$ to give a column pair. Different pairs are orthogonal. The other row in this plane lies in $`I-P`$, and phases give the usual rotation. Common directions and unmatched perpendicular directions yield angles $`0`$ and $`\pi/2`$, respectively, by rank equality. All angles satisfy $`|\sin\theta|\le\sqrt{h/\Delta}`$. Different blocks act on orthogonal spaces even when they share a level number. This feature is essential for the sharp constant. A controlled choice of forward, adjoint or bypass takes direct sums of the same bounds.

## 4. Testing a product target in an arbitrary environment

Define the isometry $`Jf(U)=|\bar Ux\rangle\otimes f(U)`$ and let $`J_k`$ append $`k`$ such factors. For a normalized purified final Haar wavefunction $`\Psi`$, the actual mean joint fidelity is $`F=\|J_k^\dagger\Psi\|^2`$. When $`F\gt 0`$, take $`f=J_k^\dagger\Psi/\sqrt F`$. Then $`\|f\|=1`$, its degree is at most $`Q+k`$, and $`\sqrt F=\langle J_k f,\Psi\rangle`$. This choice includes all correlations with discarded work and all outcomes.

On a source $`(\nu,\mu)`$, (1) for $`W=\bar V`$ with the input $`\bar x`$ preserves the right $`K`$-type $`\mu`$. Each output has signature $`\lambda=\nu-e_i`$. Its level increases by one when $`\nu_i\le0`$ and stays unchanged when $`\nu_i\gt 0`$. To bound the latter probability, consider the dual coupling

```math
\bar T=-\sum_{i,j}d\pi_\nu(E_{ji})\otimes E_{ji}.
```

Since $`d\bar V(E_{ij})=-E_{ji}`$ and $`c_D(\bar V)=D`$, the column eigenvalues are

```math
(c_D(\nu-e_i)-c_D(\nu)-D)/2=-\nu_i-D+i.
```

They are all at most $`N`$. On stays they are at most $`-D+N`$ since $`\nu_i\gt 0`$ implies $`i\le N`$. The expectation on $`V_\mu\otimes\bar x`$ inside $`V_\nu\otimes\bar V`$ is $`s(\mu)-s(\nu)`$, since the compression there is $`-d\pi_\nu(E_{DD})`$ and the two traces of diagonal generators have eigenvalues $`s(\nu),s(\mu)`$. The difference has magnitude at most $`N`$ by interlacing, as $`\nu_D\le s(\nu)-s(\mu)\le\nu_1`$. Thus the stay probability $`p`$ satisfies $`-N\le N-Dp`$ and

```math
p\le p_0:=2N/D.
\qquad\text{(5)}
```

The degree bound remains valid at every step, since $`J_k`$ increases the degree by at most $`k`$.

The individual signature paths in $`J_k f`$ are orthogonal even after selecting the terminal level. In detail, for a transition to a fixed $`(\lambda,\mu)`$, distinct source signatures have orthogonal left images by (1). For a common source $`(\nu,\mu)`$ the squared transition operator on that source is scalar times the identity. Its right part is a $`K`$-intertwiner on the multiplicity-one $`V_\mu`$ by fixing $`\bar x`$, and its left part is an isometry. Spectators remain unchanged. Consequently orthogonality survives each prescribed transition, which proves the assertion by induction. Path norms squared may therefore be treated as probabilities. The number of stays is dominated by $`\mathop{\mathrm{Bin}}(k,p_0)`$, for example by coupling each conditional stay to a fresh uniform random number. No assumption of independence of output registers has been made.

Writing $`P_{\ge b}=\sum_{m\ge b}P_m`$ and $`P_{\lt b}=I-P_{\ge b}`$, for $`1\le b\le k`$ we obtain

```math
\sqrt F\le\|P_{\ge b}\Psi\|+\|P_{\lt b}J_k f\|
\le\|P_{\ge b}\Psi\|+
\sqrt{\Pr\{\mathop{\mathrm{Bin}}(k,p_0)\ge k-b+1\}}.
\qquad\text{(6)}
```

At $`b=k`$ the error is at most $`\sqrt{2kN/D}`$. For $`Q\sim C\sqrt{Dk}`$ and $`0\lt C\lt \infty`$ it tends to zero for $`k=o(D^{1/3})`$. This exponent is optimal for a bound uniform in the environment. Take $`f(U)=(Ux)^{\otimes Q}`$, which is supported on $`\nu=(Q,0,\ldots,0)`$ and $`\mu=0`$ by the symmetric-power representation. After $`h`$ raises and no stays the sole possible signature is $`(Q,0,\ldots,0,-h)`$ since the $`K`$-type remains zero. Only $`i=1`$ (stay, for $`Q\gt 0`$) and $`i=D`$ (raise) can occur next. Their dual eigenvalues are $`-Q-D+1,h`$ with mean $`h-Q`$. Hence the conditional stay probability is $`Q/(D+Q+h-1)`$ and

```math
\|P_{\lt k}J_k f\|^2=1-\prod_{h=0}^{k-1}\frac{D+h-1}{D+Q+h-1}.
\qquad\text{(7)}
```

For $`k\sim aD^{1/3}`$ this tends to $`1-\exp(-Ca^{3/2})`$. This is a limitation of a uniform projection estimate, independent of whether a particular optimal algorithm has that environment.

## 5. Exponential weights and a sharp constant in the converse

For $`\beta\gt 0`$ weight level $`m`$ by $`\exp W(m)`$ where

```math
W(0)=0,\qquad W(m)-W(m-1)=\mathop{\mathrm{arsinh}}(\beta\sqrt{k/m}).
```

We write $`e^W`$ for the diagonal operator. All uses have finite degree support. For an adjacent plane rotation of sine $`s`$ and log-weight difference $`w`$, conjugation by the weight gives determinant one and squared Frobenius norm $`2+4s^2\sinh^2w`$. Its singular values are reciprocal, with the larger equal to $`\exp(\mathop{\mathrm{arsinh}}(|s|\sinh w))`$. By (4), **each call**, including its full direct sum, has weighted norm at most $`\exp(\mathop{\mathrm{arsinh}}(\beta\sqrt{k/\Delta}))`$. Known isometries do not change the weighted norm. Hence $`\|e^W\Psi\|\le\exp(Q\mathop{\mathrm{arsinh}}(\beta\sqrt{k/\Delta}))`$.

For $`S\sim\mathop{\mathrm{Bin}}(k,p_0)`$, Section 4 gives $`\|e^{-W}J_k f\|^2\le\mathbb E\exp(-2W(k-S))`$. The increments of $`W`$ decrease, so $`W(k-S)\ge (1-S/k)W(k)`$. Weighted Cauchy–Schwarz now gives the finite inequality

```math
\frac{\log F^\star}{k}
\le\frac{2Q}k\mathop{\mathrm{arsinh}}(\beta\sqrt{k/\Delta})
-2w_k+\log(1+p_0(e^{2w_k}-1)),\qquad w_k=W(k)/k.
\qquad\text{(8)}
```

Let $`k\to\infty`$, $`k=o(D)`$, $`Q/\sqrt{Dk}\to C\lt \infty`$. Then $`\Delta/D\to1`$, $`p_0\to0`$, and the right Riemann sum $`w_k`$ tends to

```math
I(\beta)=\int_0^1\mathop{\mathrm{arsinh}}(\beta/\sqrt{u})\,du
=\mathop{\mathrm{arsinh}}\beta+\beta(\sqrt{1+\beta^2}-\beta)
```

by integration by parts. The endpoint singularity is integrable. More precisely monotonicity gives $`0\le k I(\beta)-W(k)\le I(\beta\sqrt{k})`$ by comparing with the integral over the first mesh interval. Thus

```math
\limsup\frac{\log F^\star}{k}\le -2\sup_{\beta\ge0}\big[I(\beta)-C\beta\big].
```

Since $`I'(\beta)=2(\sqrt{1+\beta^2}-\beta)`$, the optimizer for $`0\lt C\lt 2`$ is $`\beta=1/C-C/4`$, with $`\mathop{\mathrm{arsinh}}\beta=\log(2/C)`$. Substitution gives

```math
\boxed{\displaystyle\limsup \frac{\log F^\star}{k}\le \log(C^2/4)+1-C^2/4.}
\qquad\text{(9)}
```

For $`C=0`$ send $`\beta`$ to infinity after the dimension limit. For $`C\ge2`$ this method only gives the trivial limit upper bound zero on the log rate. In particular a vanishing log rate alone does not determine the unrooted value at $`C=2`$.

One useful moving-boundary consequence follows by taking $`Q/\sqrt{Dk}=2-\delta`$ with $`\delta\downarrow0`$, $`\delta\sqrt{k}\to\infty`$, and $`\sqrt{k/D}=o(\delta)`$. Choose the optimizer with $`C=2-\delta`$, so $`\beta\sim\delta/2`$. In (8) use $`\mathop{\mathrm{arsinh}}x\le x`$. The errors from $`\Delta/D`$ and $`p_0`$ are $`O(\delta\sqrt{k/D})=o(\delta^2)`$, and $`I(\beta\sqrt{k})/k=O((1+\log(1+\delta\sqrt{k}))/k)=o(\delta^2)`$. Expanding the right side of (9) gives

```math
\log F^\star\le -(1/2+o(1))k\delta^2.
\qquad\text{(10)}
```

## 6. A control bound for every fixed copy count

Pool levels $`m\ge k`$ as a terminal level $`k`$. Assume $`k\le\Delta`$. Let

```math
\tau=\frac1{\sqrt{k}}\arcsin\sqrt{k/\Delta}.
```

An edge $`h`$ joins levels $`h-1,h`$. Use $`\tau`$ units of continuous time to interpolate all the rotations in a single call simultaneously at constant angular velocity. By (4) the angular velocity on edge $`h\le k`$ is at most $`\arcsin(\sqrt{h/\Delta})/\tau\le\sqrt h`$ in absolute value, since $`\arcsin(x)/x`$ is increasing on $`[0,1]`$. Rotations at $`h\gt k`$ act entirely within the pooled level. All known gates and changes of bases outside these rotations preserve every level norm, so the following quantities paste continuously across query boundaries.

Let $`p_h`$ be the squared norm on level $`h`$, $`r_h=\sqrt{p_h}`$ for $`0\le h\le k`$. Within a call let $`A_h^2`$ be the mass on level $`h`$ participating in rotations to the level above and $`B_h^2`$ the mass participating in rotations to the level below. The planes are orthogonal, so $`A_h^2+B_h^2\le p_h`$. Inward current $`j_h`$ across edge $`h`$ is the derivative of the mass at levels $`\ge h`$. Differentiating the rotations and applying Cauchy–Schwarz gives

```math
\dot p_h=j_h-j_{h+1},\qquad
|j_h|\le 2\sqrt h\, A_{h-1}B_h,\qquad j_0=j_{k+1}=0.
```

Set $`a_h=A_h/r_h`$, $`b_h=B_h/r_h`$ (both zero if $`r_h=0`$). Choose real $`|c_h|\le1`$ such that $`j_h=2\sqrt h\, c_h A_{h-1}B_h`$, taking $`c_h=0`$ for zero denominator. All choices are measurable. We obtain the controlled real linear system

```math
\dot r_h=u_h r_{h-1}-u_{h+1} r_{h+1},\qquad
u_h=\sqrt h\, c_h a_{h-1}b_h\quad(1\le h\le k),
\qquad\text{(11)}
```

where $`u_0=u_{k+1}=0`$, terms outside the chain are omitted, $`a_h,b_h\ge0`$, $`a_h^2+b_h^2\le1`$. Each $`r_h`$ is Lipschitz on a call as the norm of a differentiable projected vector with bounded derivative. At its zero set the derivative vanishes almost everywhere and the incident controls vanish by choice. Thus (11) holds almost everywhere, including times of vanishing levels. The initial condition is $`r(0)=e_0`$.

Let $`V_k(T)`$ denote the supremum of $`r_k(T)^2`$ over measurable controls in (11), allowing signed real amplitudes. The generator is skew-symmetric, so solutions have norm one. The value is nondecreasing by idling, and $`\sqrt{V_k}`$ is $`\sqrt k`$-Lipschitz by bounding the terminal derivative and truncating trajectories. Equation (6) gives the finite bound

```math
\sqrt{F^\star(D,k,Q)}
\le \sqrt{V_k(Q\tau)}+\sqrt{2kN/D}.
\qquad\text{(12)}
```

For fixed $`k`$ and $`Q/\sqrt D\to t`$, one has $`\limsup F^\star\le V_k(t)`$. There is no assumption that all abstract controls are physically attainable in this converse. [Part VII](flow.md) implements the controls, so (12) and the decoding in [Part V](profile.md) identify the limiting curve.

At $`k=2`$, (11) allows exactly $`u_1^2+u_2^2/2\le1`$. The boundary is the three-coordinate evolution of Yuan, Zeier and Khaneja with coupling ratio $`\sqrt2`$. See the [spin-chain comparison](../../references/README.md#spin-chain-control) for the distinction between these equations and their optimality in the query model.

At $`k=1`$ the angular speed in (11) has magnitude at most one, giving $`V_1(t)=\sin^2(\min\{t,\pi/2\})`$. The lower bound follows directly. Start with $`\Phi=D^{-1/2}\sum_i|i,i\rangle`$, apply $`U^\dagger`$ to the first register, and mark $`x`$ in that register. The marked component is $`D^{-1/2}|x\rangle|\bar Ux\rangle`$. The reflection about the prepared state uses $`U`$ and $`U^\dagger`$ around the known reflection about $`\Phi`$. Alternating it with the marked reflection produces marked probability $`\sin^2((2b+1)\arcsin(1/\sqrt D))`$ in $`2b+1`$ queries by the two-dimensional rotation formula. Discarding the first register gives at least this fidelity. Choosing an odd count within budget approaching the lesser of $`t\sqrt D`$ and $`(\pi/2)\sqrt D`$ to $`o(\sqrt D)`$ accuracy suffices for $`t\gt 0`$. At $`t=0`$ the limit follows from nonnegativity. Thus

```math
\boxed{\displaystyle\lim_{Q/\sqrt D\to t}F^\star(D,1,Q)=
\sin^2(\min\{t,\pi/2\}).}
```

## Background references

1. D. Bacon, I. L. Chuang and A. W. Harrow, [The Quantum Schur Transform I. Efficient Qudit Circuits](https://arxiv.org/abs/quant-ph/0601001), for the ordinary subgroup-adapted basis and Clebsch–Gordan transform.
2. D. Grinko, A. Burchardt and M. Ozols, [Gelfand–Tsetlin basis for partially transposed permutations, with applications to quantum information](https://arxiv.org/abs/2310.02252), Sections 2.3–2.4 and 4, especially the signed signatures and direct and dual one-box transformations.

The references supply representation-theoretic conventions and background. The progress label, query bound, target test and optimized estimates are derived above. These arguments alone make no priority claim.

[Threshold theorems and proof map](README.md) · [General word bounds](../README.md) · [Verification](../../verification/README.md)
