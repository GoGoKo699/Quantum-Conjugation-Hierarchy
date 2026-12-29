# Sharp threshold for a conjugated column

How many queries are needed for a batch to pass **every** output test? At any fixed target fidelity strictly between zero and one the answer for a conjugated column is $`(2+o(1))\sqrt{Dk}`$ as both dimension and batch size grow. There is no restriction on their relative growth. The same leading budget gives both the direct and conjugate batches together.

## Query model

Use the [word model](../README.md) with one conjugated letter. Fix a real basis vector $`x`$, draw $`U`$ once from Haar measure on $`\mathrm U(D)`$ and put $`v=Ux`$. Each call uses $`U`$ or $`U^\dagger`$ with coherent bypass. Direction may depend on past measurement results. Known exact gates and workspace are free. No conjugate oracle is supplied. The budget $`Q`$ is the maximum over all branches. For a target $`y(U)`$ define

```math
F_y^\star(D,k,Q)=
\sup_{\mathcal A}\mathbb E_U\,
\langle y^{\otimes k}|\rho_{\mathcal A}(U)|y^{\otimes k}\rangle.
```

The score includes every failure. Write $`F^\star`$ for $`y=\bar v`$ and $`F^\star_{\mathrm{pair}}`$ for the same joint test with $`y=v\otimes\bar v`$ up to reordering the registers. Logarithms are natural. Throughout, $`D\to\infty`$.

## Theorem 1. The full joint test at every growing batch size

Let $`k\to\infty`$ at **any** rate relative to $`D`$. Then

```math
\boxed{\begin{aligned}
\limsup Q/\sqrt{Dk}\lt 2 &\quad\Longrightarrow\quad F^\star\to0,\\
\liminf Q/\sqrt{Dk}\gt 2 &\quad\Longrightarrow\quad F^\star\to1 .
\end{aligned}}
```

For every fixed desired joint fidelity $`0\lt \alpha\lt 1`$, the minimum query budget is therefore $`(2+o(1))\sqrt{Dk}`$. This holds also for a guarantee on every device. In fact for this target the mean and worst-device optima coincide at each finite $`D,k,Q`$. Simulate the processor with $`VU`$ for an independent Haar $`V`$ and apply $`\bar V^\dagger`$ on each output. Every call still costs one and the overlap is constant as a function of the actual device. For finite randomness, match the finitely many real and imaginary polynomial moments of $`V`$ appearing in the score by a finite convex combination, by compactness and Carathéodory's theorem. The constructions below already work pointwise.

A limiting ratio of 2 alone cannot specify an unrooted fidelity. On any chosen diverging sequence of $`D,k`$, use the two bounds for fixed ratios $`2\pm1/m`$ and then let $`m`$ diverge sufficiently slowly. This gives two budgets with limiting ratio 2 and respective fidelity limits zero and one. A finer statement follows below.

**Paired output.** The two implications also hold for $`F^\star_{\mathrm{pair}}`$. Discarding the direct half gives the upper bound. The [harmonic construction](harmonics.md) targets the full product before tracing out any registers. In the randomization above undo $`V`$ on the direct half as well. The mean and worst-device optima therefore coincide for the pair. When $`k/D\to\infty`$, fidelity tending to one costs only $`o(k)`$ calls. Appending the direct copies individually would cost $`k`$ more.

## Theorem 2. Exact decay rate and zero error for sparse batches

Suppose $`k\to\infty`$, $`k=o(D)`$, $`Q/\sqrt{Dk}\to c`$. For finite $`c`$ put $`u=c^2/4`$. Then

```math
\boxed{\displaystyle
\lim (F^\star)^{1/k}=
\begin{cases}
u e^{1-u},&0\le c\lt 2,\\
1,&2\le c\le\infty .
\end{cases}}
```

For example at $`c=1`$ the optimal joint probability is $`(e^{3/4}/4+o(1))^k`$. The formula fixes the leading exponent, leaving finite-size prefactors open. For $`c\gt 2`$ in this sparse regime, **all copies can be prepared exactly for every device** for sufficiently large $`D`$. Consequently the minimum exact budget also has leading constant 2 here. For very large batches exact preparation and asymptotically unit fidelity have different costs. For example, exact correctness requires $`Q\ge k`$, by the [real plane rotation test](../attainment.md).

The leading threshold, sparse exponent and exact sparse cost also hold for $`y=U^s\bar Ux`$ for any fixed nonnegative integer $`s`$. Appending the direct suffix or undoing it on the $`k`$ outputs gives

```math
F^\star(D,k,Q-sk)\le F_{U^s\bar Ux}^\star(D,k,Q)
\le F^\star(D,k,Q+sk),
```

with the left inequality used for $`Q\ge sk`$. The shift is $`o(\sqrt{Dk})`$ and the limiting root is continuous. This comparison does not imply a finite-budget equality of average and worst-device optima for a mixed word. At $`c=0`$ only the upper inequality is needed.

For the pair, $`F^\star(D,k,Q-k)\le F^\star_{\mathrm{pair}}(D,k,Q)\le F^\star(D,k,Q)`$ for $`Q\ge k`$. This gives the same sparse exponent and leading exact cost, with $`c=0`$ by the upper bound. At $`c=2`$, approach from below to obtain the root limit by monotonicity. For exact paired preparation, the probability of seeing $`x`$ at all $`2k`$ sites on a real plane rotation by $`\theta`$ is $`\cos^{4k}\theta`$. Its largest frequency is $`4k`$, while any processor has frequencies at most $`2Q`$. Thus exactness requires $`Q\ge 2k`$.

## Theorem 3. Finer curves

For each fixed positive integer $`k`$, as $`Q/\sqrt D\to T\ge0`$, the exact limiting fidelity is the value $`V_k(T)`$ of the finite chain defined in [Part IV](chain.md) and attained in [Part V](profile.md). In particular

```math
V_1(T)=\sin^2(\min\{T,\pi/2\}).
```

For $`k\to\infty`$ with $`k=o(D^{2/3})`$ the critical window is characterized by a single continuous profile,

```math
Q=2\sqrt{Dk}+t\sqrt D+o(\sqrt D)
\quad\Longrightarrow\quad
F^\star\to G(t),\qquad
G(t)=\lim_{n\to\infty} V_n(2\sqrt n+t).
```

This is an analytic variational characterization with finite-chain error bounds. In particular $`G(t)`$ is positive for every finite $`t`$, tends to zero on the left and equals one for all sufficiently large positive $`t`$. The value at the rounded central budget is $`G(0)`$ in this range. In [Part V](profile.md) we show $`G(0)\ge0.6485748`$ and $`\log G(t)\sim-t^2/2`$ as $`t\to-\infty`$. A closed form for $`G(0)`$ is unresolved. The fixed-$`k`$ conclusion holds for $`U^s\bar Ux`$. For this suffix the critical statement is established here only for $`k=o(\sqrt D)`$, where $`sk=o(\sqrt D)`$.

The fixed-batch and critical conclusions also hold for the pair by the full-product decoding in [Part V](profile.md). Simply adding $`k`$ direct calls would lose the critical time scale for $`k`$ comparable to or larger than $`\sqrt D`$.

## Theorem 4. Unequal direct and conjugate counts

Let $`m`$ count direct copies of $`v`$ and $`n`$ count conjugates. Test the entire product. For $`n\to\infty`$ with arbitrary $`m`$, for $`n=0`$ with $`m\to\infty`$, or for bounded positive $`n`$ with $`m/\sqrt D\to\infty`$, define

```math
B_D(m,n)=
\begin{cases}
2\sqrt{Dn},& m\le n,\\
\sqrt{(m-n)^2+4Dn},& n\le m\le n+2D,\\
2\sqrt{D(m-D)},&m\ge n+2D .
\end{cases}
```

The optimal score tends to zero for $`\limsup Q/B_D\lt 1`$ and to one for $`\liminf Q/B_D\gt 1`$. One can prepare $`\max(n,m-2D)`$ conjugates and discard any surplus. An arbitrary adaptive processor faces the same leading cost. For $`Q/D\to t\gt 1`$ finite the best total at fixed fidelity in $`(0,1)`$ is $`((t^2+1)/2+o(1))D`$. The [optimization](unequal.md) also treats unequal output values.

**Boundary.** With fixed $`n\ge1`$ and $`\sqrt D\ll m\ll D`$, the additional calls above $`m`$ have order $`D/m`$. For $`m/\sqrt D\to s`$ finite the [fixed-count bounds](fixed.md) show why the growing-batch theorem cannot simply be extrapolated. The interior curve for $`0\lt s\lt \lim Q/\sqrt D\lt \infty`$ is open in general.

## Theorem 5. Preparing outputs from a classical record

Here $`k=m+n`$ counts **all** outputs. Keep the full query model, but require every dependence of the final preparation on $`U`$ to pass through a classical outcome. The decoder can prepare any entangled state conditional on that outcome. For $`D,k\to\infty`$ at arbitrary relative rates, uniformly in the split,

```math
Q/(D\sqrt{k})\to C\quad\Longrightarrow\quad
F_{\mathrm{cl}}^\star\to \exp(-1/C^2)\quad(0\lt C\lt \infty).
```

The limits at zero and infinity are zero and one. The [proof](classical.md) bounds the concentration of every posterior and gives a matching measurement. At fixed joint fidelity $`\alpha\in(0,1)`$ the leading cost is $`D\sqrt{k}/\sqrt{\log(1/\alpha)}`$. Theorem 1 already yields the comparison with quantum processing, independently of Theorem 4.

## Theorem 6. Surviving quantum memory

Keep $`k=m+n`$. Let $`D\to\infty`$, $`k/D\to\infty`$, $`m/k\to a`$, $`b=1-a`$ and $`Q/\sqrt{Dk}\to C`$ finite. After the last query only a classical record and $`q`$ qubits remain. There is no other correlated system across this interruption. For $`C\gt 2\sqrt{\max(a,b)}`$, define

```math
x=\sqrt{C^2/4-a},\qquad y=\sqrt{C^2/4-b},\qquad
g(z)=(1+z)\log_2(1+z)-z\log_2 z
```

with $`g(0)=0`$. The [minimum number of surviving qubits](memory.md) for any fixed joint fidelity in $`(0,1)`$ is $`D R(a,C)+o(D)`$, where

```math
R(a,C)=g\left(\frac{C/2-x}{x+y}\right)+g\left(\frac{C/2-y}{x+y}\right).
```

The optimal score tends to zero if $`\limsup q/D\lt R(a,C)`$ and to one if $`\liminf q/D\gt R(a,C)`$. The limits at the [minimum query budget](memory.md#the-query-boundary) need separate care. For a balanced split at $`C=\sqrt 2`$, every $`q=O(D)`$ gives vanishing fidelity. Theorem 5 describes a larger query scale.

## What this settles about the hierarchy

In application order let $`a`$ be the number of maximal runs of like signs, plus one if the final applied letter is conjugated. Write $`G_a=(kD^{a-1})^{1/a}`$. For $`k\to\infty`$, $`k=o(D)`$ and any fixed $`c\gt 2`$, compare the mixed targets at $`Q\sim c\sqrt{Dk}`$.

| Matrix order | Optimal joint result |
|---|---|
| $`U\bar Ux`$ | Exactly 1 eventually, pointwise |
| $`\bar U Ux`$ | $`\exp[-\frac12 k\log(D/k)+O_c(k)]`$ by [Theorem A](../README.md) |

At the harder word's own scale $`Q\sim c(kD^2)^{1/3}`$, the [sparse construction](sparse.md) reaches exact success for $`c\gt 3`$. Below 3 it gives a lower bound of $`r e^{1-r}`$ on the limit inferior of the root, with $`r=(c/3)^3`$. Optimality of 3 has **not** been proved. [Part VI](sparse.md) gives the construction for arbitrary fixed runs.

There cannot be a single exact curve indexed just by $`a`$ and $`Q/G_a`$ on the entire range $`1\le k\le D`$. Take $`k=D`$ and $`Q=\lfloor2.1D\rfloor`$. One minus and seven consecutive minuses both have $`a=2`$. The first has fidelity tending to one by Theorem 1. The second has fidelity tending to zero by [Part VIII](words.md), since $`2.1(1+2.1)=6.51\lt 7`$. This obstruction leaves room for sharper laws indexed by the actual word and batch ratio.

## Proof map

| Question | Argument |
|---|---|
| Why must every adaptive strategy fail below 2? | [I. Ordered derivatives](derivatives.md) bound the part of a processor that can overlap the joint test. |
| How can one attain 2 even when $`k\gg D`$? | [II. Harmonic components](harmonics.md) locate the weight of the paired target. [III. Transport](transport.md) moves amplitude through its levels. Part II also treats controlled reflections as a separate query model. |
| What is the sparse decay rate? | [IV. Branching and weights](chain.md) bound all processors. [VI. Sparse transfer](sparse.md) constructs a matching tilted distribution and gives sufficient constants for longer words. |
| What happens on the finer time scale? | [IV. The finite chain](chain.md) gives the allowed currents. [VII. Mass flow](flow.md) realizes them and proves convergence. [V. Limiting profile](profile.md) identifies the physical score and bounds its center and left tail. [IX. Corrected observable](window.md) extends the converse to $`k=o(D^{2/3})`$. |
| Why does run count alone fail for sharp thresholds? | [VIII. Word length](words.md) compares the spectral cutoff of the processor with the energy of the target. |
| How can two unequal batches share calls? | [Dense and sparse bounds](unequal.md), [converse at the dimension scale](potential.md) and [unequal construction](unbalanced.md) prove Theorem 4. [Finitely many conjugates](fixed.md) require a separate clock and construction. |
| How much does a classical record cost? | [Posterior bounds and a matching measurement](classical.md) prove Theorem 5 using [Part II](harmonics.md) and [Part III](transport.md). |
| How many qubits must survive? | [Compression using spare copies](memory.md), [energy of a successful branch](memory-converse.md) and [the volume a decoder can cover](memory-volume.md) prove Theorem 6. |

Equation numbers are local to each part. The three pages of Theorem 6 share one sequence. The leading threshold and the sparse exponent do not depend on the critical-window proof. The first time $`G`$ reaches one, a closed form for $`G(0)`$, the profile for dense batches and optimality of the mixed-order constant 3 remain open.

[General word bounds](../README.md) · [Related work](../../references/README.md) · [Reproduce the checks](../../verification/README.md) · [Repository](../../README.md)
