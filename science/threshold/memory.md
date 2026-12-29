# How much quantum memory must survive the last query?

A processor can use the device now and deliver the states later. It may write down as much classical information as it likes. How many qubits must it also keep?

Suppose $`k/D\to\infty`$, $`Q\sim2.5\sqrt{Dk}`$ and exactly $`D`$ qubits survive. The processor can deliver $`k`$ copies of the column with joint fidelity tending to one, or $`k`$ copies of its conjugate. Request half of each instead and the best joint fidelity tends to **zero**.

[Construction](#2-construction) · [Query lower bound](memory-converse.md) · [Decoder bound](memory-volume.md) · [Crossing and intermediate splits](#which-split-costs-more)

## 1. The memory law

Draw one unknown Haar unitary $`U`$ on $`\mathbb C^D`$ and use it throughout. Set $`v=Ue_0`$. Request the pure target

```math
\xi(v)=v^{\otimes m}\otimes\bar v^{\otimes n},\qquad k=m+n .
```

Conjugation uses the prescribed basis. Allow at most $`Q`$ calls on every branch to $`U`$ or $`U^\dagger`$ with coherent bypass. Allow adaptive measurements, free known operations and unlimited private workspace before a single interruption. Only a classical record and a register of dimension $`M`$ survive. There is no prior entanglement or other correlated system across the interruption. The decoder has no more queries. Its outputs may be entangled. The score is the Haar mean of $`\langle\xi(v),\rho_U\,\xi(v)\rangle`$ for the decoded state $`\rho_U`$, counting every failure. Write $`F`$ for its supremum over allowed processors. Write $`q=\log_2 M`$ for surviving qubits.

Take $`D\to\infty`$, $`k/D\to\infty`$, $`a_D=m/k\to a`$, $`b_D=n/k\to b=1-a`$ and $`Q/\sqrt{Dk}\to C`$ finite. Either group may be empty or sublinear in $`k`$. Define

```math
C_{\min}=2\sqrt{\max(a,b)},\qquad
g(x)=(1+x)\log_2(1+x)-x\log_2 x,\quad g(0)=0 .
```

**Theorem.** For fixed $`C\gt C_{\min}`$ put

```math
x=\sqrt{C^2/4-a},\qquad y=\sqrt{C^2/4-b}.
```

The sharp rate in qubits per dimension is

```math
\boxed{R(a,C)=g\left(\frac{C/2-x}{x+y}\right)
              +g\left(\frac{C/2-y}{x+y}\right).}
```

Specifically,

```math
\limsup q/D\lt R(a,C)\ \Longrightarrow\ F\to0,\qquad
\liminf q/D\gt R(a,C)\ \Longrightarrow\ F\to1 .
```

Thus for every fixed fidelity $`0\lt f\lt 1`$, the minimum surviving memory is $`R(a,C)D+o(D)`$ qubits. Integer rounding has no effect on the leading law. Nothing here assigns a fidelity at the memory boundary. Mean performance can be made uniform in the device. Simulate $`VU`$ and its adjoint by drawing a known independent Haar multiplier $`V`$ and recording it. After decoding, apply $`V^\dagger`$ on direct outputs and $`V^T`$ on conjugate outputs.

For $`C\lt C_{\min}`$ even unrestricted preparation has vanishing fidelity. At $`C=C_{\min}`$ the lower implication holds with the limiting rate from above, which is infinite for $`a=b`$. The query ratio at equality cannot by itself guarantee success. See [the query boundary](#the-query-boundary).

### Examples with the same total count

| $`C`$ | All direct or all conjugate | Three quarters of one kind | Half of each |
|---:|---:|---:|---:|
| 2.01 | 1.805755 | 1.601587 | 1.578709 |
| 2.50 | 0.902410 | 0.994733 | 1.010237 |
| 3.00 | 0.630299 | 0.706559 | 0.721791 |
| 4.00 | 0.380037 | 0.426528 | 0.436615 |

The entries are limiting qubits per dimension. Here **pure** means all direct or all conjugate, and **balanced** means half of each. The relative cost of the pure and balanced tasks reverses between the first two rows. At $`C=2.01`$ and $`q/D\to1.7`$ the balanced task succeeds and the pure tasks fail. The opening example gives the opposite outcome. These are fixed-margin asymptotics. A small margin can require very large dimensions.

### Two identities that explain the answer

Use $`d=D-1`$ and natural logarithms throughout the proof. Write $`G=(\log 2)g`$. For $`s\gt 0`$ set

```math
w(s)=\sqrt{1+2s+(a-b)^2s^2},\qquad
u(s)=\frac{w(s)-1+(a-b)s}{2},\qquad
v_*(s)=\frac{w(s)-1-(a-b)s}{2}.
```

Both occupations $`u,v_*`$ are nonnegative. They satisfy $`u(1+v_*)=as`$ and $`v_*(1+u)=bs`$. Define $`\mathcal H_a(s)=G(u(s))+G(v_*(s))`$. The scaled error $`t=t(a,C)=(x+y)^{-2}`$ obeys

```math
\frac1t+(a-b)^2t=C^2-2,\qquad
R(a,C)=\mathcal H_a(t)/\log 2 .
\qquad\text{(1)}
```

Indeed $`1/t`$ is the larger root of $`z^2-(C^2-2)z+(a-b)^2=0`$ and $`w(t)=C\sqrt t`$. For a pure batch this gives $`C=\sqrt t+1/\sqrt t`$, $`R=g(t)`$. For a balanced target $`t=1/(C^2-2)`$ and $`R=2g((\sqrt{1+2t}-1)/2)`$.

### How the bounds meet

The [paired preparation theorem](README.md#theorem-1-the-full-joint-test-at-every-growing-batch-size) supplies $`N`$ copies of each kind with vanishing joint error when $`\liminf Q/\sqrt{DN}\gt 2`$. Reserve the desired outputs. A joint measurement on the remaining copies estimates a reference ray. The error about that reference determines two occupation counts. Compressing both counts gives the sum of entropies in the theorem.

An arbitrary encoder need never prepare spare copies. Its lower bound has two parts.

1. The [query argument](memory-converse.md) applies the [ordered derivative inequality](derivatives.md) to the whole experiment. A successful branch must cover a set of possible directions of a minimum volume. The signed difference between the direct and conjugate counts enters through the phase of its target amplitude.
2. The [decoder argument](memory-volume.md) bounds the volume covered by any fixed rank-$`M`$ range. This forces the same two entropies, even for entangled output states.

Equations (1)–(4) are on this page, (5)–(15) in the query argument and (16)–(21) in the decoder argument. All three use the same $`k=m+n`$.

## 2. Construction

Choose fixed $`\max(a,b)\lt \alpha\lt C^2/4`$ and prepare $`N=\lfloor\alpha k\rfloor`$ copies of each kind. Set aside the required $`m`$ and $`n`$ outputs and use the $`N-m`$ direct and $`N-n`$ conjugate spares to estimate the ray. Work first with the ideal product. At the end, the trace-distance bound and Jensen’s inequality transfer the bounded score with $`o(1)`$ loss. This avoids multiplying the preparation error by $`k/D`$.

### 2.1. A common chart for both groups

For a reference ray, choose its unit representative as the first basis vector. In the direct basis and the corresponding conjugate basis use the chart

```math
v(z)=(\sqrt{1-|z|^2/k},z/\sqrt k),\qquad z\in\mathbb C^d,\quad |z|^2\lt k .
```

Choosing the first component positive fixes a phase, which changes a product ket only by an overall phase. Squared ray error about the reference is $`|z|^2/k`$. For a block of $`j`$ identical copies, embed its symmetric space into $`d`$ oscillator modes by forgetting the longitudinal occupation. On a region $`|z|^2\le K D`$ with fixed $`K`$, this sends the block uniformly to within $`o(1)`$ in norm of the coherent ket $`|\sqrt{j/k}\,z\rangle`$, with conjugation for a conjugate block. Here $`|z\rangle`$ has number-basis coefficients $`e^{-|z|^2/2} z^h/\sqrt{h!}`$ for multi-indices $`h`$.

This is the local approximation of [Butucea, Guţă and Nussbaum, Theorem 4.1 and the proof following (41)](https://arxiv.org/pdf/1705.03445). In each transverse occupation sector the two kets have the same normalized direction. The squared norm difference is the sum of squared differences of square roots of the probabilities of $`\mathrm{Bin}(j,\rho)`$ and $`\mathrm{Poisson}(j\rho)`$, with $`\rho=|z|^2/k`$. The bound $`3\rho^2`$ for small $`\rho`$ in that proof is uniform in the copy count. At $`j=0`$ both are vacuum. This argument works even for diverging $`D^2/k`$.

In particular, denoting the two-block embedding by $`J`$, we have

```math
J\xi(v(z))\ \simeq\ |\sqrt{a_D}\,z\rangle\otimes|\sqrt{b_D}\,\bar z\rangle
=:\psi_{a_D}(z)
\qquad\text{(2)}
```

with uniform vanishing norm error on these regions. Always use the finite proportions in the kets. Merely replacing them by their limits in (2) could cause a nonvanishing norm error.

### 2.2. Learn the ray by measuring the spares

Use $`\lfloor\eta k\rfloor`$ direct spares with fixed $`0\lt \eta\lt \alpha-a`$ to choose a coarse reference. On $`j`$ direct copies use the measurement with density $`\binom{D+j-1}j |w\rangle\langle w|^{\otimes j}`$ against Haar rays on the symmetric space. Its completeness follows from the symmetric resolution of identity. The squared error has beta parameters $`d,j+1`$. Thus the true chart coordinate satisfies $`|z|^2/D\to1/\eta`$ in probability. The chart has the required radius with probability tending to one for sufficiently large fixed $`K`$.

Let $`L_1=N-m-\lfloor\eta k\rfloor`$, $`L_2=N-n`$, and $`A_i=\sqrt{L_i/k}`$. The remaining spares embed as $`|A_1z\rangle|A_2\bar z\rangle`$ with vanishing error. For each mode pair use quadratures $`X,P`$ with $`[X,P]=i`$ and vacuum variance $`1/2`$. Measure the commuting pair $`X_1+X_2`$, $`P_1-P_2`$. Divide the complex combination of the two readings by $`\sqrt2(A_1+A_2)`$. The resulting vector in the ideal coherent model is

```math
\widehat z=z+Z,\qquad
Z_i\ \text{independent circular complex Gaussians},\qquad
\mathbb E|Z_i|^2=(A_1+A_2)^{-2}.
```

This noise law is consistent with [Cerf and Iblisdir’s phase-conjugated input measurement, after (18)](https://arxiv.org/pdf/quant-ph/0102077). Here it is obtained directly from the means and variances of commuting quadratures on a product Gaussian state.

Report $`v(\widehat z)`$ with an arbitrary fallback if the estimate leaves the coordinate domain. With probability tending to one both squared norms are $`O(D)`$. Taylor expansion on that region gives

```math
\begin{aligned}
\frac{k}{D}(1-|\langle v(z),v(\widehat z)\rangle|^2)
&=\frac{|Z|^2}{D}+O(D/k)
\\
&\longrightarrow\ s=\frac1{(\sqrt{\alpha-a-\eta}+\sqrt{\alpha-b})^2}
\end{aligned}
\qquad\text{(3)}
```

in probability. In fact the inner product is $`1-|Z|^2/(2k)+i\mathrm{Im}\langle z,\widehat z\rangle/k+O(D^2/k^2)`$. Total variation convergence of the measurement laws is sufficient here. No moment convergence with an unbounded scaling is assumed. This construction includes exact balance without dividing by the difference of the spare counts.

### 2.3. Why two occupations determine the memory

For a circular complex Gaussian of variance $`s`$ in one coordinate, the average of $`|\sqrt a\,z\rangle|\sqrt b\,\bar z\rangle`$ projectors is a centered two-mode Gaussian. In the order $`X_1,P_1,X_2,P_2`$, its covariance has diagonal blocks $`(1/2+as)I_2,(1/2+bs)I_2`$ and off-diagonal block $`\sqrt{ab}\,s\,\mathrm{diag}(1,-1)`$. A two-mode squeeze with

```math
\tanh(2\theta)=\frac{2\sqrt{ab}\,s}{1+s},\qquad
c_\theta=\cosh\theta,\quad h_\theta=\sinh\theta
```

changes the annihilation operators to $`c_\theta A-h_\theta B^\dagger`$ and $`c_\theta B-h_\theta A^\dagger`$. Multiplication of the covariance blocks makes the cross block zero and the two diagonal blocks $`(1/2+u(s))I_2,(1/2+v_*(s))I_2`$. Thus the result is a product of thermal states, with eigenvalues $`x^j/(1+x)^{j+1}`$ in a mode of mean occupation $`x`$. The convention is vacuum at $`x=0`$. See [Weedbrook et al., Gaussian Quantum Information, Sections II.B–C](https://arxiv.org/pdf/1110.3234) for these standard Gaussian operations, with quadratures rescaled to our convention.

This computation selects the squeezing parameter. Concentration of the scaled error in (3) suffices for the actual code, even for a non-Gaussian posterior. Recenter the retained target at the reported ray, so its new coordinate $`z'`$ satisfies $`|z'|^2/d\to s`$ in probability. In (2) apply the same squeeze to every mode pair. For fixed $`z'`$ the two expected **total** occupation counts divided by $`d`$ are

```math
\begin{aligned}
&h_\theta^2+(c_\theta\sqrt{a_D}-h_\theta\sqrt{b_D})^2 |z'|^2/d,\\
&h_\theta^2+(c_\theta\sqrt{b_D}-h_\theta\sqrt{a_D})^2 |z'|^2/d .
\end{aligned}
\qquad\text{(4)}
```

They tend to $`u(s),v_*(s)`$, respectively, by the same covariance calculation. The variance of each total is $`O(d+|z'|^2)`$. Indeed each one-mode marginal is a displaced thermal state with thermal mean $`h_\theta^2`$ and displacement $`\mu`$ as in (4). Its number variance is $`h_\theta^2(1+h_\theta^2)+(1+2h_\theta^2)|\mu|^2`$ by expansion of the displaced number operator. Distinct pairs are independent for a fixed coordinate. This estimate is uniform even if most of the displacement lies in one direction.

Keep both totals at most $`H_1=\lceil d(u(s)+\epsilon)\rceil`$ and $`H_2=\lceil d(v_*(s)+\epsilon)\rceil`$ respectively, for any fixed $`\epsilon\gt 0`$. The joint retained weight tends to one by Chebyshev and the union bound, first on the event that $`|z'|^2/d`$ is close to $`s`$, then in mean since the weight is bounded. Pull this cutoff subspace back through the inverse squeeze. Its dimension is at most

```math
\binom{d+H_1}{d}\binom{d+H_2}{d}.
```

For a finite implementation take its image under $`J^\dagger`$ in the actual target space. Since $`J^\dagger`$ contracts distances and $`J^\dagger J=I`$, the distance of the true target to this image tends to zero by (2). Project onto the image, store the successful component isometrically and invert after the interruption. Even assigning zero score on failure gives the expectation of the squared retained weight, tending to one. The oscillator measurements above likewise restrict to valid effects on the finite input spans. For a finite classical record, combine the spare measurements into one measurement on their finite span. Round the reported ray to a finite net of mesh $`D/k`$ in pure-state trace distance. By the triangle inequality this changes the square root of the scaled error in (3) by at most $`\sqrt{D/k}=o(1)`$. Only the rounded ray and a success flag are needed for decoding.

Stirling’s formula gives a sufficient qubit rate $`g(u(s)+\epsilon)+g(v_*(s)+\epsilon)`$. Taking $`\alpha`$ up to $`C^2/4`$, $`\eta`$ down to zero and $`\epsilon`$ down to zero yields the claimed upper bound by continuity. Every strict memory margin permits fixed choices in the correct order. No call at the exact preparation boundary is required.

## The query boundary

The [unequal-batch theorem](unequal.md) gives $`C_{\min}=2\sqrt{\max(a,b)}`$ at $`k/D\to\infty`$. The lower bound here also explains that value directly. Suppose $`C\lt C_{\min}`$, take $`C\lt C_1\lt C_2\lt C_{\min}`$ and carry out the [energy argument](memory-converse.md#4-the-energy-remaining-after-success) with the full output range and $`\chi=1`$. No localization or memory bound is needed. One may pad with bypasses to a positive multiplier less than $`C_1`$. A nonvanishing score would give $`I+J\le(C_2^2-2+o(1))d`$ and $`\sqrt{IJ}\ge(|a-b|-o(1))d`$. But $`I+J\ge2\sqrt{IJ}`$ would require $`C_2^2\ge2+2|a-b|=C_{\min}^2`$.

At $`C=C_{\min}`$ the proof with $`C_2\gt C_{\min}`$ gives the right-limit rate as a necessary lower bound. For $`a\ne b`$ the error parameter tends to $`1/|a-b|`$. For $`a=b`$ it diverges, as does $`\mathcal H_a(t)`$. In particular if $`m/k\to1/2`$, $`Q/\sqrt{Dk}\to\sqrt2`$ and $`q=O(D)`$, fidelity tends to zero. This can happen even on sequences where unrestricted preparation succeeds. Taking fixed multipliers $`C_{\min}\pm1/j`$ first, then increasing $`j`$ sufficiently slowly, gives two sequences approaching the same query ratio with different unrestricted fidelity limits. This does not determine a finite-size critical profile.

For a fixed finite rate $`r=q/D\gt 0`$ in the limit, the leading query coefficient is the infimum of $`C\gt C_{\min}`$ with $`R(a,C)\lt r`$. Indeed $`t(a,C)`$ decreases strictly and $`\mathcal H_a`$ increases strictly by [the entropy integral (19)](memory-volume.md#63-the-exact-volume-exponent), so one may bracket the infimum by fixed margins. If that infimum is $`C_{\min}`$, use the subthreshold result just proved. At $`r=1`$ the coefficients are approximately $`2.386905`$ for a pure batch and $`2.513392`$ for a balanced batch.

## Which split costs more?

Compare the two endpoint splits for $`C\gt 2`$ with the same total $`k`$. Parameterize $`C=\sqrt z+1/\sqrt z`$ for $`0\lt z\lt 1`$. Write $`h=\sqrt{1+z^2}`$ and $`u=((1+z)/h-1)/2`$. In natural units the balanced rate minus the pure rate is

```math
D_0(z)=2G(u)-G(z).
```

It tends to zero as $`z\downarrow0`$. At $`z=1`$, $`u=(\sqrt2-1)/2\lt 1/4`$ and $`G(1/4)\lt \log 2`$ since $`5^5\lt 2^{12}`$. Consequently $`D_0(1)\lt 0`$ because $`G(1)=2\log 2`$. To count its zeros put

```math
L=\log(1+1/z),\quad
E=\log\frac{(1+z+h)^2}{2(1+z)},\quad
W=\frac{(1+z^2)^{3/2}}{1-z}-1 .
```

Since $`\log(1+1/u)=L+E`$ and $`2u'=(1-z)/h^3`$, the sign of $`D_0'`$ is the sign of $`E-WL`$. This last expression decreases strictly from $`\log2`$ to $`-\infty`$. Here are explicit derivative bounds.

- $`E'\le2(1+z)/(2+z)-1/(1+z)\le5/6`$.
- $`W/z\ge1`$ and $`(W/z)'\ge5/2`$. To see the derivative estimate write $`W/z=(1+B(z))/(1-z)`$, where $`B(z)=((1+z^2)^{3/2}-1)/z=(3/2)z\int_0^1\sqrt{1+wz^2}\,dw`$. Thus $`B'\ge3/2`$.
- The function $`zL`$ increases and its derivative $`L-1/(1+z)`$ decreases. For $`z\le1/5`$, $`(WL)'\ge\log6-5/6\gt 5/6`$. For $`z\ge1/5`$, $`(WL)'\ge(5/2)zL\ge(\log6)/2\gt 5/6`$.

Consequently $`D_0`$ increases and then decreases, with exactly one interior zero. Translating back to queries, there is a unique crossing

```math
2.0945016355\lt C_\times\lt 2.0945016356,\qquad C_\times\simeq2.094501636 .
```

Below the crossing, in the common range $`2\lt C\lt C_\times`$, the balanced task takes less memory. Above it the pure task takes less. The [rational calculation](../../verification/memory.py) gives opposite signs at the two stated endpoints.

### An intermediate split can cost more than both

At $`C=2.1`$ and $`q/D\to1.44`$, the same calculation gives the following strict comparisons.

| Direct fraction | Required qubits per dimension | Limiting joint fidelity |
|---:|---:|---:|
| 1 | $`(1.4282297,1.4282298)`$ | 1 |
| 0.9 | $`(1.4461518,1.4461519)`$ | 0 |
| 0.5 | $`(1.4343373,1.4343374)`$ | 1 |

There is a local reason that the memory cost rises when a small second group enters a pure batch. Fix $`C\gt 2`$, take $`a=1-\epsilon`$ and set $`p_0=4/C^2`$. From the formula for $`R`$,

```math
v_*(t)=\kappa\epsilon+O(\epsilon^2),\qquad
\kappa=\frac{p_0}{2(1+\sqrt{1-p_0})}\gt 0.
```

The other occupation stays positive and varies smoothly. Since $`g(z)=z\log_2(1/z)+O(z)`$ near zero,

```math
R(1-\epsilon,C)-R(1,C)
=\kappa\epsilon\log_2(1/\epsilon)+O(\epsilon).
```

This compares limiting rates. It does not predict a subleading cost for a minority fraction tending to zero with $`D`$.

### Discarding outputs and dividing the budget

The [entropy integral (19)](memory-volume.md#63-the-exact-volume-exponent) also checks how the result behaves when the number of requested outputs changes. Set $`P=4a/C^2`$, $`B=4b/C^2`$, the limits of $`4Dm/Q^2`$ and $`4Dn/Q^2`$. Write $`Z=(\sqrt{1-P}+\sqrt{1-B})^2`$. Dividing the argument of the logarithm in (19) by $`l(1-l)`$ absorbs the constant two and gives

```math
R(a,C)=\int_0^1\log_2\left(1+\frac{P/l+B/(1-l)}{Z}\right)\,dl.
```

The integrand increases in each load. Discarding either kind of output at fixed query budget can only decrease the rate.

For finitely many separate preparations on the same device, let $`w_i`$ be the limiting fractions of the queries used with $`\sum_{i} w_i\le1`$. Denote their own loads and denominators by $`P_i,B_i,Z_i`$, all strictly inside the query regime. The combined loads are $`\sum_{i} w_i^2P_i,\sum_{i} w_i^2B_i`$. Concavity of the square root and $`w_i^2\le w_i`$ give $`\sqrt Z\ge\sum_{i} w_i\sqrt{Z_i}`$, padding unused budget by a zero-load component. Put $`\gamma_i=w_i^2Z_i/Z`$ and $`X_i=(P_i/l+B_i/(1-l))/Z_i`$. Then $`\sum_i\gamma_i\le1`$ and

```math
1+\sum_i\gamma_i X_i\le\prod_i(1+X_i).
```

Taking logarithms and integrating shows that the joint rate is at most the sum of the separate rates. The [converse](memory-converse.md) allows fully joint processing.

## Scope

Only the quantum register crossing one interruption is charged. Peak workspace, elementary gates, a decoder with more queries and an extra shared entangled system are outside the result. The [classical-record theorem](classical.md) describes a larger query scale where no qubits have to survive.

[Next, the adaptive converse](memory-converse.md) · [Proof map](README.md) · [Verification](../../verification/README.md) · [Prior work](../../references/README.md#surviving-quantum-memory)
