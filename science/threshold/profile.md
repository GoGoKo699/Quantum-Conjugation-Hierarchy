# Part V. The critical profile and a quantitative lower bound

## Identification of the physical curve

With the edge indexed by its right endpoint as in [Part IV](chain.md), let $`V_k(T)`$ be the value defined after (11) there. Equivalently, maximize $`p_k(T)`$ with $`p_h(0)=\mathbf{1}_{\{h=0\}}`$, nonnegative masses and the flow constraints (1) of [Part VII](flow.md). The current $`j_{h+1}`$ in Part IV is $`J_h`$ in Part VII, which labels the same edge by its left endpoint. Squaring amplitudes and taking square roots of masses give the two directions of the equivalence. The conditions $`|J_h|\le2\sqrt{h+1}\sqrt{R_h L_{h+1}}`$ are convex constraints on the masses, currents and allocations. This gives a one-dimensional chain with time-dependent controls independent of the device dimension.

For fixed $`k`$ the upper bound follows from [Part IV](chain.md) (12). For the lower bound, use Section 3 of [Part VII](flow.md) and project on the last harmonic level. Its probability approaches the chosen control's final mass, with all failures charged. To decode, use the multiplicity vector in [Part II](harmonics.md) for $`r=k,d=0,p=k`$. The full target has $`\Pr(p=k)\to1`$. Indeed $`p(p+D-1)\le k(k+D-1)`$ and its mean is $`k(D-1)`$, so the probability of dropping from the top is at most $`k^2/(D+2k-2)`$. Thus decoding the top component gives conditional overlap tending to one with the paired product. Taking the supremum proves the matching lower bound for both tests.

### Convergence and finite-chain bounds

Set $`g_n(t)=V_n(2\sqrt n+t)`$ when the argument is nonnegative. The exact continuum transport of [Part VII](flow.md), Sections 2 and 4, gives $`G(t)=\lim_n g_n(t)`$, nondecreasing and 1-Lipschitz, with

```math
G(t)\ge g_n(t)-C_0n^{-1/6}.
```

Here and below $`n`$ is sufficiently large for the fixed $`t`$. An upper error bound follows by an independent propagation estimate. Use the real skew generator of (11) on levels $`0`$ through $`m`$ and conjugate by increasing diagonal weights with log increments $`w_h=\mathop{\mathrm{arsinh}}(\lambda/\sqrt h)`$. Its symmetric part has off-diagonal entries of modulus at most $`\lambda a_{h-1} b_h`$. By $`2|ab|\le |a|^2+|b|^2`$ and the allocation constraints, its norm is at most $`\lambda`$. The weighted propagator over duration $`s`$ has norm at most $`e^{\lambda s}`$ by differentiating its squared norm.

Stop any trajectory to $`m\gt n`$ at time $`2\sqrt n+t+d`$, $`d\gt 0`$, assuming $`m`$ large enough. The norm at levels $`\ge n`$ is at most $`\sqrt{g_n(t+d)}`$, since pooling the tail gives an admissible flow on the shorter chain. The remaining time is $`2(\sqrt m-\sqrt n)-d`$. Starting below $`n`$, the amplitude that can reach $`m`$ in this time is bounded by

```math
\exp\left(\lambda[2(\sqrt m-\sqrt n)-d]-
\sum_{h=n}^{m}\mathop{\mathrm{arsinh}}(\lambda/\sqrt h)\right)
\le \exp\left(-\lambda d+\frac{\lambda^3}{2\sqrt n}\right).
```

Indeed $`\mathop{\mathrm{arsinh}} u\ge u-u^3/6`$ for $`u\ge0`$, $`\sum_{h=n}^m h^{-1/2}\ge 2(\sqrt m-\sqrt n)`$ and $`\sum_{h=n}^\infty h^{-3/2}\le3/\sqrt n`$. The actual state evolves linearly once its controls have been chosen, so the two initial pieces can be bounded separately. Let $`m\to\infty`$. We get

```math
\sqrt{G(t)}\le \sqrt{g_n(t+d)}
+\exp\left(-\lambda d+\lambda^3/(2\sqrt n)\right).
```

For example $`\lambda=n^{1/6}`$ and $`d=(1+\log n)n^{-1/6}`$ give $`G(t)\le g_n(t)+O((1+\log n)n^{-1/6})`$. This provides a converging prescription through finite chains. For each fixed chain the control problem can also be approximated by finite menus of piecewise-constant controls. To obtain a uniform approximation, on each short interval of length $`s`$ replace its generator by its time average, with $`O_n(s^2)`$ error in the propagator by the iterated integral expansion. That average is in the compact convex hull of the generator set. A finite convex combination can be executed for the proportional subintervals with the same first-order accuracy. A sufficiently fine finite net of controls and proportions then suffices on this fixed mesh.

Applying the same weight bound directly from 0 to $`m`$, with $`\lambda=1`$ and $`\sum_{h=1}^m h^{-1/2}\ge2\sqrt m-2`$, gives $`G(t)\le e^{2(t+5/2)}`$. Thus $`G(t)\to0`$ on the left. It is positive for every finite $`t`$. Indeed, take a fixed large $`n`$ with $`2\sqrt n+t-C_0 n^{-1/6}\gt 0`$. A sequence of $`n`$ positive small rotations in that time gives positive mass at $`n`$, and [Part VII](flow.md) sends all of that mass to $`m`$ within the remaining time. For sufficiently large $`t`$ a fixed such $`n`$ can instead be reached with probability one by sequential full rotations, proving $`G(t)=1`$ there.

### Physical upper bound for the critical window

Let $`k=o(\sqrt D)`$ diverge and $`Q/\sqrt D=2\sqrt k+t+o(1)`$. In [Part IV](chain.md), $`N=Q+2k+2`$ and $`\Delta=D-2N`$. The random number of stays in the product test has mean at most $`2kN/D=o(\sqrt k)`$. Take $`b=k-\lfloor\epsilon_D\sqrt k\rfloor`$ with $`\epsilon_D\downarrow0`$ sufficiently slowly that $`2kN/D=o(\epsilon_D\sqrt k)`$ and $`\epsilon_D\sqrt k\to\infty`$. Equation (6) of that part and Markov's inequality give

```math
\sqrt{F^\star}\le\sqrt{V_b(Q\tau_b)}+o(1),\qquad
\tau_b=b^{-1/2}\arcsin\sqrt{b/\Delta}.
```

This uses precisely the interpolation of [Part IV](chain.md), Section 6, with levels at and above $`b`$ pooled. Since $`Q\tau_b=2\sqrt b+t+O(k/\sqrt D)+o(1)=2\sqrt b+t+o(1)`$, the uniform Lipschitz estimate proves the upper bound $`G(t)`$. [Part IX](window.md) extends it to $`k=o(D^{2/3})`$ by cancelling the first-order error in the progress estimate.

### Physical lower bound

Fix $`n`$ large and $`d\gt C_1 n^{-1/6}`$, where $`C_1`$ bounds the additive cost in [Part III](transport.md) (6). First use the finite harmonic construction for time $`2\sqrt n+t-d`$ to place squared amplitude approaching $`g_n(t-d)`$ at harmonic level $`n`$. Project on this level, counting other outcomes as failures. Conditional on it the state is exactly $`\phi_{n,n}`$, since each returned coin block preserves the specified one-dimensional direction in each label.

Use the retained set of levels in [Part III](transport.md), Section 6. Its weight tends to one. The coherent continuation of [Part II](harmonics.md) from level $`n`$ to each retained $`p`$ costs at most $`[2\sqrt k-2\sqrt n+C_1 n^{-1/6}+o(1)]\sqrt D`$ calls. Thus it fits the remaining budget and gives conditional fidelity tending to one with the entire paired product. Take the dimension limit first, then $`n\to\infty`$ with $`d\downarrow0`$. This proves the claimed lower bound. The lower argument itself works for all $`k=o(D)`$.

### What can be said at the center and on the left tail?

A single initial rotation improves the success probability at the center over the value one-half from a Poisson distribution. Write $`\Phi`$ and $`\varphi`$ for the standard normal distribution function and density. Then for $`0\le a\le\pi/2`$,

```math
G(t)\ \ge\ \Phi(t-a)+
\big[\sin(2a)+(a-t)\sin^2a\big]\varphi(a-t).
```

In particular $`G(t)\ge\Phi(t)`$, and at $`t=0`$ the choice $`a=3/5`$ gives $`G(0)\ge 0.6485748`$. The [center certificate](../../verification/threshold.py) verifies the decimal lower bound by rational interval estimates for the standard functions.

To prove it, begin with an isolated rotation through $`a`$ on the first edge at unit speed. On the infinite chain then take the skew controls $`u_h=\sqrt h/2`$ of [Part IV](chain.md) (11) from equal allocations. For elapsed time $`2z`$ from this rotation the signed amplitudes are

```math
r_h(z)=e^{-z^2/2}\frac{z^h}{\sqrt{h!}}
\left(\cos a+\sin a\frac{h-z^2}{z}\right).
```

At zero use the continuous limit. The formula follows by differentiating the coherent amplitudes $`e^{-z^2/2}z^h/\sqrt{h!}`$, which solve the same linear evolution with vacuum initial condition. Their derivative solves it with initial condition $`e_1`$. The displayed vector has norm one by the first two centered moments of the Poisson law. Squaring gives allowed currents. Pool all levels at and above $`n`$ into the last level of a finite chain. The last incoming mass allocation need only include the old allocation on level $`n`$, so the finite chain is feasible. No infinite-dimensional gate is required.

At $`z=\sqrt n+(t-a)/2`$ the tail mass equals the expectation of $`(\cos a+\sin a\,Z)^2`$ on $`Z\ge(n-z^2)/z`$, where $`Z=(X-z^2)/z`$ for $`X`$ Poisson of mean $`z^2`$. The threshold tends to $`a-t`$. The central limit theorem applies, and the standardized fourth moments $`3+1/z^2`$ give uniform integrability. The normal integral gives the bound.

In fact $`\log G(t)\sim-t^2/2`$ as $`t\to-\infty`$. For the upper bound use the weights of the finite-chain comparison from 0 to $`m`$ with any fixed $`\lambda\gt 0`$. The decreasing-integrand comparison in [Part IV](chain.md) gives

```math
\sum_{h=1}^m\mathop{\mathrm{arsinh}}(\lambda/\sqrt h)
\ge m I(\lambda/\sqrt m)-I(\lambda)
=2\lambda\sqrt m-\lambda^2-I(\lambda)+o(1).
```

Let $`m\to\infty`$ first. Then $`\log G(t)\le2[\lambda t+\lambda^2+I(\lambda)]`$. Take $`\lambda=-t/2`$ and use $`I(\lambda)=O(1+\log(1+\lambda))`$. The lower bound follows from $`G(t)\ge\Phi(t)`$.

[Threshold theorems and proof map](README.md) · [General word bounds](../README.md) · [Verification](../../verification/README.md)
