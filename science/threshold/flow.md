# Part VII. Continuous mass flow and its realization

We first translate the chain of [Part IV](chain.md) into a flow of probabilities. Two different uses of the same harmonic rotations then suffice. Interpolating an exact transfer schedule gives a bound for continuous propagation. Compressing the rotation on each edge realizes a prescribed finite-chain control with vanishing error.

## 1. Currents and amplitudes

For levels $`0`$ through $`k`$ consider nonnegative absolutely continuous masses $`p_h`$ summing to one and currents $`J_h`$ from $`h`$ to $`h+1`$. Adopt

```math
\begin{aligned}
\dot p_h &= J_{h-1}-J_h, & J_{-1}&=J_k=0,\\
|J_h| &\le 2\sqrt{h+1}\sqrt{R_h L_{h+1}}, & R_h+L_h &\le p_h,\quad R_h,L_h\ge0 .
\end{aligned}\qquad\text{(1)}
```

Here $`R_h,L_h`$ are measurable allocations of mass. These are second-order cone constraints and allow signed currents.

Any signed trajectory from [Part IV](chain.md) (11) gives feasible masses by squaring its coordinates. Use $`R_h=a_h^2p_h`$, $`L_h=b_h^2p_h`$ and absorb amplitude signs in the currents. Conversely, choose real measurable $`u_h,v_h`$ with $`u_h^2+v_h^2\le1`$ and

```math
J_h=2\sqrt{h+1}\,u_hv_{h+1}\sqrt{p_hp_{h+1}}.
```

For positive mass one may set $`v_h=\sqrt{L_h/p_h}`$ and solve for $`u_h`$ on the right edge, taking zero when the denominator vanishes. The bound on $`J_h`$ ensures $`|u_h|\le\sqrt{R_h/p_h}`$. At zero mass set both controls to zero. Each amplitude $`w_h=\sqrt{p_h}`$ is Lipschitz, since $`|\dot p_h|\le C_k\sqrt{p_h}`$ bounds the derivatives of $`\sqrt{p_h+\epsilon}`$ uniformly. Where $`w_h=0`$ its derivative is zero almost everywhere. Therefore $`\dot w=B w`$ almost everywhere, with real skew matrix $`B`$ given by

```math
B_{h+1,h}=-B_{h,h+1}=\sqrt{h+1}\,u_hv_{h+1}
```

and otherwise zero. Approximate the control pairs in $`L^1`$ by bounded step functions taking values in the same unit disk, for example by averaging on intervals. The resulting evolution converges uniformly by integrating the perturbation of skew generators, whose propagators have norm one.

## 2. Transfer between two levels

For any integers $`k\ge n`$ with $`n`$ sufficiently large, a continuous control can transfer unit mass from $`n`$ to $`k`$ in time at most

```math
2(\sqrt k-\sqrt n)+C n^{-1/6}. \qquad\text{(2)}
```

It can keep levels below $`n`$ fixed. By homogeneity the same time suffices for any mass at $`n`$ with no mass above it.

To prove (2), fix the two integers and introduce an auxiliary dimension $`D`$. Use the exact schedule of [Part III](transport.md) (6). Interpolate every simultaneous rotation step in time

```math
\tau_D=\max_{0\le h\lt k}\frac{\arcsin s_h}{\sqrt{h+1}}
=\frac{2}{\sqrt D}+O_k(D^{-3/2}),
```

where $`s_h`$ is the harmonic transfer sine of [Part II](harmonics.md). The speed across edge $`h`$ is at most $`\sqrt{h+1}`$. At a shared level the two active coordinates are orthogonal, and all local changes preserve mass. Thus the interpolation satisfies (1) by the current bound of [Part IV](chain.md). The schedule has $`Q/2`$ steps and does not touch the lower levels. Writing $`\rho(t)=\sqrt{t(D+t-2)}`$ as in [Part III](transport.md) gives

```math
\frac{Q\tau_D}{2}\le
\frac{2(\rho(k)-\rho(n))}{\sqrt D}
+O(n^{-1/6})+o_{n,k}(1).
```

The constant in $`O(n^{-1/6})`$ is absolute by the sum over doubling segments in [Part III](transport.md). The leading term tends to $`2(\sqrt k-\sqrt n)`$. Choose $`C`$ larger than that absolute constant, take a sufficiently large finite $`D`$ for the given pair and idle for any spare time. This proves (2) without interchanging limits in $`k`$ and $`D`$.

## 3. Physical realization at fixed chain length

Use the harmonic levels $`\phi_{h,h}`$ of [Part II](harmonics.md). For fixed $`k`$ we can realize any trajectory of (1) from level zero to vanishing error at normalized time $`Q/\sqrt D\to T`$. Use the step controls of Section 1, setting $`u_k=v_0=0`$ to idle the outer endpoints on their unused edges.

On a constant-control interval encode each count with a known coin by the isometry

```math
W|h\rangle=|h\rangle\big(u_h|R\rangle+v_h|L\rangle+
\sqrt{1-u_h^2-v_h^2}\,|0\rangle\big).
```

Let $`G`$ be the skew generator rotating the disjoint pairs $`|h,R\rangle,|h+1,L\rangle`$ at speed $`\sqrt{h+1}`$ for $`h\lt k`$. Then $`W^\dagger G W=B`$. Use one adjoint and one forward call to perform the maximal rotations in [Part II](harmonics.md). A pair takes time $`s=2/\sqrt D`$ and the edge angles are $`s\sqrt{h+1}+O_k(D^{-3/2})`$. Decode and mark return to the input coin space. In operator norm on the known coordinates the successful block is

```math
W^\dagger e^{sG}W+O_k(D^{-3/2})=e^{sB}+O_k(1/D).
```

Failures stop and produce a default output. We use the unnormalized successful block. Telescoping the contractions over $`O_T(\sqrt D)`$ pairs gives vanishing total error. For each fixed piecewise constant approximation round interval lengths down to whole pairs. If necessary shorten the last intervals to fit $`Q`$ and idle any remaining calls. The time lost tends to zero. Taking finer controls after the dimension limit proves the claim.

## 4. Consequence for the limiting continuous profile

Here $`A_k(T)=V_k(T)`$ and $`a(t)=G(t)`$ in the notation of [Part V](profile.md). Write $`A_k(T)`$ for the supremum of $`p_k(T)`$ under (1) from $`p_0(0)=1`$. It is nondecreasing by idling. It is also 1-Lipschitz independently of $`k`$. Indeed, during a first interval of duration $`s\le\pi/2`$, the bound $`|J_0|\le2\sqrt{p_0(1-p_0)}`$ implies $`p_0(s)\ge\cos^2 s`$ by separation of variables with continuous endpoint limits. For the rest of a trajectory propagate its skew controls from $`e_0`$ instead of $`w(s)`$. Signed amplitudes still give admissible masses by squaring, with the signs absorbed into the currents. The propagator preserves inner products. The difference of the final two probabilities on any one coordinate is at most $`\sqrt{1-|\langle w(s),e_0\rangle|^2}\le\sin s`$, by the norm of the difference of the two rank-one projectors. This proves the asserted Lipschitz bound, also for larger intervals by subdivision.

For fixed real $`t`$ put $`a_k(t)=A_k(2\sqrt k+t)`$ once the argument is nonnegative. By (2) and freezing all lower levels,

```math
a_k(t+C_1 n^{-1/6})\ge a_n(t)\quad(k\ge n)
```

for an absolute $`C_1`$ and sufficiently large $`n`$. Thus $`a_k(t)\ge a_n(t)-C_1n^{-1/6}`$ by the uniform Lipschitz property. Taking a lower limit in $`k`$ and then an upper limit in $`n`$ proves existence of the limit $`a(t)`$. Convergence is uniform on compact intervals by the same Lipschitz bound. [Part V](profile.md) combines this continuous profile with the sharper harmonic transport of [Part III](transport.md) to identify the physical optimum.

[Threshold theorems and proof map](README.md) · [General word bounds](../README.md) · [Verification](../../verification/README.md)
