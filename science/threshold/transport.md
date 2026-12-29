# Part III. Discrete transport at the required speed

## Model and result

There are levels $`0,\ldots,N`$. At each level, known local isometries may split the amplitude into left, right and idle components. An edge step simultaneously rotates disjoint coordinate pairs $`(h,\mathrm{right})`$ and $`(h+1,\mathrm{left})`$ through prescribed angles in $`[0,\arcsin s_h]`$. Local changes of coordinates at each level are free. Take a constant $`0\lt \eta\lt 1/2`$. When $`s_h\ge s`$ for every edge, $`\eta\le s\le1-\eta`$, there is exact deterministic transfer from level $`0`$ to level $`N`$ in

```math
N/s+O_\eta(\sqrt N)
```

steps or fewer. This is optimal to leading order for uniform $`s_h=s`$. The final sections cover small speeds, where additive accuracy matters. This statement concerns the discrete rotation model. A physical query count additionally requires an implementation of each such step.

## 1. One translation

Fix a speed $`0\lt \sigma\lt s`$, and abbreviate $`a=(1+\sigma)/2`$, $`b=(1-\sigma)/2`$. Use a normalized density $`g`$ supported on $`[0,2L]`$. The mass at level $`h`$ at position $`x`$ is

```math
p_h(x)=\int_h^{h+1}g(u-x)\,du .
```

We use $`0\le x\le N+1-2L`$. For a step with $`x+\sigma\le N+1-2L`$, split each site's mass at $`h+b`$ into the integrals to the left and right. Send their nonnegative square roots to its left and right coin components. This is a known local isometry because the masses are predetermined. Edge $`h`$ now has a pair whose full mass is the integral on $`[h+b,h+1+b]`$. Within this interval the initial split is after length $`a`$. Change it to a split after length $`b`$ by a positive rotation. This shifts the cut from $`h+1`$ to $`h+1-\sigma`$. Summing each site's coins after all rotations gives exactly $`p_h(x+\sigma)`$, because every site boundary has shifted by $`-\sigma`$. The two exterior fluxes vanish by the support condition. The nonnegative square roots can then be recombined by known local rotations.

On one such unit interval of positive mass, let $`p`$ be the fraction in its leftmost length $`b`$ and $`q`$ the fraction in its rightmost length $`b`$. The normalized initial and final amplitude pairs are $`(\sqrt{1-q},\sqrt q)`$ and $`(\sqrt p,\sqrt{1-p})`$. Since $`p+q\le1`$, the required rotation angle $`\theta`$ is in $`[0,\pi/2]`$ with

```math
\sin\theta=\sqrt{(1-p)(1-q)}-\sqrt{pq}. \qquad\text{(1)}
```

Empty intervals need no rotation.

## 2. A compact density with uniform speed

If the density on the interval is proportional to $`e^{\lambda u}`$, in coordinates $`0\le u\le1`$, then $`p=(e^{\lambda b}-1)/(e^\lambda-1)`$ and $`q=e^{\lambda a}p`$, with the continuous interpretation at zero. Equation (1) gives

```math
\sin\theta=
\frac{\sinh(\lambda a/2)-\sinh(\lambda b/2)}{\sinh(\lambda/2)}
=\frac{\sinh(\lambda\sigma/4)}{\sinh(\lambda/4)}\le\sigma ,
```

by convexity of $`\sinh`$ on the positive half-line and symmetry.

Now assume $`\sigma\ge\eta/2`$ and choose

```math
M=\frac{4}{\eta}\log\frac{4}{\eta^2},\qquad
g(z)=c_L\exp\left(-\frac{M(z-L)^2}{2L}\right)\mathbf{1}_{[0,2L]}(z),
```

where $`c_L`$ normalizes the integral. On every unit interval inside the support, the density is the exponential of the tangent line to its logarithm at the midpoint multiplied by a factor in $`[e^{-M/(8L)},1]`$. With $`\epsilon=M/(8L)`$, each of $`p,q,1-p,1-q`$ differs by a factor in $`[e^{-\epsilon},e^\epsilon]`$ from its value for that exponential. Substitution in (1) gives

```math
\sin\theta\le\sigma+2(e^\epsilon-1)\le\sigma+M/L
```

for all sufficiently large $`L`$.

For a unit interval crossing the left support boundary, the positive part of the density has logarithmic slope at least $`M/2`$ for $`L\ge2`$. Translate the initial length $`1-b`$ of the interval to the right by $`b`$. Every positive value increases by a factor at least $`e^{Mb/2}`$, and zero values cause no difficulty. Thus $`1-q\le e^{-Mb/2}\le\eta^2/4\le\sigma^2`$, using $`b\ge\eta/2`$. By (1), $`\sin\theta\le\sqrt{1-q}\le\sigma`$. At the right boundary the same argument uses $`1-p`$. This proves the bound even for the first and last occupied sites, with no discarded tails.

## 3. Total cost and optimality

Take $`L=\lfloor\sqrt N\rfloor`$, $`X=N+1-2L`$, $`t=\lceil X/(s-M/L)\rceil`$, $`\sigma=X/t`$. For all sufficiently large $`N`$, $`\eta/2\le\sigma\le s-M/L`$. Exactly $`t`$ translations take the packet from $`x=0`$ to $`X`$. By Section 2 every required angle is admissible. The initial packet lives on the first $`2L`$ sites, and the terminal packet on the last $`2L`$. A sequence of at most $`2L-1`$ individual Givens rotations prepares or collapses either endpoint, with each angle at most $`\pi/2`$. Each such rotation costs at most $`\lceil\pi/(2\arcsin\eta)\rceil`$ steps by repeating a smaller angle on the chosen pair. This proves the claimed total bound. Bounded $`N`$ can be handled by successive full transfers and an enlarged constant.

For the reverse inequality within this model, assign cost $`d_0=0`$, $`d_{h+1}-d_h=1/s_h`$. A two-coordinate rotation by $`\theta`$ changes the mass in the second coordinate by at most $`|\sin\theta|`$ times the total mass in that pair, because the two rank-one coordinate projections before and after rotation differ by an operator of norm $`|\sin\theta|`$. Thus the expectation of $`d`$ increases by at most one in a step, summing over disjoint pairs. Any exact transfer needs at least $`\sum_{h=0}^{N-1}1/s_h`$ steps. If the terminal mass at $`N`$ tends to one, the lower bound retains a factor $`1-o(1)`$.

In particular, if $`s_h=s(h/N)+o(1)`$ uniformly for continuous $`s:[0,1]\to[\eta,1-\eta]`$, the exact transfer cost divided by $`N`$ tends to $`\int_0^1du/s(u)`$. For the upper bound partition the chain into a fixed number of consecutive blocks, use each block's minimum speed and concatenate exact transfers. Refine the partition after the large-$`N`$ limit. The expectation bound gives the reverse inequality.

## 4. Small speeds with additive accuracy

For $`\sigma\to0`$ there is a different compact density allowing

```math
\sin\theta\le\sigma\left[1+C(\sigma^2+L^{-2})\right] \qquad\text{(2)}
```

uniformly over the position and all edges. Define $`f(u)=u^6`$ on $`[0,1/2]`$, $`f(u)=1/16-(3/16)(1-u)^2`$ on $`[1/2,1]`$. Reflect about 1 and extend by zero. This function is continuously differentiable with Lipschitz derivative. Set $`g(z)=f(z/L)/(L\int f)`$.

For $`l=(1+\delta)/2`$, $`r=(1-\delta)/2`$ and sufficiently small $`|\delta|`$, the key inequality is

```math
\left(\frac1l\int_{z-l}^z g\right)
\left(\frac1r\int_z^{z+r}g\right)
\ge \left[1-C_0(\delta^2+L^{-2})\right]g(z)^2 . \qquad\text{(3)}
```

Where the two integrals touch the central part of the density, $`f(z/L)`$ is bounded below by an absolute positive constant for large $`L`$. Taylor expansion of the two averages, omitting the common normalization, gives $`f(z/L)-l f'(z/L)/(2L)+O(L^{-2})`$ and $`f(z/L)+r f'(z/L)/(2L)+O(L^{-2})`$. The product differs from $`f(z/L)^2`$ by $`O(|\delta|/L+L^{-2})`$, which suffices.

For the two tails it suffices by reflection and scaling to treat $`u_+^6`$ at a point $`y\gt 0`$ with interval lengths $`1+\delta,1-\delta`$. Divide the product of the two averages by $`y^{12}`$ and call the quotient $`B_\delta(y)`$. At equal lengths and $`y\ge1`$, expansion gives

```math
B_0(y)=1+y^{-2}+y^{-4}-5y^{-6}/7+3y^{-8}/7-y^{-10}/7+y^{-12}/49
\ge1+y^{-2}.
```

For $`0\lt y\le1`$, $`B_0(y)=((1+y)^7-y^7)/(49y^5)\ge127/49`$, since the numerator divided by $`y^5`$ decreases there by binomial expansion. For $`0\lt y\le2`$, shortening both intervals to the smaller length gives

```math
B_\delta(y)\ge\frac{1-|\delta|}{1+|\delta|}B_0\left(\frac y{1-|\delta|}\right)\ge1
```

for all sufficiently small $`|\delta|`$, by the strict surplus just proved. For $`y\ge2`$ the two normalized averages have the integral forms $`\int_0^1(1-(1+\delta)t/y)^6dt`$ and $`\int_0^1(1+(1-\delta)t/y)^6dt`$. Their product has derivative in $`\delta`$ bounded by $`C_2/y`$. Hence

```math
B_\delta(y)\ge1+y^{-2}-C_2|\delta|/y\ge1-C_2^2\delta^2/4 .
```

This proves (3).

In a unit interval with left endpoint $`v`$, move the cut continuously from $`a`$ to $`b`$, writing $`u`$ for its position relative to $`v`$. Where the density is positive the absolute angular derivative is

```math
\frac{g(v+u)}{2\sqrt{\int_v^{v+u}g\;\int_{v+u}^{v+1}g}}
\le \frac{1+O(\sigma^2+L^{-2})}{2\sqrt{u(1-u)}} \qquad\text{(4)}
```

by (3), because $`|2u-1|\le\sigma`$. The angle is continuous at any support boundary and constant where the density vanishes. The integral of $`1/(2\sqrt{u(1-u)})`$ from $`b`$ to $`a`$ equals $`\arcsin\sigma`$. Thus $`\theta\le(1+O(\sigma^2+L^{-2}))\arcsin\sigma`$, giving (2).

## 5. A refinement eliminating the cubic angular error

For the same sixth-power density there exist absolute constants $`\sigma_0\gt 0,C_5,L_0`$ such that for all $`0\lt \sigma\le\sigma_0`$ and $`L\ge L_0`$ every required angle in Section 1 satisfies

```math
\theta\le (1+C_5/L^2)\arcsin\sigma . \qquad\text{(5)}
```

An angle in this inequality is the actual rotation of the two nonnegative amplitudes.

On an interval touching the central part of the density, the logarithm of $`g`$ has Lipschitz derivative of order $`O(L^{-2})`$ there. Indeed on the corresponding scaled interval, $`f`$ is bounded below and has Lipschitz derivative. Relative to the exponential of the tangent line of $`\log g`$ at the midpoint, both the density and every nonempty subintegral differ by a factor $`1+O(L^{-2})`$. The absolute angular derivative in (4) is therefore bounded by $`1+O(L^{-2})`$ times that of this exponential. Integrate from $`b`$ to $`a`$ and use the exact exponential calculation from Section 2.

It remains to treat a pure sixth-power tail, reflected if needed, with the density proportional to $`u_+^6`$. Write $`z`$ for the midpoint of the unit interval. On bounded $`z\le Z`$, where $`Z`$ is any fixed sufficiently large constant, the shorter-interval comparison of Section 4 gives $`B_\delta(y)\ge1`$ for sufficiently small $`|\delta|`$, uniformly over all cuts where the density is positive. Indeed the rescaled point $`y`$ is at most $`2Z+1`$, so the strict surplus of $`B_0`$ is uniformly positive there and on a slightly larger interval. Thus the angular derivative is bounded by the constant-density derivative.

For $`z\gt Z`$ set $`r=1/z`$. In unit coordinates $`0\le u\le1`$ the density is proportional to $`h_r(u)=(1+r(u-1/2))^6`$. Let

```math
H(r,u)=\frac{h_r(u)}
{\sqrt{\left(u^{-1}\int_0^u h_r\right)
\left((1-u)^{-1}\int_u^1 h_r\right)}}.
```

The angular derivative is $`H(r,u)/(2\sqrt{u(1-u)})`$. The function $`H`$ is real analytic near $`(0,1/2)`$ and $`H(-r,u)=H(r,1-u)`$. Thus

```math
\tfrac12[H(r,u)+H(r,1-u)]=1+r^2 E(r,u)
```

for a continuous $`E`$ near that point. At $`u=1/2`$, the expression on the left is $`B_0(2/r)^{-1/2}=1-r^2/8+O(r^4)`$ as $`r\downarrow0`$. Hence $`E(0,1/2)=-1/8`$, and the paired average is at most one whenever $`|r|`$ and $`|u-1/2|`$ are sufficiently small. Choose $`Z`$ large enough and then $`\sigma_0`$ small enough for the two ranges of $`z`$. The integration interval $`[b,a]`$ and the factor $`1/(2\sqrt{u(1-u)})`$ are symmetric under $`u\mapsto1-u`$. Integrating the paired inequality proves $`\theta\le\arcsin\sigma`$ for pure tails. This proves (5) in all cases.

## 6. Two-query radial propagation

Suppose one discrete step costs two queries and its available speed on the edge from $`h`$ to $`h+1`$ is

```math
s_h=\frac{2\sqrt{(h+1)(D+h-1)}}{D+2h}.
```

These are the harmonic coupling speeds at equal occupations in [Part II](harmonics.md). Put $`\rho(t)=\sqrt{t(D+t-2)}`$. Then $`s_h=1/\rho'(h+1)`$ and $`\rho'`$ decreases. For integers $`k\ge n`$ with $`n`$ sufficiently large and $`k=o(D)`$, the cost $`Q`$ of exact deterministic transfer from level $`n`$ to level $`k`$ satisfies

```math
\frac Q{\sqrt D}\le\frac{2(\rho(k)-\rho(n))}{\sqrt D}
+O\left(n^{-1/6}+\frac{\log(k+1)}{\sqrt D}\right). \qquad\text{(6)}
```

Split the interval into successive segments $`[N,M]`$ with $`N=n,2n,4n,\ldots\lt k`$ and $`M=\min(2N,k)`$. Leave all lower levels unchanged. Take $`L=\lfloor N^{1/3}\rfloor`$. If $`M-N\lt 2L`$, sequential rotations suffice with $`O(L\sqrt{D/N})`$ queries since $`s_h`$ is at least a constant times $`\sqrt{N/D}`$ throughout. Otherwise use Section 1 on local coordinates starting at $`N`$, with the density of Section 4. At position $`x`$ take step length

```math
\sigma(x)=\frac{1}{(1+C_5/L^2)\rho'(N+x)}
```

on the segment, shortening the terminal step to stop at $`x=M-N+1-2L`$. All active edges have $`h+1\ge N+x`$. By convexity of $`\arcsin`$ and (5), every angle is admissible. Since the maximal speed tends to zero, $`\sigma\le\sigma_0`$ eventually. The number of full steps is $`(1+C_5/L^2)`$ times a left-endpoint sum of $`\rho'(N+x)`$, with excess over the corresponding integral before multiplication bounded by $`\max_x\sigma(x)\rho'(N)=O(1)`$ as $`M\le2N`$. The interior therefore costs at most $`2(1+C_5/L^2)(\rho(M)-\rho(N))+O(1)`$ queries. The endpoint preparations cost $`O(L\sqrt{D/N})`$ queries. After division by $`\sqrt D`$ the two excess costs from $`L^{-2}`$ and the endpoints are respectively $`O(\sqrt N/L^2)`$ and $`O(L/\sqrt N)`$, both $`O(N^{-1/6})`$. Summing these over the doubling sequence costs $`O(n^{-1/6})`$. The main terms telescope and the rounding errors cost $`O(\log(k+1)/\sqrt D)`$. This proves (6).

For clarity, the radial cutoff needed for an output of $`k`$ copies is typically below $`k`$. Suppose the harmonic decomposition uses weights on $`0\le p\le k`$ satisfying

```math
\mathbb E[p(p+D-1)]=k(D-1),\qquad
\mathop{\mathrm{Var}}[p(p+D-1)]=k^2(D-1).
```

Take $`k\to\infty`$, $`k=o(D)`$, set $`\beta=(D/k)^{1/4}`$ and retain the levels $`n\le p\le k`$ with

```math
p(p+D-1)\le k(D-1)+\beta k\sqrt D.
```

For each fixed $`n`$ these levels have weight tending to one by Chebyshev's inequality. On every retained level $`2\rho(p)/\sqrt D\le2\sqrt k+O(\beta\sqrt{k/D})=2\sqrt k+o(1)`$. The time required after a fixed initial stage reaching $`n`$ is therefore at most $`2\sqrt k-2\sqrt n+O(n^{-1/6})+o(1)`$ in normalized query units. If the physical implementation uses a common pair of query directions and allows coherent bypass, one can label each retained destination in superposition and pad its own exact transport schedule to the longest one. This is an achievability estimate only.

[Threshold theorems and proof map](README.md) · [General word bounds](../README.md) · [Verification](../../verification/README.md)
