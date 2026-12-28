# Joint fidelity beyond the dimension

A large batch can be prepared by estimating reference directions and evolving the residual fluctuations. For the converse, exposing all but one direction of the shared unitary leaves a parameter whose polynomial span can be counted.

All logarithms are natural.

Fix the length $`j`$, write $`F^\star(D,k,Q)`$ for the optimal expected joint squared fidelity in the [repeated Haar model](README.md), and assume $`k\ge D\ge 2j`$. Put

```math
H=\frac{(D+Q)^2}{Dk}.
```

For positive constants depending at most on the fixed length,

```math
\min\{1/2,(c_j H)^{D-1}\}\le F^\star(D,k,Q)
\le \min\{1,(C_j H)^{s}\}.\qquad\text{(1)}
```

One may take $`s=D-1`$ at $`j=1`$, and $`s=D-2j+5/2`$ at $`j\ge2`$. The proof gives a better word-dependent $`s`$ for some words. In particular $`s=D-j+1/2`$ for $`j\ge2`$ whenever every transition between letters is of the same type, covering constant signs and strictly alternating signs. For a simpler proof at all $`j`$ one may take $`s=\min(D-j,D-2j+2)`$.

Thus if $`D\to\infty`$, $`k/D\to\infty`$ and $`Q=o(\sqrt{Dk})`$, then uniformly, even for arbitrarily fast growth of $`k`$,

```math
-\log F^\star=(1+o(1))D\log\frac{Dk}{(D+Q)^2}.
```

For $`k\ge D`$ and $`Q\le c\sqrt{Dk}`$, where $`c`$ is a sufficiently small absolute constant, the [exponential bound](exponential.md) together with (1) gives

```math
-\log F^\star=\Theta_j\!\left(D\log\left(1+\frac{Dk}{(D+Q)^2}\right)\right)
```

as $`D`$ grows. Indeed (1) handles small $`H`$, and the exponential bound handles $`H`$ bounded below. These are logarithmic statements. Section 5 explains a genuine obstruction to an exact exponent $`D-1`$ uniform over all words.

## 1. A symmetric cloner turns an available batch into joint overlap

Write $`d_t=\dim\mathrm{Sym}^t(\mathbb C^D)=\binom{D+t-1}{D-1}`$ and $`S_t`$ for the symmetric projector. For $`0\le L\le k`$, the channel on symmetric inputs

```math
X\longmapsto (d_L/d_k)S_k(X\otimes I^{\otimes (k-L)})S_k
```

is completely positive and trace preserving. Indeed the partial trace of $`S_k`$ is $`(d_k/d_L)S_L`$ by averaging the identity $`S_k=d_k\int P_z^{\otimes k}\,dz`$ over Haar rays. This identity follows directly by Gaussian moments. First project the available input onto the symmetric sector, replacing any rejected branch by an arbitrary symmetric state. This channel preserves or increases the original joint overlap. The cloner then multiplies it exactly by $`d_L/d_k`$, since $`S_ky^{\otimes k}=y^{\otimes k}`$. The construction is draw-independent and uses no additional oracle calls.

Take $`B=B_j\ge1`$ so that $`L\ge D`$ outputs of joint fidelity at least $`1/2`$ for every device can be made with at most $`B\sqrt{DL}`$ calls, by [reference transport](transport.md). Integer rounding can be absorbed in $`B`$. For $`Q\ge BD`$ use $`L=\min(k,\lfloor Q^2/(B^2D)\rfloor)`$. If $`L=k`$, the assertion follows directly. Otherwise

```math
F^\star\ge\tfrac12\prod_{i=1}^{D-1}\frac{L+i}{k+i}
\ge\tfrac12(L/k)^{D-1}\ge\tfrac12[H/(8B^2)]^{D-1}.
```

For $`Q\lt BD`$ choose $`L=0`$, giving the fixed state $`S_k/d_k`$. Since $`d_k\le[e(k+D-1)/(D-1)]^{D-1}`$, its fidelity is at least $`[D/(4e k)]^{D-1}\ge[H/(4e(1+B)^2)]^{D-1}`$. This proves the lower bound in (1) for every individual draw after averaging the processor's outcomes.

## 2. Conditional exposure of the last unused input direction

Let $`x`$ be the real basis input, $`C_i`$ either identity or conjugation according to letter $`i`$, and $`T_i=C_{i+1}C_i`$ for $`1\le i\lt j`$. Expose

```math
a_1=x,\qquad b_h=Ua_h,\qquad a_{h+1}=T_h b_h,\qquad y=C_j b_j .
```

Write $`A_h=\mathrm{span}_{\mathbb C}\{a_i:i\le h\}`$, $`B_h=UA_h`$, with $`A_0=B_0=0`$. Set $`r_h=\|P_{A_{h-1}^\perp}a_h\|`$, so $`r_1=1`$. Conditional on the history through $`h-1`$, the unexposed isometry $`A_{h-1}^\perp\to B_{h-1}^\perp`$ is Haar. This follows iteratively since the next input is fixed by the past and fixing its image leaves a Haar isometry on the orthogonal complements. In particular

```math
b_h=UP_{A_{h-1}}a_h+r_h\eta_h
```

with $`\eta_h`$ uniform on the remaining complex sphere, of dimension $`D-h+1`$ almost surely.

Here is a quantitative bound for small residuals. Set $`m_h=\#\{1\le i\lt h:T_i\ne T_h\}`$. Then $`T_h A_h`$ adds at most $`1+m_h`$ complex dimensions beyond $`B_{h-1}`$, since $`T_h x=x`$ and $`T_{h}T_i b_i=b_i`$ at matches. Consequently

```math
r_{h+1}^2=\mathrm{dist}(b_h,T_h A_h)^2
\ge r_h^2\|P_{(B_{h-1}+T_h A_h)^\perp}\eta_h\|^2.
```

Conditionally the last squared projection stochastically dominates a $`\mathrm{Beta}(D-h-m_h,1+m_h)`$ variable. This follows by restricting to a subspace of dimension $`D-h-m_h`$ and normalizing complex Gaussians. All $`r_h\gt 0`$ almost surely by induction, which justifies the asserted dimensions.

For $`j\ge2`$ take

```math
s=D-\tfrac12-\max_{1\le h\lt j}(h+m_h).
```

Then $`D-2j+5/2\le s\le D-j+1/2`$. For every $`h\lt j`$ the beta shape $`\alpha=D-h-m_h`$ satisfies $`\alpha-s\ge1/2`$. A beta integral gives

```math
\mathbb E[Z^{-s}]=\prod_{i=0}^{m_h}\frac{\alpha+i}{\alpha+i-s}\le(2D)^{1+m_h},
\quad Z\sim\mathrm{Beta}(\alpha,1+m_h).
```

Taking conditional expectations successively proves

```math
\mathbb E\,r_h^{-2s}\le(2D)^{j(j-1)/2}\quad(1\le h\le j).\qquad\text{(2)}
```

This is a bound on dependent exposures. It does not assume independent residual lengths.

## 3. Rank and joint target spectrum

Condition on the first $`j-1`$ exposures. Put $`n=D-j+1`$, $`r=r_j`$, $`p=1-r^2`$, and $`e=P_{A_{j-1}^\perp}a_j/r`$. Parametrize the remaining isometry as $`V H(\eta)`$ where $`V`$ is a fresh Haar isometry from $`A_{j-1}^\perp`$ to $`B_{j-1}^\perp`$, and $`H(\eta)`$ is unitary on $`A_{j-1}^\perp`$ with $`H(\eta)e=\eta`$. The direction $`\eta`$ is sampled independently of $`V`$. For every fixed $`\eta`$, the resulting residual isometry is Haar, so the conditional device law is unchanged for any choice of the sampling measure. Fix $`V`$ for the rank and spectrum estimates. The entire target varies as

```math
y(\eta)=C_j(b+rV\eta),\qquad b=UP_{A_{j-1}}a_j\in B_{j-1},\quad\|b\|^2=p.
```

Later conjugation affects only the phase of an inner product. Each oracle on the full space is the sum of its fixed action on $`A_{j-1}`$ and its varying residual block. This parametrization is an integration argument and supplies the original processor no extra information.

For a common subspace of rank $`N`$ containing the purified final vectors at this fixed history and $`V`$, the average joint overlap over $`\eta`$ is at most

```math
\min\left(1,N\left\|\int P_{y(\eta)}^{\otimes k}\,d\eta\right\|\right).
```

Indeed each pure final state is dominated by the common projector, and one takes its trace against the target average tensored with the workspace identity. The target norm is bounded by the supremum of the absolute row integrals of the Gram kernel $`\langle y(\eta),y(\eta')\rangle^k`$. For example, the synthesis map sending a coefficient function to the integral of that function times $`y(\eta)^{\otimes k}`$ gives the same norm squared for its two Gram products. Schur's bound follows from $`2|f(\eta)f(\eta')|\le |f(\eta)|^2+|f(\eta')|^2`$ and the symmetry of the absolute kernel.

### Short projective variant, enough for the leading logarithm and sharp at one letter

Take $`\eta=(t,w)`$ in coordinates starting with $`e`$, a Haar ray lifted so $`t\ge0`$ is real, $`t^2+\|w\|^2=1`$. Set

```math
H(\eta)=
\begin{pmatrix}t&-w^\dagger\\w&I-ww^\dagger/(1+t)\end{pmatrix}.
```

Direct multiplication verifies unitarity. Purify and pad the algorithm, allowing controlled forward, adjoint and idle choices. Clearing the scalar $`(1+t)^Q`$ makes the final vector a polynomial of degree at most $`2Q`$ in $`2n-1`$ real coordinates. Each query contributes a numerator of degree at most two, with the same denominator for either orientation. Reduce $`t^2`$ by the sphere relation. The coefficient vectors therefore span at most $`2\binom{2n-2+2Q}{2n-2}`$ dimensions, and division by a nonzero scalar preserves that span. This rank is at most $`[C(1+Q/D)]^{2n-2}`$ for an absolute $`C`$.

For each fixed $`\eta`$ and independent $`\eta'`$, $`1-|\langle\eta,\eta'\rangle|^2`$ has law $`\mathrm{Beta}(n-1,1)`$. By the triangle inequality and $`1-u\ge(1-u^2)/2`$ on $`[0,1]`$, the absolute Gram row integral is at most

```math
\int_0^1 (n-1)t^{n-2}e^{-kr^2 t/2}\,dt
\le\Gamma(n)\left(\frac{2}{kr^2}\right)^{n-1}.
```

Thus the conditional answer is at most $`\min(1,[CH/r^2]^{n-1})`$. For $`j=1`$ we have $`r=1`$ and this proves (1) with $`s=D-1`$. For $`j\ge2`$, choose $`s_0=\min(D-j,D-2j+2)\le \min(n-1,s)`$, use $`\min(1,z)\le z^{s_0/(n-1)}`$ and integrate by (2). The resulting polynomial in $`D`$ is absorbed in $`C_j^{s_0}`$ since $`s_0`$ grows linearly in $`D`$ at fixed $`j`$.

### Full sphere variant, retaining the additional half power

Let $`j\ge2`$ and now take $`\eta`$ uniform on the full complex unit sphere in $`n`$ dimensions. For $`\eta\ne e`$ use the unitary

```math
H(\eta)=I-\frac{(e-\eta)(e-\eta)^\dagger}{1-\eta^\dagger e}.
```

It sends $`e`$ to $`\eta`$ and is unitary since $`\|e-\eta\|^2=2\mathrm{Re}(1-\eta^\dagger e)`$. The omitted point has measure zero. Clearing the common real denominator $`|1-\eta^\dagger e|^{2Q}`$ gives a vector polynomial of degree at most $`3Q`$ in $`2n`$ real variables, including inverse, direct and idle branches. Reducing the square of any one coordinate using the sphere equation gives

```math
N\le2\binom{2n-1+3Q}{2n-1}\le[C(1+Q/D)]^{2n-1}.
```

For fixed $`\eta`$, write $`Z=\langle\eta,\eta'\rangle=u e^{i\phi}`$ with uniform independent phase and $`1-u^2\sim\mathrm{Beta}(n-1,1)`$. The squared deficit is

```math
1-|p+r^2 Z|^2=r^2(1-u^2)+pr^2|1-Z|^2\ge r^2(1-u^2).
```

It is also at least $`2pr^2(1-\mathrm{Re}Z)\ge pr^2(1-\cos\phi)`$. Averaging the two bounds, the absolute Gram row integral is at most

```math
\mathbb E e^{-kr^2(1-u^2)/4}\,
\mathbb E e^{-kpr^2(1-\cos\phi)/4}
\le\Gamma(n)\left(\frac{4}{kr^2}\right)^{n-1}
\frac{C}{\sqrt{kpr^2}},
```

using $`1-\cos\phi\ge 2\phi^2/\pi^2`$ on $`[-\pi,\pi]`$. Combining rank and norm yields the conditional bound $`\min(1,[CH/r^2]^{n-1/2}p^{-1/2})`$. Since $`s\le n-1/2`$, this is at most $`(CH)^s r^{-2s} p^{-1/2}`$.

## 4. Integrability of the last phase factor

On $`\{p\ge 1/2\}`$, (2) directly bounds the extra expectation. On $`\{p\lt 1/2\}`$ we have $`r^{-2s}\le2^s`$ and $`p^{-1/2}\le|\langle x,b_{j-1}\rangle|^{-1}`$ because $`x\in A_{j-1}`$ and $`T_{j-1}`$ preserves its overlap magnitude. Conditional on exposures through $`j-2`$, that scalar has the law of a shift of $`r_{j-1}d\,Z'`$, with $`d=\|P_{B_{j-2}^\perp}x\|`$ and $`Z'`$ a scalar coordinate on a complex sphere of dimension $`D-j+2`$. Its density before scaling is bounded by $`D/\pi`$. For every complex shift $`v`$, $`\mathbb E|Z'+v|^{-1}\le2D+1`$ by integrating the reciprocal on the unit disk and bounding it by one outside. Moreover, $`B_{j-2}`$ is a uniform complex $`(j-2)`$-plane since its successive orthonormalized image directions are conditionally uniform. Hence $`\mathbb E d^{-2}=(D-1)/(D-j+1)`$, with the same value one if $`j=2`$. Cauchy–Schwarz and (2) now give

```math
\mathbb E p^{-1/2}\le (2D+1)\sqrt{\mathbb E r_{j-1}^{-2}\,\mathbb E d^{-2}}\le D^{O_j(1)}.
```

It follows that $`\mathbb E[r^{-2s}p^{-1/2}]\le 2^sD^{O_j(1)}\le C_j^s`$, proving (1). In particular there is no additive exceptional-set error that could dominate the fidelity at very large $`k`$.

## 5. Two letters, no queries and a real half-power difference

For any two signs, the fixed output $`x^{\otimes k}`$ attains

```math
\mathbb E|\langle x,y\rangle|^{2k}\ge(cD/k)^{D-3/2}\qquad(k\ge D\ge3).
```

Indeed condition on $`U_{00}`$ with $`x=e_0`$. The remaining parts of its first row and column are independent uniform vectors with norm $`\sqrt{1-|U_{00}|^2}`$ by independent left and right block invariance. Regardless of signs, the return magnitude therefore has law $`|p+(1-p)Z|`$ for $`p=|U_{00}|^2`$ and $`Z`$ a scalar coordinate on the complex unit sphere in $`D-1`$ dimensions. Put $`h=D/(4k)\le1/4`$. On $`\{\mathrm{Re} Z\ge1-h\}`$ the overlap raised to $`2k`$ is at least $`(1-h)^{2k}\ge e^{-D}`$. The real coordinate has density proportional to $`(1-u^2)^{D-5/2}`$ on $`[-1,1]`$ with normalizing prefactor at least $`1/2`$. Integrating on $`[1-h,1-h/2]`$ gives probability at least $`(h/4)(h/2)^{D-5/2}`$. This gives the claimed lower after adjusting $`c`$.

The [exact zero-query result](zero.md) gives the corresponding upper bound and fixed-dimension equivalent. The uniform Haar-state benchmark $`1/d_k`$ scales as $`k^{-(D-1)}`$ at fixed $`D`$. A full $`D-1`$ power with a dimension-only prefactor cannot hold uniformly in $`k`$ for the repeated problem.

## 6. Two letters at every query budget

There is a stronger two-term estimate for **all four two-letter words**. For $`D\ge3`$, $`k\ge D`$ and any $`Q`$, define

```math
J=\min\{1,H^{D-1}+(D/k)^{D-3/2}\}.
```

Then with absolute $`0\lt c\lt 1\lt C`$,

```math
\boxed{\qquad c^D J\le F^\star\le C^D J.\qquad}\qquad\text{(3)}
```

The lower follows by choosing the better of §§1 and 5. The constants exponential in $`D`$ matter. In particular (3) gives uniform order up to dimension-dependent factors for fixed $`D`$, not a universal constant-factor estimate. The proof of the upper separates a singular cap from its complement.

### 6.1 A change of variables and the singular cap

Condition on the phase of the upper-left entry of $`U`$, removing it by a global phase to make that entry real positive. This phase multiplies the target by a global scalar and can be retained as a constant factor in each oracle branch. Write

```math
\begin{aligned}
&t=\cos\psi=\sqrt p,\quad r=\sin\psi=\sqrt{1-p},\\
&Ux=tx+ra=s_\psi,\qquad U=G_\psi(1\oplus V).
\end{aligned}
```

Here $`a`$ is a uniform complex unit vector in $`x^\perp`$, $`p`$ has density $`(D-1)(1-p)^{D-2}`$ independently of $`a`$, and $`G_\psi`$ rotates the ordered orthonormal pair $`(x,a)`$ to $`(tx+ra,-rx+ta)`$, fixing its complex orthogonal complement. The residual $`V`$ is Haar on $`x^\perp`$. Condition on $`a`$ as well. Put $`e=T_1a`$, $`\eta=Ve`$, $`z=\langle a,\eta\rangle`$, and

```math
y_0=t s_\psi+r G_\psi\eta,\qquad
\beta=\|\eta+a\|=\sqrt{2(1+\mathrm{Re}z)}.
```

The actual target is $`C_{2}y_0`$ up to a global phase. We can generate $`V=H_a(\eta)V_0`$ with $`\eta`$ uniform on the complex sphere of $`x^\perp`$, $`V_0`$ independently uniform among isometries taking $`e`$ to $`a`$, and

```math
H_a(\eta)=I-\frac{(a-\eta)(a-\eta)^\dagger}{1-\eta^\dagger a}.
```

This follows by conditioning on the image of $`e`$. The exceptional point $`\eta=a`$ has measure zero. Fixing $`V_0`$ henceforth leaves the joint target law over $`p,\eta`$ unchanged.

For fixed $`p`$, the ray of $`y_0`$ is a Haar ray $`Y`$ conditioned on $`|\langle s_\psi,Y\rangle|^2=p`$. In fact choosing the phase with $`\langle s_\psi,Y\rangle=t`$ leaves its orthogonal component uniform. The density of that squared overlap for Haar $`Y`$ at $`p`$ is precisely the density above of $`p`$. The joint law of $`p`$ and the target ray can thus be written, using Haar ray measure $`\mu`$, as

```math
\delta\big(g(p,Y)\big)\,dp\,d\mu(Y),
\quad g(p,Y)=|\langle s_\psi,Y\rangle|^2-p.
```

For almost every $`Y`$ there is a unique root in $`(0,1)`$. Indeed with $`u=\sqrt{p/(1-p)}`$ the equation is $`|uY_x+Y_a|^2=u^2`$, where $`Y_x=\langle x,Y\rangle`$, $`Y_a=\langle a,Y\rangle`$. This quadratic has exactly one positive root if $`|Y_x|\lt 1`$ and $`Y_a\ne0`$. The same exceptional sets have zero probability under the constructed law, since $`\langle a,y_0\rangle=tr(1+z)`$. At a root, using the representative $`y_0`$ and differentiating with $`Y`$ held fixed,

```math
\partial_p g=2t\mathrm{Re}\left\langle\frac{x}{2t}-\frac{a}{2r},y_0\right\rangle-1
=-1-\mathrm{Re}z=-\beta^2/2 .
```

Thus the ray measure restricted to $`\beta\ge b\gt 0`$ is dominated by $`2b^{-2}\mu`$. Conjugating the ray preserves this domination.

To interpret the delta notation directly, test against continuous functions supported on compact subsets where $`0\lt p\lt 1`$, $`|Y_x|\lt 1`$ and $`Y_a\ne0`$. Replace $`\delta(g)`$ by $`\mathbf1_{\{|g|\le\epsilon\}}/(2\epsilon)`$. Integrating first in $`Y`$ and conditioning on the squared overlap gives the claimed joint law in the limit by continuity of the sphere integral. Integrating first in $`p`$ gives the reciprocal derivative at the unique root by the one-dimensional change of variables on a neighborhood of the root. Compact support away from degeneracy gives a uniform bound there. The excluded sets have zero probability for the joint law, so the density and restriction conclusions follow by exhaustion.

### 6.2 Bounding an algorithm on a small cap without an additive remainder

Put $`d=2D-3`$, the real sphere dimension of $`\eta`$. For any restricted integration measure $`\nu`$ on $`(p,\eta)`$ supported on $`\beta\le b\le1/8`$, put $`A_\nu=\int P_y^{\otimes k}\,d\nu`$. We claim

```math
\begin{aligned}
&\int F\,d\nu\le M\,[C(1+Qb/D)]^d\,\|A_\nu\|,\\
&M=\begin{cases}1& p\text{ fixed},\\2Q+1& p\text{ varying}.\end{cases}
\end{aligned}\qquad\text{(4)}
```

The measure need not be normalized. Indeed set $`h=\eta+a`$ and substitute $`\eta=-a+\lambda h`$ in $`H_a`$ and its adjoint, scaling the real coordinates by the same formal variable $`\lambda`$. In particular the numerator of $`H_a`$ becomes $`(2a-\lambda h)(2a^\dagger-\lambda h^\dagger)`$ and the denominator becomes $`2-\lambda h^\dagger a`$. For $`|\lambda|\le2`$ the denominator has modulus at least $`2-2b`$. Both continuations differ from their unitary values at zero by at most $`C b`$ in operator norm, uniformly on the disk. This gives norm $`\le e^{C Qb}`$ for the analytic continuation of the whole purified circuit, since all other gates and the branch controls cost norm at most one. Its degree-$`m`$ Taylor coefficient therefore has vector norm at most $`e^{C Qb}2^{-m}`$, and is a homogeneous polynomial of degree $`m`$ in the real coordinates of $`h`$. Dependence on $`\psi`$ is trigonometric of degree at most $`Q`$ throughout, by the explicit rotation in each query.

Choose $`L=\lceil C'(D+Qb)\rceil`$ with sufficiently large absolute $`C'`$. The sum through $`L`$ at $`\lambda=1`$ has norm at most two by the tail bound and unitarity at one. The coefficient span of any polynomial through degree $`m`$ has dimension at most

```math
2M\binom{d+m}{d}
```

by eliminating one coordinate square with the sphere relation for $`\eta`$ and counting the $`\psi`$ frequencies. For any such vector contribution of norm at most $`A`$ and span rank $`N`$, the norm in $`L^2(\nu)`$ after applying the target projector tensored with the private identity is at most $`A\sqrt{N\|A_\nu\|}`$, by exactly the rank argument in §3. Apply the triangle inequality to the partial sum and then to every remaining coefficient separately. After removing the factor $`\sqrt{2M\|A_\nu\|}`$, the bound is

```math
\begin{aligned}
&2\sqrt{\binom{d+L}{d}}+
e^{C Qb}\sum_{m\gt L}2^{-m}\sqrt{\binom{d+m}{d}}\\
&\le [C''(1+Qb/D)]^{d/2}.
\end{aligned}
```

For the tail use $`\binom{d+m}{d}\le2^{d+m}`$ and the choice of $`L`$. Squaring proves (4). This treatment of the entire tail retains the small spectral factor even for arbitrarily large $`k`$.

### 6.3 Summing the regions

On $`\beta\ge1/8`$, use the full rational span bound of §3 for $`H_a`$ and the $`2Q+1`$ trigonometric frequencies of $`\psi`$. The rank is at most $`(2Q+1)[C(1+Q/D)]^d`$. The restricted target norm is at most $`128/d_k`$ by §6.1 and the symmetric moment identity. Thus this contribution is at most $`C^D H^{D-1}`$, using $`d_k^{-1}\le(D/k)^{D-1}`$ and $`2Q+1\le 2D(1+Q/D)`$.

For the rest, start at $`b=1/8`$ and take dyadic shells $`b/2\le\beta\lt b`$, replacing $`b`$ by $`b/2`$ until $`Qb\le D`$. Each included shell has $`Qb\gt D`$ and contributes by (4) and §6.1 at most

```math
(2Q+1)[C Qb/D]^d\frac{8}{b^2 d_k}
\le C_1^D H^{D-1}b^{d-2}.
```

The geometric sum is bounded independently of $`Q`$ because $`d\gt 2`$.

In the remaining cap $`\beta\lt b`$ with $`Qb\le D`$, fix $`p`$ first and apply (4) with $`M=1`$. Its rank factor is at most $`C^D`$. The cap target operator is dominated by the full conditional sphere operator. The full sphere estimate of §3 with $`n=D-1`$ bounds its norm by

```math
(CD/k)^{D-3/2} (1-p)^{-(D-3/2)}p^{-1/2}.
```

Integrating the last factors over $`p`$ costs exactly $`(D-1)\int_0^1 [p(1-p)]^{-1/2}\,dp=\pi(D-1)`$. Thus the cap contributes at most $`(C'D/k)^{D-3/2}`$ uniformly over $`Q`$. Combining the three regions and the trivial bound one proves (3).

The proof of §§5–6 also covers $`D=3`$, outside the general $`D\ge 2j`$ range of (1). The real-coordinate density exponent is $`1/2`$, the sphere integral uses $`n=D-1=2`$, and $`d-2=1`$ makes the shell sum finite. Section 1 and the transport construction only need $`D\ge2`$. The [qubit case](qubit.md) requires a different estimate.

[Back to the scientific guide](README.md) · [Verification](../verification/README.md)
