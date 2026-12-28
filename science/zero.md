# Exact two-letter optimum with no calls

With no information from the device, the best fixed output can still beat the uniform symmetric guess. The return amplitude determines which direction to guess and the size of that advantage.

For all four two-letter words, every $`D\ge2`$ and every $`k\ge1`$, the best zero-query strategy is to return $`x^{\otimes k}`$. Put $`d_k=\binom{D+k-1}{k}`$ and let $`(z)_h`$ denote a rising factorial. The optimal mean joint squared fidelity is

```math
\begin{aligned}
&F^\star(D,k,0)=(D-1)\sum_{h=0}^k\binom{k}{h}^{\!2} b_h,\\
&b_h=B(2k-2h+1,2h+D-1)\frac{h!}{(D-1)_h}.
\end{aligned}\qquad\text{(1)}
```

Here $`B`$ is the beta integral. Uniformly in both parameters, with absolute constants,

```math
\begin{aligned}
&F^\star(D,k,0)=(D-1)\sum_{h=0}^k\binom{k}{h}^{\!2} b_h,\\
&b_h=B(2k-2h+1,2h+D-1)\frac{h!}{(D-1)_h}.
\end{aligned}\qquad\text{(2)}
```

For fixed $`D`$ and $`k\to\infty`$ this sharpens to

```math
F^\star(D,k,0)\sim \tfrac{\sqrt\pi}{2}\,\Gamma(D)\,k^{-D+3/2}.\qquad\text{(3)}
```

The improvement over the Haar-state benchmark $`1/d_k`$ grows as $`\sqrt{k}`$ once $`k\gg D^2`$. It is already of order $`k/D`$ when $`D\ll k\ll D^2`$.

## The target law

Choose $`x=e_0`$. The law of the ray of $`y`$ is invariant under unitaries fixing $`x`$. For two direct letters use $`U\mapsto VUV^\dagger`$ and for $`U\bar U`$ use $`U\mapsto VUV^T`$ with $`Vx=x`$. The other words follow by conjugation. Given $`U_{00}`$, the remainders of the first row and column are independent uniform vectors of common norm $`\sqrt{1-p}`$ with $`p=|U_{00}|^2\sim\mathrm{Beta}(1,D-1)`$ by independent left and right unitary invariance on the complement. Consequently

```math
S=|\langle x,y\rangle|^2 \ \overset{\rm law}=\ |p+(1-p)Z|^2 ,
```

where $`Z`$ is an independent coordinate of a uniform unit vector in $`\mathbb C^{D-1}`$. Circular invariance absorbs the phase of the first term. The moment $`\mathbb E S^k`$ is exactly (1) by expanding both powers and retaining equal powers of $`Z,\bar Z`$.

For $`D\ge3`$ the scalar $`Z`$ has disk density $`(D-2)(1-|z|^2)^{D-3}/\pi`$. We show the density of $`S`$ relative to the Haar-ray density $`(D-1)(1-S)^{D-2}`$ is increasing. Put $`z_0=p+(1-p)Z`$, $`w=1-|z_0|^2`$ and $`L=|1-z_0|^2`$. Integrate the conditional planar density against the density of $`p`$. Substituting $`v=p/(1-p)`$ and dividing by the planar Haar-coordinate density gives

```math
\frac{D-2}{w^{D-2}} \int_0^{w/L}
\frac{(w-vL)^{D-3}}{1+v}\,dv
=(D-2)\int_0^1\frac{(1-t)^{D-3}}{L+tw}\,dt .
```

Average over the argument of $`z_0`$ at fixed $`S`$. The circle mean of $`(a-b\cos\theta)^{-1}`$ is $`(a^2-b^2)^{-1/2}`$ for $`a\gt |b|`$, by the tangent half-angle substitution. The radial likelihood ratio is

```math
R_D(w)=(D-2)\int_0^1\frac{(1-t)^{D-3}}{\sqrt{w^2(1-t)^2+4wt}}\,dt .\qquad\text{(4)}
```

This decreases strictly in $`w=1-S`$. At $`D=2`$, $`w=4p(1-p)\sin^2(\arg Z/2)`$ is the product of independent $`\mathrm{Beta}(1,1/2)`$ and $`\mathrm{Beta}(1/2,1/2)`$ variables. Its moments are those of $`\mathrm{Beta}(1/2,1)`$ by cancellation of rising factorials, determining its law on $`[0,1]`$. Thus $`R_2(w)=1/(2\sqrt w)`$ is also decreasing.

## Optimizing over arbitrary zero-call outputs

The largest eigenvalue of $`\mathbb E P_y^{\otimes k}`$ is the optimum. Its support is in the symmetric sector. At fixed $`S`$, lift the ray with positive $`x`$ component. Its component in $`x^\perp`$ has uniform direction by invariance. Averaging the phase of that direction removes entries across different numbers $`h`$ of particles in $`x^\perp`$. Each remaining block is scalar by the symmetric moment identity. Its eigenvalue is

```math
\begin{aligned}
&\frac{\binom{k}{h}\mathbb E[S^{k-h}(1-S)^h]}{\binom{D+h-2}{h}}
=\frac1{d_k}\mathbb E R_D(W_h),\\
&W_h\sim\mathrm{Beta}(D-1+h,k-h+1).
\end{aligned}
```

The equality follows by inserting the Haar-ray density. The beta variables have a common total shape and can be coupled as successive order statistics of $`D+k-1`$ independent uniform scalars. They increase with $`h`$. Since $`R_D`$ decreases strictly, the unique largest eigenvalue occurs at $`h=0`$. This proves (1).

## Exact binomial formula and a uniform asymptotic

Let $`d_k=\binom{D+k-1}{k}`$, $`n=2k+D-1`$ and $`X\sim\mathrm{Bin}(n,1/2)`$. For all four two-letter words, $`D\ge2`$ and $`k\ge1`$, the optimum at zero calls satisfies

```math
\begin{aligned}
&d_k F^\star\sim (1+k/D) f(D/\sqrt k),\\
&f(a)=a\int_0^\infty e^{-x^2-ax}\,dx.
\end{aligned}\qquad\text{(A)}
```

In particular

```math
0\le 1-\frac{d_k F^\star}{1+k/D}\le \frac{2k}{D^2}.\qquad\text{(B)}
```

The crossover regimes including fixed $`D`$ have a single relative asymptotic, uniform as $`D+k\to\infty`$,

```math
\begin{aligned}
&d_k F^\star\sim (1+k/D) f(D/\sqrt k),\\
&f(a)=a\int_0^\infty e^{-x^2-ax}\,dx.
\end{aligned}\qquad\text{(C)}
```

### Proof of (A)

The beta sum for $`\mathbb E S^k`$ in (1) simplifies by factorial cancellation to

```math
\begin{aligned}
&F^\star=\frac{(D-1)!(k!)^2}{(2k+D-1)!}\,A_{D-2,k},\\
&A_{m,k}=\sum_{h=0}^k\binom{2k-2h}{k-h}\binom{2h+m}{h}.
\end{aligned}
```

Let $`B_{m,k}=\sum_{r=0}^k\binom{2k+m+1}{r}`$. Both arrays satisfy
$`T_{m,k}=T_{m-1,k}+T_{m+1,k-1}`$ for $`m,k\ge1`$ by Pascal's rule, reindexing the second part of the $`A`$ sum by $`h-1`$. The boundaries agree at $`T_{m,0}=1`$ and $`T_{0,k}=4^k`$. For $`B`$ the latter identity uses symmetry of the odd binomial row. For $`A`$ use the coefficient of $`z^k`$ in $`(\sum_{r\ge0}\binom{2r}{r}z^r)^2=(1-4z)^{-1}`$. Induction on $`k`$, then on $`m`$ at each fixed $`k`$, proves $`A=B`$. Multiplying by $`d_k`$ proves (A).

### Proof of (B) and (C)

Let $`q=k/(k+D)`$ and $`r_s`$ be the product in (A), zero for $`s\gt k`$. For $`s\le k`$,

```math
0\le1-r_s/q^s
\le\sum_{i=0}^{s-1}\left(1-\frac{1-i/k}{1+i/(k+D)}\right)
\le s(s-1)/k.
```

The outer bound also holds for $`s\gt k`$. Average against $`(1-q)q^s`$ on $`s\ge0`$. This geometric law has second factorial moment $`2(k/D)^2`$, proving (B).

If $`D/\sqrt k\to\infty`$, (B) and $`f(a)\to1`$ prove (C). Otherwise pass to a subsequence $`D/\sqrt k\to a\in[0,\infty)`$, so $`k\to\infty`$. For $`s=\lfloor x\sqrt k\rfloor`$ and fixed $`x\ge0`$, expanding logarithms gives

```math
\log r_s=-\frac{sD+s(s-1)}{k}
+O\!\left(\frac{s(D+s)^2}{k^2}\right)\longrightarrow -a x-x^2.
```

For domination, $`r_s\le\exp[-s(s-1)/(2k)]`$ follows by discarding the denominator corrections and using $`1-u\le e^{-u}`$. The step functions $`r_{\lfloor x\sqrt k\rfloor}`$ are bounded by a fixed integrable Gaussian envelope, enlarging its prefactor near the origin. Integration gives $`d_k F^\star/\sqrt k\to\int_0^\infty e^{-x^2-ax}\,dx`$. Dividing the right side of (C) by $`\sqrt k`$ yields the same strictly positive limit, including $`a=0`$. This proves (C) along every sequence.

Completing the square gives $`f(a)=(\sqrt\pi/2)a e^{a^2/4}\mathrm{erfc}(a/2)`$. For fixed $`D`$ the last integral tends to $`\sqrt\pi/2`$ and $`d_k\sim k^{D-1}/\Gamma(D)`$, recovering the exact prefactor. The global comparison with $`\min(1+k/D,\sqrt{D+k})`$ follows also from $`f(a)\asymp\min(a,1)`$, treating bounded $`D+k`$ directly.

[Back to the scientific guide](README.md) · [Verification](../verification/README.md)
