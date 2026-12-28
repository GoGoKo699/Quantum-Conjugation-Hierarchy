# Exponential upper bound for all words

When the batch and dimension have similar sizes, a constant-factor estimate on the fidelity root can be inconclusive. A span bound gives exponential decay in the smaller of the two sizes.

Write $`F(U)`$ for the unconditional joint overlap of a fixed processor. Write $`r=\min(k,D-1)`$. For $`D\ge2j`$ and $`Q\le\sqrt{rk}/512`$ we will show

```math
\mathbb E_U F(U)\le (6+j(j+1))\exp[-r/(1024j^5)].\qquad\text{(1)}
```

The constants here are convenient for the proof and have no optimality claim.

## Small real rotations leave the law unchanged

Put $`x=e_0`$. For $`\omega\in\{-1,1\}^r`$, let

```math
\begin{aligned}
&v_\omega=r^{-1/2}\sum_{i=1}^r\omega_i e_i,\quad
H_\omega=v_\omega x^\dagger-xv_\omega^\dagger,\\
&R_\omega=e^{\theta H_\omega},\quad
\tau=\sin\theta=\tfrac12\sqrt{r/k},\quad 0\lt \theta\le\pi/6.
\end{aligned}
```

For an independent Haar $`V`$, every $`VR_\omega`$ is Haar. The rotation is real, so it occurs in the same orientation at every target letter. Let $`W_h(V)=V^{\sigma_h}\cdots V^{\sigma_1}`$. Compare $`z_\omega=y(VR_\omega)`$ with $`z'_\omega=W_j(V)R_\omega x`$. Only the first rotation remains in the latter. Since $`R_\omega-I`$ is supported on $`T_\omega=\mathrm{span}_{\mathbb C}\{x,v_\omega\}`$ and has norm at most $`2\tau`$, telescoping gives

```math
\|z_\omega-z'_\omega\|\le
2\tau\sum_{h=1}^{j-1}\|P_{T_\omega}W_h(V)R_\omega x\|.\qquad\text{(2)}
```

For a fixed $`\omega`$, these projections are small with high probability. To see why, put $`w=R_\omega x`$ and let $`C_h`$ denote identity or conjugation according to sign $`h`$. Expose the pairs $`a_1=w`$, $`b_h=Va_h`$, $`a_{h+1}=C_{h+1}C_h(b_h)`$. The true reference prefix is $`C_h(b_h)`$. Given the previous pairs the residual map between the two orthogonal complements is Haar. Indeed the next input is fixed by the past. The part inside the previously exposed span has known image. The orthogonal part has uniform image of the same length in the remaining range. Conditioning on that image leaves a uniform residual map by invariance. A dependent input reveals no new direction.

Set $`S_h=\mathrm{span}_{\mathbb C}\{x,v_\omega,b_i,\bar b_i:1\le i\le h\}`$, $`S_0=T_\omega`$ and $`M_h=\|P_{S_{h-1}}b_h\|`$. At step $`h\ge2`$ the earlier input span lies in $`S_{h-2}`$, which is stable under conjugation. Thus the known part of $`b_h`$ has norm at most $`M_{h-1}`$. The new part has norm at most one with uniform direction in dimension at least $`D-h+1`$. A fixed coordinate of such a direction exceeds $`t`$ in modulus with probability at most $`(1-t^2)^{D-h}`$, by the normalized complex Gaussian representation. A union bound on a basis of $`S_{h-1}`$ gives

```math
M_h\le M_{h-1}+\sqrt{2h}\,t
```

outside conditional probability $`2h e^{-(D-h)t^2}`$, with $`M_0=0`$. Take $`t=1/(16j^2\sqrt{2j})`$. Except on an event of probability at most $`j(j+1)e^{-(D-j)/(512j^5)}`$, every $`M_h\le1/(16j)`$.

Call a sign good for $`V`$ when $`\|z_\omega-z'_\omega\|\le\tau/8`$. Equation (2) and the preceding estimate bound the **expected fraction** of bad signs by $`j(j+1)e^{-(D-j)/(512j^5)}`$. We require no simultaneous good event for all signs.

## Separation of the actual product targets

Fix $`V`$. At Hamming distance $`h`$, the reference vectors have inner product $`1-2\tau^2h/r\ge1/2`$. Their distance minimized over global phase is $`2\tau\sqrt{h/r}`$. For two good signs with $`h\ge r/4`$ the actual rays therefore have distance at least $`3\tau/4`$. Using the identity $`d_{\rm ray}(u,v)^2=2-2|\langle u,v\rangle|`$ gives

```math
|\langle z_\omega,z_\nu\rangle|^k\le e^{-9k\tau^2/32}=e^{-9r/128}.
```

This estimates the actual tensor powers without replacing them by approximate products.

Set $`A_V=2^{-r}\sum_{\omega\ {\rm good}}P_{z_\omega}^{\otimes k}`$. Its nonzero eigenvalues are those of the Gram matrix of the columns $`2^{-r/2}z_\omega^{\otimes k}`$. Bound its absolute row sums using the far-pair estimate and a Hamming ball for the near pairs. With $`h_2`$ the binary entropy in bits,

```math
\|A_V\|\le 2^{-r(1-h_2(1/4))}+e^{-9r/128}.\qquad\text{(3)}
```

## Bounding the space reached by the processor

For fixed $`V`$, all dependence on the signs is through $`R_\omega`$ or $`R_\omega^\dagger`$. Each call is a sign-linear skew generator of norm at most one evolved for time $`\theta`$, between known gates. Forward, inverse and idle choices can be combined in a block diagonal generator after purification and padding. All private work is retained.

Put $`L=\lfloor r/128\rfloor`$. Taylor expansion by total generator degree bounds the norm of the order-$`h`$ term by $`(Q\theta)^h/h!`$. Since $`\theta\le(\pi/6)\sqrt{r/k}`$ and $`Q\le\sqrt{rk}/512`$, $`2\mathrm e Q\theta\lt L+1`$. Truncation after $`L`$ costs vector norm at most $`2^{-L}`$. Reducing $`\omega_i^2=1`$ leaves the truncated vectors in a common subspace of dimension at most

```math
N=\sum_{\ell\le L}\binom r\ell\le2^{r h_2(1/128)}.
```

Let $`\Pi`$ project onto this subspace. Projecting each true final vector changes an event probability by at most $`2^{1-L}`$. The projected densities are dominated by $`\Pi`$. The contribution from good signs is at most

```math
2^{1-L}+\mathrm{Tr}[\Pi(A_V\otimes I_{\rm work})]
\le 2^{1-L}+N\|A_V\|.
```

The workspace dimension drops out. In (3) the two natural logarithmic exponents per sign after multiplying by the rank bound are approximately $`-0.08512`$ and $`-0.02462`$. Add the fraction of bad signs and average over $`V`$. Since $`VR_\omega`$ is Haar for each fixed $`\omega`$, this proves (1). Indeed $`D-j\ge r/2`$, $`2^{1-L}\le4e^{-r(\log 2)/128}`$, and both terms from (3) decay faster than $`e^{-r/1024}`$.

[Back to the scientific guide](README.md) · [Verification](../verification/README.md)
