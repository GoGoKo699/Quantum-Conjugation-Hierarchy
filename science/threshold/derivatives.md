# Part I. An all-ratio converse from derivatives

This proof uses complexified derivatives, finite tensor products and the Haar inner product. It does not require a decomposition into irreducible representations.

## Statement

Let $`U`$ be Haar in $`\mathrm U(D)`$, let $`x`$ be a real basis vector and set $`f(U)=(\bar U x)^{\otimes k}`$. All query, adaptation and fidelity conventions are the [joint test conventions](README.md). Write $`M=\sqrt{k(D-1)}`$. If $`D,k\to\infty`$ at any relative rates, then

```math
\limsup Q/M\lt 2 \quad\Longrightarrow\quad F^\star\to0.
```

The factor two comes from the exact norm of a triangular operator acting on the whole list of derivatives of the processor. Taking separate norm bounds on each product-rule term would lose this factor.

## 1. Right derivatives

Identify $`x`$ with its coordinate index. On Haar-square-integrable vector functions, for Hermitian $`H`$ set

```math
D_H Z(U)=\frac1i\frac{d}{dt}Z(Ue^{itH})\big|_{t=0}.
```

Extend complex linearly in $`H`$ and write $`D_{ab}=D_{E_{ab}}`$. These derivations satisfy $`D_{ab}^*=D_{ba}`$ by Haar invariance, $`D_{ab}(Z^\dagger)=-(D_{ba}Z)^\dagger`$, and the matrix-unit commutators. On the right indices of tensor-product matrix coefficients they act by a sum over factors, using $`E_{ab}`$ on defining factors and $`-E_{ba}`$ on conjugate factors. In particular they preserve total polynomial degree in $`U,\bar U`$. In indices $`i,j\ne x`$ put

```math
\mathcal D Z=(D_{xi}Z)_i,\qquad
A=\mathcal D^*\mathcal D=\sum_i D_{ix}D_{xi},\qquad
A'=\sum_i D_{xi}D_{ix}.
```

All these arguments take place on finite-dimensional spaces of scalar polynomial functions, extended by identity on private registers. All norms of vector functions are Haar $`L^2`$ norms, summing squares over tuple indices. We write $`\mathcal D^n`$ for the list of all ordered derivatives $`D_{xi_1}\cdots D_{xi_n}`$, including repetitions.

Purify any processor retaining all work and histories. Pad to $`Q`$ calls with bypass. Its final state $`\Psi`$ has pointwise norm one and polynomial degree at most $`Q`$. Conditional directions after measurements are covered by an upper bound allowing coherent direct sums of forward, inverse and bypass calls. No branch is normalized separately.

## 2. A shear on all derivative orders

For $`\tau\gt 0`$ collect the tuple $`Y_n=\tau^n\mathcal D^n Z/n!`$ for $`0\le n\le Q`$. Derivatives $`D_{xi}`$ commute with one another. On a single query,

```math
D_{xi}U=U E_{xi},\qquad D_{xi}U^\dagger=-E_{xi}U^\dagger,
```

and every second derivative in these directions vanishes because $`E_{xi}E_{xj}=0`$. Introduce the fixed block shift $`B`$ with $`(BY)_0=0`$ and

```math
(BY)_{n;i_1,\ldots,i_n}
=\frac1n\sum_{a=1}^n E_{x i_a}
Y_{n-1;i_1,\ldots,\widehat{i_a},\ldots,i_n}.
```

For a given $`a`$, summing the squared norms over $`i_a`$ inserts $`\sum_i E_{ix}E_{xi}=I-xx^\dagger`$ on the physical query register. Therefore each block has norm at most one by triangle inequality, giving $`\|B\|\le1`$. The domain of its nonzero block lies in label $`x^\perp`$ and its range lies in label $`x`$.

The product rule now gives $`Y(UZ)=U(I+\tau B)Y(Z)`$ and $`Y(U^\dagger Z)=(I-\tau B)U^\dagger Y(Z)`$, with query multiplication on every tuple entry. The unitary parts preserve norm. On the orthogonal label decomposition the other factor is bounded by the scalar shear

```math
\left\|\begin{pmatrix}1&\tau\\0&1\end{pmatrix}\right\|
=\exp(\mathop{\mathrm{arsinh}}(\tau/2)).
```

This bound also holds for direct sums of directions and bypass. Known isometries preserve each derivative norm, and only order zero is present initially. Consequently

```math
\sum_{n=0}^Q\frac{\tau^{2n}}{(n!)^2}\|\mathcal D^n\Psi\|^2
\le e^{2Q\mathop{\mathrm{arsinh}}(\tau/2)}.
\qquad\text{(1)}
```

For $`1\le n\le Q`$ take $`\tau=2n/Q`$ and use $`\mathop{\mathrm{arsinh}}(t)\le t`$ to obtain

```math
\|\mathcal D^n\Psi\|^2\le (n!)^2\left(\frac{eQ}{2n}\right)^{2n}.
\qquad\text{(2)}
```

For $`n\gt Q`$ the left side is zero since each query can be hit at most once.

## 3. Spectral tails from ordered derivatives

Write $`\Pi_{\ge a}`$ for the spectral projection of $`A`$ on eigenvalues at least $`a`$, extended componentwise to tuples. Define $`L=D+2Q`$. The commutator identity is

```math
(A\otimes I)\mathcal D-\mathcal D A=H\mathcal D,
\qquad
H_{ij}=D_{ji}-\delta_{ij}D_{xx}.
\qquad\text{(3)}
```

Indeed $`[D_{jx},D_{xi}]=D_{ji}-\delta_{ij}D_{xx}`$ and $`[D_{xj},D_{xi}]=0`$. Each entry of $`H`$ commutes with $`A`$, since $`A`$ contracts the complement indices and has net $`x`$ weight zero. This can also be checked directly with the commutators. The operator $`H`$ is self-adjoint.

We need $`\|H\|\le L`$ on degree at most $`Q`$. In a tensor representation with $`p`$ defining and $`q`$ conjugate factors, $`p+q\le Q`$, the term $`D_{xx}`$ has norm at most $`Q`$. The block matrix $`[D_{ji}]_{i,j\ne x}`$ on the added tuple index receives a partial swap of norm at most one from each defining factor. Each conjugate factor $`l`$ contributes $`-|\Omega\rangle\langle\Omega|`$ between the tuple index and that factor, with $`\Omega=\sum_{i\ne x}e_i\otimes e_i`$. Their sum in absolute value has norm at most $`D-1+(q-1)`$ when $`q\ge1`$. To see this, let $`J_l`$ insert the unnormalized $`\Omega`$ in those two positions, leaving the other factors unchanged. Then $`J_l^*J_l=(D-1)I`$, and for distinct positions $`J_l^*J_h`$ copies a single complement coordinate from one position to the other and has norm at most one. The block Gram matrix $`[J_l^*J_h]`$ has norm at most $`D-1+(q-1)`$ by the row-sum bound. The same bound holds for $`\sum_{l} J_{l}J_{l}^*`$. This proves $`\|H\|\le L`$ on tensor indices. An eigenbasis on the right indices together with the tuple index gives eigenfunctions through matrix coefficients. These span the polynomial space as the representations vary, proving the spectral estimate there too.

By (3) and simultaneous diagonalization, $`\mathcal D`$ sends an eigenvector of $`A`$ with eigenvalue $`a_0`$ to a tuple supported on $`A`$ eigenvalues in $`[a_0-L,a_0+L]`$. In particular $`\mathcal D\Pi_{\ge a}Z`$ lies wholly in the output region $`\ge a-L`$. It is orthogonal to $`\mathcal D\Pi_{\lt a}Z`$ since $`\mathcal D^*\mathcal D=A`$, and remains orthogonal after projecting that other term onto the region $`\ge a-L`$. Hence

```math
\|\Pi_{\ge a-L}\mathcal D Z\|^2\ge a\|\Pi_{\ge a}Z\|^2.
```

Iterating this estimate on ordered tuples, then using (2), gives for $`n\ge1`$ and $`a\gt (n-1)L`$

```math
\|\Pi_{\ge a}\Psi\|^2
\le\frac{(n!)^2(eQ/(2n))^{2n}}{\prod_{b=0}^{n-1}(a-bL)}.
\qquad\text{(4)}
```

This argument makes no claim that different derivatives of $`Z`$ are statistically independent.

## 4. Low spectral support has small joint fidelity

For completeness, let $`P=ff^\dagger`$, $`R=I-P`$, tensoring with identity on private registers. For $`i\ne x`$ write $`u_i=D_{xi}f`$. These vectors are sums over all possible locations of $`-\bar U e_i`$ in place of $`\bar U x`$. They are orthogonal to $`f`$ and one another and have norm $`\sqrt k`$. Also $`D_{ix}f=0`$, $`D_{ix}u_i=kf`$, $`D_{xi}P=u_i f^\dagger`$, $`D_{ix}P=-f u_i^\dagger`$. Thus

```math
\langle A(PZ),PZ\rangle
=\sum_i\|u_i f^\dagger Z+P D_{xi}Z\|^2\ge M^2\|PZ\|^2,
```



```math
RA(PZ)=-\sum_i u_i u_i^\dagger Z+\sum_i u_i f^\dagger D_{ix}Z.
```

On the degree-$`Q`$ space, $`A'\le A+DQ`$ since $`A'-A=\sum_i(D_{xx}-D_{ii})`$ acts on each defining or conjugate tensor index with norm at most $`D-1`$ per factor. Fix $`0\lt \eta\lt 1`$ and $`a=\eta M^2`$. For $`Z`$ supported on $`A\lt a`$ within that space, orthogonality of the $`u_i`$ gives

```math
\|RA(PZ)\|\le(k+\sqrt{k(a+DQ)})\|Z\|.
```

Let $`p_\star`$ be the norm of $`P`$ restricted on its input to this low spectral subspace. For unit $`Z`$ in it, expanding the real part of $`\langle AZ,PZ\rangle`$ by self-adjointness and decomposing $`Z=PZ+RZ`$ gives

```math
M^2\|PZ\|^2\le \|P AZ\|\|PZ\|+k+\sqrt{k(a+DQ)}
\le a p_\star^2+k+\sqrt{k(a+DQ)}.
```

The last step uses that $`AZ`$ has the same spectral support. Taking a supremum yields

```math
p_\star^2\le\frac{k+\sqrt{k(a+DQ)}}{M^2-a}.
\qquad\text{(5)}
```

This tends to zero for fixed $`\eta\lt 1`$ and $`Q=O(M)`$ as $`D,k\to\infty`$.

## 5. Conclusion

Choose $`\eta\lt 1`$ with $`\limsup Q/M\lt 2\sqrt\eta`$. Since $`L/M^2\to0`$, (4) applies to $`a=\eta M^2`$ for every fixed $`n`$ and sufficiently large dimensions. Its right side has limsup at most

```math
(n!)^2\left(\frac en\right)^{2n}
\left(\frac{\limsup Q/M}{2\sqrt\eta}\right)^{2n}.
```

By Stirling's formula the first two factors grow only linearly in $`n`$. Sending $`n\to\infty`$ after the dimension limit makes the upper bound vanish. The triangle inequality and (5) now give $`\sqrt F=\|P\Psi\|\le p_\star+\|\Pi_{\ge a}\Psi\|\to0`$ uniformly over all processors. This proves the claim.

[Threshold theorems and proof map](README.md) · [General word bounds](../README.md) · [Verification](../../verification/README.md)
