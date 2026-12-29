# How the queries limit localization

[Theorem and construction](memory.md) · [The decoder bound](memory-volume.md)

The processor can choose a different code for every classical report. We will find one report for which the code must give appreciable overlap on a large set of rays. The key step is (10), where even a small constant success probability gives the full leading energy bound.

Use the [memory law notation](memory.md#1-the-memory-law), with $`k=m+n`$, $`a_D=m/k`$, $`b_D=n/k`$, $`d=D-1`$, $`M=2^q`$ and natural logarithms.

## 3. What a successful processor must supply

Suppose, along a subsequence, a processor has mean fidelity bounded below by a fixed $`f_0\gt 0`$. Suppose also that $`\limsup (\log M)/d\lt \mathcal H_a(t(a,C))`$, allowing $`C=C_{\min}`$ with the right limit for the converse. Fix $`C\lt C_1\lt C_2`$ so close to $`C`$ that

```math
\limsup(\log M)/d\lt \mathcal H_a(t(a,C_2)).
\qquad\text{(5)}
```

We will produce a set in $`\mathbb C^d`$ with incompatible upper and lower volume bounds. All small margins below are fixed before the dimension limit.

### Coarse localization and a rank bound per branch

For the proof, augment the processor by an independent experiment costing at most $`(C_1-C)\sqrt{Dk}`$ extra queries up to rounding. Prepare $`\lfloor\gamma k\rfloor`$ pairs, for fixed $`0\lt 2\sqrt\gamma\lt C_1-C`$, and perform the covariant ray measurement on the direct copies. For the ideal direct product its density is proportional to $`|\langle w,v\rangle|^{2\lfloor\gamma k\rfloor}`$ against Haar rays by the symmetric resolution of identity. The squared error has beta parameters $`d,\lfloor\gamma k\rfloor+1`$. Its mean and variance give

```math
k(1-|\langle w,v\rangle|^2)/D\to 1/\gamma
\quad\text{in probability}.
```

The vanishing joint preparation error preserves this conclusion. Thus $`w`$ supplies a chart of radius of order $`\sqrt{D/k}`$ at arbitrarily small fixed additional query multiplier. It is used only for the converse. The original decoder can ignore it. Any correlation of original success with failure of coarse localization costs at most the latter’s probability.

Write $`Q'`$ for the enlarged query count. In this section let $`b`$ as a subscript or summation index denote a branch. For a finite realization, justified below, refine classical branches through Kraus indices of the decoder and any discarded system. For a fixed decoder Kraus map from the surviving register, its output range has dimension at most $`M`$. After projecting onto the separately symmetric output space, which leaves the target amplitude unchanged, denote the resulting range projector on branch $`b`$ by $`P_b`$. Let $`\Psi_b(U)`$ be the unnormalized output vector there. Then

```math
\sum_b\|\Psi_b\|_{L^2(U)}^2\le1,\qquad
\sum_b\int|\langle\xi(v),\Psi_b(U)\rangle|^2\,dU\ge f_0.
```

### Finite realization of adaptive measurements

Group the final records by a finite diamond-norm net of decoder channels and a finite net of coarse rays. Such nets exist in the fixed input and output dimensions. Errors can be made arbitrarily small for each instance. Allow a coherent direct sum of forward, inverse and bypass calls for the upper bound on success. Pad branches to a common number of slots.

Regard the oracle operation as a matrix $`O(U)`$ on a port of dimension $`h`$. In a mathematical copy of the protocol replace each slot by the known isometry
```math
|j\rangle\ \longmapsto\ h^{-1/2}\sum_i |i\rangle|i,j\rangle .
```

Keep the label pairs untouched. If $`G_t`$ is their reduced state after $`t`$ slots then $`G_t=(I_{i_t}/h)\otimes S_t`$ up to ordering, and $`\mathrm{Tr}_{j_t}\,S_t=G_{t-1}`$, with $`G_0=1`$. Trace preservation gives the second equality even with adaptive choices.

All these matrices are finite. Purify $`S_t`$ successively. A purification of $`S_t`$ also purifies $`G_{t-1}`$ after grouping $`j_t`$ into the purifying space. It is related to the existing purification by an isometry on the private factor, enlarging that space if needed. Applying the displayed slot isometry then purifies $`G_t`$. The final reduced state of labels, surviving register and finite classical record is an extension of the last $`G_t`$ and is realized the same way, discarding any unused purification.

Contract each label pair with $`\sqrt h\sum_{ij}O(U)_{ij}\langle i,j|`$ on the ket and its adjoint on the bra. This is a polynomial identity, with no physical postselection. It recovers the original output for every device and replaces the stored slots in the finite realization by actual oracle calls.

This reduces arbitrary measurement histories to a finite realization for the upper bound on success. Arbitrarily small approximation errors can be absorbed by reducing $`f_0`$ once. Now refine the finite environment and decoder as above. Every branch has a fixed range and includes a coarse ray $`w_b`$ in its record.

### A global limit on derivatives

Let $`D_{ab}`$ be complex-linear right derivatives, defined on Hermitian generators $`B`$ by $`D_B Z=(1/i)\partial_s Z(Ue^{isB})|_{s=0}`$ and extended to matrix units. Put

```math
A=\sum_{j=1}^d D_{j0}D_{0j},\qquad
A'=\sum_{j=1}^d D_{0j}D_{j0},\qquad
H=\frac{2(A+A')}{k}.
```

The [ordered derivative bound, equation (4)](derivatives.md#3-spectral-tails-from-ordered-derivatives) gives, for the full state of polynomial degree at most $`Q'`$ in entries of $`U,\bar U`$ and derivative orders $`1\le j_0\le Q'`$ with $`u\gt (j_0-1)(D+2Q')`$,

```math
\|\mathbf 1_{\{A\ge u\}}\Psi\|^2
\le\frac{(j_0!)^2(eQ'/(2j_0))^{2j_0}}
{\prod_{j=0}^{j_0-1}[u-j(D+2Q')]} .
\qquad\text{(6)}
```

The estimate survives final constant contractions. Here and below norms of functions use normalized Haar measure. On this degree space, $`A'-A= D D_{00}-\sum_{j=0}^d D_{jj}`$ commutes with $`A`$ and has norm at most $`dQ'`$ by summing the weights of the individual tensor factors. As $`Q'/k\to0`$ and $`\limsup Q'/\sqrt{Dk}\le C_1`$, choose $`C_1\lt C_*\lt C_2`$ and take $`u=C_*^2 kD/4`$. For fixed $`j_0`$ the limsup in (6) is bounded by $`(j_0!)^2(e/j_0)^{2j_0}(C_1/C_*)^{2j_0}`$, which tends to zero as $`j_0\to\infty`$. Therefore projection onto

```math
E=\{\text{degree at most }Q',\quad H\le C_2^2D\}
```

loses $`o(1)`$ in total norm. The projection acts only on coefficient functions, so each range $`P_b`$ is preserved. Performing this projection **before** selecting a branch avoids any assumption on the probability of individual records.

### A branch with nonvanishing localized overlap

Set $`u_b(v)=\|P_b\xi(v)\|^2`$ and $`s_b(v)=k(1-|\langle w_b,v\rangle|^2)/D`$. Choose $`\delta\gt 0`$ small compared with $`f_0`$ and a fixed $`K\gt 1/\gamma`$. Use a smooth cutoff $`0\le\chi_b\le1`$ equal to one for $`u_b\ge2\delta,\ s_b\le K`$, zero if $`u_b\le\delta`$ or $`s_b\ge2K`$, with fixed transition widths in the two variables. Before spectral projection, the success contribution on $`u_b\lt 2\delta`$ is at most $`2\delta`$ in total by the range bound. The contribution on $`s_b\gt K`$ is $`o(1)`$ by the coarse experiment. Spectral projection changes the norm of the direct sum of localized overlap amplitudes by $`o(1)`$. Thus, after normalizing one nonzero projected branch, there exist a unit vector function $`\psi\in E`$ in a fixed output range $`P`$, a fixed reference ray $`w`$ and its cutoff $`\chi`$ such that

```math
\|F_\chi\psi\|_2^2\ge c_0\gt 0,\qquad
F_\chi\psi=\chi\,\langle \xi,\psi\rangle ,
\qquad\text{(7)}
```

where $`c_0`$ is independent of dimension. This follows by averaging with the squared branch norms as weights. The projected branch need not be physically realizable.

## 4. The energy remaining after success

For $`1\le j\le d`$ use the real vector fields $`X_j,Y_j`$ of right multiplication by the skew-Hermitian generators

```math
(E_{j0}-E_{0j})/\sqrt k,\qquad i(E_{j0}+E_{0j})/\sqrt k,
```

respectively. Let $`\nabla`$ list these derivatives. They are skew-adjoint under Haar measure and $`H=\nabla^\dagger\nabla=-\sum_j(X_j^2+Y_j^2)`$. Let $`e_j^+,e_j^-`$ be normalized single replacements by $`Ue_j`$ in the direct group and $`\overline{Ue_j}`$ in the conjugate group, respectively, keeping all other factors unchanged. Let $`e_j^{+-}`$ replace one in each group. A replacement means the uniform normalized sum over such slots. Terms with an empty required group are omitted. Direct differentiation gives

```math
\begin{aligned}
X_j\xi&=\sqrt{a_D}\,e_j^++\sqrt{b_D}\,e_j^-,\\
Y_j\xi&=i\sqrt{a_D}\,e_j^+-i\sqrt{b_D}\,e_j^-,\\
H\xi&=2d\,\xi-4\sqrt{a_Db_D}\sum_{j=1}^d e_j^{+-}.
\end{aligned}
\qquad\text{(8)}
```

The second derivatives with two replacements inside one group cancel. Replacements across the two groups add. The extra term has norm $`4\sqrt{a_D b_D d}`$ by orthogonality. The real directional derivative of $`\xi`$ along any unit combination has norm one. Hence $`|\nabla u_b|\le2`$, and $`|\nabla s_b|\le2\sqrt{s_b/D}`$ by differentiation of the ray overlap. In particular $`|\nabla\chi|\le L`$ for a fixed constant, including when $`k/D`$ grows arbitrarily fast.

### Localization without paying the inverse success probability

Let $`W`$ be the isometry of multiplication by $`\xi`$ from scalar to output-valued functions, so $`F_\chi=\chi W^\dagger`$. For smooth scalar $`h`$ the product rule gives

```math
\begin{aligned}
HW h&=W(H+2d)h+\mathcal R h,\\
\mathcal R h&=(H\xi-2d\xi)h
-2\sum_j[(X_j\xi)X_jh+(Y_j\xi)Y_jh].
\end{aligned}
\qquad\text{(9)}
```

The single-replacement vectors are orthonormal across groups and indices. Consequently $`\|\mathcal R h\|_2\le2\sqrt d\,\|h\|_2+\sqrt8\|\nabla h\|_2`$. Indeed the derivative combinations are $`\sqrt{a_D}(X_j+iY_j)h`$ and $`\sqrt{b_D}(X_j-iY_j)h`$. This keeps the cross term in (8) at lower order.

Fix the chart and the range obtained in Section 3. Among all unit vectors in $`E`$ valued in this range, now choose $`\psi`$ maximizing $`\|F_\chi\psi\|_2^2`$. This finite-dimensional enlargement is for an upper bound on success. Its maximum $`\lambda`$ is at least $`c_0`$ by (7). With $`u=W^\dagger\psi`$, the eigenvector equation for the compressed $`F_\chi^\dagger F_\chi`$ gives

```math
\langle W(\chi^2u),H\psi\rangle=\lambda\langle\psi,H\psi\rangle
```

because $`H\psi`$ belongs to the same low space and output range. Move $`H`$ to the first slot and apply (9). Taking real parts and integrating by parts gives the exact identity

```math
\begin{aligned}
\|\nabla(\chi u)\|_2^2+2d\lambda
&=\lambda\langle\psi,H\psi\rangle+\|u\nabla\chi\|_2^2\\
&\quad-\mathrm{Re}\langle\mathcal R(\chi^2u),\psi\rangle .
\end{aligned}
\qquad\text{(10)}
```

Here $`\mathrm{Re}\langle\nabla(\chi^2u),\nabla u\rangle=\|\nabla(\chi u)\|_2^2-\|u\nabla\chi\|_2^2`$. From (8), $`\|\nabla u\|_2\le\|\nabla\psi\|_2+\sqrt{2d}=O(\sqrt D)`$. Thus the two error terms on the right of (10) are $`O(1)`$ and $`O(\sqrt D)`$ respectively. Since $`\lambda\ge c_0`$, the normalized scalar function $`h=F_\chi\psi/\|F_\chi\psi\|_2`$ satisfies

```math
\|\nabla h\|_2^2\le C_2^2D-2d+o(D).
\qquad\text{(11)}
```

Only the lower-order error is divided by the success probability. Bounding the energy globally and dividing the entire bound by that probability would lose the fixed-fidelity result.

### The phase consumes energy

Write $`h=\rho e^{i\theta}`$ locally away from zeros and put

```math
I=\int|\nabla\rho|^2,\qquad J=\int \rho^2|\nabla\theta|^2 .
```

These quantities are defined by the real and imaginary parts of $`\bar h\nabla h/|h|`$ off the zero set, extended by zero there. Weak gradients vanish almost everywhere on a zero set. Thus $`I+J=\|\nabla h\|_2^2`$.

The right commutators are $`[X_j,Y_j]=(2i/k)(D_{jj}-D_{00})`$. With inner products linear in the second argument, integration by parts gives

```math
\begin{aligned}
\sum_j\mathrm{Im}\langle X_j h,Y_j h\rangle
&=\left\langle h,\frac{d D_{00}-\sum_{j=1}^d D_{jj}}{k}h\right\rangle\\
&=d(b_D-a_D)+O(dQ'/k).
\end{aligned}
\qquad\text{(12)}
```

On degree at most $`Q'`$ the unscaled numerator has weights between $`-dQ'`$ and $`dQ'`$. Taking the inner product with the mixed target adds $`d(n-m)`$ to each weight. The cutoff is invariant under all diagonal right phases. Thus it preserves the interval of weights. No definite charge assumption on the branch is required.

The imaginary part in (12) is a sum of products of modulus and phase derivatives, with a quarter rotation of the $`X,Y`$ components. Its absolute value is bounded by $`\sqrt{IJ}`$. Combining with (11) yields

```math
\begin{aligned}
I+J&\le (C_2^2-2+o(1))d,\\
IJ&\ge((a-b)^2-o(1))d^2,\\
I&\le (1/t(a,C_2)+o(1))d .
\end{aligned}
\qquad\text{(13)}
```

The last step uses the larger root in (1). For exact balance the phase bound gives zero at leading order. Then the first inequality alone gives the stated bound on $`I`$.

## 5. How much volume the queries require

Use the [chart of Section 2.1](memory.md#21-a-common-chart-for-both-groups) centered at $`w`$, rotating the direct basis and its conjugate together. Volume below always means $`d\nu(z)=d^{2d}z/\pi^d`$. By construction the pushforward of $`|h|^2dU`$ is supported in the set

```math
S=\{z: |z|^2\le 2KD,\quad \|P\xi(v(z))\|^2\ge\delta\}.
\qquad\text{(14)}
```

Indeed $`1-|\langle w,v\rangle|^2\le2KD/k=o(1)`$ implies the radius bound for all sufficiently large dimensions. Denote the volume of $`S`$ by $`V`$.

### Removing the unused columns and the phase

Let $`m(v)^2`$ be the average of $`\rho^2=|h|^2`$ over the fiber of unitaries with the given first ray. The ray metric used here is normalized by $`ds^2=\|dv\|^2-|\langle v,dv\rangle|^2`$. Averaging satisfies

```math
\frac1k\int|\nabla_{\mathrm{ray}}m|^2\,d\mu_{\mathrm{ray}}\le I .
```

To see this, write the fiber as $`U\mathcal K`$ with $`\mathcal K=\mathrm U(1)\times\mathrm U(d)`$ acting on the right. Its square-root average is the $`L^2(\mathcal K)`$ norm of $`R\mapsto\rho(UR)`$. Differentiate this norm in each horizontal direction at $`U`$. At $`UR`$ the lifted directions are conjugated by $`R^{-1}`$, an orthogonal change of horizontal frame. Summing the squared norm derivative bounds and integrating proves the assertion, since the $`2d`$ base velocities form an orthonormal frame divided by $`\sqrt k`$. The norm inequality holds also for weak derivatives by regularization.

In these coordinates the Haar ray density relative to $`\nu`$ is the constant $`d!/k^d`$ on $`|z|^2\lt k`$. Indeed $`|z|^2/k`$ has the beta law with parameters $`d,1`$ and a uniform independent direction. Direct differentiation gives

```math
ds^2\le\|dv\|^2=\frac{|dz|^2}{k}
+\frac{(\mathrm{Re}\langle z,dz\rangle)^2}{k^2(1-|z|^2/k)}
\le\frac{|dz|^2}{k(1-|z|^2/k)}.
```

The chart is separated from its boundary on $`S`$ for all sufficiently large $`D`$. Put $`b_0(z)=m(v(z))\sqrt{d!/k^d}`$ in the chart and zero outside. It has unit norm in $`L^2(\nu)`$, is supported in $`S`$ and satisfies

```math
\|\nabla_{\mathbb R} b_0\|_2^2
\le \frac{I}{1-2KD/k}
\le(1/t(a,C_2)+o(1))d .
```

### The minimum possible support

The symmetric decreasing rearrangement $`b_0^*`$ of $`b_0`$ is supported on a ball of radius at most $`R=(d!V)^{1/(2d)}`$. It has the same norm and no greater gradient norm by the Euclidean Pólya–Szegő inequality. The gradient comparison follows from coarea, Cauchy–Schwarz on each level and the isoperimetric inequality, with approximation for Sobolev functions. Integrating the divergence of $`z(b_0^*)^2`$ in $`2d`$ real dimensions gives

```math
d\le\||z|b_0^*\|_2\,\|\nabla_{\mathbb R} b_0^*\|_2
\le R\,\|\nabla_{\mathbb R} b_0\|_2 .
```

Using Stirling yields the necessary volume

```math
\boxed{\displaystyle \liminf\frac{\log V}{d}\ge 1+\log t(a,C_2).}
\qquad\text{(15)}
```

The [decoder bound](memory-volume.md) forces a strictly smaller exponent under (5). Together the bounds rule out a nonvanishing score.

[Memory law](memory.md) · [Mixed derivative checks](../../verification/memory_operators.py) · [Proof map](README.md)
