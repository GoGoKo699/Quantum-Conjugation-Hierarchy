# Part VIII. Why an index-only exact curve fails

## Statement

In the [word model](../README.md) let the same Haar unitary of dimension $`D`$ generate every letter of a fixed word of length $`j`$. Use either $`U`$ or $`\bar U`$ as each target letter, starting at a prescribed real unit basis vector $`x`$. Write $`v(U)`$ for the target direction and $`F^\star`$ for the supremum of the Haar mean squared overlap with $`v(U)^{\otimes k}`$, including all failures.

For **every** fixed word, as $`D,k\to\infty`$ with no condition on their ratio,

```math
\limsup\frac{Q(D+Q-1)}{kD}\lt j
\quad\Longrightarrow\quad F^\star\longrightarrow0.
\qquad\text{(1)}
```

Consequently nonvanishing joint overlap requires a sufficiently large degree budget. It does not give a matching algorithm. As a polynomial-degree bound, it cannot detect the additional cost imposed by the absence of a conjugate query port.

### Consequences

* At $`k/D\to\rho\in(0,\infty)`$, the limit is zero when $`Q/\sqrt{kD}\to c`$ and $`c^2+c/\sqrt\rho\lt j`$. For $`k/D\to\infty`$ the sufficient condition for vanishing becomes $`c\lt \sqrt j`$.
* At $`k=o(D)`$ the criterion becomes $`\limsup Q/k\lt j`$. For all-direct words [Theorem A](../README.md) already implies vanishing in this range, and $`jk`$ calls give exact output. For a word with a minus, the existing sparse logarithmic converse is stronger.
* At $`k=D`$ and $`Q=\lfloor 2.1D\rfloor`$, this excludes nonvanishing overlap for a run of seven minus letters. [Theorem 1](README.md) gives convergence to one for a single minus. Both have $`a=2`$.

The [sign argument](../exponential.md) proves an exponential bound when $`Q\le\sqrt{k\min(k,D-1)}/512`$. That result gives a rate. Equation (1) gives a larger certified range at comparable or larger batch sizes, with no rate asserted. The real-rotation degree bound in [the exact preparation bound](../attainment.md) uses exact correctness and by itself does not imply vanishing Haar mean fidelity.

## Proof

All function norms below use normalized Haar measure. Let $`H_b`$ be an orthonormal basis of Hermitian matrices for the trace inner product. It is also an orthonormal complex basis for all matrices under the Hilbert–Schmidt inner product. Write $`\partial_b`$ for the derivative at $`e^{itH_b}U`$ at $`t=0`$, and $`L=-\sum_b\partial_b^2`$. Haar invariance gives integration by parts. We use

```math
\sum_b H_b A H_b=\mathrm{tr}(A)I,
\qquad \sum_b H_b A H_b^T=A^T.
```

These follow from $`\sum_b (H_b)_{rs}(H_b)_{tu}=\delta_{ru}\delta_{st}`$.

### 1. Spectral cutoff

Purify the processor retaining all private registers, with idle slots padding every branch to $`Q`$. Its output $`\Psi(U)`$ has pointwise norm one. Every amplitude is a polynomial of total degree at most $`Q`$ in entries of $`U,\bar U`$ because adjoint calls only transpose the conjugate entries. This allows coherent controlled choices for the upper bound. With arbitrary workspace the function is still a finite sum of scalar monomials times fixed vectors.

On such functions the spectrum of $`L`$ lies in $`[0,Q(D+Q-1)]`$. Each monomial is a matrix coefficient of a tensor product of $`q\le Q`$ copies of the defining or conjugate representation. The left derivative inserts generators $`iH_b`$ or $`-i\bar H_b`$. In the negative sum of squares each individual factor contributes $`DI`$. Each ordered pair of distinct factors contributes the swap for equal signs, or $`-|\Omega\rangle\langle\Omega|`$ for opposite signs, where $`\Omega=\sum_i e_i\otimes e_i`$. Each ordered-pair contribution is bounded above by the identity. Diagonalizing this positive sum on the tensor representation gives the stated spectral bound on its coefficients and hence on their span.

### 2. Energy of the ray

Write $`v_p`$ for the prefix through letter $`p`$, with $`v_0=x`$, and $`A_p`$ for the suffix after letter $`p`$, so $`v=A_p v_p`$. Put $`H_b^{(+)}=H_b`$, $`H_b^{(-)}=\bar H_b`$ and interpret a sign as $`\pm1`$. Then

```math
\partial_bv=i\sum_{p=1}^j \sigma_p A_p H_b^{(\sigma_p)}v_p.
```

The operator with columns $`\partial_b v`$ has norm at most $`j`$, since either operation $`c\mapsto\sum_b c_b H_b^{(\pm)}`$ preserves the Hilbert–Schmidt norm and application to a unit vector is contractive. Write $`\partial_bv=\alpha_bv+w_b`$, with $`w_b\perp v`$. Then $`\alpha_b`$ is imaginary, $`\sum_b|\alpha_b|^2\le j^2`$ and $`W=[w_b]_b`$ has operator norm at most $`j`$. In particular

```math
V=\sum_b\|w_b\|^2\le j^2D,\qquad
\big\|\textstyle\sum_b w_b\otimes w_b\big\|=\|WW^T\|_{\mathrm{HS}}\le j^2\sqrt D.
```

Also $`\|Lv\|\le j^2D`$ directly by the product rule. Indeed single-letter terms have norm $`D`$, and each ordered pair inserts $`\sum_b H_b^{(s)} A H_b^{(t)}`$ for an intervening unitary $`A`$, of norm at most $`D`$ by the contraction identities.

We claim $`V/D\to j`$ in $`L^1`$. Diagonal terms in $`\sum_b\|\partial_bv\|^2`$ total $`jD`$. Opposite-sign cross terms have magnitude at most one by the transpose identity. For $`p\lt q`$ with equal signs, the magnitude is at most $`D|\langle v_p,v_q\rangle|`$. Finally subtraction of $`\sum_b|\alpha_b|^2`$ costs at most $`j^2`$.

To check the needed prefix overlaps, let $`C_p`$ be identity or complex conjugation according to sign $`p`$. Reveal $`a_p=C_p v_{p-1}`$ and $`b_p=U a_p`$, so $`v_p=C_p b_p`$. Let $`S_h`$ be the span of $`x,b_i,\bar b_i`$ for $`i\le h`$. Conditional on the previous pairs, the unexposed block of $`U`$ is Haar on the orthogonal complements. For $`p\ge2`$ all earlier inputs belong to $`S_{p-2}`$. The known part of $`b_p`$ thus has norm at most $`M_{p-1}`$, where $`M_h=\|P_{S_{h-1}} b_h\|`$. The new part has uniform direction in at least $`D-p+1`$ dimensions and length at most one. Consequently $`\mathbb E M_p\le\mathbb E M_{p-1}+\sqrt{(2p-1)/(D-p+1)}`$ with $`M_0=0`$, also at the initial step. Since $`S_{q-1}`$ is invariant under conjugation, $`|\langle v_p,v_q\rangle|\le M_q`$ for $`p\lt q`$. This proves the claim with error $`O_j(D^{-1/2})`$.

### 3. Projection estimates uniform in the batch size

Put $`f=v^{\otimes k}`$, $`P=ff^\dagger`$ and $`R=I-P`$, tensoring output operators with the workspace identity when needed. Define $`u_b=R\partial_bf`$. For $`z\perp v`$ let $`Jz`$ be the normalized sum over the $`k`$ possible locations of $`z`$ among $`k-1`$ factors $`v`$. This is an isometry. Then $`\partial_b f=k\alpha_bf+u_b`$, with $`u_b=\sqrt k Jw_b`$. In particular

```math
\partial_bP=u_bf^\dagger+fu_b^\dagger,\qquad
\|[u_b]_b\|_{\mathrm{op}}\le j\sqrt k,\qquad
\sum_b\|u_b\|^2=kV.
```

One must cancel the common phase before estimating second derivatives, particularly if $`k`$ is much larger than $`D`$. The product rule gives

```math
R(LP)R=-2\sum_bu_bu_b^\dagger,\qquad
R(LP)f=RLf+2k\sum_b\alpha_b u_b .
```

In $`RLf`$ the single-factor terms have combined norm at most $`\sqrt k\|Lv\|`$. The ordered two-factor terms with exactly one $`w_b`$ equal $`-2(k-1)\sum_b\alpha_b u_b`$, cancelling the large coefficient above. Those with two $`w_b`$ have norm at most $`2\sqrt{\binom k2}\,j^2\sqrt D`$, since distinct unordered pairs of locations are orthogonal. Thus

```math
\|R(LP)\|_{\mathrm{op}}\le j^2\left(2k+\sqrt k D+2\sqrt k+2\sqrt{\binom k2}\sqrt D\right)=o(kD).
```

Let $`Z`$ have the same spectral cutoff as $`\Psi`$ with bounded $`L^2`$ norm, and assume $`Q(D+Q-1)/(kD)\le c\lt j`$. Then $`\|\nabla Z\|_2=O(\sqrt{kD})`$ by integration by parts. Since $`R(\partial_bP)=u_bf^\dagger`$, the operator with block entries $`R(\partial_bP)`$ arranged in one row has norm at most $`j\sqrt k`$, also with private registers present. Hence

```math
\|RL(PZ)\|_2\le\|R(LP)\|_\infty\|Z\|_2+2j\sqrt k\|\nabla Z\|_2=o(kD).
```

Using $`R\partial_b(PZ)=u_b f^\dagger Z`$ and self-adjointness,

```math
\begin{aligned}
\mathop{\mathrm{Re}}\langle L Z,PZ\rangle
&=\|\nabla(PZ)\|_2^2+\mathop{\mathrm{Re}}\langle RZ,RL(PZ)\rangle\\
&\ge k\int V\|PZ\|^2\,dU-o(kD).
\end{aligned}
\qquad\text{(2)}
```

### 4. From energy to vanishing overlap

Set $`T=L/(kD)`$ and $`Z_n=T^n\Psi`$ for each fixed integer $`n\ge0`$. On the relevant spectral space $`0\le T\le c`$ and $`\|Z_n\|_2\le c^n`$. To replace $`V/D`$ by $`j`$ in (2), the pointwise boundedness of $`\Psi`$ must be used. A mere $`L^2`$ estimate on $`Z_n`$ would allow concentration on exceptional Haar draws.

For $`h\gt 0`$ fixed approximate $`Z_n`$ by $`Z_{n,h}=[(I-e^{-hT})/h]^n\Psi`$. The scalar approximants converge uniformly to $`t^n`$ on $`[0,c]`$ as $`h\downarrow0`$, uniformly controlling the $`L^2`$ approximation error. The heat operator is contractive in the pointwise supremum norm, so $`\|Z_{n,h}\|_\infty\le(2/h)^n`$. For completeness, each $`\exp(s\partial_b^2)`$ averages translations along the one-parameter subgroup with a centered Gaussian of variance $`2s`$. The product formula on the finite-dimensional scalar polynomial space gives the contraction for $`e^{-hT}`$.

Thus $`\int(V/D-j)\|PZ_{n,h}\|^2\,dU\to0`$ at fixed $`h`$. The difference on replacing $`Z_{n,h}`$ by $`Z_n`$ is bounded by $`(j^2+j)\|Z_n-Z_{n,h}\|_2(\|Z_n\|_2+\|Z_{n,h}\|_2)`$. Taking the large-dimension limit first and then $`h\downarrow0`$ gives the replacement.

Now divide (2) by $`kD`$. Cauchy–Schwarz yields

```math
j\|PZ_n\|_2^2\le \mathop{\mathrm{Re}}\langle PZ_{n+1},PZ_n\rangle+o(1)
\le\|PZ_{n+1}\|_2\|PZ_n\|_2+o(1).
```

For $`s_n=\limsup\|PZ_n\|_2`$ this implies $`j s_n\le s_{n+1}`$, including the case $`s_n=0`$. Therefore $`s_0\le(c/j)^n`$ for every fixed $`n`$. Sending $`n\to\infty`$ proves $`\|P\Psi\|_2^2\to0`$. The argument applies to every sequence of processors, including a sequence approaching the optimal values, which proves (1).

## Checks and remaining gap

The proof uses the full joint projector, retains arbitrary workspace and takes the fixed power limit only after the large-dimension limit. The improved budget range concerns vanishing probability and supplies neither an exponential rate nor a matching threshold constant. The comparison between different words does not rule out a sharp sparse curve for a fixed conjugated word.

[Threshold theorems and proof map](README.md) · [General word bounds](../README.md) · [Verification](../../verification/README.md)
