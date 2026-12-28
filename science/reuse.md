# An exact joint transfer from independent devices to repeated Haar

Replacing each occurrence by a fresh draw would also change what the processor knows. Orthogonal projections and interpolation recover the desired tensor power exactly, before taking a fidelity bound.

Constants may depend on fixed word length $`j`$. Write $`N=jk`$, assume $`1\le k\le c_jD`$ for sufficiently small fixed $`c_j\gt 0`$, and put $`u=k/D`$. We work with squared fidelity. Write $`\mathcal C_h`$ for the identity or entrywise conjugation according to the sign at position $`h`$ in application order, and let

```math
y=\mathcal C_j(U)\cdots \mathcal C_1(U)x,\qquad U\sim\mathrm{Haar}(\mathrm U(D)).
```

Fix a processor with purified final state $`\Phi(U)`$, including all failure branches. Write $`\Phi_s`$ for its projection to the symmetric subspace on the $`k`$ output sites. The joint success amplitude $`(\langle y|^{\otimes k}\otimes I)\Phi_s`$ is unchanged by this projection. The projection can be used as a physical filter with failed branches assigned arbitrary default outputs.

For $`0\le m\le k`$ let $`B_m`$ bound the independent-device mean joint fidelity for the same word and $`m`$ output sites in every dimension $`d'`$ between $`D/(100j)`$ and $`D/j`$, with budget $`2jQ`$ to allow for purified adaptive choices of query direction. Set $`B_0=1`$. We prove

```math
\boxed{\displaystyle
\mathbb E_U F_k\le C_j^k\max_{0\le t\le k} u^t B_{k-t}.}\qquad\text{(1)}
```

For all-direct words with $`Q\lt jk`$, $`B_m`$ may instead bound the one-device target $`Ax`$ in the same dimension range with only $`\lfloor Q/j\rfloor`$ calls. The extra factor for this refinement is absorbed in $`C_j^k`$.

In particular, an independent bound $`B_m\le [C_j(m/D+Q^a/(mD^{a-1}))]^m`$ for $`m\ge1`$ yields

```math
\mathbb E F_k\le
\left[C_j\left(\frac kD+\frac{Q^a}{kD^{a-1}}\right)\right]^k.
```

Indeed $`(k/m)^m\le e^{k/e}`$. If the independent bound requires $`m\le c'_j d'`$, shrink $`c_j`$ once. For all-direct words the bound $`B_m\le C_j^k u^{(m-\lfloor Q/j\rfloor)_+}`$ gives $`C_j^k u^{(k-\lfloor Q/j\rfloor)_+}`$. All bounds may be capped at one.

## 1. Two interpolation facts

Take a grid of $`4n+4`$ equally spaced integer ranks in an interval of ranks proportional to the ambient dimension, away from zero, with spacing comparable to the ambient dimension divided by $`n+1`$. Any subset of $`n+1`$ nodes interpolates a polynomial of degree at most $`n`$ at either ambient endpoint with sum of absolute coefficients at most $`C^n`$ for $`n\ge1`$. In the Lagrange formula the denominators at the $`i`$th selected node are bounded below by the spacing to the power $`n`$ times $`i!(n-i)!`$, with $`0\le i\le n`$. Numerators are bounded by the ambient dimension to the power $`n`$. The same estimate holds extrapolating in reciprocal rank to zero, since transformed spacings are bounded below by a constant times the transformed interval length divided by $`n+1`$. Such grids exist for all degrees $`O_j(k)`$ used here by taking $`c_j`$ small.

In particular, for two polynomials $`f,g`$ of degree at most $`n`$, nonnegative on the grid, with $`f(0),g(d)\ge0`$ in ambient dimension $`d`$,

```math
f(0)g(d)\le C^n\mathop{\mathrm{avg}}_{r\text{ on grid}} f(r)g(r).\qquad\text{(2)}
```

Indeed put aside the nodes at which $`f(r)\lt f(0)/(2C^n)`$ and likewise for $`g`$. There are at most $`n`$ of each by interpolation. The remaining nodes give (2), with a changed constant.

We also need a reverse product estimate. For a tuple of independent Haar matrices $`H`$, let $`f,g`$ be nonnegative functions polynomial in the entries and conjugates, invariant under scalar multiplication of each matrix by a phase. If their combined degree is at most $`n`$, then

```math
(\mathbb E f)(\mathbb E g)\le C^n\mathbb E(fg).\qquad\text{(3)}
```

Take independent Haar tuples $`H,H'`$ and write $`W=H'H^\dagger`$ componentwise, independent of $`H`$. Each unitary in $`W`$ is, up to a phase, a product of four Hermitian involutions. Diagonalize after removing a scalar so the determinant is one. Such a diagonal matrix is the product of adjacent two-coordinate factors $`(z,z^{-1})`$ using successive cumulative diagonal products $`z`$. Group the odd and even pairs separately. Each disjoint group is the product of two involutions by multiplying the pair diagonal by the swap on each pair and then by the swap again. Use identity on unused coordinates. All choices may be made measurably by ordering eigenvalues and completing orthogonal bases in coordinate order.

Replace each involution $`2P-I`$ by $`P+e^{it}(I-P)`$ in these products, and multiply $`H`$ on the left by the resulting tuple. This gives a path from $`H`$ to $`H'`$ up to phases. At each fixed time it has Haar law conditional on $`W`$. Along the path the functions are trigonometric polynomials of combined degree at most $`4n`$. A nonzero trigonometric polynomial $`p`$ of degree $`b`$ has

```math
\|p\|_\infty\le 2^{2b}\exp\left(\int_0^{2\pi}\log|p(t)|\,\frac{dt}{2\pi}\right).
```

Multiply by $`e^{ibt}`$ and factor the ordinary polynomial. A factor $`z-w`$ has maximum at most $`2\max(1,|w|)`$ on the circle and geometric mean $`\max(1,|w|)`$ by the elementary circle mean formula. Consequently the mean of the product along the path is at least $`2^{-8n} f(H)g(H')`$ by the arithmetic-geometric mean inequality. If a factor vanishes identically this still holds. Average to prove (3).

## 2. A weighted estimate for projected words

Fix pairwise orthogonal rank-$`d`$ projections $`P_h`$ on $`\mathbb C^D`$, for $`D/(4j)\le d\le D/(2j)`$, and put

```math
w_P(U)= \mathcal C_j(UP_j)\cdots \mathcal C_1(UP_1)x .
```

Let $`W`$ be any specified scalar polynomial in entries of $`U,\bar U`$ of degree at most $`N`$, with coefficients allowed to depend on $`P`$. For the first $`m`$ sites define

```math
L_P(U)=\| (\langle w_P(U)|^{\otimes m}\otimes I)\Phi_s(U)\|^2 .
```

We claim

```math
\begin{aligned}
&\mathbb E_U |W(U)|^2 L_P(U)\\
&\le C_j^k B_m\,
\sup_{P'}\mathbb E_U\left|W\left(U(I-\textstyle\sum_h P'_h)\right)\right|^2,
\end{aligned}\qquad\text{(4)}
```

where the supremum uses arbitrary rank-$`r_0`$ subprojections $`P'_h\le P_h`$ with $`d/4\le r_0\le d/2`$, the same rank in each cell.

First hold $`U`$ fixed. Draw the $`P'_h`$ independently uniformly at rank $`r_0`$ within each $`P_h`$. The expectations over $`P'`$ of

```math
f=\left|W\left(U(I-\textstyle\sum_hP'_h)\right)\right|^2,
\qquad g=L_{P'}(U)
```

are polynomials in $`r_0`$ of degrees at most $`2N`$. Indeed a projection is a sum of $`r_0`$ rank-one projections onto columns of a Haar basis. Expanding any monomial and grouping equal column labels gives falling factorials of $`r_0`$ by exchangeability. This also gives the correct values at $`0,d`$. Apply (2) to the two expectations, then (3) to replace their product at each grid rank by $`C_j^k\mathbb E_{P'}(fg)`$. Both functions are invariant under basis phases and have combined degree $`O(N)`$ in the Haar bases. This bounds $`|W(U)|^2L_P(U)`$ by $`C_j^k`$ times an average of $`fg`$.

For fixed $`P'`$ use isometries $`J_h`$ onto their ranges and decompose

```math
U=V\left[I-\sum_hP'_h+\sum_h J_h A_h J_h^\dagger\right]
```

with $`V`$ Haar and the $`A_h`$ independent Haar of dimension $`r_0`$. The device $`U`$ is exactly Haar. Now $`f`$ depends only on $`V`$ and $`P'`$. At fixed $`V`$ each query to $`U`$ or its adjoint costs at most $`j`$ controlled device calls, or $`2j`$ for a coherently selected direction. The projected path is an independent word with known interleaved contractions, an initial vector of norm at most one and a final known isometry. For instance the $`h`$th contraction for $`h\gt 1`$ is $`\mathcal C_h(J_h)^\dagger \mathcal C_{h-1}(VJ_{h-1})`$.

One must expand each interleaving into a mean of **identical unitary tensor powers**. For a singular value $`0\le s\lt 1`$, take a unit-circle random variable with density $`(1-s^2)/(2\pi|1-se^{it}|^2)`$, whose $`b`$th ordinary moment is $`s^b`$ for every integer $`b\ge0`$ by geometric expansion. Use the constant one for $`s=1`$. Independent such phases in the singular value decomposition give $`L^{\otimes m}=\mathbb E T^{\otimes m}`$ for a random unitary $`T`$. Use independent choices between layers. Known unitaries are absorbed on the right into the next device, conjugating the known gate when its sign requires it. Haar law and query counts are unchanged. A known initial unit vector can be absorbed the same way. Decode the terminal isometry with any fixed default on the complement. Jensen's inequality for the squared partial amplitude therefore gives $`\mathbb E_A g\le B_m`$ for every fixed $`V`$. Integrating proves (4).

For all-direct words with $`Q\lt jk`$, expand each query of the original purified circuit as a sum of at most $`2j+1`$ contraction terms, one per active block and direction and one for the complement including any disabled controls. Every expanded branch uses at most $`Q`$ small-device calls in total, so some device receives at most $`\lfloor Q/j\rfloor`$. Fix the remaining devices in that branch after replacing the interleavings by known unitaries as above. The tested vector is now an isometric image of the selected device on a known input. Each branch contraction is implementable with a success flag and failed branches counted. Applying the triangle inequality in the joint amplitude norm costs at most $`(2j+1)^Q\le C_j^k`$ before squaring. This gives the refined version of (4).

## 3. Reconstruct all copies in one identity

Place one slot immediately before each of the $`N`$ occurrences of $`U`$ or $`\bar U`$ in $`y^{\otimes k}`$. The slot at layer $`h`$ receives $`P_h`$ in the underlying coordinates. In a plus layer the row end faces the following $`U`$ and the column end faces the preceding segment. In a minus layer exchange the ends, since $`\bar P_h=P_h^T`$. Thus insertion is a fixed linear map $`\mathcal L_U`$ from operators on $`(\mathbb C^D)^{\otimes N}`$ to $`k`$-output tensors. In particular

```math
\mathcal L_U(I)=y^{\otimes k},\qquad
\mathcal L_U(\mathcal P)=w_P(U)^{\otimes k},
\qquad \mathcal P=\bigotimes_{h=1}^j P_h^{\otimes k}.
```

Use one random Haar basis of $`\mathbb C^D`$ to choose the mutually orthogonal cells of rank $`d`$ and let $`M_d=\mathbb E_P\mathcal P`$. For a permutation $`\pi`$ of the slots write $`T_\pi`$ for its tensor permutation and $`|\pi|=N-\#\mathrm{cycles}(\pi)`$, counting all singleton cycles. Define

```math
G_D=\sum_{\pi\in S_N}D^{-|\pi|}T_\pi,
\qquad
G_{d,H}=\sum_{\sigma\in H} d^{-|\sigma|}T_\sigma,
\qquad H=(S_k)^j .
```

Then

```math
M_d G_D=(d/D)^N G_{d,H}.\qquad\text{(5)}
```

Indeed $`M_d`$ commutes with all unitary tensor powers, hence is a linear combination of the $`T_\pi`$. For completeness, commuting with $`\exp(itA)^{\otimes N}`$ for every Hermitian $`A`$ gives commutation for complex $`t`$ by analyticity and hence for invertible tensor powers by polar decomposition. On $`e_1\otimes\cdots\otimes e_N`$, diagonal phases force the image to be a linear combination of permutations. Apply invertible tensor powers and use density of independent $`N`$-tuples since $`N\le D`$. This proves the representation and also uniqueness. The coefficient of $`T_\tau`$ in $`M_d G_D`$ is $`D^{-N}\mathrm{Tr}(T_\tau^\dagger M_d)`$ since $`\mathrm{Tr} T_\pi=D^{N-|\pi|}`$. The trace against $`\mathcal P`$ factors on cycles, giving $`d^{N-|\tau|}`$ for $`\tau\in H`$ and zero otherwise by orthogonality. This proves (5).

Extrapolate the polynomial $`G_{d,H}`$ in $`1/d`$ to zero on a grid of admissible $`d`$ from §2. Its constant coefficient is the identity. The interpolation bound gives weights $`\lambda_d`$ with $`\sum_d |\lambda_d|\le C_j^k`$ such that

```math
y^{\otimes k}=\sum_d\lambda_d(D/d)^N\,
\mathbb E_P \sum_{\pi\in S_N} D^{-|\pi|}
\mathcal L_U(\mathcal P T_\pi).\qquad\text{(6)}
```

In particular the inversion is performed once. The terms carry no inverse moment coefficients and no additive collision error.

## 4. Bounding one rewiring

Multiplication by $`T_\pi`$ rewires the column ends, leaving a matrix $`P_h`$ on each new link with the label $`h`$ of its row slot. Say $`r`$ slots move, in $`t`$ original copies. Set $`m=k-t`$. The $`m`$ untouched copies contribute exactly $`w_P(U)^{\otimes m}`$. Cutting at the moved slots in the other copies leaves $`t`$ initial segments containing $`x`$, $`t`$ terminal segments containing outputs and $`r-t`$ internal segments. An internal segment contains at least one occurrence of a device. Joining the cut ends by the rewired links makes disjoint paths and closed loops. The number $`b`$ of paths joining two outputs equals the number joining two inputs. Write

* $`b_0`$ for the number joining two inputs with no internal segment,
* $`h_1`$ for the number of closed loops using one internal segment,
* $`h_2`$ for the number using at least two internal segments, and $`h=h_1+h_2`$.

Counting internal segments gives

```math
r-t\ge b-b_0+h_1+2h_2 .\qquad\text{(7)}
```

Transposes occur when a segment is traversed backwards. They preserve matrix norm. Paths from input to output thus give vectors of norm at most one. Write $`W(U)`$ for the product of all input-input scalars and closed-loop traces, with the actual $`P`$ fixed. Its total degree in $`U,\bar U`$ is at most $`N`$, so (4) applies. The two-output paths represent vectors $`\mathrm{vec} M_i`$ for matrices of operator norm at most one.

### Symmetric projection of the two-output paths

Since the tested processor was projected onto the symmetric subspace, we may project the $`2b`$ sites of these paths onto their own symmetric subspace before taking norms. Uniformly over the matrices, even if chosen as functions of $`U,P`$,

```math
\begin{aligned}
&\left\|\Pi_{\mathrm{sym},2b}\bigotimes_{i=1}^b\mathrm{vec} M_i\right\|^2\\
&\le \frac{4^b b! D(D+1)\cdots(D+b-1)}{(2b)!}
\le C^k (D/k)^b.
\end{aligned}\qquad\text{(8)}
```

The case $`b=0`$ uses value one. For standard complex Gaussian $`g`$ the left side equals $`\mathbb E\prod_i |g^T M_i g|^2/(2b)!`$ by Wick's identity. For each $`M`$ replace it by its symmetric part and subtract the mean-zero $`v^TMv`$ for independent $`v`$ inside Jensen's inequality. The difference is $`2g_+^T M g_-`$ for independent standard $`g_\pm=(g\pm v)/\sqrt2`$. Conditioning on $`g_+`$ proves

```math
\mathbb E|g^T M g|^{2b}\le 4^b b!\,\mathbb E\|g_+\|^{2b}.
```

Use Hölder over the $`b`$ factors and $`(k/b)^b\le e^{k/e}`$ to obtain (8). This step bounds the two-output factors before applying (4), so they require neither independence nor any moment hypothesis on the processor.

### Scalar moments after hiding subprojections

We need the right side of (4) with $`S=I-\sum_h P'_h`$,

```math
\mathbb E_U|W(US)|^2\le
C_j^k (k/D)^{b_0}(Dk)^{h_1}D^{2h_2}.\qquad\text{(9)}
```

This is uniform over fixed $`P,P'`$. Long loops cost at most $`D`$ apiece in amplitude and input-input paths with internal segments cost at most one. We prove the other bounds in $`L^{2N}`$ and then use Hölder. The number of scalar factors is at most $`N`$, since each uses a distinct rewired link.

Write $`Q_i=P_i-P'_i=SP_i=P_iS`$. Along an unbroken initial segment, the successive vectors are

```math
v_0=x,\qquad v_i=\mathcal C_i(UQ_i)v_{i-1}.
```

Each underlying input $`Q_i \mathcal C_i(v_{i-1})`$ belongs to a fixed subspace orthogonal to the preceding underlying inputs. Reveal $`U`$ on these inputs in order, omitting any zero vector. Conditional on all earlier revelations the next image is uniform at the specified radius in the remaining range, by Haar invariance. Its radius is at most one, and the remaining dimension is at least $`D-j`$. The conditional $`L^{2N}`$ norm of an inner product of this image or its conjugate with any earlier measurable vector of norm at most one is at most

```math
\begin{aligned}
&\left(\frac{N!}{(D-j)(D-j+1)\cdots(D-j+N-1)}\right)^{1/(2N)}\\
&\le C_j\sqrt{k/D}.
\end{aligned}\qquad\text{(10)}
```

This uses the standard complex sphere moment, obtained by dividing a complex Gaussian coordinate moment by the matching radial moment.

For an input-input path with no internal segment, its two cuts must be at opposite signs because one cut end is a row and the other is a column. Hence they are at distinct layers $`a\ne b`$. The two initial segments are prefixes of the same projected word, of lengths $`a-1`$ and $`b-1`$. If $`a`$ is the minus layer and $`b`$ the plus layer the scalar is $`v_{a-1}^T P_a v_{b-1}`$. Expose through the shorter prefix and up to the last image of the longer one. Bound that last image by (10). This pays $`C_j\sqrt{k/D}`$ in amplitude even if one prefix is empty.

For a loop with just one internal segment, the two cuts are at layers $`a\lt b`$ of the same copy, with equal signs because the outgoing end at $`a`$ connects to the incoming end at $`b`$. Traversing forward around that loop gives the trace of

```math
\mathcal C_{b-1}(UQ_{b-1})\cdots \mathcal C_{a+1}(UQ_{a+1}) \mathcal C_a(UQ_i),
```

where $`i=a`$ if the common sign is plus and $`i=b`$ if it is minus. The product preceding $`\mathcal C_a(UQ_i)`$ may be empty. Crucially all the indicated input subspaces are distinct. For each diagonal entry start at the corresponding coordinate vector and use the same exposure, bounding the final image by (10). Summing over coordinates costs $`C_j\sqrt{Dk}`$ in amplitude. This proves (9). Repeated use of the same $`U`$ among different scalars is harmless by Hölder.

### Combining the factors

Let $`A_{\pi,P}(U)`$ be the partial amplitude obtained by testing $`\Phi_s(U)`$ against $`\mathcal L_U(\mathcal P T_\pi)`$. By symmetry put the $`m`$ untouched sites first. Cauchy–Schwarz on the remaining outputs and (8) give

```math
\|A_{\pi,P}(U)\|^2\le C^k (D/k)^b |W(U)|^2 L_P(U).
```

Apply (4) and (9). With $`u=k/D`$,

```math
\begin{aligned}
\mathbb E_U\|A_{\pi,P}\|^2
&\le C_j^k B_m\, u^{-(b-b_0)}(Dk)^{h_1}D^{2h_2}\\
&= C_j^k B_m\, k^{2h} u^{-(b-b_0+h_1+2h_2)}\\
&\le C_j^k B_m\, k^{2h} u^{-(r-t)}
\end{aligned}\qquad\text{(11)}
```

by (7). The bound is uniform in $`P`$.

## 5. The permutation sum

The needed counting estimate is

```math
\sum_{\pi\in S_N} k^{h(\pi)-|\pi|}\le C_j^k .\qquad\text{(12)}
```

Here $`h`$ counts closed physical loops, unchanged if the uncut links at fixed slots are included in the description. For clarity, pair the $`2N`$ ends of slots first by their original slot pairs and separately by the physical links through successive gates, leaving the initial and terminal ends free. Give each original pair one row label in $`[k]`$, and each physical link one column label in $`[k]`$, fixing free columns to one. Put an entry of a real $`k\times k`$ standard Gaussian matrix $`G`$ at each end with these labels. Summing the expectation of the product over labels gives

```math
\mathbb E\left[\big(((G^TG)^j)_{11}\big)^k\right].
```

In the Wick expansion, each matching connecting row ends to column ends represents one permutation. Equating the two kinds of labels along this matching gives $`k^{N-|\pi|+h(\pi)}`$. All other matchings contribute nonnegative amounts. The expectation is bounded by $`\mathbb E\|G\|^{2N}\le(C_j k)^N`$. For example, use $`1/4`$-nets of the two real unit spheres of size at most $`9^k`$ each. The operator norm is at most twice the largest absolute bilinear form on the nets, and the $`2N`$th moment of their maximum is at most $`9^{2k}(2N-1)!!`$. Divide by $`k^N`$ to obtain (12).

Finally $`2|\pi|\ge r`$ since each nontrivial cycle of length $`l`$ contributes $`l-1\ge l/2`$. From (11)

```math
\begin{aligned}
&D^{-|\pi|}\|A_{\pi,P}\|_{L^2(U)}\\
&\le C_j^k k^{h-|\pi|} u^{|\pi|-(r-t)/2}\sqrt{B_{k-t}}\\
&\le C_j^k k^{h-|\pi|}\max_t\sqrt{u^t B_{k-t}}.
\end{aligned}
```

Apply the triangle inequality in (6), use (12), $`\sum_d|\lambda_d|\le C_j^k`$ and $`(D/d)^N\le(4j)^N`$. Squaring gives (1), with exponential loss only once across the full tensor power.

[Back to the scientific guide](README.md) · [Verification](../verification/README.md)
