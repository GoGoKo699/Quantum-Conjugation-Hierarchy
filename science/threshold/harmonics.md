# Part II. Preparing the harmonic components of the target

## 1. The two-query coupling for general occupation numbers

For the branching rules see [Part IV](chain.md), Sections 1–2. Assume $`D\ge3`$ and set $`x=e_D`$ by a real permutation. Put $`v=Ux`$ and $`K=\mathrm U(D-1)`$ acting on $`x^\perp`$. Write $`(p,-q)`$ for the $`D`$-entry signature $`(p,0,\ldots,0,-q)`$ when $`p,q\ge0`$. The $`K`$-invariant subspace of an irreducible representation $`V_\lambda`$ is one-dimensional precisely for such signatures, by interlacing with zero. Fix its unit vector $`h_\lambda`$ in advance and write

```math
\phi_{p,q}(U)=\pi_{(p,-q)}(U) h_{(p,-q)} .
```

Its phase convention is arbitrary but fixed. For an edge from $`(p,q)`$ to $`(p+1,q+1)`$, put

```math
\nu=(p,-q-1),\qquad
\lambda=\nu+e_D=(p,-q),\qquad
\lambda'=\nu+e_1=(p+1,-q-1).
```

The one-box rule provides known isometric intertwiners $`I_\lambda\colon V_\lambda\to V_\nu\otimes V`$ and $`I_{\lambda'}\colon V_{\lambda'}\to V_\nu\otimes V`$, where $`V=\mathbb C^D`$ is the defining representation. Their images are orthogonal. The $`K`$-invariant part of $`V_\nu\otimes V`$ has exactly the two basis vectors

```math
a=I_\lambda h_\lambda,\qquad b=I_{\lambda'}h_{\lambda'}.
```

Indeed among the admissible signatures $`\nu+e_i`$ only $`i=1,D`$ can interlace zero. The subspace in this plane with final register in direction $`x`$ is the line through $`z=h_\nu\otimes x`$. The projector $`I\otimes xx^\dagger`$ preserves the plane since it commutes with $`K`$.

For $`T=\sum_{i,j}d\pi_\nu(E_{ji})\otimes E_{ij}`$ the one-box Casimir calculation in [Part IV](chain.md), Section 3 gives eigenvalues $`-q-D`$ on $`a`$ and $`p`$ on $`b`$. Its expectation on $`z`$ is $`p-q-1`$. Indeed the compression is $`d\pi_\nu(E_{DD})`$ and the sum of the other diagonal generators annihilates the $`K`$-invariant line. Hence

```math
s^2=|\langle a,z\rangle|^2=\frac{q+1}{D+p+q},
\qquad
t^2=|\langle b,z\rangle|^2=\frac{D+p-1}{D+p+q}.
\qquad\text{(1)}
```

Choose known phases so $`z=sa+tb`$, with $`s,t\ge0`$. In these coordinates the reflection $`I\otimes(2xx^\dagger-I)`$ acts on the plane by

```math
\begin{pmatrix}2s^2-1&2st\\2st&1-2s^2\end{pmatrix}.
```

The physical circuit follows from equivariance. Encode the two input irreducible spaces by the two intertwiners. The encoded basis states are $`(\pi_\nu(U)\otimes U)a`$ and $`(\pi_\nu(U)\otimes U)b`$. On the defining register apply $`U^\dagger`$, the reflection about $`x`$, then $`U`$. Decode on the direct sum of the two intertwiner images. This gives exactly the displayed matrix on the two harmonic states, with known phases. More generally replacing the reflection by a phase on $`x`$ gives the corresponding phase on the line $`sa+tb`$. Known phases on the two irreducible spaces are free. Neither $`\pi_\nu(U)`$ nor a controlled choice between query directions needs to be implemented. The two oracle slots are always adjoint then forward, optionally bypassed.

When $`q-p=D-2`$, $`s=t=1/\sqrt2`$ and the two-query advance is exact. The same difference persists after the advance. For $`q=p`$, its transfer amplitude is $`2\sqrt{(p+1)(D+p-1)}/(D+2p)`$.

## 2. Choosing an auxiliary output and locating its weight

Allow any integers $`r\ge0`$ and $`d`$ with $`r+d\ge0`$. For the conjugated target choose $`r=k-d`$ and for the direct target choose $`r=k`$. In both cases the product of target and auxiliary registers is, up to permutation,

```math
G(U)=v^{\otimes r}\otimes\bar v^{\otimes(r+d)} .
```

The base vector $`G(I)`$ is $`K`$-invariant and its central weight is $`-d`$. In the known irreducible decomposition of $`V^{\otimes r}\otimes\bar V^{\otimes(r+d)}`$ it therefore has the form

```math
G(U)\cong\bigoplus_{p=\max(0,-d)}^r \phi_{p,p+d}(U)\otimes w_p,
\qquad \sum_p\|w_p\|^2=1.
```

The multiplicity vectors $`w_p`$ are known from $`G(I)`$. Interlacing and the central weight force the displayed signatures, and the number of defining factors gives $`p\le r`$ by the one-box rule. The proof does not require that the whole tensor representation be multiplicity free.

View $`p`$ as a random variable of probabilities $`\|w_p\|^2`$. Define $`X=p(p+D-1+d)`$. On this signature the positive quadratic Casimir $`\mathcal C`$ has eigenvalue $`(2p+d)(D-1)+p^2+(p+d)^2=2X+d(D-1)+d^2`$. On $`G(I)`$, each tensor factor contributes $`D`$. Each ordered equal-sign pair contributes a swap, fixing $`G(I)`$. Each unordered opposite-sign pair contributes $`-2|\Omega\rangle\langle\Omega|`$ on those two sites, where $`\Omega=\sum_i e_i\otimes e_i`$. Thus

```math
\langle\mathcal C\rangle=(2r+d)(D-1)+d^2,
\qquad
\mathrm{Var}(\mathcal C)=4r(r+d)(D-1).
```

For the variance, the component orthogonal to $`G(I)`$ is a sum over all opposite pairs and all $`i\lt D`$ of orthogonal basis vectors with those two sites replaced by $`e_i`$, each with coefficient $`-2`$. In particular

```math
\mathbb E X=r(D-1),\qquad \mathrm{Var}(X)=r(r+d)(D-1).
\qquad\text{(2)}
```

Write $`p_0`$ for the larger root of $`p_0(p_0+D-1+d)=r(D-1)`$. It belongs to $`[\max(0,-d),r]`$ by monotonicity there. For any $`u\gt 0`$,

```math
\Pr(|p-p_0|\ge u)
\le \frac{r(r+d)(D-1)}{u^2(D-1+|d|)^2},
```

since $`p+p_0+D-1+d\ge D-1+|d|`$. If $`r/D\to R`$ and $`d/D\to b`$ are finite then

```math
\frac pD\ \longrightarrow\ \frac{\sqrt{(1+b)^2+4R}-(1+b)}{2}
```

in probability. For $`k/D\to\rho\in(0,\infty)`$ take $`R=\rho-b`$ for the conjugated target and $`R=\rho`$ for the direct one. In particular at $`d=0`$ the limiting $`p/D`$ is $`(\sqrt{1+4\rho}-1)/2`$. For $`k/D\to\infty`$ and $`d=O(D)`$, (2) gives $`X/(kD)\to1`$ in probability, whence $`p/\sqrt{kD}\to1`$ since $`(D-1+d)/\sqrt{kD}\to0`$.

## 3. Executing simultaneous rotations and decoding the answer

Use $`r=k`$ and $`d=0`$ in the previous section. The physical level $`h`$ now means $`\phi_{h,h}`$ in its known irreducible space. Level zero is the trivial representation and costs nothing. A phase $`e^{i\omega}`$ on $`x`$ between the two queries in Section 1 gives a two-dimensional unitary with off-diagonal modulus $`2st|\sin(\omega/2)|`$. By diagonal phases before and after this unitary, both free in the orthogonal representation labels, it becomes a real rotation of either sign with any angle in absolute value at most $`\arcsin(2st)`$. Indeed one can make the first column real and nonnegative, then fix the second column by orthogonality and a phase. Thus the maximal sine on edge $`(h,h+1)`$ is

```math
s_h=\frac{2\sqrt{(h+1)(D+h-1)}}{D+2h}.
```

A given level may participate in both adjacent edges. Split its amplitude by a known local coin into right, left and idle components. Pair the right copy of $`h`$ with the left copy of $`h+1`$. Store the pair label in place of the old level and direction, using the orthogonal intertwiner images to distinguish the two branches. Because these pairs use disjoint coordinates, their direct sum requires just one $`U^\dagger`$ slot, different known phases on the edge labels, and one $`U`$ slot. Idle components bypass both calls. Decoding restores the two labels. Every component at level $`h`$ has the same unknown vector $`\phi_{h,h}(U)`$, so known coin unitaries suffice to combine the computed amplitudes. This observation allows every step of [Part III](transport.md) to cost exactly two queries, with no extra cost for encoding.

Choose a cutoff $`P`$ and let $`w=\sum_{p\le P}\|w_p\|^2\gt 0`$. Prepare the labels and multiplicities with amplitudes $`w_p/\sqrt w`$ on that set. Conditional on the label, move from 0 to $`p`$ by an exact transport schedule. Pad the shorter schedules by bypass. All have the same sequence of query directions in pairs. After transfer, the label $`p`$ agrees with the achieved irreducible space and can be erased reversibly against it or used directly as the decomposition label. There is no record of the path. Apply the fixed inverse decomposition. The result has inner product $`\sqrt w`$ with the auxiliary product $`G(U)`$ for every device. Discard the direct copies. The joint target projector tensored with the environment identity dominates the rank-one projector onto $`G(U)`$, so the required score is at least $`w`$. The same construction can retain any prescribed subset of levels by the same argument.

## 4. The cost integral and the proof of the upper budget in Theorem 1

The movement lemma in [Part III](transport.md) shows that over a long interval where all available sines are at least $`s`$, with $`s`$ in a compact subinterval of $`(0,1)`$, exact transport of $`m`$ levels costs $`m/s+O_s(\sqrt m)`$ two-query steps. The important quantity is the sine of the available angle. Repeatedly transferring one whole level at a time would lose the leading constant.

First suppose $`k/D\to\kappa\in(0,\infty)`$. Put $`z_0=(\sqrt{1+4\kappa}-1)/2`$ and take $`P=\lceil(z_0+\delta)D\rceil`$ for fixed small $`\delta\gt 0`$. By (2) the retained weight tends to one. At $`h/D\to z\gt 0`$, the sine tends to

```math
s(z)=\frac{2\sqrt{z(1+z)}}{1+2z}.
```

For fixed $`0\lt \epsilon\lt z_0`$, the first $`\lceil\epsilon D\rceil`$ levels cost $`O(D\sqrt\epsilon+1)`$ queries by successive rotations through $`\pi/2`$, since $`s_h\gtrsim\sqrt{(h+1)/D}`$ there. Partition $`[\epsilon,z_0+\delta]`$ into finitely many intervals. On each use the smallest available sine and the lemma. The same upper bound covers every shorter destination. For a final partial interval one may use its own length and the same minimum sine, increasing the error bound to that for the full interval. Dividing by $`D`$ and taking the large-dimension limit first removes the errors. Refining the partition, then sending $`\epsilon\downarrow0`$ and $`\delta\downarrow0`$, gives

```math
\limsup \frac{\text{queries}}{D}
\ \le\ 2\int_0^{z_0}\frac{dz}{s(z)}
=2\sqrt{z_0(1+z_0)}=2\sqrt\kappa .
```

Here and below a fixed positive budget margin allows all approximation parameters to be fixed before taking the dimension limit.

For $`k/D\to\infty`$, choose $`P=\lceil(1+\delta)\sqrt{kD}\rceil`$. The moment bound (2) again gives retained weight tending to one. For fixed $`0\lt \epsilon\lt 1/2`$, the sine is at least $`1-\epsilon`$ on $`h\ge C_\epsilon D`$ for large $`D`$, since $`s_h^2=1-(D-2)^2/(D+2h)^2`$. Reaching that point costs $`O_\epsilon(D)`$ by successive rotations. Use the lemma with sine $`1-\epsilon`$ on the remaining interval, attenuating larger sines as necessary. The resulting normalized limsup is at most $`2(1+\delta)/(1-\epsilon)`$. Send $`\epsilon,\delta`$ to zero.

For $`k=o(D)`$ retain **all** levels and prepare the pair exactly. Fix a sufficiently large integer $`n`$. For each destination $`p`$ use successive rotations through $`\pi/2`$ up to $`\min(p,n)`$ at cost $`O_n(\sqrt D)`$. For $`p\gt n`$ use [Part III](transport.md) (6) for the remaining interval. The common padded budget then satisfies

```math
Q_{\mathrm{exact,pair}}\le 2\sqrt{k(D+k-2)}+O(\sqrt D).
```

Keeping $`n`$ fixed makes the implicit constant absolute. Since $`k\to\infty`$ this has leading constant 2. Every sequence of ratios $`k/D`$ has a subsequence converging in the extended nonnegative line. The three cases above and [Part I](derivatives.md) therefore prove both directions of Theorem 1 for the pair and for the conjugated column alone.

## 5. One controlled reflection per step

Consider a separate model with controlled access to $`R_v=I-2vv^\dagger`$ for an unknown Haar ray. Use the same known gates, memory, worst-case budget and joint targets. The threshold in $`Q_{\mathrm{ref}}/\sqrt{Dk}`$ is **1** for either test as $`D,k\to\infty`$. Indeed with $`v=Ux`$ each call can be simulated using $`U^\dagger`$, a controlled known reflection on $`x`$ and $`U`$. [Part I](derivatives.md) gives vanishing fidelity below 1 even for the conjugate half alone.

For attainment, the full reflection on an edge, followed by a known sign change on its upper output, gives the positive rotation through $`\theta=\arcsin s_h`$, with $`\cos\theta=(D-2)/(D+2h)`$. [Part III](transport.md) needs only prescribed moves of known nonnegative amplitudes. For a pair $`A,B`$ and $`0\lt \theta\le\pi/2`$, engage $`A`$ and $`B'=\min(B,A\cot\theta)`$. The maximal required forward transfer of squared mass is

```math
\Delta_{\max}=A^2-(A\cos\theta-B'\sin\theta)^2.
```

If rotating $`A,B`$ through $`\theta`$ would pass the vertical axis, the choice of $`B'`$ empties the lower coordinate. Otherwise the full pair participates. Thus any required transfer $`0\lt \Delta\le\Delta_{\max}`$ is obtained by engaging $`\sqrt{\Delta/\Delta_{\max}}(A,B')`$ and leaving the remaining mass idle in separate coins at the two endpoints. Rotate once and recombine locally. Both active output amplitudes are nonnegative. Idle when $`\Delta=0`$.

At each level every coin carries the same unknown vector, so these splits and recombinations use only known coefficients. The disjoint pairs for all edges and destinations share one controlled reflection. This implements the stated transfers with coherent bypass. It makes no assumption of arbitrary fractional reflection gates. Each pair of calls in the transport schedule is therefore replaced by one reflection. In particular the sparse exact construction needs at most $`\sqrt{k(D+k-2)}+O(\sqrt D)`$ such calls.

[Threshold theorems and proof map](README.md) · [General word bounds](../README.md) · [Verification](../../verification/README.md)
