# Moving direct and conjugate amplitudes in one circuit

For the [unequal-batch theorem](unequal.md), the difficult case has more direct than conjugate outputs. We use a block with $`r`$ adjoints and $`s`$ forward calls. It increases the difference of the two occupations by $`s-r`$ while also moving amplitude through the harmonic levels. We take $`D\ge3`$ throughout this construction.

## 4. Achievability by transporting an unequal pair

When $`D\to\infty`$ and $`n\to\infty`$, any fixed positive relative margin above the stated threshold $`B_D(m,n)`$ gives fidelity tending to one uniformly for every device. The construction also works for $`n=0`$ and $`m\to\infty`$, and for bounded $`n`$ when $`m/\sqrt D\to\infty`$. A fixed nonzero $`n`$ and $`m=O(\sqrt D)`$ are outside this assertion.

The essential case is

```math
\begin{aligned}
&n\to\infty,\quad n=O(D),\quad L=\sqrt{Dn},\\
& \varepsilon=\sqrt{n/D},\quad \lambda=(m-n)/L\to\lambda_*\in(0,\infty).
\end{aligned}
\qquad\text{(U1)}
```

We show that $`(\sqrt{4+\lambda_*^2}+o(1))L`$ calls suffice there, before optimizing any auxiliary outputs. In particular $`\varepsilon`$ may vanish arbitrarily rapidly compared with $`1/n`$. The argument uses the harmonic construction in [Part II](harmonics.md), Sections 1–2, and the ordinary branching and tensor rules of [Part IV](chain.md), Sections 1–3.

### 4.1. A block with more forward calls than adjoints

Set $`K=\mathrm U(D-1)`$ fixing $`x`$, $`V=\mathbb C^D`$, $`V'=x^\perp`$. The harmonic state $`\phi_{p,q}(U)`$ is $`\pi_{(p,0,\ldots,0,-q)}(U)`$ applied to the fixed unit $`K`$-invariant vector. At charge $`\ell=p-q`$ we use the level $`q`$, with state $`\phi_{\ell+q,q}(U)`$ in a known orthogonal register. Local operations can split and recombine level amplitudes using auxiliary labels, because at a common level every component carries exactly the same unknown state.

Fix positive integers $`r\lt s`$, put $`c=s-r`$, and choose an integer center $`z\ge s`$. Set $`P=\ell+z-r\ge0`$ and let $`\nu=(P,0,\ldots,0,-z)`$. For $`a=r`$ or $`s`$, the $`K`$-invariants of

```math
 V_\nu\otimes\mathrm{Sym}^a V
```

have two orthonormal bases. The first is labelled by $`y=0,\dots,a`$ and consists of the invariant lines of signatures $`(P+a-y,0,\ldots,0,-z+y)`$. Indeed the symmetric-power Pieri rule adds a horizontal strip of $`a`$ boxes after a determinant twist. Only first and last rows can be enlarged if the result has a $`K`$-invariant line. Every indicated choice is allowed because $`z\ge a`$. The second basis is indexed by $`h=0,\dots,a`$ and uses $`a-h`$ copies of $`x`$ in the symmetric factor. Its other $`h`$ particles lie in $`\mathrm{Sym}^h V'`$, paired in a normalized invariant vector with the unique dual $`K`$-type $`\beta_h=(0,\ldots,0,-h)`$ of $`V_\nu`$.

The input levels $`q=z-y`$ at charge $`\ell`$ can be embedded by known isometric intertwiners into the $`a=r`$ space. In this encoding the unknown action is $`\pi_\nu(U)\otimes U^{\otimes r}`$. Use $`r`$ adjoint calls to remove the second factor. A known isometry on the $`r`$ particles now maps the $`h`$-occupation subspace into the corresponding one for $`s`$ particles, keeping its $`\mathrm{Sym}^h V'`$ vector and increasing the occupation of $`x`$ by $`c`$. This is the canonical normalized embedding on each occupation subspace. We may also phase each $`h`$ independently. These operations leave $`\pi_\nu(U)`$ untouched. Apply $`s`$ forward calls and decode the $`a=s`$ space. The output levels are $`q'=z-y'`$ at charge $`\ell+c`$. All centers use precisely the same sequence of directions. Distinct center labels can be handled coherently by controlled known encodings and decodings with the same query slots. The unknown large representation need never be queried.

### 4.2. Computing the two changes of basis

Write $`b_i^\dagger b_j`$ for the action of $`E_{ij}`$ in $`\mathrm{Sym}^a V`$. On the invariant space the coupling

```math
 T_a=\sum_{i,j}d\pi_\nu(E_{ji})\otimes b_i^\dagger b_j
```

has eigenvalues

```math
 P a-(D+P+z-1+a)y+y^2,\qquad y=0,\ldots,a,
```

by subtracting the two individual quadratic Casimirs from the total Casimir and dividing by two. In the $`h`$ basis the only nonzero entries are on the three central diagonals. With compatible phases they are

```math
\begin{aligned}
 (T_a)_{h,h}&=(P-z+h)(a-h)-h(h+D-2),\\
 (T_a)_{h+1,h}&=(T_a)_{h,h+1}\\
 &=\sqrt{(a-h)(h+1)(z-h)(P+D-1+h)} .
\end{aligned}
\qquad\text{(U2)}
```

For the diagonal, $`d\pi_\nu(E_{DD})`$ has weight $`P-z+h`$ on $`\beta_h`$. The complement coupling on the singlet is minus its complement Casimir $`h(h+D-2)`$. For the off-diagonal, first take the one-particle coupling on $`V_\nu\otimes V`$ at total $`K`$-type $`\beta_h`$ for $`h\lt z`$. The only rows are the $`x`$ row from $`\beta_h`$ and the complement row from $`\beta_{h+1}`$ by interlacing. The only columns come from first and last row additions, so the eigenvalues are $`P`$ and $`-z-D+1`$. Its $`x`$ diagonal is $`P-z+h`$. The off-diagonal modulus is therefore $`\sqrt{(z-h)(P+D-1+h)}`$. Pair the input $`\beta_h`$ with the $`h`$ complement spectators in the singlet. After this transition the $`h+1`$ complement particles are totally symmetric, because only $`\mathrm{Sym}^{h+1} V'`$ in $`V'\otimes\mathrm{Sym}^h V'`$ pairs with $`\beta_{h+1}`$. The normalized creation and annihilation factors contribute $`\sqrt{h+1}`$ and $`\sqrt{a-h}`$. The same choices of phases for these singlets give positive entries for both values of $`a`$.

Put $`H=D+P+z-1`$, $`u=z/H`$ and $`Y_a=(PaI-T_a)/H`$. Its eigenvalues are $`y+y(a-y)/H`$. Its spectral projectors $`E_{a,y}`$ are given exactly by polynomial interpolation at these distinct numbers. Thus a prepared unit vector $`\alpha`$ in the occupation basis has distribution $`\langle\alpha,E_{a,y}\alpha\rangle`$ in the first basis. For fixed $`a`$, uniformly at $`z\asymp n`$ and $`P=O(L+n)`$, the matrix $`Y_a`$ differs by $`o(\varepsilon)`$ in norm from

```math
Y_a^{(0)}=
 d\Gamma_a\begin{pmatrix}u&-\sqrt{u(1-u)}\\
 -\sqrt{u(1-u)}&1-u\end{pmatrix}.
\qquad\text{(U3)}
```

Here $`d\Gamma_a`$ sums the displayed matrix over $`a`$ two-level particles in their symmetric tensor space, with $`h`$ particles in the second level. Indeed the diagonal discrepancy from (U2) is $`O(1/D)`$ and the off-diagonal discrepancy is $`O(\varepsilon/n)`$ since $`z\asymp n`$. We also have $`\|\sum_y y E_{a,y}-Y_a\|=O(1/D)`$. All these bounds are for fixed block sizes.

### 4.3. Adjusting the mean displacement

Take nonnegative real $`\alpha_h`$ on $`0\le h\le r`$ with $`\sum_h\alpha_h^2=1`$, and extend by zero for $`h\gt r`$. Write

```math
 C_{r,s}=\sum_{h=0}^{r-1}\alpha_h\alpha_{h+1}\sqrt{h+1}
 \left(\sqrt{r-h}+\sqrt{s-h}\right).
```

For $`r,s\to\infty`$ with $`s/r`$ bounded, taking $`\alpha_h`$ constant on an integer interval of width $`\asymp\sqrt r`$ about $`rs/(r+s)`$ and zero outside gives $`C_{r,s}/\sqrt{rs}\to1`$. This follows by evaluating the slowly varying factors at the center and observing that the sum of consecutive amplitude products tends to one.

For the positive direction choose the occupation amplitudes $`(-1)^h\alpha_h`$ after the adjoints and $`\alpha_h`$ before the forwards. For the negative direction interchange the phases. The required input in each block is obtained by expressing the indicated first occupation vector in its $`y`$ basis. Equation (U3) gives the mean displacements of the two choices,

```math
v_\pm=\mathbb E_\pm(y-y')=-cu\ \pm\ 2C_{r,s}\sqrt{u(1-u)}+o(\varepsilon).
\qquad\text{(U4)}
```

A known coherent split between these choices realizes any mean between them. A component with its own split label can be recombined at the output by level-dependent known unitaries. In particular no dephasing or postselection is needed.

Choose $`r,s`$ large and then fixed so that $`c/\sqrt{rs}`$ approximates $`\lambda_*`$ from below and $`C_{r,s}\gt c/\lambda_*`$ strictly. This is possible by first choosing a ratio $`s/r\gt 1`$ for which $`(s-r)/\sqrt{rs}`$ is a little below $`\lambda_*`$, then scaling the integers. Trim fewer than $`c`$ direct copies from $`m`$ if necessary and append them at the end with ordinary forward calls. Use the trimmed $`m`$ in the following formulas and reset $`\lambda=(m-n)/L`$. Its limit $`\lambda_*`$ is unchanged and $`N=(m-n)/c`$ is an integer. The ideal trajectory at block $`i`$ has $`\ell=ci`$ and center $`q=n Z(i/N)`$, with $`Z`$ the nonnegative root of

```math
Z(\tau)\bigl(1+\varepsilon\lambda\tau+\varepsilon^2 Z(\tau)\bigr)=\tau^2 .
\qquad\text{(U5)}
```

Equivalently $`\sqrt{q(D+\ell+q)}=ci/\lambda`$. Differentiating gives its desired displacement per block,

```math
 \frac{dq}{di}=-cu_0+2(c/\lambda)\sqrt{u_0(1-u_0)},\qquad
 u_0=\frac{q}{D+\ell+2q}.
```

This is strictly inside the interval in (U4) for every $`\tau\in[\delta,1]`$ with $`\delta\gt 0`$ fixed, uniformly up to a margin proportional to $`\varepsilon`$. In fact $`q\asymp_\delta n`$, $`u_0\asymp_\delta\varepsilon^2`$, $`1-u_0`$ is bounded below and $`u-u_0=O(1/D)`$ at $`z=q`$. The corresponding square-root error is $`o(\varepsilon)`$ by $`n\to\infty`$.

Start at $`i_0=\lceil\delta N\rceil`$. Replace the curve between $`i_0`$ and $`N`$ by a finite piecewise linear interpolation through integer block times, including both endpoints. On each segment use its constant displacement $`v`$ per block. The first two derivatives of $`Z`$ are uniformly bounded by (U5). A sufficiently fine fixed partition therefore preserves a margin proportional to $`\varepsilon`$, even at all centers within $`o(n)`$ of the interpolated curve. The same estimates hold on a small open neighborhood of the interpolated segment in variables $`z/n,\ell/L`$.

### 4.4. Following the displacement coherently

Let $`a_y(z,\ell)`$ and $`b_y(z,\ell)`$ denote the input and output probabilities in the $`y`$ and $`y'`$ bases after mixing the two choices at center $`z`$, padding the input by zeros through $`s`$. We use the exact mixing fraction $`(v-v_-)/(v_+-v_-)`$ for the positive choice, with the actual finite-dimensional means $`v_+,v_-`$ before taking the asymptotic expansion in (U4). Thus

```math
\sum_y a_y=\sum_y b_y=1,\qquad \sum_y y(a_y-b_y)=v .
\qquad\text{(U6)}
```

On a fixed segment these kernels are smooth functions of $`z,\ell`$ by (U2) and interpolation, continued to real parameters in the neighborhood above. The characteristic-polynomial identity of (U2) extends off the integer grid. The tridiagonal determinant recurrence uses only squares of the off-diagonals, so before normalization the identity is polynomial in $`P,z`$. It holds for all sufficiently large integer pairs and hence identically. In the real neighborhood the entries are smooth and the spectrum remains simple. Thus the projector identities and (U6) continue to hold under the differentiations below. Write $`D_{j,k}`$ for differentiation $`j`$ times in $`z`$ and $`k`$ times in $`\ell`$. For $`j+k\le 2`$ we have

```math
\left|D_{j,k}(a_y-\alpha_y^2)\right|+
 \left|D_{j,k}(b_y-\alpha_y^2)\right|
 \le C\varepsilon n^{-j}L^{-k}.
\qquad\text{(U7)}
```

Indeed in the scaled variables $`z/n,\ell/L`$, $`Y_a`$ differs from $`\mathrm{diag}(h)`$ by $`O(\varepsilon)`$ with two bounded derivatives of the same order. The factors $`z-h`$ in (U2) are bounded below by a fixed multiple of $`n`$ and the other large factors by fixed multiples of $`D`$. The eigenvalue gaps stay bounded below, so the same differentiable estimate holds for the projectors relative to the coordinate projectors. Both $`v_\pm/\varepsilon`$ have bounded derivatives and their difference is bounded away from zero. Thus the mixing fraction has bounded scaled derivatives. Both choices give probabilities within $`O(\varepsilon)`$ of the same $`\alpha_y^2`$, proving (U7). We also have

```math
|\sqrt{a_y}-\alpha_y|+|\sqrt{b_y}-\alpha_y|\le C\varepsilon .
\qquad\text{(U8)}
```

For each unmixed choice this follows by comparing the norms of the projected vectors, even when $`\alpha_y=0`$. Taking the norm over the two split labels gives the mixed estimate.

Take $`w=n^{3/4}`$ and a probability density $`W(t)=C_0(1-t^2)_+^8`$ on the real line. For real center $`\xi`$ put

```math
 T_\xi(z)=\int_{z-1/2}^{z+1/2}w^{-1} W((x-\xi)/w)\,dx .
```

Its masses at integer $`z`$ sum to one. At the current block let $`\xi`$ be the interpolated center and $`\ell`$ the current charge. Choose center mass $`T_\xi(z)`$ and the indicated coherent choice at each center. The required input mass at level $`q`$ and the resulting output mass there are respectively

```math
 A(q)=\sum_{y=0}^s T_\xi(q+y)a_y(q+y,\ell),\qquad
 B(q)=\sum_{y=0}^s T_\xi(q+y)b_y(q+y,\ell).
```

Starting with amplitude $`\sqrt{A(q)}`$, split into the individual centers and choices with the required complex phases. At the output, all components of a given level have known amplitudes times its common harmonic state. A known unitary on labels can concentrate them into one clean label with amplitude $`\sqrt{B(q)}`$. Both operations extend to unitaries on the full spaces. In particular the error in comparing two such clean packets is exactly the Euclidean distance between their square-root masses, independently of $`U`$.

Within a segment the next required packet $`A_{\mathrm{next}}`$ uses $`\xi+v,\ell+c`$. We claim

```math
\left\|\sqrt B-\sqrt{A_{\mathrm{next}}}\right\|_2
 \le C\varepsilon/w^2 .
\qquad\text{(U9)}
```

Write $`T=T_\xi`$ and $`d=w-|q-\xi|`$. First take $`d`$ larger than a fixed constant exceeding $`2(s+|v|+2)`$. For all bounded shifts used below, $`T`$ is comparable to $`w^{-1}(d/w)^8`$ and $`|T^{(j)}|\le C T(q)/d^j`$ for $`j=1,2`$. The difference of masses is the sum of the following three expressions with $`z=q+y`$ in each summand,

```math
 \sum_y T(z)(b_y-a_y)(z,\ell),\qquad
 \sum_y (T(z)-T(z-v))a_y(z,\ell),\qquad
 \sum_y T(z-v)(a_y(z,\ell)-a_y(z,\ell+c)).
```

Expand the first expression about $`q`$ through first order. By (U6) its zeroth term vanishes and its first term is $`-v T'(q)`$, including the derivatives of the kernels. Its remainder is bounded by $`C\varepsilon T(q)(d^{-2}+(nd)^{-1}+n^{-2})`$ by (U7). The second expression contributes $`vT'(q)`$ with the same error, using $`|v|=O(\varepsilon)`$, bounded shifts and (U7). In the third expression the zeroth term cancels by normalization. The first derivative bound on the shifted difference, using the mixed derivative in (U7), gives at most $`C\varepsilon T(q)L^{-1}(d^{-1}+n^{-1})`$. Here $`L\gtrsim n`$. The input and output masses are each comparable to $`T(q)`$ by normalization and (U7). Passing to square roots and summing squares over this interior gives $`O(\varepsilon^2/w^4)`$ because $`\sum T(q)d^{-4}=O(w^{-4})`$ there.

Only a bounded number of remaining cells near either edge can carry any mass. Compare separately the vectors with entries $`\sqrt{T(z)b_y(z,\ell)}`$ and $`\sqrt{T(z-v)a_y(z,\ell+c)}`$ and use the reverse triangle inequality. In these cells $`\sqrt T=O(w^{-9/2})`$ and its change under a shift by $`v`$ is $`O(|v|w^{-9/2})`$. The latter follows by taking the $`L^2`$ norm of the translated square root of the density over one cell, since $`\sqrt W`$ vanishes to order four. Together with (U8) this bounds each edge error in amplitude by $`O(\varepsilon w^{-9/2})`$. This proves (U9) without a dimension-dependent tail assumption.

Unitary evolution preserves prior errors. Thus the total error in norm over all $`O(L)`$ blocks from (U9) is $`O(n/w^2)=o(1)`$. At a segment boundary where $`v`$ changes, it suffices to compare packets having the same center and different bounded offsets and kernels. Each mass distribution differs in $`\ell^1`$ norm from $`T_\xi`$ by $`O(1/w+1/n)`$ by the integral of the absolute derivative of the density and (U7), since the offsets $`y`$ are bounded. Its square-root error tends to zero. There are only finitely many boundaries. Alternatively each such packet can be reset by the local rotations below.

### 4.5. Starting, decoding and counting

For fixed nonnegative charge $`\ell`$, the two-query rotation on edge $`q,q+1`$ in Part II has maximum sine

```math
 \frac{2\sqrt{(q+1)(D+\ell+q-1)}}{D+\ell+2q}.
```

By diagonal phases and repeating the rotation one can execute any desired two-coordinate elimination at cost $`O(\sqrt{D/(q+1)})`$ queries when $`q,\ell=O(D)`$. At $`i_0`$ use $`ci_0`$ forward queries to prepare $`\phi_{ci_0,0}`$, the symmetric direct product. The first packet has upper support $`O(\delta^2 n+w+1)`$ by (U5). Successive rotations from zero prepare it at total cost $`O(\delta L)+o(L)`$, including the initial forward queries. The implied constant for the $`\delta L`$ term may be chosen independently of $`\delta`$ by (U5) and the uniform edge bound.

At the final charge $`\ell=m-n`$ the target decomposes into harmonics $`(\ell+q,-q)`$ with known multiplicity vectors. By [Part II](harmonics.md), Section 2, its squared weights satisfy

```math
 X=q(D-1+\ell+q),\qquad
 \mathbb E X=n(D-1),\qquad
 \mathrm{Var}(X)=mn(D-1).
```

Indeed the expression there for the direct occupation differs from $`X`$ by $`\ell(D-1)`$. The final center $`\xi_f=nZ(1)`$ obeys $`\xi_f(D+\ell+\xi_f)=nD`$. The root with $`D-1`$ in place of $`D`$ differs by $`O(n/D)=O(1)`$ by monotonicity. Chebyshev's inequality and the slope at least $`D-1`$ give probability $`O(n/w^2)=o(1)`$ outside $`|q-\xi_f|\le 2w`$ since $`m=O(D)`$. The packet also lies in this interval for large $`n`$, and $`q\asymp n`$ there. Collapse the packet and expand it into the normalized target weights on the interval using $`O(w/\varepsilon)=o(L)`$ queries. Attach the known multiplicity vectors and apply the inverse representation transform. Truncation and packet errors vanish uniformly in norm for every $`U`$.

The blocks use at most $`(r+s)N`$ calls. For fixed block parameters, sending the starting fraction $`\delta`$ to zero bounds the limiting cost divided by $`L`$ by $`\lambda_*(r+s)/c`$. Sending $`c/\sqrt{rs}`$ towards $`\lambda_*`$ from below gives $`\sqrt{\lambda_*^2+4}`$ since $`(r+s)^2=c^2+4rs`$. Equivalently one can first fix a positive budget margin, then choose block sizes, starting fraction and partition, then let dimension and batch sizes grow. This proves the claimed cost under (U1).

### 4.6. Completing the range and optimizing the auxiliary output

If $`m\le n`$ and $`n\to\infty`$, use the equal pair from Part II and discard $`n-m`$ direct copies. If $`m\gt n`$, consider any auxiliary conjugate count $`b\in[n,m]`$ and discard the surplus at the end. The expression $`(m-b)^2+4Db`$ is minimized on this interval at

```math
 b=\max\{n,m-2D\}.
```

It suffices to attain the middle formula with this $`b`$ in place of $`n`$. When $`m/D\to\infty`$ the equal pair with $`m`$ of each kind suffices since its cost divided by $`B_D`$ tends to one. Otherwise pass to subsequences with $`m=O(D)`$. For $`b\to\infty`$ set $`\lambda_b=(m-b)/\sqrt{Db}`$ and pass to a subsequence on which it has a limit in $`[0,\infty]`$. A positive finite limit falls under (U1). At either endpoint first prepare a pair of size $`b`$ and append $`m-b`$ direct copies. Its cost $`2\sqrt{Db}(1+o(1))+m-b`$ has ratio one to the desired bound. For $`b=0`$ use $`m`$ direct calls. For bounded positive $`b`$ and $`m/\sqrt D\to\infty`$, boundedly many conjugated columns can each be prepared with fidelity tending to one in $`O(\sqrt D)`$ calls by the single-output construction, and the direct calls supply the rest. The subsequence argument covers the stated ranges.

[Threshold theorem](unequal.md) · [Fixed conjugate count](fixed.md) · [Verification](../../verification/README.md)
