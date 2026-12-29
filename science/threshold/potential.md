# The converse for batches comparable to the dimension

We prove the remaining lower bound for [the unequal-batch theorem](unequal.md). A measurement may discard information about the device. The proof needs to exclude a shortcut in which that information carries part of the charge. Section 2 bounds what any processor can reach in one query. Section 3 uses the joint test to constrain every possible discarded register.

## 2. A bound for arbitrary strategies on the dimension scale

Assume $`m,n,Q=O(D)`$ throughout Sections 2 and 3. We keep track of which directions orthogonal to $`x`$ acquire information. This will handle discarded environments in arbitrary representations of $`K`$.

### 2.1. An arrowhead matrix for a branching label

Use the coefficient basis in [Part IV, Sections 1–3](chain.md). In this section and Section 3 use scaled coordinates. Write $`h=1/D`$ for the mesh size, and let $`K=\mathrm U(D-1)`$ fix the prescribed vector $`x=e_D`$. For $`U(D)`$ signature $`\lambda`$ with right $`K`$-type $`\mu`$, let

```math
t_i=h(\lambda_i+1-i),\quad u_j=h(\mu_j-j),\quad
X=\sum_i t_i-\sum_j u_j=h\big(s(\lambda)-s(\mu)\big).
```

Here $`s`$ is the sum of the entries and $`t_i\ge u_i\ge t_{i+1}`$. Associate the matrix and its Schur complement

```math
M=\begin{pmatrix}X&b^*\\ b&B\end{pmatrix},\quad
B=\mathrm{diag}(u_j),\qquad
F(z)=\frac{\prod_i(z-t_i)}{\prod_j(z-u_j)}
=z-X-b^*(z-B)^{-1}b .
```

The $`u_j`$ are distinct. Interlacing makes the residues of $`F`$ nonpositive, so $`|b_j|^2=-\mathrm{Res}_{u_j}F`$ defines the matrix up to irrelevant phases. Its spectrum is $`(t_i)`$. Write $`\sigma=\sum_j |b_j|^2\delta_{u_j}`$. On degree cutoffs $`C D`$, $`\|M\|,\|B\|,\|b\|`$ are uniformly bounded and $`\sum_j(-1-u_j)_+\le C`$. These statements hold with constant slack for adjacent labels.

For $`0\lt \theta\lt 1`$, $`\beta=\sqrt{1-\theta^2}`$, define

```math
W_\theta=\theta X+\max_{\|y\|\le1}
\{2\beta\,\mathrm{Re} y^*b-\theta y^*(B+I)y\}.
```

This vanishes at the trivial label. We prove for fixed $`\eta\gt 0`$, uniformly over purified $`Q`$-call strategies $`\Psi`$,

```math
\left\|\mathbf 1_{\{W_\theta\gt Q/D+\eta\}}\Psi\right\|_2=o(1).
\qquad\text{(2.1)}
```

The norm is the vector-valued Haar norm. A bound on the mean alone would be insufficient.

### 2.2. Regularization with uniform constants

Let $`C_0=B+I`$, $`g(v)=(-v)_+^4`$. For small fixed $`\epsilon\gt 0`$ replace $`W_\theta`$ by the minimum over $`l\gt 0`$, $`l+\theta C_0\succ0`$, of

```math
H(l)=\theta X+l+\beta^2 b^*R b+
\frac{\epsilon}{l}+\epsilon\mathrm{tr}\,\big(g(C_0)R\big),
\qquad R=(l+\theta C_0)^{-1}.
```

Denote the minimum by $`W_\epsilon`$, suppressing $`\theta`$. Completing a square gives $`W_\epsilon\ge W_\theta`$. At the trivial label $`W_\epsilon=2\sqrt\epsilon`$. The minimum is interior and unique by strict convexity and divergence at the boundary. At the minimizer put $`y=\beta Rb`$, $`S=\epsilon g(C_0)R^2`$. Then

```math
\|y\|^2+\mathrm{tr}\,S+\epsilon/l^2=1 .
```

Constants below may depend on the degree bound and $`\theta`$. The minimizer is bounded above uniformly by evaluating at a fixed large $`l`$ and using $`\sum_j(-1-u_j)_+=O(1)`$. It is at least $`\sqrt\epsilon`$. Every $`l+\theta(1+u_j)`$ is bounded below by a positive constant depending on $`\epsilon`$. Indeed it is at least $`l/2`$ unless $`-1-u_j\gt l/(2\theta)`$, in which case the corresponding term of $`\mathrm{tr}\,S`$ gives a lower bound $`\sqrt\epsilon\,(-1-u_j)^2`$. Also $`H''(l)\ge 2\epsilon/l^3`$.

### 2.3. The one-call bound

Fix a forward block with source signature $`\nu`$ and total right type $`\mu`$. First suppose $`\nu\succ\mu`$. Take $`(\nu,\mu)`$ as the common center. Output column $`i`$ changes $`t_i`$ by $`+h`$. The input $`x`$ row stays at the center, while input complement row $`j`$ changes $`u_j`$ by $`-h`$. The right change of basis is diagonalization of $`M`$ on the active space. Indeed the scaled one-box coupling of Part IV, Section 3 has column eigenvalues $`t_i`$, $`x`$ diagonal $`X`$, and complement compression diagonal $`u_j`$. The missing rows with $`\mu_j=\nu_{j+1}`$ cancel the columns $`t_{j+1}=u_j`$ in $`F`$. Adding those decoupled coordinates gives exactly $`M`$ up to row phases.

Let $`P_i`$ and $`R_j^{\,0}`$ denote first derivatives of the minimum with respect to $`t_i`$ and $`u_j`$ at the center. At an interlacing boundary take derivatives from the feasible side. Equivalently, substitute the rational expression for $`F(w)`$ below into $`H`$ and use the local smooth extension of the stationary point given by its strictly positive curvature. Only feasible increments enter the bound. The envelope rule permits keeping $`l`$ fixed. Put $`w=-1-l/\theta`$ and $`L=(w-B)^{-1}=-\theta R`$. Since $`\theta b^*Rb=F(w)-w+X`$, we get

```math
P_i=\theta+\frac{\beta^2}{\theta}\left(1-\frac{F(w)}{w-t_i}\right),
```

```math
R_j^{\,0}=-\theta+\frac{\beta^2}{\theta}\left(-1+\frac{F(w)}{w-u_j}\right)
+\epsilon g'(1+u_j)R_{jj}-\theta S_{jj}.
```

Evaluate canceled factors by continuity even if $`w=t_i`$. The remainders in the first-order changes of the minimum are uniformly $`O_\epsilon(h^2)`$. With $`l`$ fixed, a change $`\delta`$ in one $`t_i`$ multiplies $`F(w)`$ by $`1-\delta/(w-t_i)`$, and a change in one $`u_j`$ multiplies it by $`(w-u_j)/(w-u_j-\delta)`$. The numbers $`F(w)/(w-t_i)`$ have bounded magnitude and bounded $`l`$ derivatives because they are the eigenvalues in a fixed eigenbasis of

```math
F(w)(w-M)^{-1}=
\begin{pmatrix}1&b^*L\\ Lb&F(w)L+Lbb^*L\end{pmatrix}.
```

All denominators on the right stay uniformly separated from zero for $`l`$ near the minimum. The trace penalty varies in just one term under a $`u`$ change. Hence $`H'`$ at the old minimum changes by $`O_\epsilon(h)`$, and the lower curvature bound puts the new minimum within $`O_\epsilon(h)`$, giving the stated remainder. Indeed the further decrease from reoptimizing is at most the magnitude of the new derivative at the old minimizer times the displacement, by convexity.

In the common row basis the difference between output and input potentials divided by $`h`$ is, up to $`O_\epsilon(h)`$ in operator norm, the column diagonal of $`P_i`$ transformed to that basis plus the row diagonal $`(0,R_j^{\,0})`$. The resolvent formula gives

```math
G=
\begin{pmatrix}
\theta & \beta y^*\\
\beta y &-\theta(yy^*+S)+\epsilon g'(C_0)R
\end{pmatrix}.
```

Ignoring the last term gives a contraction. Indeed the Schur complements for $`I+G`$ and $`I-G`$ without that term are $`I-yy^*-\theta S`$ and $`I-yy^*+\theta S`$, both positive by stationarity. The omitted term is $`O(\sqrt\epsilon)`$ in norm since $`|g'|^2\le Cg`$ on the bounded interval and $`\mathrm{tr}\,S\le1`$. The individual input and output changes divided by $`h`$ are also bounded by constants depending only on $`\epsilon,\theta,C`$.

If there is no $`x`$ row, the only possible violation is $`\mu_j=\nu_j+1`$ for the unique repairing index $`j`$. The block is one-dimensional. The scaled coordinates still weakly interlace at the common center with $`t_j=u_j`$, hence $`b_j=0`$. The change divided by $`h`$ is $`P_j+R_j^{\,0}+O_\epsilon(h)`$, the decoupled diagonal entry of the same $`G`$ up to that error.

### 2.4. From the one-call inequality to a tail bound

Weight coefficient space by $`\exp(\tau W_\epsilon/h)`$ for small fixed $`\tau\gt 0`$. In each block the common scalar cancels. After a unitary basis change the weighted query is a product of exponentials of two bounded Hermitian matrices times $`\tau`$, with linear term $`\tau(G+O_\epsilon(h))`$. The weighted inverse has the negative linear term. The operator norms are consequently at most

```math
\exp\big(\tau[1+O(\sqrt\epsilon)+O_\epsilon(h)+O_\epsilon(\tau)]\big).
```

All errors are uniform on the relevant blocks, using the degree cutoff with slack for complete blocks. The left basis change preserves the label at the output. The bound survives entanglement with spectators, direct sums of query directions and bypass. Known isometries commute with the weight. Multiplication over $`Q`$ slots bounds the norm above the cutoff in (2.1) by

```math
\exp\left(\frac{\tau}{h}
\left[2\sqrt\epsilon-\eta+
 Qh\big(O(\sqrt\epsilon)+O_\epsilon(h)+O_\epsilon(\tau)\big)\right]\right).
```

First fix $`\epsilon`$ small, then $`\tau`$ small, then take $`D`$ large. This proves (2.1).

## 3. Testing an unequal product against arbitrary discarded registers

Suppose $`m/D\to a`$, $`n/D\to c`$ and $`Q=O(D)`$, with $`a,c`$ finite and nonnegative. We show that the preceding propagation bound for $`W_\theta`$ forces the joint fidelity to vanish whenever

```math
\limsup Q/D \lt  L(a,c),\qquad
L(a,c)=
\begin{cases}
2\sqrt c,&a\le c,\\
\sqrt{(a-c)^2+4c},&c\le a\le c+2,\\
2\sqrt{a-1},&a\ge c+2.
\end{cases}
```

The proof allows the discarded registers to depend on the unknown device. This matters because they can carry a large fraction of the total representation weight.

### 3.1. A gap forced by interlacing

Take any sequence of coefficient labels $`(\lambda,\mu)`$ of degree at most $`C D`$ for a fixed $`C`$. In particular $`\|\lambda\|_1,\|\mu\|_1\le CD`$. Use the scaled arrowhead notation of the preceding section. Both spectra stay in a fixed compact interval, $`X`$ stays bounded, and $`\sigma`$ has bounded mass since $`\|b\|\le\|M\|`$. Pass to a subsequence with limits $`X_0,\sigma_0`$ in the ordinary and weak senses respectively. We claim

```math
\sigma_0((-1,0))=0,\qquad
\sigma_0((-\infty,-1])\ge (-X_0)_+ .
\qquad\text{(3.1)}
```

Indeed $`t_j\ge u_j+h`$ and $`u_j\ge t_{j+1}`$. Introduce the measure

```math
d\nu_D(s)=\sum_{j=1}^{D-1}{\mathbf{1}}_{[t_{j+1},u_j]}(s)\,ds.
```

These intervals have disjoint interiors and lie in a fixed compact set. For fixed $`0\lt \delta\lt 1/2`$, let $`l=\lceil\delta D\rceil`$ and $`r=\lfloor(1-\delta)D\rfloor`$. The middle intervals have total length at most

```math
\sum_{j=l}^{r}(u_j-t_{j+1})
=h\sum_{j=l}^r(\mu_j-\lambda_{j+1})
\le h(\lambda_l-\lambda_{r+1})=O_\delta(h).
```

The last estimate uses monotonicity and the bound on $`\|\lambda\|_1`$. Intervals with $`j\lt l`$ lie above $`-\delta-O_\delta(h)`$, and those with $`j\gt r`$ lie below $`-1+\delta+O_\delta(h)`$. Thus every weak limit $`\nu_0`$ has no mass in $`(-1,0)`$. Also every subsequential limit $`t_*`$ of $`t_1`$ is nonnegative by the degree bound.

Passing to a further subsequence for these last two limits, the Schur complement for nonreal $`z`$ gives

```math
F_D(z)=\frac{\prod_i(z-t_i)}{\prod_j(z-u_j)}
=(z-t_1)\exp\!\left(\int\frac{d\nu_D(s)}{z-s}\right)
\longrightarrow
(z-t_*)\exp\!\left(\int\frac{d\nu_0(s)}{z-s}\right).
```

The limiting expression extends analytically across $`(-1,0)`$ and is strictly negative there. On the other hand it equals $`F_0(z)=z-X_0-\int(z-s)^{-1}d\sigma_0(s)`$ off the real line. The reality of this continuation implies zero $`\sigma_0`$ mass in the gap. For example, integrate $`\mathrm{Im}(F_0(x+i\epsilon)-i\epsilon)`$ against any continuous test function supported compactly in the gap. The integral tends both to zero and, by the Poisson kernel, to $`\pi`$ times its $`\sigma_0`$ integral. Hence for $`-1\lt z\lt 0`$,

```math
z-X_0
\lt \int\frac{d\sigma_0(s)}{z-s}
\le\frac{\sigma_0((-\infty,-1])}{z+1}.
```

Letting $`z`$ increase to zero proves (3.1).

### 3.2. What each appended copy does

Put $`v=Ux`$. For a vector-valued Haar wavefunction $`g`$ define the isometry

```math
(Jg)(U)=v^{\otimes m}\otimes\bar v^{\otimes n}\otimes g(U).
```

Append the factors successively. The right type $`\mu`$ stays fixed, since $`x`$ and $`\bar x`$ are invariant under the stabilizer. Starting at a fixed label, the squared norms along successive signature paths are probabilities, with transitions given by the squared coordinates of the $`x`$ row in the one-box change of basis. This also holds for arbitrary superpositions of starting labels and arbitrary spectator registers. To recall the reason, in the normalized matrix-coefficient transform of [Part IV, Sections 2 and 4](chain.md), distinct incoming signatures at a common output signature have orthogonal left images. For a single transition the map on the right type is a scalar times an isometry by multiplicity-free branching. Thus previously orthogonal paths remain orthogonal under each further specified transition. This proves the probability interpretation by induction, including after a final selection of labels.

Choose a circle $`|z|=R`$ outside a fixed disk containing all scaled spectra throughout these appends, with a fixed positive margin. For a direct copy the new label is $`\lambda+e_i`$. If its probability is $`p_i`$, the spectral theorem in the $`x`$ row gives

```math
\sum_i\frac{p_i}{z-t_i}=\frac1{F_D(z)},\qquad
F_D^{\mathrm{new}}(z)=F_D(z)\left(1-\frac{h}{z-t_i}\right).
```

The conditional mean of the increment is exactly $`-h`$.

For a conjugate copy the transition is to $`\lambda-e_i`$. Apply the preceding row formula to the dual signatures $`-\lambda^{\mathrm{rev}},-\mu^{\mathrm{rev}}`$ with entries in reverse order. Their scaled eigenvalues are $`t'_{D+1-i}=-t_i-1+h`$ and $`u'_{D-j}=-u_j-1`$. At $`y=-z-1+h`$,

```math
F_D^{\mathrm{dual}}(y)
=-F_D(z)\prod_j\frac{z-u_j}{z-u_j-h}.
```

Since $`F_D^{\mathrm{new}}(z)=F_D(z)(1+h/(z-t_i))`$, the conditional mean increment is exactly

```math
h\prod_j\frac{z-u_j-h}{z-u_j}
=h\left(\frac{z}{z+1-h}+O(h)\right).
```

For $`\mu=0`$ the product telescopes. Changing $`u_j`$ from $`-jh`$ to $`-jh+h\mu_j`$ changes the log of its factor by $`O(h^2|\mu_j|)`$ along that segment, uniformly on the circle. The degree bound makes the total error $`O(h)`$ in the product.

Throughout, $`F_D`$ is uniformly bounded on the circle by its Schur formula. Each increment has size $`O(h)`$. For $`O(D)`$ copies the sum of centered martingale differences therefore has mean square $`O(h)`$, uniformly in the initial label and in $`z`$ on the circle. Integration gives the same estimate in mean square circle norm. With subscripts denoting the start and end of the path,

```math
F_{\mathrm{end}}(z)-F_{\mathrm{start}}(z)
=-mh+nh\frac{z}{z+1}+o_{\mathbb P}(1)
\qquad\text{(3.2)}
```

in that norm, with a uniform error in probability. In particular, except on an event of probability $`o(1)`$, the circle norm of the error is at most $`h^{1/4}`$ by the mean square estimate.

For any sequence of paths satisfying this last bound, take a subsequence on which the starting and terminal $`X,\sigma`$ converge. Write $`X_0,\sigma_0`$ for the starting limits and $`X_1,\sigma_1`$ for the terminal ones. Equality of the Laurent coefficients in (3.2) gives

```math
X_1=X_0+a-c,\qquad \sigma_1=\sigma_0+c\,\delta_{-1}.
```

Here the coefficient of each negative power is a moment, up to sign, of a measure on a common compact interval, where moments determine the measure. Consequently (3.1) implies

```math
\sigma_1((-\infty,-1])\ge c+(-X_0)_+
=\max\{c,a-X_1\}.
\qquad\text{(3.3)}
```

### 3.3. Combining the witnesses

For $`0\lt \theta\lt 1`$, write $`\beta=\sqrt{1-\theta^2}`$. In the variational definition of $`W_\theta`$, choose the unit vector along the projection of $`b`$ onto $`B\le-1+\epsilon`$, or zero if that projection vanishes. The quadratic term costs at most $`\theta\epsilon`$. Taking the limit inferior, using weak convergence on the open interval $`(-\infty,-1+\epsilon)`$ and then sending $`\epsilon`$ down to zero gives

```math
\liminf W_\theta(\mathrm{end})\ge
\theta X_1+2\beta\sqrt{\max\{c,a-X_1\}}.
```

The supremum over $`0\lt \theta\lt 1`$ equals

```math
\sqrt{(X_1)_+^2+4\max\{c,a-X_1\}}.
```

Negative $`X_1`$ cannot improve on zero. On the nonnegative axis the square is $`X_1^2+4(a-X_1)`$ up to $`a-c`$ when that point is positive, then $`X_1^2+4c`$. Its minimum occurs at $`X_1=\min\{2,(a-c)_+\}`$ and gives $`L(a,c)^2`$.

Choose $`q`$ strictly between $`\limsup Q/D`$ and $`L(a,c)`$. The possible $`X_1`$ lie in a fixed compact interval. By continuity and compactness a finite list of $`\theta`$ values makes the maximum of the limiting lower expressions strictly greater than $`q`$ throughout that interval. For all sufficiently large $`D`$, every path satisfying the error bound after (3.2) therefore ends with at least one $`W_\theta\gt q`$. Otherwise a countersequence with convergent endpoint data would violate the limit inferior bound for that finite list.

Let $`E`$ be the union of these terminal label events, also denoting its orthogonal projector by $`E`$. For every normalized $`g`$ of degree at most $`Q+m+n`$, all paths have degree at most $`Q+2(m+n)=O(D)`$. The probability argument gives $`\|(I-E)Jg\|=o(1)`$ uniformly. The propagation bound for the finite list gives $`\|E\Psi\|=o(1)`$ on every purified $`Q`$-query algorithm. Its joint score is $`\|J^*\Psi\|^2`$. When this is positive take $`g=J^*\Psi/\|J^*\Psi\|`$, whose degree is at most $`Q+m+n`$. Then

```math
\|J^*\Psi\|=|\langle Jg,\Psi\rangle|
\le \|E\Psi\|+\|(I-E)Jg\|=o(1).
```

No assumption on independent successes, product form of the discarded registers or a lower bound on the probability of any measurement branch was used.

[Threshold theorem](unequal.md) · [Matching construction](unbalanced.md) · [Verification](../../verification/README.md)
