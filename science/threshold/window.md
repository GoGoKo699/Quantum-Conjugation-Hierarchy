# Part IX. Extending the critical converse to larger sparse batches

The notation for Haar blocks and level $`m`$ is that of [Part IV](chain.md). All operators on coefficient indices are tensored with the identity on unused physical registers. The target is $`\bar Ux`$ with known basis vector $`x=e_D`$. This is a converse in the original adaptive model and also allows coherent control of the query direction.

## Statement

Let $`k\to\infty`$, $`k=o(D^{2/3})`$ and

```math
Q/\sqrt D=2\sqrt k+t+o(1),\qquad -\infty\lt t\lt \infty.
```

Let $`V_n(T)`$ be the optimal terminal mass for the chain of $`n`$ edges with the controls in equation (11) of [Part IV](chain.md). Then

```math
\limsup F^\star(D,k,Q)\le \lim_{n\to\infty}V_n(2\sqrt n+t).
\qquad\text{(1)}
```

We use existence and continuity of the limit as proved in [Part VII](flow.md). The upper bound itself below also works with a right limit of a lower limit in $`n`$. Together with the physical lower bound of [Part V](profile.md) this yields Theorem 3 on the larger range for the conjugated column.

The ordinary negative-mass level $`m`$ is useful at the start. Farther out, an environment carrying many positive powers can shift the terminal level appreciably. We correct for it using the negative part of a differential operator, retaining the interaction between positive and negative signatures. The proof uses an ordinary level bound for the first fixed number of levels and an exponential estimate for the rest.

## 1. The corrected observable

Put $`N=Q+2k+2`$ and $`\eta=N/D`$. Thus $`N=O(\sqrt{kD})`$ and $`\eta=o(1)`$. Work on whole adjacent branching blocks through the degree budget. For a signature $`\nu`$ of $`\mathrm U(D)`$ and an interlacing signature $`\mu`$ of $`K=\mathrm U(D-1)`$, write $`\nu^+,\mu^+`$ for their coordinatewise positive parts, and $`\alpha,\zeta`$ for their negative parts taken in reverse order with signs reversed. Each part is a nonnegative partition, padded by zeros to the original signature length. Let

```math
p=|\nu^+|-|\mu^+|,\qquad m=|\alpha|-|\zeta|,\qquad
w=s(\nu)-s(\mu)=p-m,
```

where $`|\cdot|`$ is the sum for nonnegative partitions and $`s`$ is the signed sum. Both $`p`$ and $`m`$ are nonnegative.

The scalar of $`A=\sum_{i\ne x}D_{ix}D_{xi}`$ on $`(\nu,\mu)`$ follows from [Part I](derivatives.md) and the Casimir formula of [Part IV](chain.md). Indeed $`D_{xx}=w`$, $`A+A^\prime=c_D(\nu)-c_{D-1}(\mu)-w^2`$ and $`A-A^\prime=s(\mu)-(D-1)w`$ by the commutators. Thus

```math
a(\nu,\mu)=\tfrac12\big[c_D(\nu)-c_{D-1}(\mu)-w^2+s(\mu)-(D-1)w\big],\quad
c_d(\nu)=\sum_i\nu_i(\nu_i+d+1-2i).
```

Define $`H`$ to be diagonal on these labels, with scalar

```math
H(\nu,\mu)=a(\nu,\mu)-a(\nu^+,\mu^+)=a_-+pm,\quad
a_-:=a(\alpha,\zeta)-|\zeta|+(D-1)m.
\qquad\text{(2)}
```

Indeed the Casimir separates into two parts by reversal and sign change, and the cross term in $`-w^2/2`$ is $`pm`$. In particular $`a_-`$ is the scalar with the positive entries removed from both signatures.

Uniformly for degree at most $`N`$,

```math
a_-=mD+O(mN),\qquad H=mD+O(mN).
\qquad\text{(3)}
```

To see this, $`a(\alpha,\zeta)=|\zeta|`$ at $`\alpha=(\zeta,0)`$ by direct substitution. From there add the $`m`$ boxes of $`\alpha`$ in row order, preserving dominance and interlacing. The difference after an addition in row $`i`$ from a current partition $`\xi`$ is $`\xi_i+1-i-(|\xi|-|\zeta|)=O(N)`$ by the displayed scalar formula. Here $`i\le N`$ since all added entries are positive. This proves (3), including exact zero at $`m=0`$. Thus $`H`$ is nonnegative on the needed degree spaces for large $`D`$.

## 2. The product test has high corrected progress

Let $`J`$ append $`|\bar Ux\rangle`$, $`J_k`$ append $`k`$ copies and $`\Psi`$ be any purified final wavefunction. For $`F\gt 0`$ the environment $`g=J_k^\dagger\Psi/\sqrt F`$ has Haar norm one and degree $`\le Q+k`$, and $`\sqrt F=\langle J_k g,\Psi\rangle`$. As proved by the orthogonal transition argument in Section 4 of [Part IV](chain.md), the signatures of $`J_k g`$ may be treated as a random path for any terminal diagonal test. Each step from $`(\nu,\mu)`$ has output $`(\nu-e_i,\mu)`$ and the distribution is the spectral distribution of the dual coupling on the $`\bar x`$ row. Its eigenvalue $`\bar t_i=-\nu_i-D+i`$ has conditional mean $`-w`$, and the probability of a stay, meaning $`\nu_i\gt 0`$, is $`\le2N/D`$.

By the scalar formula the change in $`a`$ is $`D-1+w+\bar t_i`$, of conditional mean $`D-1`$. On a raise, $`\nu_i\le0`$ and the positive part does not change. In this case $`i\ge D-N`$ by removability, so the change in $`H`$ is $`D+O(N)`$. On a stay, $`i\le N`$, and $`a(\nu^+,\mu^+)`$ changes by $`-\nu_i+i+p-1=O(N)`$. The change of $`H`$ on that event is exactly $`-m`$. It follows that

```math
\mathbb E[\Delta H\mid\text{past}]\ge D-1-O(N^2/D),\qquad
\mathop{\mathrm{Var}}(\Delta H\mid\text{past})=O(DN).
\qquad\text{(4)}
```

For the variance, bound the squared deviation about $`D`$, using $`O(N^2)`$ on raises and $`O(D^2)`$ on stays. Subtracting the conditional means gives martingale differences with total variance $`O(kDN)`$. The initial value is nonnegative. The cumulative mean deficiency relative to $`kD`$, divided by $`D\sqrt k`$, is $`O(\sqrt k/D+\sqrt k\,\eta^2)=o(1)`$ by the assumption on $`k`$. The similarly scaled standard deviation is $`O(\sqrt\eta)=o(1)`$. Choose any $`\ell_D\downarrow0`$ sufficiently slowly that both bounds are $`o(\ell_D)`$. Chebyshev's inequality gives, uniformly in the environment,

```math
\sqrt F\le\|\mathbf{1}_{\{H\ge H_*\}}\Psi\|+o(1),\qquad
H_*=D(k-\ell_D\sqrt k).
\qquad\text{(5)}
```

## 3. A query estimate with the first-order error cancelled

Consider a forward multiplication by $`U`$ and use the right Clebsch–Gordan multiplicity space at fixed source signature $`\nu`$ and total $`K`$-type $`\mu`$ from Sections 2–3 of [Part IV](chain.md). Write $`H_0`$ for the input operator and $`H_1`$ for the output operator pulled back through this multiplication. Reversing the basis change treats the adjoint call. Here $`H_0,H_1`$ denote matrices, while $`H(\nu,\mu)`$ denotes a scalar.

If the $`x`$ row is absent, the sole row and column have $`\beta=\mu-e_j`$, $`\lambda=\nu+e_j`$ with $`\mu_j=\nu_j+1`$. In this block $`a`$ increases by one, as also follows from the derivative identity $`A_1-A_0=I\otimes P_{x^\perp}+B+B^\dagger`$ with the $`x`$ row absent. The same change for the positive part is one if $`\nu_j\ge0`$ and zero otherwise. Indeed in the former case the two positive signatures change at the same index in the same way as the full signatures, with the same no-$`x`$ violation. In the latter both positive signatures are unchanged. Thus $`H_1-H_0`$ is zero or one.

Otherwise $`\nu\succ\mu`$. Set

```math
h=m(\nu,\mu),\quad H_c=H(\nu,\mu),\quad
\rho=\sqrt{h/D}.
```

All rows other than $`x`$ are indexed by $`j`$ with $`\delta_j:=\mu_j-\nu_{j+1}\gt 0`$. The columns are $`1`$ and $`j+1`$ for these same $`j`$. The **lower** rows and columns are the matched pairs with $`\mu_j\le0`$, and the remaining pairs have $`\mu_j\gt 0`$. The lower level is $`h-1`$ and the other level $`h`$. Let $`L`$ be the orthogonal projector onto the lower columns, $`J_+=I-L`$. Order the rows as the $`x`$ row, lower rows $`l`$ and other rows $`g`$. Denote by $`e`$ the unit vector for the first row and by $`P_l,P_g`$ the column isometries inserting the respective coordinate subspaces into the multiplicity space. The shifted tensor coupling $`S=T-wI`$ has the Hermitian matrix

```math
S=\begin{pmatrix}0&b^\dagger&c^\dagger\\ b&R&0\\ c&0&W\end{pmatrix}.
```

Here $`T=\sum d\pi_\nu(E_{ji})\otimes E_{ij}`$, the $`x`$ diagonal of $`T`$ is $`w`$ by the difference of diagonal traces, and $`R,W`$ are the respective diagonal parts of $`\mu_j-j-w`$. The eigenvalues of $`S`$ are the column entries $`\nu_i+1-i-w`$. On the lower columns they are $`-D+O(N)`$ and on the others $`O(N)`$. Similarly $`R=-DI+O(N)`$ and $`W=O(N)`$ in operator norm. Empty groups may be dropped. If $`h=0`$ all $`H`$ entries vanish by (3), so assume $`h\ge1`$ below.

For a lower row the positive signatures agree with those at the central label $`(\nu,\mu)`$, so its value of $`H`$ is $`H_c+R_{jj}-1`$ by the scalar formula. For a lower column it is $`H_c`$ plus its eigenvalue of $`S`$. For every $`g`$ row and every other column, including column 1, $`p`$ increases by one with the negative signatures unchanged, so $`H`$ is $`H_c+h`$. The $`x`$ row has value $`H_c`$. We obtain

```math
H_1-H_0=\mathop{\mathrm{diag}}(h,-R+(1+h)I,0)+(S-hI)L.
\qquad\text{(6)}
```

In particular $`\|H_i-H_c I\|\le C_0 D`$ for $`i=0,1`$ and an absolute $`C_0`$.

### 3.1 The size of the coupling $`b`$

Write $`a_+=a(\nu^+,\mu^+)`$. The squared off-diagonal norm on the $`x`$ row is $`\|b\|^2+\|c\|^2=a(\nu,\mu)=H_c+a_+`$, since the off-diagonal entries of $`T`$ on this input apply $`d\pi_\nu(E_{xi})`$ for $`i\ne x`$. Replace the negative entries of both signatures by zeros. The reduced block keeps the $`g`$ rows, their matched columns and the first column because the zero interval separates the groups. Its lower group disappears. Its coupling $`c_+`$ satisfies $`\|c_+\|^2=a_+=O(N^2)`$ by the same row identity and the box-addition bound used in (3).

Use the unshifted $`r_j=\mu_j-j`$ and $`t_i=\nu_i+1-i`$. For an active $`g`$ row $`j`$, the characteristic polynomial of $`T`$ at $`r_j`$ equals $`-|c_j|^2\prod_{s\ne j}(r_j-r_s)`$ over the other noncentral rows, and also $`\prod_i(r_j-t_i)`$ over columns. The active row values are distinct and $`t_{j+1}\lt r_j\lt t_j`$ in the full indexed list, also in the reduced block. Dividing the evaluations for the two blocks therefore gives

```math
\frac{|c_j|^2}{|(c_+)_j|^2}
=\prod_{s\in l}\frac{r_j-t_{s+1}}{r_j-r_s}
=\prod_{s\in l}\left(1+\frac{\delta_s}{r_j-r_s}\right)
\in [1,\exp(h/(D-2N))]. \qquad\text{(7)}
```

Indeed $`r_j-r_s\ge D-2N`$ and $`\sum_{s\in l}\delta_s=h`$. Summing over $`g`$ gives $`\|c\|=O(N)`$ and the cancellation

```math
0\le H_c-\|b\|^2=\|c\|^2-a_+
\le (e^{h/(D-2N)}-1)a_+
=O(hN^2/D)=O(H_c\eta^2). \qquad\text{(8)}
```

If there is no $`g`$ row the difference is zero.

### 3.2 Bounding the remaining matrix entries

The trace difference between lower rows and lower columns of $`S`$ equals $`h`$ by the trace identity of [Part IV](chain.md). Since their projections have equal rank, the total spectral weight lost and gained is the same. The two eigenvalue groups are $`-D+O(N)`$ and $`O(N)`$, so the common weight obeys

```math
\|J_+P_l\|_{\mathrm{HS}}^2
=\|Le\|^2+\|LP_g\|_{\mathrm{HS}}^2
=\rho^2(1+O(\eta)).
\qquad\text{(9)}
```

Here the Hilbert–Schmidt norm is on the multiplicity space. In particular all three norms are $`O(\rho)`$. The eigenvalue equation

```math
S(LP_g)-(LP_g)W=(Le)c^\dagger
```

improves the last bound to $`\|LP_g\|_{\mathrm{HS}}=O(\eta\rho)`$ by dividing entries in eigenbases of the two sides by their gaps $`D+O(N)`$. Consequently $`\|Le\|^2=\rho^2(1+O(\eta))`$.

Write $`E=(S-hI)J_+`$, so $`\|E\|=O(N)`$. Its $`xx`$ entry is $`-h-e^\dagger(S-hI)Le=O(h\eta)`$ by (9). Its $`ll`$ compression has norm $`O(N\rho^2)=O(h\eta)`$. For the $`xl`$ entry we need cancellation stronger than the immediate $`O(N\rho)`$ bound. The identity

```math
D J_+P_l=(J_+e)b^\dagger+J_+P_l(R+DI)-S J_+P_l
```

follows from $`SP_l=e b^\dagger+P_lR`$ and $`SJ_+=J_+S`$. Indeed $`S J_+P_l=(J_+e)b^\dagger+J_+P_lR`$. Since $`\|R+DI\|+\|SJ_+\|=O(N)`$ and $`\|J_+P_l\|=O(\rho)`$ by (9), both remainder terms in the display have norm $`O(N\rho)`$. Thus $`J_+P_l=(J_+e)b^\dagger/D+O(\eta\rho)`$ in norm. Using $`EJ_+=E`$ gives

```math
\|e^\dagger E P_l\|
\le |e^\dagger E e|\,\|b\|/D+O(N\eta\rho)
=O(D\rho\eta^2),
\qquad\text{(10)}
```

using $`h\le N`$ and $`\|b\|=O(D\rho)`$.

For clarity, (6) and $`(S-hI)L=S-hI-E`$ give the following bounds on the submatrices of $`\Delta H=H_1-H_0`$. All estimates are in operator norm.

| Block | Bound | Reason |
|---|---|---|
| $`xx`$ | $`O(h\eta)`$ | equals $`-E_{xx}`$ |
| $`ll`$ | $`I+O(h\eta)`$ | equals $`I-E_{ll}`$ |
| $`gg`$ | $`O(h\eta^2)`$ | at most $`\Vert(S-hI)L\Vert\,\Vert LP_g\Vert^2`$ |
| $`xg`$ | $`O(h\eta)`$ | at most $`\Vert(S-hI)L\Vert\,\Vert Le\Vert\,\Vert LP_g\Vert`$ |
| $`xl`$ | $`b^\dagger+O(D\rho\eta^2)`$ | equation (10) |
| $`gl`$ | $`O(N\rho)`$ | equals $`-P_g^\dagger E P_l`$ |

The two entries from $`l`$ to $`(x,g)`$ must be combined as a single column operator. Its squared norm is at most $`(\|b\|+O(D\rho\eta^2))^2+O(N^2\rho^2)=H_c(1+O(\eta^2))`$ by (8). The off-diagonal self-adjoint matrix made of this column and its adjoint has the same norm as the column. The diagonal block remainder has norm $`O(1+h\eta)`$. Since $`h\eta/\sqrt{H_c}=O(\eta\sqrt{h/D})=O(\eta^2+h/D)`$, this proves for some absolute $`C_1`$

```math
\boxed{\ \|\Delta H\|\le \sqrt{H_c}\,[1+C_1(\eta^2+h/D)]+C_1.\ }
\qquad\text{(11)}
```

The first-order $`N/D`$ loss has disappeared. The $`h/D`$ term will be absorbed by a small change of the progress coordinate.

## 4. A weight with additive precision in time

Fix a real $`\beta\gt 0`$. Choose a large absolute constant $`a_0`$ and then a sufficiently large constant $`r`$ depending only on $`\beta`$ and the absolute constants below. On the needed label spaces define

```math
X=\sqrt{H/D+rI},\qquad
Y=2(X-a_0 X^3/D).
\qquad\text{(12)}
```

These functions are increasing in $`H`$ on the ranges used, since $`X^2=O(N+r)=o(D)`$ uniformly. One can define them arbitrarily on other labels for the finite degree estimates. We will show for one query multiplication $`\mathcal M`$ and its inverse

```math
\|e^{\beta Y}\mathcal M e^{-\beta Y}\|
\le\exp\!\left[\frac{\beta}{\sqrt D}
\left(1+O(\eta^2+D^{-1/2})\right)\right]
\qquad\text{(13)}
```

on the inputs of degree $`\le Q`$. It suffices to prove this blockwise for the operators $`Y_i`$ corresponding to $`H_i`$, $`i=0,1`$. Without the $`x`$ row it follows at once from the scalar difference bound of one, since the slope of (12) as a function of $`H`$ is at most $`1/(D\sqrt r)`$. If $`h=0`$ in an $`x`$ block there is no change.

For $`h\ge1`$ put $`z=\sqrt{H_c/D+r}`$. We have $`h\le 2z^2`$ for sufficiently large $`D`$. Section 3 gives $`\|X_i-zI\|\le C_0/z`$ by the scalar difference of square roots. Take $`r\ge2C_0+1`$. The positive square-root difference estimate, obtained by integrating $`e^{-sX_1}(\Delta H/D)e^{-sX_0}`$ over $`s\ge0`$, gives

```math
\|X_1-X_0\|\le \frac{\|\Delta H\|}{2Dz}(1+C_2/z^2).
```

In the difference $`X_1^3-X_0^3=X_1^2(X_1-X_0)+X_1(X_1-X_0)X_0+(X_1-X_0)X_0^2`$, replacing the outer factors by $`zI`$ gives $`3z^2(X_1-X_0)`$ with norm error $`\le C_3\|X_1-X_0\|`$, by the same bound on $`\|X_i-zI\|`$. For fixed $`a_0`$, $`3a_0 z^2/D\lt 1`$ eventually. Combining (11) and (12) therefore yields

```math
\begin{aligned}
\sqrt D\,\|Y_1-Y_0\| \le {}&
(1-3a_0 z^2/D+C_3a_0/D)(1+C_2/z^2)\\
&\cdot\left[
\sqrt{1-r/z^2}\,(1+C_1\eta^2+C_1 h/D)
+\frac{C_1}{\sqrt D\,z}\right].
\end{aligned}
\qquad\text{(14)}
```

The exponential estimate requires control of second-order errors even for large $`\beta`$. For $`V(s)=e^{sY_1}e^{-sY_0}`$,

```math
V'(s)=e^{sY_1}(Y_1-Y_0)e^{-sY_1}V(s).
```

The Hermitian part of the generator is the even commutator series $`\cosh(s\,\mathrm{ad}_{Y_1})(Y_1-Y_0)`$, with $`\mathrm{ad}_Y Z=YZ-ZY`$. Its norm is at most $`\cosh(s\,\mathop{\mathrm{diam}}\sigma(Y_1))\|Y_1-Y_0\|`$ by subtracting the midpoint of the spectrum in the commutator. The spectral diameter is $`\le C_4/z`$ by (12) and the spread bound for $`X_1`$. For $`r\ge C_4^2\beta^2`$, the hyperbolic cosine for $`0\le s\le\beta`$ is at most $`1+C_5\beta^2/z^2`$. Differentiating $`\|V(s)v\|^2`$ for each vector $`v`$ and integrating now bounds the log norm of $`V(\beta)`$ by

```math
\beta(1+C_5\beta^2/z^2)\|Y_1-Y_0\|.
```

The argument is symmetric under exchanging 0 and 1.

To complete (13), choose $`a_0\ge2C_1+1`$, then $`r\ge C_3`$ so the first factor in (14) is at most $`1-2a_0 z^2/D`$. Its product with $`1+C_1\eta^2+C_1 h/D`$ is at most $`1+C_1\eta^2`$ by $`h\le2z^2`$. Increase $`r`$ if necessary so that

```math
(1+C_2/z^2)(1+C_5\beta^2/z^2)\sqrt{1-r/z^2}\le1
\quad(z^2\ge r).
```

For example it suffices to take $`r\ge2(C_2+C_5\beta^2)`$ by bounding the first two factors by an exponential and the square root by $`\exp(-r/(2z^2))`$. The additive term in (14) remains $`O(D^{-1/2})`$. This proves (13). Known operations preserve each label, and controlled oracle choices are direct sums. The degree restriction is harmless since the full blocks touching degree $`\le Q`$ have already been used before restricting inputs.

## 5. Reducing the initial stage to a fixed chain

Take $`s\gt 0`$ and a fixed integer $`n`$ large enough that $`2\sqrt n+t+s\gt 0`$. Interrupt the purified algorithm after

```math
Q_n=\lfloor (2\sqrt n+t+s)\sqrt D\rfloor
```

calls, which is within the total budget eventually. Split its state orthogonally by $`m\lt n`$ and $`m\ge n`$. The norm of the latter part is bounded in the limit by $`\sqrt{V_n(2\sqrt n+t+s)}`$, using the disjoint-rotation chain estimate of Section 6 of [Part IV](chain.md) before any final product test. Concretely, that proof interpolates each call in time $`\arcsin\sqrt{n/(D-2N)}/\sqrt n=(1+o(1))/\sqrt D`$, pooling $`m\ge n`$ into its final node. The chain value is continuous for fixed $`n`$. There is no assertion that the split is a physical measurement. It is used linearly in the Haar function space.

For the component initially at $`m\lt n`$, (3) and (12) give $`Y\le2\sqrt{n+r}+o(1)`$ with $`n,r`$ fixed as $`D\to\infty`$. The final test region $`H\ge H_*`$ from (5) has $`Y\ge2\sqrt k-o(1)`$ since $`\ell_D\to0`$ and $`k^{3/2}/D=o(1)`$. During the remaining calls the total log-weight correction beyond $`\beta(Q-Q_n)/\sqrt D`$ in (13) is

```math
O_\beta(\sqrt k\,(\eta^2+D^{-1/2}))=o(1).
```

Applying the weighted bound and then the triangle inequality in (5) proves

```math
\limsup\sqrt{F^\star(D,k,Q)}
\le\sqrt{V_n(2\sqrt n+t+s)}
+\exp\!\big(\beta[2\sqrt{n+r}-2\sqrt n-s]\big).
\qquad\text{(15)}
```

All constants were independent of the algorithm. First send $`n\to\infty`$ with $`\beta`$ and $`s`$ fixed. Then send $`\beta\to\infty`$ with $`s`$ fixed, and finally $`s\downarrow0`$. Existence and continuity of the limiting chain profile give (1).

## Dependencies and scope

The ordinary and dual branching conventions and proof of path orthogonality are in [Part IV](chain.md). The only asymptotic inputs about the chain are the elementary finite-chain interpolation and the existence and continuity of its limiting profile from critical transport. All other estimates have been derived here. The regime $`k=o(D^{2/3})`$ is sufficient for the stated corrections to vanish. This argument does not establish its optimality.

[Threshold theorems and proof map](README.md) · [General word bounds](../README.md) · [Verification](../../verification/README.md)
