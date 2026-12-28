# Minimal mixed-order separation and finite query budgets

Haar integration fixes a score matrix, and positivity certificates bound every allowed processor. The last section gives a variational formulation for any finite budget.

In the Haar $`U(D)`$ model, the two mixed orders differ at $`(D,j,k,Q)=(3,2,1,1)`$, where $`j`$ counts letters. This instance minimizes dimension, positive copy count, and query count for the mixed pair. Length two is the first length that admits distinct orders of a fixed multiset of letters.

## Certified values

Take $`x=e_0`$. The score is expected squared overlap with $`y^{\otimes k}`$, with arbitrary joint output, memory and known gates allowed. Each endpoint is rounded outwards. The first two columns of values are bounds on the optimum with the indicated query direction.

| $`D`$ | $`k`$ | Target | Forward | Adjoint | Best with either |
|---:|---:|---|---:|---:|---:|
| 3 | 1 | $`U\bar Ux`$ | [0.505707660, 0.505707664] | [0.499720359, 0.499720363] | [0.505707660, 0.505707664] |
| 3 | 1 | $`\bar U Ux`$ | [0.491304149, 0.491304153] | [0.501041674, 0.501041678] | [0.501041674, 0.501041678] |
| 3 | 2 | $`U\bar Ux`$ | [0.311290227, 0.311290237] | [0.305119789, 0.305119798] | [0.311290227, 0.311290237] |
| 3 | 2 | $`\bar U Ux`$ | [0.299176655, 0.299176665] | [0.308996740, 0.308996749] | [0.308996740, 0.308996749] |
| 2 | 2 | Either mixed order | [0.623711163, 0.623711166] | [0.616755227, 0.616755229] | [0.623711163, 0.623711166] |

In particular the one-output qutrit difference in the order shown obeys

```math
\begin{aligned}
&F_{-+}^*-F_{+-}^*\\
&\ \geq\ \frac{4551368946105350881}{9000000000000000000}\\
&-\frac{1002083354877801489907381}{2000000000000000000000000}\\
&\ =\ \frac{83987698310488352833571}{18000000000000000000000000}\\
&\ \gt \ 0.00466598.
\end{aligned}
```

Here $`-+`$ means first conjugated, then ordinary. The two-output qutrit gap is bounded below by

```math
\frac{1444891885856529040864519}{630000000000000000000000000}\gt 0.00229347.
```

The certificates bracket optima and do not identify exact optimizer matrices.

## Model checks and minimality

For dimension two set $`J=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)`$. The identity $`\bar U=(\det U)^{-1}JUJ^\dagger`$ gives $`U\bar U=-(\det U)^{-1}(UJ)^2`$ and $`\bar UU=-(\det U)^{-1}(JU)^2`$. Also $`\bar U^2=(\det U)^{-2}(JUJ^\dagger)^2`$. Each change of variable preserves Haar measure. Known left and right factors implement the transformed oracle and its inverse transformation, with controlled wrappers in controlled calls. The phase occurs in the target only, so there is no need to simulate controlled access up to an unknown phase. All four two-letter optima thus agree for all budgets and copy counts in dimension two. Dimension one is trivial. This argument concerns length two.

With no queries, $`U\mapsto\bar U`$ exchanges the target distributions for both mixed words, including arbitrary tensor powers. The best fixed output is a top eigenvector of the mean target projector. The verifier checks the shifted matrix $`\lambda I-R_0`$ is singular positive semidefinite in each case. Here $`R_0`$ is the entrywise conjugate of the mean projector, which has the same spectrum. Both words give $`5/12`$ for $`(D,k)=(3,1)`$, $`11/45`$ for $`(3,2)`$ and $`8/15`$ for $`(2,2)`$.

The first of these values also follows directly. For $`D\gt 1`$, diagonal phases kill off-diagonal cross terms in $`\mathbb E|(U\bar U)_{00}|^2`$. The surviving terms give $`2/[D(D+1)]+(D-1)/(D^2-1)=(D+2)/[D(D+1)]`$. Covariance under $`U\mapsto WUW^T`$ with $`W`$ fixing $`e_0`$ makes the complementary eigenvalue constant, and the first eigenvalue exceeds it by $`1/(D^2-1)`$. The same covariance with general $`W`$ identifies arbitrary fixed unit input with basis input for each mixed word, using $`W`$ or $`\bar W`$ as appropriate.

For one call the forward, adjoint and bypass components have global phase charges $`1,-1,0`$. The target projector is phase invariant. Integrating over global phase kills every cross term, including in the presence of a common final isometry. The query-independent input weights make the final average a convex combination of normalized directional strategies and a zero-query strategy. A fixed-direction strategy can attain the latter by ignoring a call. This proves the maximum over directions even if coherent direction selection is offered in one call. The phase argument uses Haar $`U(D)`$.

For a fixed direction, write $`A_{ia}=U_{ia}`$ or $`A_{ia}=\bar U_{ai}`$. The index transposition in the second formula is essential. Purify the input as $`\sum_a|a\rangle|\xi_a\rangle`$, with $`G_{ab}=\langle \xi_a,\xi_b\rangle`$. Let the final isometry map $`|i\rangle|\xi_a\rangle`$ to $`\sum_o |o\rangle|z_{iao}\rangle`$. With inner products conjugate-linear in the first argument, the overlap is the squared norm of $`\sum_{iao}v_{iao}z_{iao}`$ for $`v_{iao}=A_{ia}\overline{(y^{\otimes k})_o}`$. Its average is $`\mathrm{Tr}(RX)`$ for $`R=\mathbb E vv^\dagger`$ and $`X`$ the output environment Gram matrix. A positive $`X`$ with $`\mathrm{Tr}_o X=I_i\otimes G`$ and $`\mathrm{Tr}G=1`$ realizes a processor. Indeed $`G`$ is positive as a diagonal block, and Gram factorization gives families with identical input and output inner products. An isometry of their spans extends after padding memory. Conversely any deterministic instrument gives such a family by purification. All $`D^k`$ ordered output coordinates are retained.

The dual inequalities $`B\otimes I_o\succeq R`$ and $`\mathrm{Tr}_i B=\lambda I_a`$ imply $`\mathrm{Tr}(RX)\le \lambda`$ directly. Real witnesses work for arbitrary complex strategies. Indeed $`\mathrm{Tr}(RX)\le\mathrm{Tr}[B(I_i\otimes G)]=\lambda`$. No assumption about exact dual attainment is needed.

## Two ways to integrate the same device

[The certificate verifier](../verification/finite.py) integrates conditional rows. [An independent replay](../verification/weingarten.py) uses the permutation Gram matrix. With $`k=1,2`$ the relevant moment orders are $`2k+1=3,5`$. Each verifier retains the same device throughout.

For each product of entries and conjugates, first compare the row and column multisets, which must separately balance by diagonal phases. Let $`r`$ be the largest occupied zero-based row index. Conditional on rows $`s\lt r`$, the column vector of entries in row $`r`$ is uniform on the unit sphere in a complex space of dimension $`D-r`$, with orthogonal projection

```math
P_{ab}=\delta_{ab}-\sum_{s\lt r} U_{sa}\bar U_{sb}.
```

For $`m`$ occurrences of this row on each side, its conditional moment is

```math
\frac{\sum_{\sigma\in S_m}\prod_{j=1}^m P_{a_j b_{\sigma(j)}}}
{(D-r)(D-r+1)\cdots(D-r+m-1)}.
```

A circular complex Gaussian projected by $`P`$ has the numerator as its Wick moment. Its direction is uniform and independent of its squared norm, whose $`m`$th moment gives the denominator. If the counts differ the expectation is zero by phase invariance. Expanding the projections reduces the largest occupied row, terminating at the empty product. Repeated permutations count with multiplicity. The script performs this calculation in rational arithmetic for every entry of $`R`$, with no inversion of a permutation Gram matrix.

For the second method, the Haar projector uses permutations as spanning tensors. Their Gram matrix is $`K_{\pi\sigma}=D^{\#\mathrm{cycles}(\pi^{-1}\sigma)}`$. By [Collins and Śniady, §§2.1–2.2](https://arxiv.org/pdf/math-ph/0402073), the moment is the sum of entries of $`K^+`$ over row and column matchings. At order five the matrix is singular in both tested dimensions. Solve $`K^3 z=K\delta_{\rm id}`$ on class functions. Then $`Kz=K^+\delta_{\rm id}`$ by diagonalizing the real symmetric matrix. Translation recovers every column. The replay checks the four Moore–Penrose identities on the full permutation space and compares all 30,184 entries of the twelve objectives exactly.

## Five rational parameters per certificate

The search used the symmetry group of the distinguished input line. For $`W`$ in $`U(1)\oplus U(D-1)`$, the change $`U\mapsto WUW^T`$ acts on the query pair by $`W\otimes W`$ or its conjugate and on the output up to phase by a unitary. The following real block form of $`B`$ respects that symmetry. With rational tuple $`(a,b,c,e,f)`$ and $`m=D-1`$, let

```math
\begin{aligned}
&B_{00,00}=a+m(e-b)+f,\\
&B\big|_{\{|0j\rangle,|j0\rangle\}}=\begin{pmatrix}a&c\\c&b\end{pmatrix}\quad (j\gt 0),\\
&B\big|_{e_0^\perp\otimes e_0^\perp}=eI+f\,\mathrm{SWAP}.
\end{aligned}
```

All other couplings vanish. Thus $`\mathrm{Tr}_i B=(a+me+f)I_a`$. For $`D=2`$ take $`f=0`$ as the last block is one-dimensional. The integers in `SEEDS` have common denominator $`10^{25}`$ and keys giving $`k,D`$, signs in application order, and direction ($`0`$ forward, $`1`$ adjoint).

For reproducibility, the search minimized $`a+me+f-\mu\log\det S`$ where $`S=B\otimes I_{D^k}-R`$. Newton iterations from $`B=DI`$ with decreasing $`\mu`$ were refined at $`\mu=10^{-10}`$ in higher precision. This motivates the primal seed $`\mu S^{-1}`$. Verification needs neither the search nor an assumption about sufficiency of the symmetry reduction.

Given each rational seed, compute $`Y`$ by rounding $`10^{-10} S^{-1}`$ entrywise to multiples of $`10^{-17}`$ with ties to even. Write $`t=D^k`$, $`T=\mathrm{Tr}_oY`$, $`H=\mathrm{Tr}_i T/D`$ and $`G=H+(1-\mathrm{Tr}H)I/D`$. Reconstruct

```math
X=Y+(I_i\otimes G-T)\otimes I_t/t.
```

The script then rechecks symmetry, both partial traces and normalization, strict positivity of $`X`$ and $`S`$, and both objectives using exact fractions. Clearing the positive common denominator permits fraction-free symmetric elimination. Each pivot is positive for the one-call witnesses. For the zero-call shifted matrix, a zero pivot is accepted only if the entire residual row vanishes and a nontrivial nullspace is explicitly required.

## Exact finite characterization at arbitrary budgets

There is also a finite semidefinite program for each $`D,j,k,Q`$. This is an application of the usual Gram-matrix realization principle for sequential quantum operations. See [Chiribella, D'Ariano and Perinotti, Theorem 6](https://arxiv.org/pdf/0904.4483) for related realization theory. The following version keeps formal polynomial coefficients. It supplies an exact optimization problem where the scaling theorems leave constants open. Its size can be prohibitive.

Let $`\mathcal M_t`$ list the ordinary monomials of degree at most $`t`$ in formal variables $`u_{ia},\bar u_{ia}`$, including the constant. Do not quotient by unitarity relations. At a node $`s`$ of a tree of classical query-direction choices after $`t`$ calls, a subnormalized state vector has form $`\sum_{m\in\mathcal M_t}m(U)\xi_{s,m}`$. Store the Gram matrix $`G_s`$ of its coefficient vectors. At the root $`G_\varnothing=[1]`$.

For each child direction $`e`$ take a positive semidefinite matrix $`K_{s,e}`$ indexed by $`(m,a)`$, where $`a`$ runs over a query register of dimension $`D+1`$ with a bypass position. Impose

```math
\sum_e\mathrm{Tr}_a K_{s,e}=G_s .
```

A single bypass position suffices because all bypass data can be routed into memory. The corresponding calls are $`A_+(U)=1\oplus U`$ and $`A_-(U)=1\oplus U^\dagger`$. Define known scalar coefficients $`L^{e}_{i,n;m,a}`$ by $`m A_e(U)_{ia}=\sum_n L^{e}_{i,n;m,a} n`$. Impose the linear updates

```math
G_{se}[n,n']=\sum_{i,m,a,m',a'}
\overline{L^{e}_{i,n;m,a}}\,
K_{s,e}[(m,a),(m',a')]\,
L^{e}_{i,n';m',a'}.
```

This is just the Gram matrix after multiplication and summation of like monomials. In a convention granting coherent direction selection in a single call, use one child with matrix $`1\oplus U\oplus U^\dagger`$ instead. For the ordinary model the direction is classical. Earlier outcomes with the same direction history may be retained in private memory and used as controls inside a node.

At leaves, choose $`X_s\succeq0`$ on $`(m,o)`$ with $`\mathrm{Tr}_o X_s=G_s`$. Maximize

```math
\sum_{|s|=Q}\mathrm{Tr}\left[X_s\,\mathbb E_U v v^\dagger\right],
\qquad v_{mo}=m(U)\overline{(y^{\otimes k})_o}.
```

All expectations are finite Haar moments. Terms with unbalanced powers vanish by the global phase. Coefficients are rational in the basis-input model.

To verify necessity, expand any circuit with subnormalized branches, retaining a purification of every unobserved register. Group the outcomes by direction and use orthogonal records within a group. Known operations preserve the Gram matrix of the formal coefficient vectors after summing over the branches. Conversely choose Gram factors at each node. The summed partial trace condition says that the old coefficient family and the concatenation of new families with orthogonal direction flags have identical Gram matrices. An isometry maps the old family to the new one, and reading the flag realizes the classical choice. After the query the resulting Gram matrix is precisely the one required at the child. Continue, using the same Gram argument for the leaf outputs. Formal monomial dependencies after restriction to actual unitaries do not affect either direction. This also bounds the needed workspace by finite Gram ranks.

Thus the program is exact for all finite sizes under the stated convention. Its value can in principle be specified as a real algebraic number by polynomial elimination over real and imaginary matrix entries, since the feasible sets are compact by the trace constraints and the finite linear updates. The program can be very large.

[Back to the scientific guide](README.md) · [Verification](../verification/README.md)
