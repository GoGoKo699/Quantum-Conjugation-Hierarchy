# Independent devices, Gaussian inputs and changes of basis

This auxiliary experiment assigns one independent oracle to each letter. A random change of basis transfers its mean score to a test on a prescribed tuple. We can then choose a tuple that exposes the cost of each change of sign.

## 1. Exact calculation for the hard input

Give each of the $`j`$ letters its own independent Haar device. The input $`x`$ is a real basis state. Keep one factor per maximal run of signs, **including a possible final direct run**. Set all other devices to identity before the random changes of basis below. Write $`s=R`$ for the number of retained factors and $`b`$ for the number of minus runs. Take $`d=\lfloor(D-1)/s\rfloor`$ and disjoint $`d`$-dimensional blocks $`V_1,\ldots,V_s`$ after the singleton root $`V_0`$ spanned by $`x=|0\rangle`$. We use $`D\ge s+1`$, as guaranteed in the nontrivial small-copy range.

Let $`G_r:V_{r-1}\to V_r`$ be independent matrices with independent entries of density $`\pi^{-1}e^{-|z|^2}`$. Put $`M_r=G_r/\sqrt d`$. The direct device at step $`r`$ is $`\exp(i\lambda T_r)`$ with $`T_r`$ having only the forward block $`M_r`$ and the reverse block $`M_r^\dagger`$. All samples give legal unitaries. Let $`Z_r=G_r`$ on a plus and $`Z_r=\overline{G_r}`$ on a minus, $`W_r=Z_r/\sqrt d`$, $`X_r=W_r^\dagger W_r`$, and $`Y=W_s\cdots W_1 x`$. Independence and $`\mathbb E X_r=I`$ give $`\mathbb E\|Y\|^2=1`$.

For $`\tau_r=1`$ on a plus and $`-1`$ on a minus, the required forward block is exactly

```math
\begin{aligned}
&F_r^{\rm out}=i\tau_r\lambda W_r\mathrm{sinc}(\lambda\sqrt{X_r}),\\
&\mathrm{sinc}(t)=\sin(t)/t,\quad \mathrm{sinc}(0)=1 .
\end{aligned}
```

This follows by expanding the exponential in odd powers. The root amplitude is $`\cos(\lambda\sqrt{X_1})`$, a real scalar. Only a forward move at each step can reach $`V_s`$. For the ideal output $`y`$ set $`f_* = P_{V_s}y\langle y|0\rangle`$. Integrating the last matrix first, then the preceding matrices in descending order, gives

```math
\begin{aligned}
\mathbb E\langle Y,f_*\rangle
 &= i^s(-1)^b \lambda^s a_d^{s-1} c_d ,\\
a_d&=\frac1d\mathbb E\mathrm{Tr}\left[X_r\mathrm{sinc}(\lambda\sqrt{X_r})\right]\quad(r\ge2),\\
c_d&=\mathbb E[X_1\mathrm{sinc}(2\lambda\sqrt{X_1})].
\end{aligned}
```

Indeed the square matrices have right-unitary invariance, so each integrated matrix is $`a_d I`$. At the root use $`\mathrm{sinc}(t)\cos(t)=\mathrm{sinc}(2t)`$. The square-matrix factor is absent at $`s=1`$.

The inequality $`\mathrm{sinc}(t)\ge1-t^2/6`$ follows by integrating $`\cos u\ge1-u^2/2`$. For a Gaussian column scaled by $`1/\sqrt d`$ $`w`$, $`\mathbb E\|w\|^4=1+1/d`$. Two independent such columns satisfy $`\mathbb E|\langle w,w'\rangle|^2=1/d`$. Summing over columns yields $`\mathbb E\mathrm{Tr}(X_r^2)/d=2`$ for $`r\ge2`$. Consequently

```math
a_d\ge1-\lambda^2/3,
\qquad c_d\ge1-\tfrac23\lambda^2(1+1/d).
```

At $`\lambda=1/2`$ the ideal absolute correlation is at least

```math
\rho_s=2^{-s}\,(11/12)^{s-1}\,(2/3).
```

No conditioning of the Gaussian input is necessary.

## 2. Hermite estimates with a finite weight budget

Purify the processor with fixed interleavings, keeping all outputs and work, and pad to the worst-case number of calls. Outcome-dependent oracle selections can be implemented with controlled calls to the fixed finite list, with at most a word-dependent constant overhead. A controlled inverse changes the sign of the generator. Known routings act outside the unknown exponential. Let $`q\ge1`$ bound the total absolute evolution time and take $`q\le d`$. For the joint estimate take $`q=\max(sk,C_j Q)`$, with $`C_j`$ large enough for routing. When this exceeds $`d`$, the upper bound for words with a minus follows directly from fidelity at most one.

The Hilbert space includes Gaussian $`L^2`$, the quantum computer, and every free index. Our inner product is linear on the ket. For each selected entry $`z`$ of $`Z_r`$ set

```math
D_z=\partial_z,\qquad A_z=\bar z-\partial_z=(\partial_{\bar z})^\dagger,
\qquad E_z=D_z+A_z=\bar z .
```

Here $`E_z`$ acts by multiplication. In particular $`A_z^\dagger=\partial_{\bar z}`$, while $`D_z^\dagger=z-\partial_{\bar z}`$. Interchanging these two adjoint rules would give a wrong orientation. In real variance-one coordinates the Wirtinger pair is a unitary transform of the two real derivatives. Write $`N`$ for total Hermite degree and $`\|u\|_{(r)}=\|(1+N/q)^{r/2}u\|_{L^2}`$, where the right-hand norm is Gaussian $`L^2`$. We first give fixed-weight bounds. For weights through $`sk`$ see [the interval estimate](intervals.md).

On degree $`h`$, the column of all annihilators has norm $`\sqrt h`$ by Hermite lowering. The adjoint row of creators has norm at most $`\sqrt{h+1}`$. There is a different estimate when just one of a matrix's two labels is an input. With $`a_{ij}`$ independent annihilation modes the canonical commutator gives

```math
\begin{aligned}
&\sum_j\left\|\sum_i a_{ij}^\dagger v_i\right\|^2\\
&=(\# j)\sum_i\|v_i\|^2+\\
&\sum_{i,i',j}\langle a_{i'j}v_i,a_{ij}v_{i'}\rangle\\
&\le(d+h)\sum_i\|v_i\|^2 .
\end{aligned}
```

Cauchy–Schwarz and the full annihilator column bound justify the last inequality. Interchange $`i,j`$ for the other index order and take adjoints between neighboring levels for annihilator matrices. These estimates allow arbitrary spectator labels. Comparing neighboring weights, and using $`q\le d`$, gives

```math
\begin{aligned}\|Cu\|_{(r)}&\le C_r\sqrt q\|u\|_{(r+1)},\\
\|Mu\|_{(r)}&\le C_r\sqrt d\|u\|_{(r+1)}.\end{aligned}\qquad\text{(1)}
```

The first estimate applies to an annihilation supplying all its indices or a creation consuming all of them. The second applies to a matrix consuming one index and supplying the other, including $`E`$ and its ordinary transpose. A creation supplying fresh labels does not have the first bound.

For completeness, write $`S=(1+N/q)^{r/2}`$. Any active generator $`T`$ is a sum of the two degree shifts, each bounded on degree $`h`$ by $`C_s\sqrt{1+h/d}`$ from the matrix estimate. Relative changes of neighboring weights are at most $`C_r/(q+h)`$. Distinct input degrees have orthogonal outputs for a fixed shift. Thus

```math
\|[S,T]S^{-1}\|\le C_{s,r}\sup_{h\ge0}
\frac{\sqrt{1+h/d}}{q+h}\le C_{s,r}/q .
```

To justify this formula with unbounded multiplication, first cap the degree in $`S`$ at any integer. The capped operator is a scalar plus an operator supported on finitely many Hermite levels. It and its inverse preserve the domain of $`T`$ because $`T`$ is bounded on those levels. The similarity transform of the skew generator differs from it by a bounded operator of norm $`O_{s,r}(1/q)`$. Norm integration over time at most $`q`$ costs $`e^{O_{s,r}(1)}`$. All known interleavings commute with $`S`$. Removing the cap by monotone convergence proves the weighted propagator estimate for every subcircuit. The fixed initial vector lies in degree zero. This proves $`\|\Phi\|_{(r)}=O_{s,r}(1)`$ at every intermediate time. For finite circuits, differentiating the pointwise matrix exponentials is legitimate by the integral derivative formula. Each fixed derivative has bounded norm at fixed $`d,q`$, and multiplication by entries adds only polynomial growth. The weighted estimates above give the dimension-uniform bounds used below.

## 3. A uniform joint test

Write $`L_i=U_i^{\sigma_i}`$ for the desired letters, $`L=L_j\cdots L_1`$ and $`\overline F`$ for the mean joint score on an independent Haar tuple.

For an arbitrary tuple, choose independent Haar unitaries $`R_1,\ldots,R_j`$ and an independent Haar $`R_0`$ from the stabilizer fixing $`x`$. Run the algorithm on the tuple whose required letters are

```math
L_i'=R_i L_i R_{i-1}^\dagger,\qquad L'=L_j'\cdots L_1',
```

then undo $`R_j`$ on every output. At a minus letter the direct oracle supplied to the algorithm is $`\overline{R_i}U_i R_{i-1}^{\mathsf T}`$, so no forbidden oracle or unknown gate is needed. This works with inverses and controls. Fixing all random rotations, the simulation preserves the number of calls.

Conditional on $`R_0`$, the tuple $`(L'_1,\ldots,L'_j)`$ is independent Haar by successive left multiplication. The tuple is independent of $`R_0`$, and entrywise conjugation also preserves Haar. Since

```math
R_j^\dagger=L R_0^\dagger(L')^\dagger ,
```

condition on the primed tuple and twirl by $`R_0^\dagger`$ on every site after applying $`(L')^\dagger`$ on every site. The common phase on $`x^\perp`$ erases the cross terms between $`x^{\otimes k}`$ and its orthogonal complement. The scalar on the target line after decoding by $`L`$ equals the primed joint fidelity. After averaging,

```math
\widetilde\rho\succeq\overline F P_{Lx}^{\otimes k}
```

on **every** fixed tuple. The rotations occur outside the given processor. The argument averages bounds on fixed circuits and requires no coherent Haar sampling.

[Back to the scientific guide](README.md) · [Verification](../verification/README.md)
