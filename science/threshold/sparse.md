# Part VI. Exact sparse transfer and the matching exponent

We start from [the symmetric transfer construction](../attainment.md). All oracle calls below have a fixed direction per slot. Only coherent bypass, known gates and private memory are needed. All heralding probabilities are charged, and no branch retries.

## Statement for one negative run

Let $`V`$ be the ordinary product for a negative run. One invocation of $`V`$ or $`V^\dagger`$ costs the length of that run in elementary oracle queries. The input is either a known real basis state $`x`$, or $`t`$ copies of a unit vector $`v`$. In the latter case $`v`$ may depend on the very same oracle. The target is $`m`$ copies of $`\bar Vx`$ or $`\bar Vv`$, respectively. Suppose $`m\to\infty`$, $`m=o(D)`$ and, in the second case, $`m=o(t)`$. Set

```math
\gamma =
\begin{cases}
D^{-1/2} &\text{known input},\\
\sqrt{t/[D(D+t)]}&\text{input copies},
\end{cases}
\qquad T=\sqrt{m}/\gamma.
```

* Exact deterministic preparation for every oracle costs at most $`(2+o(1))T`$ invocations.
* For $`0\lt C\lt 2`$ and $`Q/T\to C`$, a heralded procedure with $`Q`$ invocations achieves a probability $`p`$ of exact preparation satisfying

```math
\liminf_{m\to\infty}\frac{\log p}{m}\ge 1+\log(C^2/4)-C^2/4 .
```

Consequently the same lower bound holds for logarithmic joint fidelity per output. At $`Q/T\to2`$ the lower bound is zero by monotonicity. This last claim alone gives no convergence of the unrooted fidelity to one at the boundary.

## A reversible pair of coordinates

Let $`\xi_h`$ denote the ideal state at count $`h`$, with $`h`$ target copies and $`t-h`$ source copies in symmetric coordinates. In the known case omit the source entirely. Distinct counts are orthogonal. For an edge $`h\to h+1`$, let $`J,K`$ be the two known isometries from the lower and upper spaces into the common label space. In the input-copy case these are $`B/\sqrt{D+h}`$ and $`A^\dagger/\sqrt{D+t-h-1}`$ of that construction. Explicitly, $`a_i,b_i`$ annihilate a source or target particle in mode $`i`$, with the square-root occupation factor. We use $`B=\sum_i |i\rangle\otimes b_i^\dagger`$ and $`A=\sum_i \langle i|\otimes a_i`$. Then $`B^\dagger B=(D+h)I`$ and $`AA^\dagger=(D+t-h-1)I`$ on the respective sectors. The product $`A(V^\dagger\otimes I)B`$ has entries $`\bar V_{ji}a_i b_j^\dagger`$ summed over $`i,j`$, giving the forward factor $`\sqrt{(t-h)(h+1)}`$ on the prescribed product states and the same reverse factor by $`V^T\bar V=I`$. In the known case use

```math
J=\frac{\sum_j |j\rangle\otimes b_j^\dagger}{\sqrt{D+h}},
\qquad K=|x\rangle\otimes I.
```

Writing $`S=V^\dagger\otimes I`$, the compressed matrix $`K^\dagger S J`$ sends $`\xi_h`$ to $`s_h\xi_{h+1}`$ and its adjoint sends $`\xi_{h+1}`$ to $`s_h\xi_h`$, where

```math
s_h^2=\frac{h+1}{D+h}
\begin{cases}
1 &\text{known input},\\
(t-h)/(D+t-h-1)&\text{input copies}.
\end{cases}
```

For the known case this is simply creation in mode $`\bar Vx`$ and its adjoint. Uniformly for $`0\le h\lt m`$, the angle $`\theta_h=\arcsin s_h`$ equals $`(1+o(1))\gamma\sqrt{h+1}`$, and $`\theta_{\max}=o(1)`$.

Choose $`0\le\beta\le\theta_h`$. A flag in $`S`$ attenuates the overlap to $`\sin\beta`$ by multiplying the zero-to-zero block by $`\sin\beta/s_h`$. Include the zero flag in $`J,K`$ and keep the letter $`S`$ for the attenuated unitary. Put

```math
u=J\xi_h,\quad v'=K\xi_{h+1},\quad
P=JJ^\dagger,\quad F=KK^\dagger,\quad
w=(S^\dagger v'-\sin\beta\,u)/\cos\beta .
```

Then $`u,w`$ are orthonormal and $`Pw=0`$. The second projection $`S^\dagger F S`$ on their plane is onto $`\sin\beta\,u+\cos\beta\,w`$. Hence

```math
-(I-2P)(I-2S^\dagger F S)
```

is the real rotation of $`u`$ toward $`w`$ through $`2\beta`$.

We must access these two coordinates coherently. On a branch indicating the lower count prepare $`u`$ with $`J`$. On the upper branch prepare $`v'`$ with $`K`$, apply $`S^\dagger`$ and mark success on $`I-P`$ with a further independent amplitude $`1/(2\cos\beta)`$, possible since the angles are small. The unattenuated compression from $`F`$ to $`I-P`$ has singular pair $`v',w`$ with value $`\cos\beta`$, since

```math
(I-P)S^\dagger v'=\cos\beta\,w,\qquad FS w=\cos\beta\,v'.
```

Thus the marked compression has singular value $`1/2`$ on this pair. One exact amplitude amplification iteration, with reflections about the known input and marked ranges, gives precisely $`w`$ with the extra success flag fixed. This takes three invocations in directions $`V,V^\dagger,V`$. Remove the fixed extra flag. The branch bit can now be erased by testing $`P`$ against $`I-P`$ coherently. The count has been replaced by the edge label and this branch bit, so no count information remains to spoil the rotation. Reverse the encoder to decode after rotating.

In any matching of disjoint edges we can therefore rotate edge $`h`$ through an arbitrary angle $`\alpha_h`$ at total cost

```math
\max_h\frac{|\alpha_h|}{\theta_h}+8
```

or less. Indeed take the next even integer $`r`$ above or equal to this maximum, choose $`\beta_h=|\alpha_h|/r`$ on each active edge, and apply $`r/2`$ reflection pairs. A known sign conjugation gives negative angles. Omit the circuit if all angles vanish. Both encoder costs and the rounding are included. Every slot has a common direction across edges, and unused branches coherently bypass the call. The two-dimensional identities also ensure that the state conditional on any count measurement remains the exact prescribed product for that count.

## A translated probability distribution

Let $`L`$ be a large positive integer. Use the continuous density

```math
g(z)=\frac{5}{2L^5}\max\{0,\min(z,2L-z)\}^4,
\qquad p_h(x)=\int_h^{h+1}g(z-x)\,dz.
```

The amplitudes of our count state are nonnegative square roots of masses. A useful uniform estimate, valid for $`0\lt d\le1`$, is

```math
g(z)\le \frac{1+O(1/L)}{d}
\sqrt{\int_{z-d}^z g(y)\,dy\;\int_z^{z+d}g(y)\,dy}. \qquad\text{(1)}
```

Away from the central corner scale to $`d=1`$ and work with $`r_+^4`$ or its reflection. For $`r\ge1`$ the product of the two integrals is $`r^8+2r^4/5-r^2/5+1/25\ge r^8`$. For $`0\lt r\lt 1`$ it is $`r^5((r+1)^5-r^5)/25\ge r^8`$ since $`r^{-3}+5r^{-2}+10r^{-1}+10+5r\ge31`$ on this interval. Where the two integrals straddle the corner all values differ by a relative $`O(1/L)`$. Outside support the left side is zero. In addition, with $`\eta=(1-1/L)^4`$,

```math
g(z)+g(z+1)\ge 2\eta \int_z^{z+1}g(y)\,dy. \qquad\text{(2)}
```

This follows by convexity on either side of the corner and the lower bound from the smaller endpoint on intervals containing the corner.

We move along any count segment $`0,\ldots,N`$, with labels shifted by the segment start if needed. Choose $`a\ge0`$, $`b=\eta\tanh a`$ and define the subnormalized masses and fluxes

```math
r_h(x)=e^{-2ah+2b x}p_h(x),\qquad
j_h(x)=e^{-2a(h+1/2)+2b x}\frac{g(h+1-x)}{\cosh a}.
```

Here $`0\le x\le N-2L+1`$. All exterior fluxes vanish. The derivative $`p_h'(x)=g(h-x)-g(h+1-x)`$ and (2) give

```math
j_{h-1}(x)-j_h(x)-r_h'(x)
=e^{-2ah+2b x}\big[\tanh a\,(g(h-x)+g(h+1-x))-2b p_h(x)\big]\ge0. \qquad\text{(3)}
```

For $`a=0`$ equality holds everywhere.

Take a step from $`x`$ to $`x+\delta`$, with $`0\lt \delta\le1/2`$. First on even edges, then on odd edges, transfer the masses $`\int_0^\delta j_h(x+u)\,du`$ by real rotations. After both matchings (3) shows that every resulting mass dominates $`r_h(x+\delta)`$. A known local attenuation with a common good flag discards any excess. When $`a=0`$ the translation is deterministic and exact.

Here is a bound that also justifies feasibility of every transfer, including at the moving support boundary. Within one matching interpolate each current edge to partial flux $`\int_0^\tau j_h(x+u)\,du`$, $`0\le\tau\le\delta`$. Divide each site's mass by its own initial factor $`e^{-2ah+2b x}`$. In these units each incoming element of flux is at least the corresponding untilted element, since its multiplier is $`(1+\tanh a)e^{2bu}`$. Each outgoing element is at most the untilted element, since

```math
(1-\tanh a)e^{2bu}\le1
```

by $`2u\le1`$ and $`b\le\tanh a`$. Thus it suffices to bound the two untilted intermediate masses below. Write $`z=h+1-x-\tau`$. For the first matching the left and right masses integrate $`g`$ respectively on $`[h-x,z]`$ and $`[z,h+2-x]`$. For the second matching these intervals are $`[h-x-\delta,z]`$ and $`[z,h+2-x-\delta]`$. Both always contain the adjacent intervals of length $`1-\delta`$. Missing end edges carry zero flux and give the same formulas by extension.

If the two actual masses during an edge transfer are $`P_1,P_2`$, the angular derivative of the nonnegative pair $`(\sqrt{P_1},\sqrt{P_2})`$ is $`j_h(x+\tau)/(2\sqrt{P_{1}P_{2}})`$. Equation (1) and the preceding comparison bound this by

```math
\frac{(1+O(1/L))e^{2b\delta}}{2(1-\delta)\cosh a}.
```

This bound holds on every interval of positive flux and extends to endpoints by continuity. Where the flux vanishes no rotation is needed. Thus each matching needs angle at most $`\delta(1+O(\delta+1/L))/(2\cosh a)`$ on each edge, with constants independent of $`a`$.

## Endpoint handling and exact cost

At the start of a segment prepare the normalized vector proportional to $`\sqrt{r_h(0)}`$ by sequential rotations on its first $`2L`$ counts. At the end rotate the final normalized shape onto count $`N`$ on the last $`2L`$ counts. These steps are deterministic, including when the intermediate procedure has a success flag. Each rotation needs at most $`\pi/2`$ radians. Their combined cost on any segment is $`O(\sqrt L/\gamma+L)`$ since $`\theta_h\gtrsim\gamma\sqrt{h+1}`$ in global labels. The success probability is exactly $`\sum_h r_h(N-2L+1)/\sum_h r_h(0)`$. Both endpoints are integer translates, so this ratio is

```math
\exp\{-2(a-b)(N-2L+1)\}. \qquad\text{(4)}
```

For deterministic preparation choose one segment $`N=m`$, $`a=0`$, $`L\to\infty`$, $`L=o(m)`$, and $`\delta\to0`$ with $`\theta_{\max}=o(\delta)`$, shortening the last step if needed. During the step at $`x`$, all active edges have global labels $`h\ge\lfloor x\rfloor`$. Thus the two matchings together cost at most

```math
\frac{(1+o(1))\delta}{\gamma\sqrt{\lfloor x\rfloor+1}}+16.
```

The monotone sum of these weighted step lengths is bounded by $`2\sqrt m+O(1)`$ before division by $`\gamma`$. The total additive cost $`O(m/\delta+1)`$ is $`o(T)`$. Both endpoint costs are also $`o(T)`$. This proves the exact deterministic assertion. One may take $`L=\lfloor\sqrt m\rfloor`$ and $`\delta=\sqrt{\theta_{\max}}`$ for large $`m`$.

## Subthreshold optimization

Fix $`\lambda\gt 0`$. Partition $`[0,1]`$ into $`R`$ equal cells and split the $`m`$ count edges at the corresponding floors. Use exact deterministic motion on the first cell. For the cell with left endpoint $`z=i/R\gt 0`$, choose the constant tilt

```math
a(z)=\mathop{\mathrm{arsinh}}(\lambda/\sqrt z).
```

With $`R`$ fixed, each endpoint cost is $`o(T)`$, and every angle denominator on this cell is at least $`(1-o(1))\gamma\sqrt{mz}`$. The cell therefore costs at most $`(1+o(1))T/[R\sqrt z\cosh a(z)]+o(T)`$. Each success produces the precise input for the next cell. Equation (4) supplies the joint probability by multiplication. First taking $`m,D\to\infty`$, then $`R\to\infty`$, the normalized cost upper bound and negative log probability per output tend to

```math
C_\lambda=\int_0^1\frac{dz}{\sqrt{z+\lambda^2}}=2(\sqrt{1+\lambda^2}-\lambda),\qquad
I_\lambda=2\int_0^1\left[\mathop{\mathrm{arsinh}}(\lambda/\sqrt z)-\frac{\lambda}{\sqrt{z+\lambda^2}}\right] dz.
```

Indeed the first cell costs at most $`(2+o(1))T/\sqrt R`$ and the integrable logarithmic singularity causes no endpoint difficulty. Integration by parts gives $`I_\lambda=2\mathop{\mathrm{arsinh}}\lambda-\lambda C_\lambda`$. Since $`e^{-\mathop{\mathrm{arsinh}}\lambda}=C_\lambda/2`$, this becomes

```math
I_\lambda=C_\lambda^2/4-1-\log(C_\lambda^2/4).
```

Choose $`C_\lambda\lt C`$ so all errors fit the allocated budget for large enough fixed $`R`$, then take $`C_\lambda\uparrow C`$. This proves the lower bound for every sequence of budgets specified above.

## Consequence for a fixed word with negative runs

Let $`b\ge1`$ be the number of negative runs and $`e`$ indicate an initial positive run. Put $`a=2b+e`$ and let $`\ell_i`$ denote the length of negative run $`i`$. Let $`\ell_0`$ be the initial positive run length when present, and one otherwise. Define

```math
H=\ell_0^e\prod_{i=1}^b\ell_i^2,
\qquad G=(kD^{a-1})^{1/a},
\qquad C_{\mathrm{alg}}=aH^{1/a}.
```

For $`k\to\infty`$, $`k=o(D)`$, the procedure above gives exact preparation for every device with $`(C_{\mathrm{alg}}+o(1))G`$ elementary queries. If $`Q/G\to C\in(0,C_{\mathrm{alg}})`$, set $`r=(C/C_{\mathrm{alg}})^a`$. The same construction gives

```math
\liminf\frac{\log F^\star}{k}\ge1+\log r-r .
```

These are achievable bounds. [Part IV](chain.md) proves optimality for a single initial negative letter followed by a fixed direct suffix. Optimality remains open for longer negative runs, a direct prefix or multiple negative runs.

To see the allocation, set $`q=CG/a`$. When $`e=1`$ prepare $`m_0=\lfloor q/\ell_0\rfloor`$ exact copies with the positive prefix. Otherwise take $`m_0=D`$ as a bookkeeping convention only and use the known-input construction for the first negative run. For $`1\le i\lt b`$ set

```math
m_i=\left\lfloor \frac{q^2m_{i-1}}{\ell_i^2 D^2}\right\rfloor,
\qquad m_b=k .
```

All actual input-copy stages have $`m_i=o(m_{i-1})`$ and $`m_{i-1}=o(D)`$. Indeed prior to the last stage the unrounded counts are proportional to $`D(k/D)^{(e+2i)/a}`$, so every count diverges and rounding is immaterial. Each earlier negative run therefore costs $`(2+o(1))q`$ elementary queries at deterministic exact fidelity. Every positive run following a negative run acts on $`o(q)`$ copies. The remaining last run gets $`2q`$ elementary calls to leading order, corresponding to $`2\sqrt r+o(1)`$ times its own $`T`$ in run invocations. At $`C=C_{\mathrm{alg}}`$ use the deterministic assertion for this final run as well. For a strict subthreshold budget carry out the calculation with $`C'\lt C`$ and let $`C'\uparrow C`$ to absorb all rounding and lower-order costs. Each preceding stage outputs the precise input for the next, so there is no accumulated approximation and no assumption of independence between the input and the oracle.

### Example with a hidden intermediate input

For $`\bar U Ux`$, put $`G=(kD^2)^{1/3}`$. First make $`t=\lfloor G\rfloor`$ copies of $`Ux`$. Since $`k=o(t)`$ and $`t=o(D)`$, the input-copy construction uses another $`(2+o(1))D\sqrt{k/t}`$ calls. The total is $`(3+o(1))G`$. Thus any fixed ratio above 3 suffices eventually. No claim of exactness at $`\lfloor3G\rfloor`$ follows. An adaptive processor need never produce a separate intermediate batch, so minimizing this two-stage cost does not prove a converse.

[Threshold theorems and proof map](README.md) · [General word bounds](../README.md) · [Verification](../../verification/README.md)
