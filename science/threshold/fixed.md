# What changes with a fixed number of conjugates?

Keep $`n\ge1`$ fixed in the [joint test](unequal.md). When $`m`$ is comparable to $`\sqrt D`$, the growing-batch threshold can give a false prediction. Sections 5.1 and 5.3 bracket the score using the finite chain. Section 5.2 gives an explicit two-level counterexample. Section 5.4 identifies the order of the extra calls when $`\sqrt D\ll m\ll D`$.

The proofs use the [charge estimates of Section 1](unequal.md), the [append laws of Section 3](potential.md) and the [unequal block of Section 4](unbalanced.md).

## 5. The boundary with finitely many conjugates

### 5.1. A clock adapted to the direct count

Let $`n\ge 1`$ be fixed and $`m/\sqrt D\to s`$, $`Q/\sqrt D\to t`$ with $`s,t`$ finite and nonnegative. With the finite-chain value $`V_n`$ of [Part IV, Section 6](chain.md), we have

```math
V_n((t-s)_+)\ \le\ \liminf F^\star_{m,n}\ \le
\limsup F^\star_{m,n}\ \le\ V_n\left(\sqrt{(t^2-s^2)_+}\right).
```

Thus the score vanishes for $`t\le s`$ and stays bounded away from zero for $`t\gt s`$. In fact $`V_n(u)\gt 0`$ at every $`u\gt 0`$ by using small positive rotations on the edges in order. This settles the onset of nonvanishing score.

For the lower bound use $`m`$ forward calls and the remaining budget for the conjugates whenever $`Q\ge m`$. At $`s=0`$ the conjugate marginal suffices for the upper bound. For $`0\lt t\lt s`$ or $`t=0\lt s`$, (1.2) suffices. We prove the remaining upper bound without an independence assumption. In this section the unscaled charge and level conventions of Section 1 apply again.

Suppose $`0\lt s\le t`$ and fix $`0\lt \epsilon\lt 1`$. By the two projection estimates of Section 1, the square root of the joint score is bounded by the terminal norm on $`Y\ge (1-\epsilon)m`$, $`h\ge n`$, plus $`o(1)`$. Indeed (1.2) first excludes $`X\lt (1-\epsilon)m`$. On the remaining subspace use Part IV, (6), at its exact top level $`n`$. Its error in norm is at most $`\sqrt{2nN/D}=o(1)`$. The labels $`X,h,Y`$ commute and $`Y\ge X`$.

Represent the underlying unweighted branching blocks of Section 1.3 as a network in the query number $`j`$ and the charge $`Y`$, pooling levels $`h\ge n`$ into $`n`$. Each forward call propagates its input rows for one unit of time with charge velocities $`+1`$ on the upper row of a rotation and $`-1`$ on the lower row. It then rotates the two amplitudes at their common output charge. An inverse call rotates first and propagates its two output amplitudes with the reversed velocities. All basis changes other than these rotations preserve charge and level locally, allowing arbitrary splitting and recombination at a common location. A one-dimensional block may propagate at either unit velocity. Bypasses have velocity zero. Thus every propagated component has constant squared norm along its segment, and at each event the total incident squared norm is conserved. At the terminal layer continue all components vertically, keeping their levels and charges unchanged.

Fix $`0\le u\lt 1`$ and write $`\gamma=(1-u^2)^{-1/2}`$. Use the clock $`\tau=\gamma(j-uY)`$. Every segment has strictly positive duration in this clock, at most $`d_*=\gamma(1+u)`$. For the two segments assigned to any rotation these durations are $`d_\pm=\gamma(1\mp u)`$ in either order and satisfy $`d_+d_-=1`$. Assign a forward rotation its incoming pair of segments and an inverse rotation its outgoing pair. Each segment is assigned at most once. At every clock slice the mass, defined as the sum of squared norms of the components crossing the slice, is one by local conservation and positivity of the durations. At simultaneous events respect the original order of the operations and take right limits. The initial point is $`(0,0)`$. Any transfer across a fixed edge at clock time zero has size $`O_n(D^{-1/2})`$, using the one-layer sine bound, and disappears in the limit. We follow the original branch amplitudes on the network. No reordering of the physical processor is required.

On the scaled time $`w=\tau/\sqrt D`$ let $`p_h(w)`$ be the mass at level $`h`$. Let $`R_h(w)`$ and $`L_h(w)`$ count the portions in assigned segments at this level for rotations with the next higher and next lower level, respectively. Then $`R_h+L_h\le p_h`$. Let $`I_h(w)`$ count the cumulative signed transfer to level $`h`$ from $`h-1`$, for $`1\le h\le n`$. We have $`p_h(w)=\mathbf 1_{\{h=0\}}+I_h(w)-I_{h+1}(w)`$ with $`I_0=I_{n+1}=0`$.

The sine in a rotation on edge $`h`$ is bounded by $`b_h=\sqrt{h/\Delta}`$. If $`P,P'`$ are the two assigned masses, the absolute transfer is at most $`2b_h\sqrt{PP'}+b_h^2(P+P')`$, using the inverse formula for an event assigned its outgoing segments. For $`v\lt w`$, enlarge $`[v,w]`$ by $`d_*/\sqrt D`$ on both sides to an interval $`J`$, extending all allocations by zero to negative times. Then

```math
|I_h(w)-I_h(v)|\le
2b_h\sqrt D\sqrt{\int_J R_{h-1}\,\int_J L_h}
+b_h^2 d_*\sqrt D |J|.
```

Indeed every assigned segment of such an event lies inside $`J`$. In the first term multiply each mass by its duration in $`\tau`$, leaving the product unchanged. Sum by Cauchy–Schwarz and integrate along the segments. For the second term each duration is at least $`1/d_*`$.

Events at clock zero cause at most $`O_{n,u}(D^{-1/2})`$ change to the initial masses by the same estimate with an interval beginning just before zero. On compact time intervals the bound gives a modulus $`O_{n,u}(|w-v|+D^{-1/2})`$, so a subsequence of the currents converges uniformly to Lipschitz functions. This follows by first extracting limits on a dense set. The masses then converge uniformly, and the bounded allocations have weak-* convergent subsequences with the limiting allocation constraints. Pass to the limit in the displayed inequality on fixed intervals, then differentiate at Lebesgue points. The result is

```math
|\dot I_h|\le 2\sqrt h\sqrt{R_{h-1} L_h}.
```

These are precisely the chain flow constraints of [Part VII](flow.md). Every selected terminal component is already in the continued, stationary part of the network at clock time $`\gamma(Q-u(1-\epsilon)m)`$. Its mass contributes to the pooled final level there. Hence the limiting score is at most $`V_n(\gamma(t-u(1-\epsilon)s))`$. Send $`\epsilon`$ to zero and use continuity. For $`t\gt s`$ take $`u=s/t`$. For $`t=s`$ let $`u`$ increase to one. This proves the claimed comparison. In particular the joint score vanishes even at $`t=s`$. At $`s=0`$ this gives the known score $`V_n(t)`$. For $`0\lt s\lt t`$ the bounds generally leave a gap. The full curve in that region remains open. Section 5.3 improves the constructive side for $`0\lt s\lt t`$.

### 5.2. Why the growing-batch formula cannot be continued to one conjugate

For $`n=1`$ and $`m/\sqrt D\to1`$ consider a block from Section 4 with $`r=z=1`$ and $`s=3`$. Although $`s\gt z`$, only $`h,y\in\{0,1\}`$ occur by the two branching rules. There are just two rows, and the same coupling calculation applies through the last available row. The first basis and occupation basis are related, up to signs, by an angle

```math
\theta_a=\arcsin\sqrt{a/(D+\ell+a-1)},\qquad a=1,3.
```

In fact the two coupling eigenvalues differ by $`D+\ell+a-1`$ and the top eigenvalue exceeds the $`h=0`$ diagonal by $`a`$. A phase $`-1`$ on the second occupation and known level signs give a rotation by $`\theta_1+\theta_3`$. This costs four calls and adds two units of charge. At $`\ell=O(\sqrt D)`$ the angle is $`(1+\sqrt3)/\sqrt D+O(D^{-1})`$. A block with $`r=s=z=1`$ adds no charge and rotates by $`2/\sqrt D+O(D^{-1})`$ at cost two.

Starting at level zero, perform $`\lfloor(m-1)/2\rfloor`$ of the four-call blocks. The accumulated angle tends to $`(1+\sqrt3)/2`$. Add the two-call blocks until the angle reaches $`\pi/2`$ up to $`o(1)`$. At charge $`\ell`$, the level-one weight of the target with $`\ell+1`$ direct sites and one conjugate is $`(D-1)/(D+\ell)`$ by the moment identity in Section 4. Hence the corresponding decoding and at most one extra direct call give joint fidelity tending to one at

```math
Q/\sqrt D\longrightarrow
2+\frac{\pi}{2}-\frac{1+\sqrt3}{2}
=2.20477\ldots\lt \sqrt5 .
```

The growing-batch formula would incorrectly predict vanishing fidelity here if used at $`n=1`$. The fixed-$`n`$ bounds above also force a strictly intermediate range. At $`n=1`$, $`s=1`$ and $`t=3/2`$ the limit inferior is at least $`\sin^2(1/2)\gt 0`$ and the limit superior at most $`\sin^2(\sqrt5/2)\lt 1`$.

### 5.3. A stronger lower bound using a finite buffer

Rename the limits $`(s,t)`$ of Section 5.1 as $`(\lambda,T)`$ to free the symbols for integer block parameters. Here $`n`$ is a fixed positive integer, $`m/\sqrt D\to\lambda\ge0`$, and $`Q/\sqrt D\to T\gt \lambda`$. The following family gives achievable scores. Optimality is open. Let $`f,g\ge0`$ satisfy $`f+g=1`$, $`f\ge g`$, $`f-g=\lambda/T`$. The amplitude chain on $`0,\ldots,n`$ starts at level zero. It evolves by a real skew matrix with nearest-neighbor entries

```math
 B_{h+1,h}=-B_{h,h+1}=
 \sqrt{h+1}\,u_h\sqrt{\rho_h}
   \bigl(\sqrt{f-\rho_{h+1}}+\sqrt{g-\rho_{h+1}}\bigr),
 \qquad 0\le h\lt n.
```

Here $`0\le\rho_h\le g`$, $`\rho_n=0`$ and $`|u_h|\le1`$ are piecewise constant. The final squared amplitude at $`n`$ after time $`T`$ is a lower bound on the limiting achievable score. In particular

```math
 \liminf F_{m,n}^\star \ge
 V_n\left(\frac{T-\lambda+\sqrt{T^2-\lambda^2}}2\right).
```

Indeed take the allocations $`a_h,b_h`$ of the ordinary finite chain and set $`\rho_h=g a_h^2`$, with $`a_n=0`$. Since $`f-g a_h^2\ge f(1-a_h^2)\ge f b_h^2`$ and $`g-\rho_h\ge g b_h^2`$, every ordinary edge speed multiplied by $`g+\sqrt{fg}`$ is simultaneously feasible by attenuating $`u_h`$. Rescale the time and use the piecewise constant approximation of Part VII. For $`n=1`$ this gives at least

```math
 \sin^2\left(\min\left\{\frac{\pi}{2},
 \frac{T-\lambda+\sqrt{T^2-\lambda^2}}2\right\}\right).
```

In particular the growing-batch zero-to-one formula cannot be extrapolated to fixed $`n=1`$. This improves the explicit example in Section 5.2. For instance $`\lambda=1`$ permits limiting fidelity one at $`T=(\pi+1)/2+1/[2(\pi+1)]\lt \sqrt5`$.

#### Physical coordinates

Fix $`r,s`$ positive integers with $`f=s/(r+s)`$ and $`g=r/(r+s)`$. Reusing $`a_h`$ now for a count, take integers $`a_h=(r+s)\rho_h`$ through a rational approximation if needed. Quantities $`r,s`$ and the buffer width $`B_0`$ below are fixed while $`D`$ grows. The signed excess of active forward over adjoint calls is $`t`$. Use labels $`h,b`$ where $`0\le h\le n`$ and $`b`$ is a nonnegative occupation number in a known bounded interval. Put $`p=t+h+b`$. Use the state obtained by applying $`\pi_\nu(U)`$ to the first half of the normalized singlet pairing the $`K`$-type $`\beta_b=(0,\ldots,0,-b)`$ in $`\nu=(p,0,\ldots,0,-h-b)`$ with $`\mathrm{Sym}^b V'`$ in a physical spectator. All labels are retained coherently. The procedure will have $`p\ge0`$ and $`p=O(\sqrt D)`$.

For one forward step couple input $`(h,b)`$ as the upper coordinate and $`(h-1,b+1)`$ as the lower. The upper query input is $`x`$. For the lower, split off one of its $`b+1`$ symmetric spectator particles for the query. Both signatures are the same and the total right type is $`\beta_b`$. In this type the only rows come from $`\beta_b`$ with $`x`$ and $`\beta_{b+1}`$ with one complement particle. The two output signatures increase the first or the last entry. The one-box transform after the forward call maps these coordinates to $`(h,b)`$ and $`(h-1,b)`$ at $`t+1`$, respectively. Orthogonal labels distinguish which pair a coordinate belongs to. The resulting rotation has sine

```math
 \sqrt{\frac{h}{D+p+h+b-1}}=\sqrt{h/D}+O(D^{-1})
```

by the two eigenvalues $`p,-h-b-D+1`$ and $`x`$ diagonal $`p-h`$. The otherwise unmatched upper branch at $`h=0`$ is unchanged. The inverse step uses the inverse transform with an adjoint query, so the lower branch now increases $`b`$ by one. Free phases permit either rotation sign. By splitting into two labels at opposite signs with adjustable probabilities, the coherent projection onto the original split reproduces any desired signed fraction of the first-order coefficient, with $`O(1/D)`$ norm error per step.

#### A periodic choice of allocations

Start with the uniform superposition over a buffer interval of $`B_0`$ successive values of $`b`$, all greater than $`r+s+1`$. At level zero and $`t=0`$ the required $`p=b`$ states can be prepared by a bounded number of calls. Apply $`b`$ adjoints to half of a maximally entangled pair of symmetric powers $`\mathrm{Sym}^b V`$. Project that half into $`\mathrm{Sym}^b V'`$. The success probability is $`(D-1)/(D+b-1)`$, which can be equalized by attenuation. The other half transforms as the conjugate symmetric power. Append $`b`$ direct columns. The product lies entirely in the highest harmonic because every contraction of $`x`$ with a complementary particle is zero. Thus a known change of basis gives the required state. A fixed extra number of direct calls at level zero can make $`t\ge r`$ at the start of each cycle.

A cycle has $`r`$ adjoints then $`s`$ forward calls. At each level $`h`$ independently, use a uniform split over all subsets of $`a_h`$ positions among the adjoints and all subsets of $`a_h`$ positions among the forwards. Selected positions take the lower branch and all other positions the upper branch. If the rotations are replaced by identity in the indicated paired coordinates, this is a permutation of paths. Each level returns to its initial buffer distribution, since each path gained and lost $`a_h`$ particles. It is unnecessary to store the initial buffer separately, since the subset and the current $`b`$ determine it.

At any slot and level, the corresponding ideal unit packet has lower fraction $`a_h/r`$ or $`a_h/s`$, respectively. Except for a bounded number of buffer values at the ends, each such fraction is spread uniformly over $`b`$, with squared amplitude equal to that fraction divided by $`B_0`$. In treating one actual slot we can use a known unitary at each $`(h,b)`$ on the path labels. Compress the selected and unselected pieces of this slot's ideal packet separately into one coordinate each, even if a piece has zero mass by supplying spare zero coordinates. Execute the indicated pairs and undo the compressions in the coordinates where the unrotated paths would land. Those operations are all local at a fixed harmonic state with spectator. Finally use a single block-diagonal success projector controlled by $`(h,b)`$ onto the known conditional path vector for the next ideal packet. Neither $`h`$ nor $`b`$ is measured. This projection is a physical operation on labels, with no projection onto an unknown superposition of different harmonics. Failure can halt.

In the interior the first-order coupling between the ideal packets of levels $`h`$ and $`h+1`$ in this slot is exactly

```math
 \frac{\sqrt{h+1}}{\sqrt D}u_h
 \sqrt{a_h/d}\sqrt{1-a_{h+1}/d},\qquad d=r\text{ or }s.
```

At each interior buffer coordinate this coefficient multiplies the uniform amplitude $`1/\sqrt{B_0}`$. The incident lower and upper conditional vector norms are the two square roots, and projection back onto the prescribed conditional vectors inserts the corresponding output factor. The unrotated part maps each packet exactly onto its successor. At the bounded number of edge sites the error of the first-order term is $`O(1/\sqrt{D B_0})`$ in norm, because every ideal amplitude there is $`O(B_0^{-1/2})`$. This includes sites of zero desired mass, where the whole unwanted first-order term can be discarded. Uniformly on the span of the ideal packets, errors per step are thus $`O(D^{-1}+1/\sqrt{D B_0})`$, with constants depending on $`r,s,n`$ but not $`B_0`$ for large $`D`$ at each fixed $`B_0`$. The $`O(D^{-1})`$ term includes replacing a first-order skew update by its exponential. Over a cycle the couplings sum to $`(r+s)B/\sqrt D`$. Across $`O(\sqrt D)`$ calls the errors of the unnormalized successful maps telescope by contractivity to $`O(D^{-1/2}+B_0^{-1/2})`$. At the end of each cycle the subset labels can be erased by known local unitaries on the ideal packets.

After the last cycle use a bounded number of additional forward calls. Conditionally consume one spectator through the lower branch when $`b\gt 0`$ and take the upper branch when $`b=0`$. In this ending procedure keep the original labels in separate registers to preserve reversibility. During cleanup supply an empty upper coordinate at $`h=n+1`$ when consuming a spectator at $`h=n`$. Route any leakage there to failure, with probability $`O(1/D)`$ per cleanup call for fixed buffer width. The fixed number of rotations gives vanishing error. At $`b=0`$ the resulting harmonic at $`h=n`$ has signature $`(t+n,0,\ldots,0,-n)`$ and is the top component of the corresponding product. The squared weight of all other components is $`O(n(t+n)/D)=o(1)`$ by the mean identity in Part II, Section 2. Thus the target is decoded by a known change of basis, discarding surplus direct copies. Extra direct outputs or rounding discrepancies of $`o(\sqrt D)`$ can be covered by reserving a vanishing fraction of the cycle time since $`f-g\lt 1`$. More explicitly one may first use a slightly smaller time with a slightly larger signed fraction so that its product exceeds $`\lambda`$, and then take the limit by continuity. Finally let $`B_0`$ grow and approximate any desired rational or real fractions and piecewise constant controls. For $`n=1`$ set $`\rho_0=g`$, $`\rho_1=0`$ and truncate the angle at $`\pi/2`$ by taking $`u_0`$ zero thereafter.

### 5.4. A smaller scale for finitely many conjugates

Fix $`n\ge1`$ and suppose $`m/\sqrt D\to\infty`$ and $`m/D\to 0`$. At any fixed joint score $`0\lt \alpha\lt 1`$ the excess over $`m`$ calls has order $`D/m`$. More precisely,

```math
Q_{\min}(\alpha)-m=\Theta_{n,\alpha}(D/m).
```

For the converse, suppose $`Q\le m+o(D/m)`$. In the arbitrary environment product test of Section 3 start from a label with level $`h_0`$ and charge $`Y_0=s(\lambda)+2n_-(\mu)\ge-h_0`$. Indeed $`Y_0+h_0`$ is the sum of the positive mass of the starting signature and the negative mass of its stabilizer type. Here $`h`$ denotes the level of Section 1.3. Take $`N=Q+2(m+n)+2`$ and $`\Delta=D-2N`$. Append the $`n`$ conjugates first. All $`n`$ raise the level with probability $`1-o(1)`$ uniformly by Part IV, (5). During the next $`m`$ direct appends the level can only stay fixed or decrease. Its conditional chance of decreasing is at most $`h/\Delta`$ at current level $`h`$, by the projection of the high $`x`$ row onto the lower columns in Part IV, (4). Hence the expected total decrease is at most $`(h_0+n)m/\Delta`$ conditional on the first $`n`$ raises. By Markov, with probability $`1-o(1)`$ the final label has

```math
h\ge(h_0+n)/2,\qquad Y=Y_0+m-n\ge m-2h .
```

This holds uniformly in the environment.

On the processor side apply (1.4) separately for each terminal level $`j\ge1`$, with $`r=p m/D`$ and $`\beta\sqrt n=b\sqrt j`$ for fixed $`p,b\gt 0`$. The norm at $`h=j`$, $`Y\ge m-2j`$ is at most

```math
\exp\left[r(Q-m)+j\left(2r+\frac{Qb^2}{2r\Delta}-\mathrm{arsinh}\,b\right)\right].
```

Here $`W(j)\ge j\mathrm{arsinh}\,b`$ and $`\mathrm{arsinh}\,\sqrt{\sinh^2 r+d}\le r+d/(2r)`$ for $`d\ge0`$. The first exponent term has nonpositive limit superior. Take $`p=b^2`$ with $`b`$ large. The coefficient of $`j`$ has limit superior at most $`1/2-\mathrm{arsinh}\,b`$. Sum the geometric series and send $`b`$ to infinity. The norm on the selected labels vanishes. Cauchy–Schwarz as in Section 3 proves that the joint score vanishes.

For attainability first take $`n=1`$. In Section 4 use $`r=z=1`$ with integer $`s\gt 1`$, allowing $`s\gt z`$. In this case only $`y,h\in\{0,1\}`$ occur for either symmetric power, since the vacuum and single complementary particle are the only allowed complementary occupations. The same two-dimensional coupling gives angles $`\theta_a=\arcsin\sqrt{a/(D+\ell+a-1)}`$ for $`a=1,s`$ at input charge $`\ell`$. Relative phases implement a rotation through $`\theta_1+\theta_s`$, at cost $`s+1`$ and charge gain $`s-1`$. Take $`k=\lceil\pi^2D/(4m)\rceil`$ and $`s=1+\lfloor(m-1)/k\rfloor`$. Both diverge. Use $`k`$ such blocks starting at level zero. Since $`\ell\le m`$ and $`s=o(D)`$, the total angle is $`(1+o(1))k\sqrt{s/D}\to\pi/2`$. At the final charge $`\ell=k(s-1)`$ the top harmonic has squared weight $`(D-1)/(D+\ell)\to1`$ in the product with $`\ell+1`$ direct and one conjugate. Append $`m-1-\ell`$ further direct copies. The total call count is $`m-1+2k`$. For general fixed $`n`$ divide the direct copies as equally as possible over $`n`$ independent runs on the same device. All bounds are pointwise and the total cost is at most $`m+(\pi^2 n^2/2+o(1))D/m`$.

[Threshold theorem](unequal.md) · [Finite chain](chain.md) · [Verification](../../verification/README.md)
