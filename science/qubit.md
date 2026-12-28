# Two-letter qubit law

On qubits all four orders reduce to squaring the same unitary. Near the set where the square is a scalar, estimating the output direction becomes easier. Integrating over distances to this set accounts for a logarithm.

For all four two-letter words on a single Haar qubit oracle, all $`k\ge1`$ and $`Q\ge0`$, put
$`\epsilon=k^{-1/2}`$, $`\delta=(Q+1)^{-1}`$ and $`t=\min(1,\epsilon/\delta)`$. Then with absolute comparison constants,

```math
F^\star(2,k,Q)\asymp \epsilon + t^2\log(e/t).
```

At $`Q`$ of order $`k^{1/4}`$ the logarithmic enhancement is of order $`\log k`$ over the zero-call baseline. The two-term law proved for $`D\ge3`$ cannot simply be extended to dimension two.

## Coordinates and a localization estimate

The [qubit identity](finite.md) reduces each case reversibly to preparing $`U^2 e_0`$. Realize Haar $`U`$ by a uniform phase times a uniform unit quaternion
$`q=(a,v)=(\cos\theta,\sin\theta\,n)`$, $`0\le\theta\le\pi`$, $`n\in S^2`$, acting by $`aI+i v\cdot\sigma`$ for the Pauli matrices. The measure is $`(2/\pi)\sin^2\theta\,d\theta\,d\sigma(n)`$ with normalized sphere area $`d\sigma`$. Condition on the phase throughout the upper bound. The square map is
$`q^2=(s,z)=(2a^2-1,2av)`$, giving the unit column
$`y=(s+i z_3,i z_1-z_2)`$. Its Jacobian on the real three-sphere is $`8a^2`$ by doubling $`\theta`$ in the area element. The multiplicity is at most two off the critical values.

For any restriction $`\nu`$ of the Haar quaternion measure to Euclidean diameter $`O(\delta)`$, or any finite positive measure on such a set, the integrated fidelity obeys

```math
\begin{aligned}
&\int F\,d\nu\le C\left\|\int P_y^{\otimes k}\,d\nu\right\|\\
&\le C\sup_{q\in\mathrm{supp}\nu}\int |\langle y(q),y(q')\rangle|^k\,d\nu(q').
\end{aligned}\qquad\text{(1)}
```

Indeed purify and pad, expanding at $`q_0`$ in the set by $`q=q_0+\lambda h`$. Both query directions are real-linear in the quaternion, with any idle control a constant block. For complex $`|\lambda|\le2`$ every slot has norm $`\le1+C\delta`$ and the whole circuit norm is bounded absolutely. Continue the adjoint slot as $`U(q_0)^\dagger+\lambda U(h)^\dagger`$ with the phase fixed, so that $`\lambda`$ is never conjugated. Taylor coefficient $`\psi_m`$ has norm $`O(2^{-m})`$ and a common span of dimension at most $`\binom{m+3}{3}`$. The [rank bound in §3](many.md) gives

```math
\|(P_y^{\otimes k}\otimes I)\psi_m\|_{L^2(\nu)}
\le C2^{-m}\sqrt{\binom{m+3}{3}\left\|\int P_y^{\otimes k}\,d\nu\right\|}.
```

Sum by the triangle inequality. The second inequality is Schur's bound on the Gram kernel.

## Upper bound

**Restrict the integration measure to the indicated region before taking each ball or box.** In particular the boxes in a dyadic shell are intersected with $`b\le|a|\le\min(2b,b_0)`$, even at $`b=\delta`$. Assume $`t\lt 1`$, since otherwise the trivial bound suffices. Fix a sufficiently small absolute $`b_0\gt 0`$. On $`|a|\ge b_0`$ cover by $`O(\delta^{-3})`$ balls of diameter $`O(\delta)`$ on the three-sphere. The square image in each ball has diameter $`O(\delta)`$ and bounded density by the Jacobian. A given ray lifts to a great circle of phases, whose intersection with that image has arc length $`O(\delta)`$. Disintegrating the uniform three-sphere law into a Haar ray and uniform phase, the row integral in (1) is $`O(\delta\epsilon^2)`$ since $`\int|\langle y,Y\rangle|^k d\mu(Y)=2/(k+2)`$ for Haar qubit rays. Total cost is $`O(t^2)`$.

On $`|a|\le\min(b_0,\max(\delta,t))`$, fix $`n`$ first and partition the $`\theta`$ interval into $`O(1+t/\delta)`$ subintervals of length at most $`\delta`$. Let $`\alpha`$ be the polar angle of $`n`$. For fixed $`n`$ the squared overlap at two angles is $`1-\sin^2\alpha\sin^2(2(\theta-\theta'))`$. The row integral even over the full interval $`[0,\pi]`$ is $`O(\epsilon/\sin\alpha)`$ by Gaussian comparison near the finitely many zeros. The angular factor is integrable over the sphere. By (1) the total cost is $`O(\epsilon+t^2)`$.

In the remaining region use dyadic shells $`b\le |a|\le2b`$, clipped at $`b_0`$, with $`b\ge\max(\delta,t)`$. In a shell localize to boxes $`|a-a_0|\le\delta`$, $`\|n-n_0\|\le\delta`$. The square-image density is $`O(b^{-2})`$. Every ray phase circle intersects the image of a box in length

```math
O(b\delta/\sin\alpha_0), \qquad \sin\alpha_0=\|P_{n_0^\perp}e_3\|.
```

To see this, all image points are $`O(b)`$ from $`(-1,0)`$ and obey $`\|P_{n_0^\perp}z\|\le C b\delta`$. A phase rotation has $`z`$-derivative $`(-z_2,z_1,s)=-e_3+O(b)`$ on the short arc connecting any two of these points. Its component along $`P_{n_0^\perp}e_3/\sin\alpha_0`$ has constant sign and magnitude at least $`\sin\alpha_0/2`$ if $`\sin\alpha_0\ge C' b`$ for sufficiently large $`C'`$. The slab bound gives the claimed length. For smaller $`\sin\alpha_0`$, use the diameter bound $`O(\delta)`$.

Hence (1) is at most $`C\epsilon^2\delta/(b\sin\alpha_0)`$ per box. Integrate over centers $`|a_0|\le3b`$ and $`n_0`$ uniform, dividing by $`c\delta^3`$, since each shell point belongs to at least this measure of boxes. Integrability of the angular factor gives $`O(t^2)`$ per shell. There are $`O(\log(e/t))`$ shells at most, proving the upper bound.

## Lower bound

Returning $`e_0^{\otimes k}`$ gives $`\gtrsim\epsilon`$ from $`|a|\le c\epsilon`$. Also estimate $`U`$ by estimating both columns to Euclidean error $`C\delta`$ with a joint success probability bounded below, using the [controlled estimation argument](transport.md). Increase $`C`$ to cover bounded budgets. Project to the closest phase times unit quaternion in Frobenius norm. This estimates $`q`$ up to sign to $`O(\delta)`$, since minimizing the squared distance of two such matrices over phase gives $`4(1-|\langle q,q'\rangle|)`$. Thus the target ray is known within $`O(\delta)`$ on the good outcome. Guess a uniform ray in a sufficiently large cap of radius $`C'\delta`$ around the estimate, taking the entire sphere when necessary. For the metric $`\sqrt{1-|\langle u,v\rangle|^2}`$ a qubit ray cap of radius $`r\le1`$ has mass $`r^2`$. On a good estimate this sampling cap contains the target cap of radius $`c\min(\epsilon,\delta)`$, giving probability $`\gtrsim t^2`$ of constant joint overlap.

To obtain the logarithmic term assume $`t\lt 1`$ and take the canonical sign $`a\ge0`$. Restrict attention to the draws with $`\sin\alpha\ge1/2`$ and
$`K\max(\delta,t)\le a\le b_0`$ for a large fixed $`K`$. On the good estimate event, the sign choice is stable. Choose the ray representative $`(\sqrt{1-R^2},Re^{i\Phi})`$ with nonnegative first component. Here $`R=2a\sqrt{1-a^2}\sin\alpha\asymp a`$. Both $`R`$ and the relative phase $`\Phi=\arg(i n_1-n_2)-\arg(s+i z_3)`$ modulo $`2\pi`$ are known to $`O(\delta)`$, as the phase of the second entry is the azimuth of $`n`$ plus $`\pi/2`$, independent of the positive scalar $`2a\sqrt{1-a^2}`$, and the first entry is bounded away from zero. Randomly choose $`R'`$ and $`\Phi'`$ independently in intervals of radius $`C''\delta`$ around their estimates, with $`C''`$ larger than twice the error constant. Clip radial guesses to the allowed interval and use defaults off this chart. The probability of $`|R'-R|\le c\epsilon`$ and angular distance $`|\Phi'-\Phi|\le c\epsilon/a`$ is $`\gtrsim t^2/a`$ by the lower cutoff on $`a`$. These conditions imply a vector error $`O(c\epsilon)`$, enough for a constant joint overlap on the guessed product, choosing $`c`$ small.

The density of $`a`$ is bounded below near zero and the angular restriction has constant mass. Integration supplies $`\gtrsim t^2[\log(b_0/(K\max(\delta,t)))]_+`$. When $`\delta\gt t`$, the additional amount $`t^2\log(\delta/t)`$ is bounded by $`\epsilon/e`$ because $`t\delta=\epsilon`$ and $`u\log(1/u)\le1/e`$ for $`u=t/\delta`$. Combining the three lower bounds proves the claimed order. Continuous random guesses may be replaced by arbitrarily fine finite discretizations at fixed $`k,Q`$ since the claim concerns a supremum.

[Back to the scientific guide](README.md) · [Verification](../verification/README.md)
