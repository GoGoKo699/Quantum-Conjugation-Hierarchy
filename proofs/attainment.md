# Joint achievability and the all-direct case

Except where explicitly extended to larger batches, $1\le k\le D$ and the word length $j$ is fixed. The constructions give worst-device guarantees, including failure branches. They work both with independent devices and when every letter reuses one device. All statements about fidelity refer to the joint squared overlap with the prescribed pure product.

## Exact transfer and the zero-error distinction

Here $U$ denotes the **ordinary product** for a whole run of minus letters. A use of this product or its adjoint costs the length of the run. In symmetric occupation coordinates let $a_i,b_i$ be the annihilation operators on source and target, respectively. On occupation vector $\mathbf n$, annihilation in mode $i$ lowers $n_i$ by one with coefficient $\sqrt{n_i}$, and its adjoint raises with coefficient $\sqrt{n_i+1}$. In this paragraph $Q$ denotes a unitary for amplification.

Consider the move from $\ell$ target particles to $\ell+1$, with $n=t-\ell$ source particles. Define
$$
A=\sum_i \langle i|\otimes a_i,\quad
B=\sum_h |h\rangle\otimes b_h^\dagger,\qquad
L=A(U^\dagger\otimes I)B .
$$
The entry is $(U^\dagger)_{ih}=\bar U_{hi}$. The known maps satisfy $AA^\dagger=(D+n-1)I$ on the source sector $n-1$ and $B^\dagger B=(D+\ell)I$ on the target sector $\ell$. In fact $B/\sqrt{D+\ell}$ and $A^\dagger/\sqrt{D+n-1}$ are known isometries into the same label and occupation space $\mathbb C^D\otimes\operatorname{Sym}^n\otimes\operatorname{Sym}^{\ell+1}$. Taking their ranges with a zero attenuation flag as input and output subspaces, $Q$ below is just the flag rotation tensored with $U^\dagger$ on labels and identity on occupations. The exact transfer thus uses only uncontrolled direct and inverse calls. One must allow the extra intermediate target particle before source annihilation, so the two cutoffs must be separate.

Write $\xi_\ell$ for the normalized product of $n$ copies of $v$ and $\ell$ copies of $\bar Uv$ in symmetric coordinates. Then
$$
L\xi_\ell=\sqrt{n(\ell+1)}\,\xi_{\ell+1},\qquad
L^\dagger\xi_{\ell+1}=\sqrt{n(\ell+1)}\,\xi_\ell.
$$
The adjoint identity follows from $U^T\bar U=I$. Thus the compressed block has the known singular pair with value
$$
s_\ell=\sqrt{\frac{(t-\ell)(\ell+1)}
 {(D+t-\ell-1)(D+\ell)}}.
$$
Choose the smallest odd $r\ge\pi/(2\arcsin s_\ell)$ and attenuate the successful block by $\sin(\pi/(2r))/s_\ell\le1$ with a known flag. If $Q$ is the resulting unitary and $P,F$ the input and success projections, the singular-pair relations give $FQ\xi_\ell=s'\xi_{\ell+1}$ and $PQ^\dagger\xi_{\ell+1}=s'\xi_\ell$, for $s'=\sin(\pi/(2r))$ with flags implicit. Hence the span of $Q\xi_\ell,\xi_{\ell+1}$ is invariant under both $QPQ^\dagger$ and $F$. On that plane the former projects onto $Q\xi_\ell$ and the latter onto $\xi_{\ell+1}$. The usual product of reflections $-(I-2QPQ^\dagger)(I-2F)$ rotates by twice the initial success angle. After $(r-1)/2$ rounds the output is the exact success vector. The case $s'=1$ needs no rounds. These reflections use known subspace tests and $Q,Q^\dagger$, without knowing $v$.

Since $r\le\pi/(2s_\ell)+2$, the total query cost is
$$
O\left((D+t)\sum_{i=1}^m[i(t+1-i)]^{-1/2}\right)
=O\left((D+t)\sqrt{m/t}\right).
$$
For $m\le t/2$, use $\sum_{i\le m} i^{-1/2}\le2\sqrt m$. For $m>t/2$ the full sum is bounded by an absolute constant by symmetry, including the middle term. The remaining $t-m$ source copies factor out. Discarding them yields exactly the prescribed pure state.

### Exact schedule

For $1\le k\le D$, let $b$ count the minus runs and let $e$ indicate an initial plus run. Then $a=2b+e$. Take $m_0$ copies of the input through the initial plus run if present. At minus run $i=1,\ldots,b$ transfer $m_i$ of the available $m_{i-1}$ particles, discard any surplus and apply any following direct run to the new particles. The sizes for $i=0,\ldots,b$ are chosen as follows. Let $\xi=(k/D)^{1/a}$. Set $m_i=\lceil D\xi^{e+2i}\rceil$, so $m_b=k$, $m_i/m_{i-1}\le2\xi^2$ and $D+m_{i-1}\le2D$. Each transfer costs $O(D\xi)$ and each paid direct batch has at most $2D\xi$ particles. If $e=0$ the initial $D$ copies of the basis input are free. If there are no minus letters, $jk$ direct calls suffice. This proves the small-batch upper bound exactly in the arbitrary-known-gates query model. At $k\ge D$, use $t=m=k$ at every conjugated stage for exact cost $O(jk)$.

**Matching high-copy exact lower bound.** Set every device equal to the same real plane rotation of angle $\theta$ taking the prescribed basis vector toward an orthogonal basis vector. Every orientation agrees. The probability of observing all $k$ outputs at the starting basis vector is $\cos^{2k}(j\theta)$, whose coefficient at frequency $2jk$ is $2^{-2k}\ne0$. Each controlled forward or adjoint call has entries of trigonometric degree at most one. After $q$ calls a purified circuit has vector degree at most $q$ and every event probability has degree at most $2q$, including adaptive protocols with stored outcomes and idle padding. Thus $q\ge jk$. This applies to the independent model by restricting it to identical devices. The exponentially small coefficient explains why this argument requires exact correctness and does not contradict the fixed-error rate.


For a finite processor, equality of the mean fidelity to one forces equality for every unitary by continuity and full Haar support. The optimum is attained by the compact [finite program](finite.md). Thus the same obstruction applies at optimal Haar mean one.

## A zero-call benchmark and cloning from exact outputs

Write $d_m=\binom{D+m-1}{m}$ and $\Pi_m$ for the symmetric-sector dimension and projector. The constant state $\Pi_k/d_k$ has fidelity $1/d_k$ with every pure product. More generally, given $t\le k$ exact copies the channel on their symmetric sector
$$
\rho\longmapsto \frac{d_t}{d_k}\Pi_k(\rho\otimes I^{\otimes(k-t)})\Pi_k
$$
has joint fidelity $d_t/d_k$. Indeed $\operatorname{Tr}_{k-t}\Pi_k=(d_k/d_t)\Pi_t$ by the Haar pure-state moment identity, so the channel is trace-preserving on that sector. It can be extended with any fixed output on the orthogonal complement. The fidelity follows by applying the product projector. In particular,
$$
\left(\frac{k}{2eD}\right)^{k-t}
\le \frac{d_t}{d_k}
=\prod_{h=t+1}^k\frac{h}{D+h-1}
\le\left(\frac kD\right)^{k-t}. \tag{1}
$$
The geometric mean of the largest $k-t$ integers in $[1,k]$ is at least $(k!)^{1/k}\ge k/e$. Empty products are one. For the all-direct word take $t=\min(k,\lfloor Q/j\rfloor)$ using $jt$ calls.

## A batch with a success flag

Suppose a word contains a minus. Its index is $a=R+\mathbf1_{\{\sigma_j=-\}}\ge2$. We prove
$$
F^{1/k}\ge c_j\min\left\{1,\frac{k}{D}+\frac{Q^a}{kD^{a-1}}\right\}. \tag{2}
$$
For the range $jk\le Q\le D$, we first prove a more specific statement by induction. A flagged procedure can return $k$ exact target copies on success with probability at least
$$
\left[c_j\min\left\{1,\frac{Q^a}{kD^{a-1}}\right\}\right]^k . \tag{3}
$$
The induction also includes all-direct words of index one, for which the stipulated budget gives the exact copies deterministically.

### Transfer of a batch

For a minus run let $V$ be its unconjugated ordered product, implemented in one run invocation. Given $k\le t\le D$ exact copies of $v$, use the two symmetric subspace reflections from the exact transfer proof. After $h$ successes there are $t-h$ source copies and $h$ copies of $\bar V v$. Conditional on those successes the next compressed block has singular pair with squared value
$$
s_h^2=\frac{(t-h)(h+1)}{(D+t-h-1)(D+h)},\qquad 0\le h<k.
$$
Choose any positive odd $r$ and attenuate the singular value to $s'_h=\min(s_h,\sin(\pi/(2r)))$ with a known flag. With $r$ run invocations including inverses and $(r-1)/2$ reflection pairs, the success probability is
$$
\sin^2(r\arcsin s'_h)\ge\min\{1,4r^2s_h^2/\pi^2\}.
$$
On success the output is the next exact singular vector, with deterministic global phase immaterial. Stop on any failure and return an arbitrary default output. There is no free postselection.

Because $t-h\ge t(1-h/k)$ and both denominator factors are at most $2D$, the product of the conditional probabilities is at least
$$
\begin{aligned}
\prod_{h=0}^{k-1}\left[
\left(1-\frac hk\right)\frac{h+1}{k}
\min\left\{1,\frac{r^2tk}{\pi^2 D^2}\right\}\right]
&=\left(\frac{k!}{k^k}\right)^2
\min\left\{1,\frac{r^2tk}{\pi^2D^2}\right\}^k\\
&\ge \left[c\min\left\{1,\frac{r^2tk}{D^2}\right\}\right]^k .
\end{aligned} \tag{4}
$$
Here $c>0$ is numerical. The factors $h+1$ are essential for the dependence on $k$.

### Budget and induction

Write the application order as a prefix of length $n$ immediately before the last minus run, the minus run of length $\ell$, and a possible direct suffix of length $f$, so $n+\ell+f=j$. Allocate $q=\lfloor nQ/j\rfloor$ calls to the prefix, $r$ the largest odd integer at most $Q/(jk)$ to each transfer, and $fk$ calls to the suffix. Then
$$
q+\ell kr+fk\le Q,\qquad r\ge Q/(3jk).
$$
When $n>0$, $q\ge nk$ and $q\ge Q/(2j)$. Thus (4) supplies conditional success probability at least
$$
\left[c_j\min\left\{1,\frac{Q^2t}{kD^2}\right\}\right]^k . \tag{5}
$$
After the transfers apply the direct suffix to each of the $k$ new copies and discard unused source copies.

If $n=0$ the input is prescribed, so $t=D$ free copies are available. Here $a=2$, and (5) is (3). Otherwise the prefix ends in a plus and has index $b=a-2\ge1$. Choose $C\ge1$ large enough for the exact schedule above on all nonempty prefixes. It uses at most $C(mD^{b-1})^{1/b}$ calls for $m\le D$ copies of this prefix. Put
$$
T=\frac{(q/C)^b}{D^{b-1}}\le D.
$$

* If $T\ge k$, prepare $t=\lfloor T\rfloor\ge T/2$ prefix copies deterministically. Since $T\ge c_j Q^b/D^{b-1}$, (5) gives (3).
* If $T<k$, recursively try for precisely $k$ prefix copies with budget $q$. By induction their joint success probability is at least $[c_j T/k]^k$, since $T/k<1$ and $C\ge1$. On that successful branch take $t=k$ in (5). As $Q\le D$, multiplying the probabilities gives at least $[c_j(T/k)(Q^2/D^2)]^k$. This implies (3) by the same lower bound on $T$.

Constants may shrink at each step of the fixed-length induction. A failed branch contributes nonnegative fidelity. Combining (3) with the better of this procedure and the zero-call state in (1) proves (2) for $jk\le Q\le D$.

For $Q<jk$ one has $Q^a/(kD^{a-1})\le j^a(k/D)^{a-1}\le j^a k/D$, so (1) suffices. For $Q>D$ and $jk\le D$ run the algorithm at budget $D$, when the term in (3) saturates. For $Q>D$ and $jk>D$, (1) already gives $F^{1/k}\ge 1/(2ej)$. This proves (2) on the full range. The deterministic schedule above gives $F=1$ once the budget reaches $C_j(kD^{a-1})^{1/a}$.

## All-direct converse for independent devices

For $t=\min(k,\lfloor Q/j\rfloor)$ the independent Haar optimum obeys
$$
\frac{d_t}{d_k}\le F^\star_{\rm ind}
\le \min\left\{1,C_j^k(k/D)^{k-t}\right\}. \tag{6}
$$
Only $Q<jk$ needs proof. Use the [independent change of bases](gaussian-setup.md) before selecting a hard tuple. The mean joint fidelity after averaging rotations is constant on every fixed tuple and equals the original Haar mean. Choose the first hard direct device to be a diagonal torus matrix times a known right unitary taking $x$ to the uniform vector. Choose every later device to be an independent diagonal torus matrix. Each phase is uniform and independent. Conditional on all phase layers except one, the target is a flat vector with independent phases in that one layer, plus known phase offsets.

Fix the twirling rotations. Purify and pad the original processor. At each original query slot split the controlled operation into its idle, forward and inverse choices indexed by device. There are at most $2j+1$ contractions per slot, with all known rotations absorbed in the corresponding term. Conditional choices after measurements are included by retaining the control register. Thus the output vector is the sum of at most $(2j+1)^Q$ vector histories of norm at most one. This decomposition keeps one selected device per occupied original slot and requires no multiplication of $Q$ by the number of devices.

In each history some device is used at most $t$ times. Fix all other phases. The vector as a function of the selected device's phases $\theta$ has Fourier support in $\{u\in\mathbb Z^D:\|u\|_1\le t\}$. Its values therefore span a space of dimension at most
$$
M_t\le2^t\binom{D+t}{t}\le(4eD/t)^t
$$
for $t\ge1$, with $M_0=1$. Here we count absolute multiplicities and then signs. The span includes all private registers. For a flat vector $w(\theta)$, averaging $P_{w(\theta)}^{\otimes k}$ over the torus gives a diagonal operator in the symmetric occupation basis with eigenvalues
$$
\frac{k!}{D^k\prod_i n_i!},\qquad \sum_i n_i=k .
$$
The largest is at most $k!/D^k$. If $\Pi$ projects to the vector history's span, its pointwise subnormalized density is dominated by $\Pi$. Taking the trace with the target projector tensored with the private identity and averaging bounds the squared projected amplitude of this history by
$$
M_t\,k!/D^k\le C^k(k/D)^{k-t},
$$
using $(k/t)^t\le e^{k/e}$ for $t>0$. Integrate all phases and use the triangle inequality for the histories in $L^2$. Their squared count is at most $(2j+1)^{2jk}$, which is absorbed in $C_j^k$. Averaging rotations proves (6).

The single-history estimate also applies to a product of known contractions and direct or adjoint calls with a prescribed device schedule. Only a bound on the number of occurrences of one selected device and the pointwise norm bound one enter the Fourier and span argument. For a schedule already fixed before twirling the same change of bases preserves its device counts.
