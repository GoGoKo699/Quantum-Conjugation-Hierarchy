# Related work and the scope of the claims

[Main results](../science/README.md) · [Sharp threshold](../science/threshold/README.md) · [BibTeX bibliography](references.bib) · [Finite certificates](../science/finite.md) · [Verification](../verification/README.md)

A processor receives a single Haar draw $`U`$ through forward and adjoint calls. It must produce copies of a prescribed column of a word in $`U`$ and $`\bar U`$, or a batch containing both a column and its conjugate. The test uses that same draw and scores all outputs together. Which oracles are supplied? Is the input known before the draw? Does the score test a ray, a batch or a channel acting on arbitrary data? For [memory comparisons](#surviving-quantum-memory), which systems reach the decoder?

The [finite separation](../science/finite.md) compares two orders with exactly the same multiset of letters. For one conjugated column the [sharp threshold](../science/threshold/README.md) fixes the leading constant 2 in units of $`\sqrt{Dk}`$ for any fixed target joint fidelity strictly between zero and one as $`D,k\to\infty`$. It also applies when the test requires $`k`$ direct copies alongside the $`k`$ conjugates.

## What can one call accomplish?

* **One conjugated letter.** [Brzić, Yoshida, Murao and Quintino, Theorems 6, 17 and 21–22](https://arxiv.org/pdf/2510.20530v2) study transformations on known inputs. For a single forward call and a known pure input, their optimal average conjugation fidelity is $`2/(D+1)`$ for $`D>2`$. In dimension three this is precisely $`1/2`$. The input to the *second* letter of either mixed word depends on the device, so treating it as known would supply extra information. The new one-output qutrit intervals both lie above $`1/2`$ when either call direction is available.
* **Gate iteration.** [Soleimanifar and Karimipour, §§II and VII](https://arxiv.org/pdf/1510.06888v2) study implementing an iterated gate with one use, including numerical optimization by semidefinite programming. Their fidelity compares Choi states. Even two unitaries with high Choi overlap can take a prescribed basis vector to orthogonal states. For example, the identity and a swap of the first two basis vectors have squared Choi overlap $`(1-2/D)^2`$.
* **Universal conjugation.** [Miyazaki, Soeda and Murao, Fig. 1](https://arxiv.org/pdf/1706.03481v5) implement conjugation with $`D-1`$ forward uses. [Ebler et al., Theorem 1](https://arxiv.org/pdf/2206.00107v3) optimize approximate universal conjugation. [Odake, Yoshida and Murao](https://arxiv.org/abs/2405.07625v4) use derivatives to bound the cost of exact transformations. These channel tasks must work on arbitrary data. In particular, availability of adjoint queries here changes the cost of transposing an inverse on a known input.
* **A different qutrit.** [Adhikari, Quintino and Studziński](https://arxiv.org/abs/2612.18264v2) optimize multiple parallel conjugate uses. In [Theorem 25](https://borowiecki.dev/pdf/2612.18264) a qutrit is the **memory** needed for optimal one-to-three conjugation of a **qubit** gate. Here three is the minimum dimension of the **unknown device** for the mixed-order separation, with unlimited private memory and only one output needed.

The qubit equivalence follows directly from the two-dimensional conjugation identity. Zero calls give identical mixed-order distributions by Haar invariance. The substantive finite result is the strict one-call gap after allowing controls, memory and a choice of direction. [Chiribella, D’Ariano and Perinotti, Theorem 6](https://arxiv.org/pdf/0904.4483v2) provide background on sequential realization. [Collins and Śniady, Corollary 2.4 and the discussion of singular dimensions](https://arxiv.org/pdf/math-ph/0402073v1) underlie one of the two independent Haar integrations.

## Rates already obtainable from earlier ingredients

**A single known input.** Theorem 17 of [Brzić et al.](https://arxiv.org/pdf/2510.20530v2) gives transposition success probability $`1/D`$ on a known pure input. Choosing the queried operation to be $`U^\dagger`$ yields $`\bar U`$ on that input. Coherent [amplitude amplification](https://arxiv.org/abs/quant-ph/0005055v1) with $`2b+1`$ calls gives success $`\sin^2((2b+1)\arcsin(1/\sqrt D))`$. Stopping at the budget or near the first peak, whichever comes first, gives the one-output limiting lower bound $`\sin^2(\min\{T,\pi/2\})`$ when $`Q/\sqrt D\to T`$. The [chain converse](../science/threshold/chain.md) proves optimality against adaptive processors. Theorem 27 of Brzić et al. rules out positive device-independent success for exact known-input conjugation with fewer than $`D-1`$ forward channel uses alone. The ordinary final call in $`U\bar Ux`$ costs one more query.

**A supply of identical inputs.** [Grosshans et al., Theorem 1 and Eqs. (10)–(11)](https://arxiv.org/pdf/2409.10393v2) give multicopy teleportation success probability

```math
p_t=\frac{t}{D(D+t-1)}.
```

Move $`U^\dagger`$ through the entangled resource by transposition. The successful block splits one particle from a symmetric batch of $`t`$ and applies $`\bar U`$ to it. This is the first step of the [batch transfer](../science/attainment.md). Its singular-pair identities explain the applicability of [oblivious amplification](https://arxiv.org/pdf/1806.01838v1) as in Theorem 28 of Gilyén et al.

Preparing $`t`$ copies of $`Ux`$ and amplifying the transfer costs $`O(t+D/\sqrt t)`$ for $`t\le D`$. Taking $`t`$ of order $`D^{2/3}`$ gives the $`O(D^{2/3})`$ algorithm for $`\bar U Ux`$. Allocating a constant fraction of a smaller budget to each step explains the achievable $`Q^3/D^2`$ term below saturation, using odd amplification lengths and attenuation to avoid overshoot. A bound on teleportation success alone leaves unrestricted adaptive algorithms unaddressed.

**A converse for one conjugated letter.** A useful lower bound follows by combining [Tang, Wright and Zhandry, Theorem 1.5 and §2.4](https://arxiv.org/pdf/2510.07622v2) with [Brzić, Grinko, Studziński and Quintino, Theorem 1](https://arxiv.org/pdf/2603.23628v3). Here are the steps needed to apply these results with controls and a Haar-mean objective.

1. For target $`\bar Ux`$, replace the device by $`VU`$ with independent Haar $`V`$ and undo $`\bar V`$ on each output. This turns the Haar mean into a uniform guarantee on every fixed device.
2. Put $`d=\lfloor D/2\rfloor\ge2`$ and specialize to the preparation reflections of Tang et al. for a pure state $`\psi`$ in dimension $`d`$. The reflection about $`(e^{i\theta}|0,0\rangle+|1\rangle|\psi\rangle)/\sqrt2`$ takes the root to the flagged state up to phase. Its conjugate prepares the flagged conjugate. The reflection is self-adjoint. Routing $`|0,1\rangle`$ through a bypassed call and correcting its known eigenvalue $`-1`$ implements a controlled use. Padding an unused dimension can be handled by this same routing.
3. At fixed simulation error the output averaged over these reflections can be simulated with $`N=O(Q^2)`$ copies of $`\psi`$. The flag and random phase do not affect the desired output ray. The maximum worst-case fidelity of sample-based transposition to $`k`$ outputs is

```math
\frac{\binom{N+d-1}{d-1}}{\binom{N+k+d-1}{d-1}}
=\prod_{i=1}^{d-1}\left(1+\frac{k}{N+i}\right)^{-1}
\le \left(1+\frac{k}{N+d-1}\right)^{-(d-1)}.
```

If the resulting fidelity is at least $`0.9`$, Bernoulli's inequality forces $`N+d-1\ge9k(d-1)`$, hence $`Q=\Omega(\sqrt{Dk})`$. This argument gives the query order. Its fixed simulation error obscures both the sharp transition constant and the exponential decay of small probabilities.

For independent letters the [independent twirl](../science/gaussian-setup.md) permits fixing the other devices to the identity. For a repeated mixed word the random left multiplier also appears between letters. The $`D^{2/3}`$ scale for one output of $`\bar U Ux`$ requires the separate [repeated-device bound](../science/reuse.md).

## Direct and conjugate outputs from samples

If the only input is $`N`$ direct copies of an unknown Haar ray, the optimal joint score for $`m`$ direct and $`n`$ conjugate outputs is

```math
\frac{d_N}{d_{\max(m,N+n)}},\qquad d_j=\binom{D+j-1}{j}.
```

This follows from [Werner's global cloning theorem](https://arxiv.org/pdf/quant-ph/9804001v1) and [Brzić et al., Theorems 1–2 and Eq. (11)](https://arxiv.org/pdf/2603.23628v3). Take $`K=\max(n,m-N)`$. The latter isometry symmetrizes the inputs with one half of each of $`K`$ unnormalized Bell pairs and multiplies by $`\sqrt{d_N/d_{N+K}}`$. Testing all $`N+K`$ direct and $`K`$ conjugate sites absorbs the symmetric projector and contracts each pair to one. Discard any surplus. The direct cloning bound for $`m\gt N`$ or the transposition bound for $`n`$ conjugates gives the matching upper bound. With zero inputs the same construction is a fixed invariant state and the larger marginal has Haar mean at most $`1/d_{\max(m,n)}`$.

For $`N=Q`$, $`m=Q+1`$, $`n=1`$, ordinary samples therefore give joint score $`(Q+1)/(Q+D)`$. At $`Q/D\to1/2`$ this tends to $`1/3`$. **An additive gain is possible below both crossovers.** A surplus proportional to $`D`$ in $`m-Q`$ or $`n`$ at $`Q\asymp D`$ makes the sample ratio exponentially small by its product formula.

The [unequal-batch theorem](../science/threshold/unequal.md) concerns reversible device access. The branch $`m\le n`$ follows by taking a marginal of the balanced result. The direct-heavy middle branch requires an adaptive converse and a construction with unequal numbers of forward and inverse slots. The optimal mix and its two crossovers follow by optimizing this one tradeoff. A restriction to a supply of copies would rule out strategies the converse must address.

## Same draw, many outputs

**Independent tests.** [Lee and Roland, Theorem 4.1](https://arxiv.org/pdf/1104.4468v3) prove a strong direct product theorem for state generation under Gram-matrix hypotheses with separate instances. The input here is shared. Even a processor that prepares the entire batch perfectly on one branch and fails on all sites on another branch can have joint overlap equal to its marginal overlap. The [joint Gaussian test](../science/gaussian.md) and [transfer to a single draw](../science/reuse.md) bound the entire batch.

**Simulation.** [Grinko and Yoshida](https://arxiv.org/abs/2509.26623v2) and [Foxman et al., p. 19](https://arxiv.org/pdf/2606.30281v2) study consistent random-oracle simulation. A simulator can use its private record when changing representations. Our processor receives only calls to the designated device. A new independent draw has the right marginal law but loses the correlation with the tested target. [Cochran and Mantri](https://arxiv.org/abs/2610.07124v1) also study Haar oracle access, with a recovery test for radiation decoding and different side information.

**Generating states from a gate.** [Chiribella and Yang, Eqs. (22)–(23) and the following bound](https://arxiv.org/pdf/1512.05839v3) obtain joint infidelity $`O(k\log Q/Q^2)`$ for pure-state generation at fixed dimension by estimating a gate and preparing copies of its estimated column. Conjugating the classical estimate preserves the overlap. Controlling the dimension dependence is essential when $`D`$ also grows.

**Replicating a conjugate gate.** [Adhikari, Quintino and Studziński, Result 2 and the discussion following Eq. (117)](https://borowiecki.dev/pdf/2612.18264) score parallel conjugate gates by global channel fidelity. In our notation, $`k=o(Q^2)`$ characterizes fidelity tending to one at fixed dimension. For growing dimension they give $`D^2 k/Q^2\to0`$ as a sufficient condition. The channel score alone does not guarantee success on a prescribed column, as the basis swap above illustrates.

**Estimation for general words.** [Haah et al., Theorem 1.1](https://arxiv.org/pdf/2302.14066v2) give a direct comparison for any fixed word. Estimate the gate in diamond distance to order $`k^{-1/2}`$ and apply the estimated word to the known input. Conjugation preserves channel distance, so the one-particle trace distance is $`O_j(k^{-1/2})`$ on a good estimate. For pure states its square is the infidelity, sufficient for constant joint overlap at cost $`O_j(D^2\sqrt k)`$. [Van Apeldoorn et al.](https://arxiv.org/abs/2207.08800v1) study vector estimation with a preparation unitary and its inverse. The [transport construction](../science/transport.md) uses coarser classical references and keeps the residual information coherent to achieve $`O_j(\sqrt{Dk})`$ calls for $`k\ge D`$ at fixed error.

**Construction ingredients.** [Werner’s cloner](https://arxiv.org/abs/quant-ph/9804001v1) and [Harrow’s Proposition 6](https://arxiv.org/pdf/1308.6595v1) supply the symmetric copying benchmark and tensor moment. See the [learning route](../learning/README.md) for how the symmetric sector enters this problem. The projected-generator simulation in the transport proof uses the principles of [Low and Chuang’s qubitization](https://arxiv.org/abs/1610.06546v3) and [Haah’s polynomial factorization](https://arxiv.org/pdf/1806.10236v4). The proof there gives the needed simulation directly.

The [chain argument](../science/threshold/chain.md) uses the subgroup-adapted bases and Clebsch–Gordan transforms of [Bacon, Chuang and Harrow](https://arxiv.org/abs/quant-ph/0601001v1) and the mixed tensor rules of [Grinko, Burchardt and Ozols, §§2.3–2.4 and 4](https://arxiv.org/pdf/2310.02252v1). Here one must also bound the movement between levels during a query and locate the joint target in those levels.

## What a classical intermediate record permits

[Van Apeldoorn et al., Theorem 23](https://arxiv.org/pdf/2207.08800v1) give vector estimation with controlled preparation and inverse calls, at cost $`O((D/\epsilon)\log(D/\delta))`$ in Euclidean norm with failure probability $`\delta`$. At accuracy of order $`1/\sqrt{k}`$ this suggests the relevant dimension dependence. A global output test also requires considering decoders that do more than prepare copies of an estimate. [Yang and Chiribella, Sections 3–4](https://arxiv.org/pdf/1306.6427v2) compare such protocols for other ensembles with samples as inputs.

[Bagan et al., Eqs. (77)–(78)](https://arxiv.org/pdf/quant-ph/0012006v2) connect the fidelity of transmitting a spin direction to extremal Jacobi roots. The [Jacobi recurrence and positive quadrature](https://dlmf.nist.gov/3.5#vi) are standard. The [classical-record curve](../science/threshold/classical.md) uses those tools to bound the concentration of every posterior from an adaptive device experiment, then controls arbitrary entangled preparations through the distance between two posterior draws. A covariant measurement on a coherently prepared range of harmonic levels attains the bound. Its statement is uniform in the split as both dimension and total count grow. It does not assert a general equivalence of cloning and estimation.

## Surviving quantum memory

**What crosses the interruption?** [Adhikari, Quintino and Studziński, Result 5 and §VII](https://borowiecki.dev/pdf/2612.18264) allow free classical storage and count the quantum register bypassing a parallel query layer. The decoder also receives the query outputs. They score global channel fidelity. The [column problem](../science/threshold/memory.md) permits adaptive forward and adjoint calls and charges for **all** quantum data retained after the last call, including any saved query outputs. The decoder gets only that register and a free classical record, with no further calls.

**Compression.** [Bisio et al., Proposition 3](https://arxiv.org/pdf/1112.3853v1) characterize memory at a chosen step of a quantum strategy through a decomposition with rank constraints. [Namiki](https://arxiv.org/abs/1511.03321v2) bounds fidelity on Gaussian ensembles of coherent states under a Schmidt-number constraint. [Farber and Gour](https://arxiv.org/abs/2610.14785v1) optimize classically assisted compression with a source purification to preserve. Here the [converse](../science/threshold/memory-converse.md) bounds the dimension of the decoder’s output range on each refined branch. It applies the query bound to the full state before selecting a branch with substantial localized overlap.

**From copies to modes.** Hybrid compression through local Gaussian models appears in [Yang et al.](https://arxiv.org/abs/1701.03372v8) for parametric families and [Yang](https://arxiv.org/abs/2404.11177v3) for shallow circuits. In the column construction, [Butucea, Guţă and Nussbaum, Theorem 4.1 and the bound after (41)](https://arxiv.org/pdf/1705.03445v2) give the local coherent-state approximation. The binomial–Poisson estimate is uniform in the copy count. This matters when $`k/D\to\infty`$ but $`D^2/k`$ need not vanish. [Weedbrook et al., §§II.B–C](https://arxiv.org/pdf/1110.3234v1) describe squeezing and thermal decomposition.

**Which split?** [Cerf and Iblisdir, after (18) and Fig. 2](https://arxiv.org/pdf/quant-ph/0102077v1) give the effective sample size $`(\sqrt N+\sqrt{N'})^2`$ for measuring direct and phase-conjugated coherent inputs. They study how the best **input** split changes with the number of clones. Conjugate samples also appear in [qudit estimation](https://arxiv.org/abs/quant-ph/0603237v2) and [shadow tomography](https://arxiv.org/abs/2403.03469v1). The memory crossing compares two **output** splits at fixed total size and query budget. One batch contains only one kind of output and the other is evenly split. An intermediate split can cost more than either.

**Gaussian norms.** For outputs of one kind the one-coordinate preparation norm follows by duality from [De Palma, Theorem 6 and Remark 2](https://arxiv.org/pdf/1703.02552v2) for the one-mode Husimi map. At direct fraction $`0\lt a\lt 1`$ the dual samples only the real plane $`(\sqrt a\,z,\sqrt{1-a}\,\bar z)`$ in two complex modes. Integrating over the full space does not bound this restriction directly. The [volume proof](../science/threshold/memory-volume.md) combines [C. King’s positive block argument, Lemma 2, (19)–(24)](https://arxiv.org/pdf/quant-ph/0212057v1) with a rotation argument in the spirit of [Lieb](https://doi.org/10.1007/BF01233426). [Gao and Adesso](https://arxiv.org/abs/2611.33955v1) optimize Schatten norms of output coefficient operators for bounded Gaussian maps on Hilbert-space inputs in [supplemental Theorem S3](https://zga-arxiv.unionpdf.com/pdf/2611.33955). The volume argument establishes the needed bound directly from $`L^r`$ to Schatten $`S^p`$ as $`r\downarrow1`$.

## Spin-chain control

The two-output dynamics have a direct precedent in [Yuan, Zeier and Khaneja, Eq. (2)](https://arxiv.org/pdf/0710.0075v1). In the [finite chain](../science/threshold/chain.md) the middle level shares its amplitude between two edges. The admissible rates satisfy

```math
u_1^2+u_2^2/2\le1.
```

Every such pair is feasible by taking the outer allocations equal to one, the middle allocations equal to $`|u_1|`$ and $`|u_2|/\sqrt2`$, and choosing the two signs. The boundary $`(u_1,u_2)=(\cos\theta,\sqrt2\sin\theta)`$ gives their equation at coupling ratio $`\sqrt2`$. Switching between boundary controls realizes the interior in the limit because a step of duration $`s`$ differs from the evolution under the averaged generator by $`O(s^2)`$.

Their longer chain in Eq. (10) alternates fixed couplings with controlled rotations. Group the two coordinates of each controlled pair. Its internal rotation preserves their squared norm, and the remaining currents have the product form used here when the fixed couplings are $`\sqrt h`$. The query bounds and physical construction here identify the chain value with the optimal adaptive fidelity in the fixed-batch limit. The critical profile follows by letting the chain grow.

## Related state preparation and discrimination problems

* [Quantum Hadamard Powers](https://github.com/GoGoKo699/Quantum-Hadamard-Powers/blob/601cbc3d30992bae22b44d176e129b51fdd5388e/science/model.md) uses a reversible preparation oracle for a **coordinatewise** power. Its target is fixed by one column. To see why that promise matters, compare the real Hadamard $`H`$ with $`H\,\mathrm{diag}(1,-1)`$. They have identical first columns, yet squaring them takes the first basis vector to orthogonal rays. Both mixed words reduce to squaring for these real examples.
* [Quantum Program Composition](https://github.com/GoGoKo699/Quantum-Program-Composition/blob/8ba036e281e4f021675367f5ec3563608a44613c/science/model.md) composes two arbitrary operations from copies of their normalized Choi states. A call here can prepare a Choi state of $`U`$, and swapping the two halves of a Choi state of $`U^\dagger`$ produces one of $`\bar U`$. The composition converse is uniform over two arbitrary programs and tests a Choi output. Restricting those programs to a conjugate pair and testing one column changes both premises.
* [Quantum Spectral Handedness](https://github.com/GoGoKo699/Quantum-Spectral-Handedness/blob/db230e2bc3693095f89f041cb7d3ef5e0813bdf5/science/qutrit-optimum.md) compares parallel and sequential qutrit discrimination with known spectrum and hidden eigenbasis. Here the order is specified, and each task is optimized separately. For real $`x`$ the two mixed outputs are complex conjugates, so a fixed measurement with real effects has identical statistics on them.
* [Hopf Coherent Updates](https://github.com/GoGoKo699/Hopf-Coherent-Updates/blob/f03bdcf38e334dfb870f4abaaefd04479c8f9dfd/science/state.md) separates preparing a state from implementing a frame for a calibrated real reflection oracle. The prescribed-input distinction carries over. For a real device, however, conjugation leaves the device unchanged and the mixed-order effect vanishes.

## Limits of the comparison

The literature search through 29 December 2026 covered global cloning, reversible state estimation, spin-direction encoding, known-input transformations, gate iteration and replication, conjugate and inverse queries, multicopy teleportation, state generation, direct products, random-oracle simulation, powers of random matrices, return probabilities and spin-chain control. For the memory law it also covered channel storage, hybrid compression, phase-conjugated inputs and Gaussian norm inequalities. The inspected sources did not yield the sharp joint threshold for a prescribed conjugated column at arbitrary relative growth of dimension and batch size, the unrestricted unequal-batch threshold, the classical-record curve for arbitrary conditional preparations, the joint adaptive upper bound for repeated mixed words or the one-call qutrit order separation.

For surviving memory the specific claim is the leading rate at every limiting output split as $`D,k/D\to\infty`$, with a strong converse and matching construction at fixed query multipliers above threshold.

Two comparisons rely on indexed abstracts or excerpts. [Yoshida and Murao](https://arxiv.org/abs/2607.29054) study conjugation given uses of an isometry channel. When the input dimension is one, each use supplies a state copy. Here the processor can also invoke the adjoint of a full preparation unitary. [Dubus, Ladeuze and Roland](https://arxiv.org/abs/2610.02133) exploit symmetry to optimize transducers in the Las Vegas query model. This project charges the maximum number of calls on any branch. A theorem stated in a different formulation could still apply. The auxiliary binomial identity and the qubit logarithmic estimate received a narrower comparison than the mixed-word bound. No claim of first publication is made.
