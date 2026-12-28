# Related work and the scope of the claims

[Main results](../science/README.md) · [BibTeX bibliography](references.bib) · [Finite certificates](../science/finite.md) · [Verification](../verification/README.md)

A processor receives a single Haar draw $`U`$ through forward and adjoint calls. It must produce $`k`$ copies of a particular column of a word in $`U`$ and $`\bar U`$. The test uses that same draw and scores all outputs together. Three distinctions matter in comparing results. Which oracles are supplied? Is the input known before the draw? Does the score test a single ray, a batch of identical rays or a channel acting on arbitrary data?

The main question resolved here is how large the **joint** overlap can be after arbitrary interleaving of queries to this one device. The [finite separation](../science/finite.md) compares two orders with exactly the same multiset of letters. The comparison below distinguishes earlier ingredients and consequences from the residual scientific claims.

## What can one call accomplish?

* **One conjugated letter.** [Brzić, Yoshida, Murao and Quintino, Theorems 6, 17 and 21–22](https://arxiv.org/pdf/2510.20530v2) study transformations on known inputs. For a single forward call and a known pure input, their optimal average conjugation fidelity is $`2/(D+1)`$ for $`D>2`$. In dimension three this is precisely $`1/2`$. The input to the *second* letter of either mixed word depends on the device, so treating it as known would supply extra information. The new one-output qutrit intervals both lie above $`1/2`$ when either call direction is available.
* **Gate iteration.** [Soleimanifar and Karimipour, §§II and VII](https://arxiv.org/pdf/1510.06888v2) study implementing an iterated gate with one use, including numerical optimization by semidefinite programming. Their fidelity compares Choi states. Even two unitaries with high Choi overlap can take a prescribed basis vector to orthogonal states. For example, the identity and a swap of the first two basis vectors have squared Choi overlap $`(1-2/D)^2`$.
* **Universal conjugation.** [Miyazaki, Soeda and Murao, Fig. 1](https://arxiv.org/pdf/1706.03481v5) implement conjugation with $`D-1`$ forward uses. [Ebler et al., Theorem 1](https://arxiv.org/pdf/2206.00107v3) optimize approximate universal conjugation. [Odake, Yoshida and Murao](https://arxiv.org/abs/2405.07625v4) give lower bounds for exact transformations. These channel tasks must work on arbitrary data. In particular, availability of adjoint queries here changes the cost of transposing an inverse on a known input.
* **A different qutrit.** [Adhikari, Quintino and Studziński](https://arxiv.org/abs/2612.18264) optimize multiple parallel conjugate uses. In [Theorem 25](https://borowiecki.dev/pdf/2612.18264) a qutrit is the **memory** needed for optimal one-to-three conjugation of a **qubit** gate. Here three is the minimum dimension of the **unknown device** for the mixed-order separation, with unlimited private memory and only one output needed.

The qubit equivalence follows directly from the two-dimensional conjugation identity. Zero calls give identical mixed-order distributions by Haar invariance. The substantive finite result is the strict one-call gap after allowing controls, memory and a choice of direction. [Chiribella, D’Ariano and Perinotti, Theorem 6](https://arxiv.org/pdf/0904.4483v2) provide background on sequential realization. [Collins and Śniady, Corollary 2.4 and the discussion of singular dimensions](https://arxiv.org/pdf/math-ph/0402073v1) underlie one of the two independent Haar integrations.

## Rates already obtainable from earlier ingredients

**A single known input.** Theorem 17 of [Brzić et al.](https://arxiv.org/pdf/2510.20530v2) gives transposition success probability $`1/D`$ on a known pure input. Choosing the queried operation to be $`U^\dagger`$ yields $`\bar U`$ on that input. Coherent [amplitude amplification](https://arxiv.org/abs/quant-ph/0005055v1) gives the $`\sqrt D`$ query scale. The ordinary final call in $`U\bar Ux`$ costs one more query.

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

If the resulting fidelity is at least $`0.9`$, Bernoulli's inequality forces $`N+d-1\ge9k(d-1)`$, hence $`Q=\Omega(\sqrt{Dk})`$. For independent letters the [independent twirl](../science/gaussian-setup.md) permits fixing the other devices to the identity. For a repeated mixed word the random left multiplier also appears between letters. The one-letter reduction leaves the stronger mixed-word converse open, including the $`D^{2/3}`$ scale for $`\bar U Ux`$.

## Same draw, many outputs

**Independent tests.** [Lee and Roland, Theorem 4.1](https://arxiv.org/pdf/1104.4468v3) prove a strong direct product theorem for state generation under Gram-matrix hypotheses with separate instances. The input here is shared. Even a processor that prepares the entire batch perfectly on one branch and fails on all sites on another branch can have joint overlap equal to its marginal overlap. The [joint Gaussian test](../science/gaussian.md) and [transfer to a single draw](../science/reuse.md) bound the entire batch.

**Simulation.** [Grinko and Yoshida](https://arxiv.org/abs/2509.26623v2) and [Foxman et al., p. 19](https://arxiv.org/pdf/2606.30281v2) study consistent random-oracle simulation. A simulator can use its private record when changing representations. Our processor receives only calls to the designated device. A new independent draw has the right marginal law but loses the correlation with the tested target. [Cochran and Mantri](https://arxiv.org/abs/2610.07124v1) also study Haar oracle access, with a recovery test for radiation decoding and different side information.

**Replication and estimation.** [Chiribella and Yang](https://arxiv.org/abs/1512.05839v3) discuss the quadratic replication scale at fixed dimension. [Haah et al., Theorem 1.1](https://arxiv.org/pdf/2302.14066v2) give a direct comparison for any fixed word. Estimate the gate in diamond distance to order $`k^{-1/2}`$ and apply the estimated word to the known input. Conjugation preserves channel distance, so the one-particle trace distance is $`O_j(k^{-1/2})`$ on a good estimate. For pure states its square is the infidelity, sufficient for constant joint overlap at cost $`O_j(D^2\sqrt k)`$. [Van Apeldoorn et al.](https://arxiv.org/abs/2207.08800v1) study vector estimation with a preparation unitary and its inverse. The [transport construction](../science/transport.md) uses coarser classical references and keeps the residual information coherent to achieve $`O_j(\sqrt{Dk})`$ calls for $`k\ge D`$ at fixed error.

**Construction ingredients.** [Werner’s cloner](https://arxiv.org/abs/quant-ph/9804001v1) and [Harrow’s Proposition 6](https://arxiv.org/pdf/1308.6595v1) supply the symmetric copying benchmark and tensor moment. See the [learning route](../learning/README.md) for how the symmetric sector enters this problem. The projected-generator simulation in the transport proof uses the principles of [Low and Chuang’s qubitization](https://arxiv.org/abs/1610.06546v3) and [Haah’s polynomial factorization](https://arxiv.org/pdf/1806.10236v4). The proof there gives the needed simulation directly.

## Related state preparation and discrimination problems

* [Quantum Hadamard Powers](https://github.com/GoGoKo699/Quantum-Hadamard-Powers/blob/601cbc3d30992bae22b44d176e129b51fdd5388e/science/model.md) uses a reversible preparation oracle for a **coordinatewise** power. Its target is fixed by one column. To see why that promise matters, compare the real Hadamard $`H`$ with $`H\,\mathrm{diag}(1,-1)`$. They have identical first columns, yet squaring them takes the first basis vector to orthogonal rays. Both mixed words reduce to squaring for these real examples.
* [Quantum Program Composition](https://github.com/GoGoKo699/Quantum-Program-Composition/blob/8ba036e281e4f021675367f5ec3563608a44613c/science/model.md) composes two arbitrary operations from copies of their normalized Choi states. A call here can prepare a Choi state of $`U`$, and swapping the two halves of a Choi state of $`U^\dagger`$ produces one of $`\bar U`$. The composition converse is uniform over two arbitrary programs and tests a Choi output. Restricting those programs to a conjugate pair and testing one column changes both premises.
* [Quantum Spectral Handedness](https://github.com/GoGoKo699/Quantum-Spectral-Handedness/blob/db230e2bc3693095f89f041cb7d3ef5e0813bdf5/science/qutrit-optimum.md) compares parallel and sequential qutrit discrimination with known spectrum and hidden eigenbasis. Here the order is specified, and each task is optimized separately. For real $`x`$ the two mixed outputs are complex conjugates, so a fixed measurement with real effects has identical statistics on them.
* [Hopf Coherent Updates](https://github.com/GoGoKo699/Hopf-Coherent-Updates/blob/f03bdcf38e334dfb870f4abaaefd04479c8f9dfd/science/state.md) separates preparing a state from implementing a frame for a calibrated real reflection oracle. The prescribed-input distinction carries over. For a real device, however, conjugation leaves the device unchanged and the mixed-order effect vanishes.

## Limits of the comparison

The literature search through 28 December 2026 covered known-input transformations, gate iteration, conjugate and inverse queries, multicopy teleportation, product-state generation, direct products, random-oracle simulation, powers of random matrices and return probabilities. The inspected sources did not yield either the joint adaptive upper bound for repeated mixed words or the one-call qutrit order separation.

Only indexed descriptions or excerpts were available for [Yoshida and Murao on isometry conjugation](https://arxiv.org/abs/2607.29054) and [Dubus, Ladeuze and Roland on symmetric transducers](https://arxiv.org/abs/2610.02133). A theorem stated in a different formulation could still apply. The auxiliary binomial identity and the qubit logarithmic estimate received a narrower comparison than the mixed-word bound. No claim of first publication is made.
