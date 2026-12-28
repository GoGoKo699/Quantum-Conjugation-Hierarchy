# What the literature already implies

**Scope of the search, 28 December 2026.** The most distinctive claim is the upper bound on **joint success for an arbitrary adaptive processor using the same draw throughout a mixed word**. The clearest finite test of order is a one-query, one-output qutrit. The papers checked below supplied adjacent results and several ingredients. The search found no prior statement or direct implication of either claim. That judgment is provisional.

## The closest finite problems

| Work | What it covers | Distinction relevant here |
|---|---|---|
| [Brzić, Yoshida, Murao and Quintino](https://arxiv.org/pdf/2510.20530), Theorems 6, 17, 21–22 | Transformations with known inputs, including one-call transposition and conjugation | The input to the second letter here depends on the very same unitary. Inserting that input into a known-input processor would require extra information. We also optimize over adjoint access. |
| [Soleimanifar and Karimipour](https://arxiv.org/pdf/1510.06888), §§II, VII | One-query iteration of an unknown gate, an SDP and numerical optima | Their figure of merit compares channels via Choi states. Our target is a prescribed column of either mixed product. |
| [Ebler et al.](https://arxiv.org/abs/2206.00107) and [Adhikari, Quintino and Studziński](https://arxiv.org/abs/2612.18264), especially Theorem 25 of the [full text](https://borowiecki.dev/pdf/2612.18264) | Universal conjugate channels and multiple parallel conjugate uses | The latter qutrit is **memory** for optimal one-to-three conjugation of a **qubit** gate. Here the qutrit is the dimension of the unknown device and private memory is unlimited. |
| [Chiribella, D’Ariano and Perinotti](https://arxiv.org/pdf/0904.4483), Theorem 6, and [Collins and Śniady](https://arxiv.org/pdf/math-ph/0402073), §2 | Sequential network realization and exact unitary integration | These justify established techniques. The application here is a strict inequality between two optimized scores, with replayable rational witnesses. |

The qubit equivalence follows quickly from the standard two-dimensional conjugation identity. The absence of a zero-query order gap follows from Haar invariance. The substantive finite step is to certify disjoint intervals after optimizing the two query directions and allowing bypass. A numerical SDP optimum alone would leave a possible tolerance issue.

## Which asymptotic rates have short derivations?

**One conjugated letter.** Applying known-input transposition to $U^\dagger$ gives conjugation with one-shot probability $1/D$ by [Brzić et al., Theorem 17](https://arxiv.org/pdf/2510.20530). With coherent amplification this already suggests the $\sqrt D$ cost.

**Two letters and one output.** [Grosshans et al., Theorem 1 and Eqs. (10)–(11)](https://arxiv.org/pdf/2409.10393) give multicopy teleportation with success probability $t/[D(D+t-1)]$. Move $U^\dagger$ through the entangled resource by transposition. The successful block then applies $\bar U$ to a copy split off from the symmetric source. The [singular pair](proofs/attainment.md) makes amplification explicit. See also [Gilyén et al., Theorem 28](https://arxiv.org/pdf/1806.01838). Preparing $t$ copies of $Ux$ and amplifying the transfer costs $O(t+D/\sqrt t)$ for $t\le D$. This gives the $O(D^{2/3})$ algorithm for $\bar U Ux$. Budgeting both operations at order $Q$ already explains the achievable $Q^3/D^2$ term below saturation. The teleportation optimum alone gives no converse for unrestricted interleavings.

**Lower-bound baseline.** Combining [Tang, Wright and Zhandry, Theorem 1.5 and §2.4](https://arxiv.org/pdf/2510.07622) with [Brzić, Grinko, Studziński and Quintino, Theorem 1](https://arxiv.org/pdf/2603.23628) gives a useful comparison. Simulating averaged preparation reflections at fixed accuracy uses $N=O(Q^2)$ copies. For state dimension $d$ proportional to $D$, the optimal sample-based transposition fidelity for $k$ outputs is
$$
\frac{\binom{N+d-1}{d-1}}{\binom{N+k+d-1}{d-1}}
\le \left(1+\frac{k}{N+d-1}\right)^{-(d-1)}.
$$
For sufficiently high fixed fidelity this forces $N=\Omega(dk)$ and hence $Q=\Omega(\sqrt{Dk})$. In the reflection reduction one uses an extra flag and a known dummy eigenstate for bypass. A single conjugated letter can be randomized by a left Haar multiplier and decoded, converting Haar mean to a uniform guarantee. With independent devices one can also fix all other letters to identity after twirling. Neither step isolates a single letter of the repeated mixed word. This baseline misses the larger exponent for $\bar U Ux$.

## Why repetition and joint testing both matter

* [Lee and Roland, Theorem 4.1](https://arxiv.org/pdf/1104.4468) study a strong direct product for state generation with separate instances and Gram conditions. Here all target registers use the same input, and the processor may correlate every failure.
* [Grinko and Yoshida](https://arxiv.org/abs/2509.26623) and [Foxman et al., p. 19](https://arxiv.org/pdf/2606.30281) concern consistent simulation of a random oracle. A simulator can use its internal record to support different representations. Our verifier tests against the designated draw, whose private record is unavailable. Generating an independent oracle with the same marginal law loses that correlation.
* [Cochran and Mantri](https://arxiv.org/abs/2610.07124) also use a Haar random oracle. Their recovery test concerns radiation decoding. The tested state and available side systems matter to a comparison.
* [Chiribella and Yang](https://arxiv.org/abs/1512.05839) discuss state and gate superreplication. Quadratic replication at fixed dimension is established context. [Werner’s cloner](https://arxiv.org/abs/quant-ph/9804001) and the [symmetric moment formula](https://arxiv.org/pdf/1308.6595) give the copying benchmark used here. The question here is the joint overlap as dimension, query budget and batch size vary together.

## Limits of the novelty assessment

Searches covered known-input transformations, gate iteration, conjugate and inverse queries, multicopy teleportation, product-state generation, strong direct products, Haar simulation, powers of random matrices and return probabilities. For [Yoshida and Murao](https://arxiv.org/abs/2607.29054) and [Dubus, Ladeuze and Roland](https://arxiv.org/abs/2610.02133) only indexed descriptions or excerpts were available. A general theorem under a different formulation could still apply. The auxiliary binomial identity and the qubit estimate have had a narrower prior-art search than the mixed-word converse. No claim of first publication is made.
