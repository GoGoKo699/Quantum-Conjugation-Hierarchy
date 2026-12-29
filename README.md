# Quantum Conjugation Hierarchy

**How many calls to a unitary and its adjoint does it take to prepare many copies of a conjugated state?** For a prescribed column the sharp cost at any fixed joint fidelity strictly between zero and one is

```math
\boxed{Q=(2+o(1))\sqrt{Dk}.}
```

Write $`v=Ux`$ for a column of the unknown matrix. The dimension $`D`$ and the number of outputs $`k`$ both grow, at any relative rate. **The same leading cost suffices for both batches together**, $`v^{\otimes k}\otimes\bar v^{\otimes k}`$, with every output tested together. Changing the order of the letters in a longer target can change even the exponent of the cost.

## The whole batch must pass

Fix a basis vector $`x`$. Draw one $`U`$ from Haar measure on $`\mathrm U(D)`$ and reuse it throughout. Each call uses $`U`$ or $`U^\dagger`$, with coherent bypass. The processor has no conjugate oracle. It may use adaptive measurements, arbitrary exact known gates and unlimited private memory. The budget counts the longest branch. A bar means entrywise conjugation in the prescribed basis.

The score is the probability of passing all the pure-state tests on the same draw, averaged over draws and including failures. For either $`\bar v^{\otimes k}`$ or the paired product, the optimum tends to **zero** if $`\limsup Q/\sqrt{Dk}\lt 2`$ and to **one** if $`\liminf Q/\sqrt{Dk}\gt 2`$. The same guarantees hold for every device after randomization. A ratio tending to 2 alone fixes no joint score.

| Regime | What can be calculated |
|---|---|
| $`k\to\infty`$, $`k=o(D)`$ | At $`Q/\sqrt{Dk}\to c\lt 2`$ the optimal $`k`$th root tends to $`u e^{1-u}`$, $`u=c^2/4`$. For $`c\gt2`$ exact preparation is eventually possible. |
| Fixed $`k`$, $`Q/\sqrt D\to T`$ | The optimal score converges to the [finite control value](science/threshold/chain.md) $`V_k(T)`$. For one output it is $`\sin^2(\min\{T,\pi/2\})`$. |
| $`k\to\infty`$, $`k=o(D^{2/3})`$ | At $`Q=2\sqrt{Dk}+t\sqrt D+o(\sqrt D)`$ the score tends to a [continuous profile](science/threshold/profile.md) $`G(t)`$. At the center $`G(0)\ge0.6485748`$. |

The [construction](science/threshold/harmonics.md) moves amplitude between neighboring components of the paired state. At $`k\gg D`$ it reaches fidelity tending to one with fewer than $`k`$ calls, while exact paired preparation requires at least $`2k`$. If a call instead supplies a **controlled reflection about the ray** of $`v`$, the corresponding leading threshold is $`\sqrt{Dk}`$ reflections.

[Threshold theorems and proof map](science/threshold/README.md) · [Why adaptive strategies cannot beat 2](science/threshold/derivatives.md) · [General word bounds](science/README.md)

## How many of each kind?

At a budget of $`Q\sim2D`$ calls, how many outputs can pass one joint test at fixed fidelity in $`(0,1)`$? If every output counts equally, the [optimal split](science/threshold/unequal.md) gives **25% more outputs** than either of two natural choices. These are leading counts as $`D`$ grows.

| Choice | Direct | Conjugate | Total |
|---|---:|---:|---:|
| Direct only | $`2D`$ | 0 | $`2D`$ |
| Balanced | $`D`$ | $`D`$ | $`2D`$ |
| Best total | $`7D/4`$ | $`3D/4`$ | $`5D/2`$ |

For $`Q/D\to t\gt 0`$ fixed, the best total exceeds the call count by a positive multiple of $`D`$ precisely for $`t\gt 1`$. Above that crossover the optimum has $`D+o(D)`$ more direct outputs than conjugates. Direct copies alone first achieve a gain proportional to $`D`$ for $`t\gt 2`$. [Smaller gains](references/README.md#direct-and-conjugate-outputs-from-samples) are possible below both thresholds.

## What must survive the last query?

Suppose the device is available today and the outputs are needed tomorrow. Let $`k`$ now count **all** outputs, with $`k/D\to\infty`$ and $`D\to\infty`$. Keep an unlimited classical record and $`q`$ qubits, with no other shared system or later queries. At $`Q\sim C\sqrt{Dk}`$ the [minimum surviving memory](science/threshold/memory.md) depends on the split even when the total stays fixed.

At $`C=2.1`$, keep $`q/D\to1.44`$. Only two of these three requests can pass the joint test with probability tending to one.

| Direct / conjugate | Required qubits per dimension | Limiting success |
|---|---:|---:|
| 100 / 0 | 1.428230 | 1 |
| 90 / 10 | 1.446152 | 0 |
| 50 / 50 | 1.434337 | 1 |

The middle request costs more memory than either endpoint. The all-direct and balanced rates [cross exactly once](science/threshold/memory.md#which-split-costs-more) for $`C\gt 2`$, at about $`2.094502`$. The rates are asymptotic. They give the zero and one limits at fixed margins, leaving the score at the memory boundary open.

With **only a classical record**, the [optimal joint fidelity](science/threshold/classical.md) has a different scale. At $`Q\sim cD\sqrt{k}`$ for fixed $`c\gt 0`$ it tends to $`\exp(-1/c^2)`$ for every split, whenever $`D,k`$ both grow. Even an entangled decoder cannot improve this limit.

## The smallest mixed-order example

These are outward bounds on the optimal **mean joint squared fidelity** with $`k`$ copies of the indicated state. The device dimension is three. Each task is optimized over both query directions and the option of skipping the call.

| Target in matrix order | One output | Two outputs | Winning call |
|---|---:|---:|---|
| $`U\bar Ux`$ | [0.505707660, 0.505707664] | [0.311290227, 0.311290237] | $`U`$ |
| $`\bar U Ux`$ | [0.501041674, 0.501041678] | [0.308996740, 0.308996749] | $`U^\dagger`$ |

An acceptance threshold of $`0.503`$ separates the one-output tasks. For one output the gap exceeds **0.00466598**. For two it exceeds **0.00229347**. With zero calls the two target distributions agree. On qubits known changes of basis make all four two-letter tasks equivalent for every copy count and budget. This proves minimality for the mixed pair in dimension, calls and positive copy count. The dimension refers to the unknown unitary. The processor's workspace is unrestricted.

[Proof, rational certificates and finite optimization](science/finite.md) · [Exact zero-query formula](science/zero.md)

## The joint law

For a fixed word of length $`j`$ in $`U,\bar U`$, let $`y`$ be its action on $`x`$. Write $`F^\star`$ for the supremum of the Haar mean of $`\langle y^{\otimes k}|\rho(U)|y^{\otimes k}\rangle`$ after at most $`Q`$ queries. Arbitrary correlations among the outputs are allowed.

Read the word in **application order**, rightmost matrix first. Let $`a`$ count the runs of equal signs, plus one if the **last applied** letter is conjugated. For any word containing a conjugated letter and $`1\le k\le D`$,

```math
\boxed{(F^\star)^{1/k}\asymp_j
\min\left\{1,\frac{k}{D}+\frac{Q^a}{kD^{a-1}}\right\}.}
```

The constants depend only on the word length. This determines the leading logarithm when the root tends to zero. It cannot give a single sharp threshold for all words with the same $`a`$. At $`k=D`$ and $`Q=\lfloor2.1D\rfloor`$ the score tends to one for one conjugated letter and to zero for [seven consecutive conjugated letters](science/threshold/words.md). Both have $`a=2`$.

For $`U\bar Ux`$ the index is 2. For $`\bar U Ux`$ it is 3. Take $`k\to\infty`$, $`k=o(D)`$ and $`Q\sim c\sqrt{kD}`$ for any fixed $`c\gt 2`$. The first target is eventually exact, while the second has

```math
F^\star=\exp\left[-\frac{k}{2}\log(D/k)+O_c(k)\right].
```

At the larger scale $`(kD^2)^{1/3}`$, a [two-stage construction](science/threshold/sparse.md) achieves exact preparation of $`\bar U Ux`$ with leading constant 3. Whether an adaptive processor can improve that constant is open.

The two ideal states are complex conjugates, so a measurement with real effects gives the same probabilities on both. The separation concerns preparing the states coherently.

The [proof guide](science/README.md) covers all-direct words, [more outputs than dimensions](science/many.md), the [qubit logarithmic correction](science/qubit.md) and exact preparation costs.

## How the batch is prepared

For general words the [batch construction](science/attainment.md) first prepares copies of the prefix state. For each conjugated run it encodes the source and target batches in symmetric occupation bases, calls the ordinary run's adjoint on a label register and amplifies a known transfer amplitude. It measures the success flag when the budget is short. On failure it returns a default state. The cost proof charges the preparation and every query, including failed branches.

For $`1\le k\le D`$ the construction is exact above a sufficiently large word-dependent multiple of $`(kD^{a-1})^{1/a}`$. For $`k\ge D`$ the [reference transport algorithm](science/transport.md) reaches any fixed accuracy with $`O_j(\sqrt{Dk})`$ queries, with the constant also depending on accuracy. These guarantees concern a prescribed input and exact known operations. Elementary gate count, peak workspace and performance on an unknown external input are separate questions.

## Learn the project

Start with the [worked bridge from Harrow’s symmetric subspace](learning/bridge.md) and the [30 milestones](learning/README.md). For a specialist route, use the [proof guide](science/README.md). The [retrieval guide](llms.txt) maps questions to the relevant statements, derivations and tests.

## Reproduce the checks

Run the exact checks with Python 3.10 or newer from the repository root. For the full suite, install NumPy and use the second command.

```sh
python3 -B verification/run.py
python3 -B verification/run.py --full
```

The full run includes the standard-library checks. Two independent Haar integrals certify the finite example. Rational bounds certify the memory comparisons. Explicit circuits, transport simulations and a test that deletes the mixed derivative check individual proof steps.

[Tests and expected results](verification/README.md) · [Literature and scope of novelty](references/README.md) · [MIT license](LICENSE)

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
