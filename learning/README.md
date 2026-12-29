# Learning the quantum conjugation hierarchy

Imagine a device whose output has the right probability in every detector with real measurement effects. Could it still fail a state preparation test? Begin with [a two-mode example](bridge.md#one-device-two-targets) or go straight to [the mathematical claims](../science/README.md).

The **11 background milestones** assemble the detector, the repeated oracle and the language for comparing all processors. The **19 narrative milestones** give more room to the distinct arguments behind a strict finite separation, an algorithm, its converse and a change of regime for large batches. Each phase ends by putting its ideas together.

[Aram W. Harrow’s review and the worked bridge](bridge.md) supply the symmetric-space foundations. Each milestone links to the specific calculation that develops the idea. The proof pages give the full hypotheses.

| Route | What becomes understandable |
|---|---|
| [M01](#m01-rays-and-observable-probabilities)–[M04](#m04-an-entire-batch-as-one-event) | What the device can do and what the verifier tests |
| [M05](#m05-symmetric-occupation-states)–[M07](#m07-spreading-a-smaller-batch) | How symmetry gives a baseline and a cloner |
| [M08](#m08-gram-matrices-and-physical-memory)–[M11](#m11-the-full-experiment) | How to bound every allowed strategy |
| [M12](#m12-orders-that-must-tie)–[M15](#m15-a-certified-qutrit-gap) | Why one qutrit call suffices to see the effect |
| [M16](#m16-pricing-one-conjugated-transfer)–[M19](#m19-the-direct-control-case) | How a circuit uses the adjoint to transfer a batch |
| [M20](#m20-a-hard-input-for-independent-letters)–[M25](#m25-the-joint-hierarchy-through-dimension) | Why correlations and device reuse respect the hierarchy |
| [M26](#m26-an-exponential-bound-near-the-crossover)–[M30](#m30-which-resource-distinguishes-the-orders) | How increasing the batch size changes the resource comparison |

## Phase I · Background and preliminaries

### M01 Rays and observable probabilities

**Central question.** How can two different vectors describe identical statistics in one detector?

**Understanding target.** Write a pure state as a unit vector up to a global phase. Its projector $`P_y=yy^\dagger`$ gives probability $`y^\dagger E y`$ for an effect $`0\le E\le I`$. Complex conjugation preserves this probability for every real effect.

**Prerequisites.** None within this map.

**Conceptual connection.** When conjugation changes the ray, a detector with complex entries can distinguish the two statistically. Preparing a state must support such later measurements too.

**Canonical sources.** [Worked interferometer](bridge.md#one-device-two-targets) and [model](../science/README.md).

### M02 Three operations on one matrix

**Central question.** Which operations on the unknown device can the circuit call?

**Understanding target.** Track the row and column of one entry. Conjugation gives $`\bar U_{ia}`$, while the adjoint has entry $`\bar U_{ai}`$. A minus in a target word requests the former operation. The query menu includes the latter.

**Prerequisites.** [M01](#m01-rays-and-observable-probabilities).

**Conceptual connection.** Getting the index order right identifies the missing physical operation and fixes the adjoint branch of the one-call calculation.

**Canonical sources.** [One-query amplitudes](../science/finite.md#model-checks-and-minimality).

### M03 Reusing a random device

**Central question.** Where does the randomness enter?

**Understanding target.** Draw $`U`$ once from Haar measure, invariant under fixed left and right unitary factors. Keep that draw through every query and every target letter. A known change of basis can preserve a marginal distribution while changing the correlation with the tested target.

**Prerequisites.** [M02](#m02-three-operations-on-one-matrix).

**Conceptual connection.** This correlation explains why independently sampling a perfect Haar simulator cannot by itself answer the question.

**Canonical sources.** [Oracle model](../science/README.md) and [simulation comparisons](../references/README.md).

### M04 An entire batch as one event

**Central question.** What probability does a successful batch measure?

**Understanding target.** Apply the product projector $`P_y^{\otimes k}`$ to the full output density. Compare independent half-successes with a shared success flag. The one-site probabilities agree, while the probability that every site passes differs.

**Prerequisites.** [M01](#m01-rays-and-observable-probabilities), [M03](#m03-reusing-a-random-device).

**Conceptual connection.** This distinguishes the event the processor must optimize from the information in its marginals.

**Canonical sources.** [Two-site calculation](bridge.md#what-the-joint-detector-counts) and [joint test](../science/gaussian-setup.md).

### M05 Symmetric occupation states

**Central question.** How many directions can the ideal batch occupy?

**Understanding target.** Group ordered basis strings by the number of occurrences of each letter of the basis. Each normalized uniform sum over one group is a symmetric basis vector. Counting weak compositions gives $`d_k=\binom{D+k-1}{k}`$.

**Prerequisites.** [M04](#m04-an-entire-batch-as-one-event).

**Conceptual connection.** A target power lies in this space even if the actual output has an antisymmetric part or is entangled with private work.

**Canonical sources.** [Harrow §1, Theorem 3](https://arxiv.org/pdf/1308.6595v1#page=4) and [occupation coordinates](../science/attainment.md).

### M06 Averaging a uniform ray

**Central question.** What information remains after a direction is averaged out?

**Understanding target.** Use unitary invariance on the symmetric sector and trace one to obtain the mean product projector $`\Pi_k/d_k`$ for a uniform complex ray. Distinguish that law from the ray obtained by applying a repeated word to a fixed input.

**Prerequisites.** [M03](#m03-reusing-a-random-device), [M05](#m05-symmetric-occupation-states).

**Conceptual connection.** The maximally mixed symmetric state guarantees overlap $`1/d_k`$ for each target. A biased target law can make another fixed output better.

**Canonical sources.** [Harrow §1, Proposition 6](https://arxiv.org/pdf/1308.6595v1#page=5) and [target law](../science/zero.md#the-target-law).

### M07 Spreading a smaller batch

**Central question.** What is achievable given $`t`$ exact copies and no further calls?

**Understanding target.** Project their tensor product with $`k-t`$ identity factors into the symmetric sector and normalize the channel using a partial trace. The resulting joint score is $`d_t/d_k`$, with the empty batch case supplied by M06.

**Prerequisites.** [M05](#m05-symmetric-occupation-states), [M06](#m06-averaging-a-uniform-ray).

**Conceptual connection.** This gives a constructive benchmark for routines that can afford only part of the requested batch.

**Canonical sources.** [Harrow §2.2, Eq. (24)](https://arxiv.org/pdf/1308.6595v1#page=9) and [cloning calculation](../science/attainment.md#a-zero-call-benchmark-and-cloning-from-exact-outputs).

### M08 Gram matrices and physical memory

**Central question.** How can a finite matrix describe unbounded workspace?

**Understanding target.** Record inner products of the workspace vectors attached to each query index and output label. Positive semidefiniteness allows a Gram factorization. Equal Gram matrices for two families give an isometry between their spans.

**Prerequisites.** [M02](#m02-three-operations-on-one-matrix), [M04](#m04-an-entire-batch-as-one-event).

**Conceptual connection.** Summing over the output label imposes preservation of inner products. These linear conditions make it possible to certify an upper bound over all admissible processors.

**Canonical sources.** [Finite realization](../science/finite.md#exact-finite-characterization-at-arbitrary-budgets).

### M09 Moments of rows and columns

**Central question.** Which terms in a Haar integral can survive?

**Understanding target.** Use diagonal phases to balance row and column counts. Condition on earlier rows to reduce the next row to a uniform vector in the remaining space. A complex Gaussian has an independent length and direction, so its radial moment converts Gaussian pairings to sphere moments.

**Prerequisites.** [M03](#m03-reusing-a-random-device), [M06](#m06-averaging-a-uniform-ray).

**Conceptual connection.** This connects the symmetric moment identity to exact integration of a one-call processor with several occurrences of one matrix.

**Canonical sources.** [Harrow §1, Eqs. (7)–(9)](https://arxiv.org/pdf/1308.6595v1#page=5) and [conditional integration](../science/finite.md#two-ways-to-integrate-the-same-device).

### M10 Polynomial spans and rank

**Central question.** How can a query bound constrain the space of final states?

**Understanding target.** A query multiplies amplitudes by entries of $`U`$ or their conjugates, or leaves a bypass unchanged. With a trigonometric parametrization, each reachable frequency contributes one coefficient vector including all workspace. Count those vectors to bound the span.

**Prerequisites.** [M02](#m02-three-operations-on-one-matrix), [M08](#m08-gram-matrices-and-physical-memory).

**Conceptual connection.** A rank bound times the spectral norm of the average target projector limits the score. Concentration of target rays makes the spectral factor important.

**Canonical sources.** [Fourier argument](../science/attainment.md#all-direct-converse-for-independent-devices) and [rank estimate](../science/many.md).

### M11 The full experiment

**Central question.** What must a matching pair of bounds compare?

**Understanding target.** Specify the input, application order, number of outputs, worst-branch query budget and direction controls. The processor is fixed before the draw and retains every failure in the mean. Give one attainable score and identify the full class a converse has to cover.

**Prerequisites.** [M04](#m04-an-entire-batch-as-one-event), [M07](#m07-spreading-a-smaller-batch), [M08](#m08-gram-matrices-and-physical-memory), [M09](#m09-moments-of-rows-and-columns), [M10](#m10-polynomial-spans-and-rank).

**Conceptual connection.** Together the detector, symmetric benchmark and processor model make a precise optimization problem. Its known-input assumption is essential when comparing to universal channel conversion.

**Canonical sources.** [Theorems and conventions](../science/README.md) and [nearby problems](../references/README.md).

## Phase II · Narrative and innovation

### M12 Orders that must tie

**Central question.** How far can symmetry alone settle the two-letter comparison?

**Understanding target.** With no calls, exchanging $`U`$ and $`\bar U`$ interchanges the mixed targets without changing their law. In dimension two a known antisymmetric matrix implements conjugation up to a target phase. Reversible changes of oracle then identify all four two-letter scores.

**Prerequisites.** [M11](#m11-the-full-experiment).

**Conceptual connection.** The first possible separation for the mixed pair needs at least three levels and one call. Target phases disappear from projectors, while phases on controlled queries can matter.

**Canonical sources.** [Qubit reduction and zero calls](../science/finite.md#model-checks-and-minimality).

### M13 The best guess with no calls

**Central question.** Does an optimal fixed guess use the known input?

**Understanding target.** Resolve the averaged target projector by how many particles lie outside the input ray. The return probability favors the input, and the ordered sector eigenvalues single out $`x^{\otimes k}`$ for every two-letter word. Compare the exact binomial expression with the symmetric benchmark.

**Prerequisites.** [M06](#m06-averaging-a-uniform-ray), [M09](#m09-moments-of-rows-and-columns), [M12](#m12-orders-that-must-tie).

**Conceptual connection.** For a qutrit the one-site baseline is $`5/12`$. This calibrates the improvement of a queried processor against the strongest free strategy.

**Canonical sources.** [Zero-query solution](../science/zero.md) and [worked qutrit baseline](bridge.md#the-qutrit-baseline).

### M14 Separating the query directions

**Central question.** Could interference with a bypass improve the one-call optimum?

**Understanding target.** Under a global phase on the Haar draw, forward, adjoint and idle amplitudes acquire frequencies $`1,-1,0`$. Since the target projector has frequency zero, averaging removes the cross terms. Compare the resulting normalized branches.

**Prerequisites.** [M08](#m08-gram-matrices-and-physical-memory), [M11](#m11-the-full-experiment), [M12](#m12-orders-that-must-tie).

**Conceptual connection.** The branch weights are fixed before the call. With more calls, different histories can share a net frequency, so the same reduction would need another argument.

**Canonical sources.** [Phase averaging](../science/finite.md#model-checks-and-minimality).

### M15 A certified qutrit gap

**Central question.** What proves that the two optimal scores differ?

**Understanding target.** For each direction use a feasible output Gram matrix for a lower bound and a positive dual slack for an upper bound. Take the better direction for each target. The weaker upper endpoint lies below the stronger lower endpoint.

**Prerequisites.** [M09](#m09-moments-of-rows-and-columns), [M13](#m13-the-best-guess-with-no-calls), [M14](#m14-separating-the-query-directions).

**Conceptual connection.** The higher score for $`U\bar Ux`$ already occurs at one output. Combining the rational gap with M12 establishes minimality for this pair without limiting memory.

**Canonical sources.** [Certified values](../science/finite.md#certified-values), [certificate replay](../verification/finite.py) and [independent integral](../verification/weingarten.py).

### M16 Pricing one conjugated transfer

**Central question.** How does a legal adjoint deliver a conjugated particle?

**Understanding target.** Use a shared label between a target creation and a source annihilation. The adjoint acts on that label in reversed index order. Track why a batch of $`t`$ particles with $`h`$ already transferred contributes $`(t-h)(h+1)`$ to the squared success numerator.

**Prerequisites.** [M05](#m05-symmetric-occupation-states), [M11](#m11-the-full-experiment), [M15](#m15-a-certified-qutrit-gap).

**Conceptual connection.** The target contributes the enhancement factor $`h+1`$ while the source loses particles. The net probability can fall again. At $`D=t=3`$ the three unamplified probabilities are $`1/5,1/4,1/5`$, including the normalizations of both isometries.

**Canonical sources.** [Transfer circuit](../science/attainment.md#how-to-run-the-transfer) and [two-particle example](bridge.md#an-adjoint-and-a-shared-label).

### M17 Amplification with a fixed budget

**Central question.** What happens if the next transfer is too expensive to make certain?

**Understanding target.** Choose an odd invocation count and attenuate the singular value when necessary to avoid overshoot. Multiply the conditional success probabilities for successive transfers. The factor $`h+1`$ produces a factorial over the batch.

**Prerequisites.** [M16](#m16-pricing-one-conjugated-transfer).

**Conceptual connection.** A failed branch still returns an output, so joint success gives a lower bound on unconditional fidelity. Exact transfer is recovered when the budget covers every rotation.

**Canonical sources.** [Amplification and flags](../science/attainment.md#a-batch-with-a-success-flag).

### M18 Counting runs in a construction

**Central question.** Why does a terminal conjugated run change the query scale?

**Understanding target.** Let $`b`$ count conjugated runs and let $`e`$ indicate an initial direct run in application order. Recover $`a=2b+e`$ by counting transitions. Each new conjugated run needs a source batch and a transfer budget. A final direct run only acts on the finished batch.

**Prerequisites.** [M11](#m11-the-full-experiment), [M17](#m17-amplification-with-a-fixed-budget).

**Conceptual connection.** If the entire prefix batch is unaffordable deterministically, recursively produce it on a success flag. This leads to the achievable term $`Q^a/(kD^{a-1})`$ in the root score for $`k\le D`$.

**Canonical sources.** [Exact schedule](../science/attainment.md#exact-schedule) and [budget induction](../science/attainment.md#budget-and-induction).

### M19 The direct control case

**Central question.** What changes when every letter is direct?

**Understanding target.** For independent devices split a purified history by its original query slots. Some device is used at most $`\lfloor Q/j\rfloor`$ times. On a diagonal phase family the available frequencies bound the contribution of that history.

**Prerequisites.** [M07](#m07-spreading-a-smaller-batch), [M10](#m10-polynomial-spans-and-rank), [M11](#m11-the-full-experiment).

**Conceptual connection.** Direct preparation followed by cloning attains the matching root scale. Keeping the slot count intact will be crucial when returning to one repeated device.

**Canonical sources.** [Direct converse](../science/attainment.md#all-direct-converse-for-independent-devices).

### M20 A hard input for independent letters

**Central question.** How can one test a processor on a specially chosen tuple and bound its Haar mean?

**Understanding target.** Insert fresh changes of basis between independent letters. Averaging over input stabilizers isolates the target line in the full output density. Use one Gaussian block per retained run to obtain a test vector with positive mean squared correlation.

**Prerequisites.** [M04](#m04-an-entire-batch-as-one-event), [M09](#m09-moments-of-rows-and-columns), [M11](#m11-the-full-experiment), [M18](#m18-counting-runs-in-a-construction).

**Conceptual connection.** Conditioning on the rotated tuple keeps the target coefficient equal to the original independent mean. This makes structured test inputs useful for a distributional converse.

**Canonical sources.** [Gaussian construction and twirl](../science/gaussian-setup.md) and [joint test](../science/gaussian.md#analytic-input-and-lower-bound-on-the-test).

### M21 Repeated derivative hits

**Central question.** Why does differentiation of a growing tensor power avoid an uncontrolled factorial?

**Understanding target.** Track the free endpoint labels of a path interval and its weight in the Gaussian degree. A normalized derivative hit costs order $`1/q`$ for padded time $`q`$. With $`h`$ hits, time ordering supplies a volume at most $`q^h/h!`$.

**Prerequisites.** [M09](#m09-moments-of-rows-and-columns), [M20](#m20-a-hard-input-for-independent-letters).

**Conceptual connection.** This keeps the total cost exponential in the number of outputs for fixed word length. A factorial loss would spoil the desired dependence on $`k`$.

**Canonical sources.** [Weighted intervals](../science/intervals.md#repeated-variables-and-growing-weights) and [recursive count](../science/intervals.md#counting-the-recursive-estimates).

### M22 Contractions between copies

**Central question.** Where does symmetry improve the joint upper bound?

**Understanding target.** Expand the squared amplitude with all partial Gaussian matchings. An internal cycle leaves a free label but forces a closing partner. Even open chains join derivatives. Surviving terminal labels pair with a symmetric output space, reducing their dimension cost.

**Prerequisites.** [M05](#m05-symmetric-occupation-states), [M20](#m20-a-hard-input-for-independent-letters), [M21](#m21-repeated-derivative-hits).

**Conceptual connection.** The processor's outputs can be correlated. Accounting for those cross-copy terms yields the independent joint estimate with its crucial factor of $`1/k`$ in the budget term.

**Canonical sources.** [Matchings and labels](../science/gaussian.md#normal-ordering-and-counting) and [terminal pairing](../science/gaussian.md#bounding-a-matching-term).

### M23 Extracting devices without a collision error

**Central question.** How can the same matrix support independent queries in a proof?

**Understanding target.** Restrict different layers to mutually orthogonal input cells and factor fresh Haar blocks into a single Haar matrix. Random unitary interleavings must reproduce the same contraction on every target copy. Vary the subprojection ranks to control scalar weights correlated with the processor.

**Prerequisites.** [M03](#m03-reusing-a-random-device), [M19](#m19-the-direct-control-case), [M22](#m22-contractions-between-copies).

**Conceptual connection.** Discarding paths that meet a reused coordinate could introduce an additive error larger than the entire score. The next step reconstructs all paths together.

**Canonical sources.** [Weighted projections](../science/reuse.md#2-a-weighted-estimate-for-projected-words).

### M24 Reassembling the repeated word

**Central question.** How does one recover the original tensor power exactly?

**Understanding target.** Interpolate the projection moment in reciprocal rank. Its permutation terms reconnect physical paths. A real Gaussian moment counts closed components, and a moved copy contributes a compensating dimension factor in the upper bound.

**Prerequisites.** [M09](#m09-moments-of-rows-and-columns), [M23](#m23-extracting-devices-without-a-collision-error).

**Conceptual connection.** The transfer controls the mean by a maximum of independent scores for fewer outputs, each weighted by a power of $`k/D`$. This restores reuse while preserving the root scale.

**Canonical sources.** [Moment inversion](../science/reuse.md#3-reconstruct-all-copies-in-one-identity), [permutation sum](../science/reuse.md#5-the-permutation-sum) and [Harrow §1.2](https://arxiv.org/pdf/1308.6595v1#page=7).

### M25 The joint hierarchy through dimension

**Central question.** What does the root law actually predict?

**Understanding target.** For $`1\le k\le D`$, combine the free benchmark, flagged construction and repeated-device converse. Locate the point where the budget term overtakes $`k/D`$ and the larger scale where it reaches one. Compare opposite mixed orders at the same budget.

**Prerequisites.** [M07](#m07-spreading-a-smaller-batch), [M18](#m18-counting-runs-in-a-construction), [M19](#m19-the-direct-control-case), [M24](#m24-reassembling-the-repeated-word).

**Conceptual connection.** A length-dependent factor in the root becomes an exponential factor in the batch score. When the root vanishes, the leading logarithm still survives.

**Canonical sources.** [Theorem A](../science/README.md) and [scale comparison](bridge.md#two-orders-one-budget).

### M26 An exponential bound near the crossover

**Central question.** What remains informative when $`k`$ is comparable to $`D`$?

**Understanding target.** Perturb the common Haar matrix by small real rotations indexed by signs. Compare the rank of low-degree sign polynomials with the spectral norm of the actual separated product targets. Bound the expected fraction of exceptional signs.

**Prerequisites.** [M10](#m10-polynomial-spans-and-rank), [M24](#m24-reassembling-the-repeated-word), [M25](#m25-the-joint-hierarchy-through-dimension).

**Conceptual connection.** The root estimate can be constant while the batch score is exponentially small. This argument detects that decay at sufficiently low budgets.

**Canonical sources.** [Sign separation and rank](../science/exponential.md).

### M27 Transporting the residual state

**Central question.** How can a large batch use a classical estimate without multiplying its full error by the copy count?

**Understanding target.** Estimate intermediate reference vectors to accuracy of order $`\sqrt{D/k}`$ for $`k\ge D`$. The expected occupation outside a good reference is of order at most $`D`$. Move those residual modes coherently and control the tail at the occupation cutoff.

**Prerequisites.** [M05](#m05-symmetric-occupation-states), [M16](#m16-pricing-one-conjugated-transfer), [M25](#m25-the-joint-hierarchy-through-dimension).

**Conceptual connection.** Preserving the residual quantum information achieves any fixed accuracy in order $`\sqrt{Dk}`$ calls for fixed word length. The exact preparation requirement has a different cost.

**Canonical sources.** [Reference transport](../science/transport.md) and [exactness test](../science/attainment.md#exact-schedule).

### M28 The last fresh direction

**Central question.** Why does the leading large-batch logarithm lose the run index?

**Understanding target.** Condition on the directions exposed by the first letters. The last new direction is uniform on a residual sphere. Bound its reachable polynomial span and integrate the target spectral bound over the random residual length. Compare with preparing a smaller batch and cloning it.

**Prerequisites.** [M06](#m06-averaging-a-uniform-ray), [M07](#m07-spreading-a-smaller-batch), [M10](#m10-polynomial-spans-and-rank), [M26](#m26-an-exponential-bound-near-the-crossover), [M27](#m27-transporting-the-residual-state).

**Conceptual connection.** For growing $`D`$, $`k/D`$ diverging and $`Q=o(\sqrt{Dk})`$, the two bounds agree in the leading logarithm. At fixed dimension the residual powers still matter.

**Canonical sources.** [Theorem B](../science/README.md) and [conditional exposure](../science/many.md#2-conditional-exposure-of-the-last-unused-input-direction).

### M29 Rare returns and qubit geometry

**Central question.** When can unusually easy draws change the answer?

**Understanding target.** For two letters and $`k\ge D\ge3`$, compare the contribution near the input ray with the regular contribution from typical directions. On qubits use the quaternion square map and sum the local bounds across scales near its singular set.

**Prerequisites.** [M12](#m12-orders-that-must-tie), [M13](#m13-the-best-guess-with-no-calls), [M28](#m28-the-last-fresh-direction).

**Conceptual connection.** The return term changes the power at fixed dimension. For $`D=2`$ a logarithmic enhancement near $`Q`$ of order $`k^{1/4}`$ coexists with exact equality of the two orders.

**Canonical sources.** [Two-letter bounds](../science/many.md#6-two-letters-at-every-query-budget) and [qubit law](../science/qubit.md).

### M30 Which resource distinguishes the orders

**Central question.** How can the finite example, the run hierarchy and the large-batch regime all hold?

**Understanding target.** Specify the dimension, batch size, call menu and precision before comparing tasks. Use the qutrit certificates to establish a strict finite gap, the root law to explain its scaling counterpart and the large-batch estimates to locate where order ceases to control the leading logarithm.

**Prerequisites.** [M15](#m15-a-certified-qutrit-gap), [M25](#m25-the-joint-hierarchy-through-dimension), [M26](#m26-an-exponential-bound-near-the-crossover), [M27](#m27-transporting-the-residual-state), [M28](#m28-the-last-fresh-direction), [M29](#m29-rare-returns-and-qubit-geometry).

**Conceptual connection.** A prescribed column, a channel on arbitrary inputs and a sample of output probabilities ask for different capabilities. For one conjugated column, distinguish a sharp leading cost from the [finer profile](../science/threshold/profile.md) near that cost. Compare the [optimal split](bridge.md#which-mix-makes-the-best-use-of-the-calls) with [classical storage](../science/threshold/classical.md). Calculate [which batch fits overnight](bridge.md#what-is-worth-keeping-overnight) when only the register after the final query is charged. Test the limits of the run index by comparing one conjugated letter with seven at $`k=D`$.

**Canonical sources.** [Sharp joint threshold](../science/threshold/README.md), [length obstruction](../science/threshold/words.md), [general statements](../science/README.md), [scope of verification](../verification/README.md) and [literature comparison](../references/README.md).
