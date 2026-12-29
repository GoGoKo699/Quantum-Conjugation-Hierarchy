# Joint fidelity of a word in one Haar unitary and its conjugate

The two vectors $`U\bar Ux`$ and $`\bar U Ux`$ are complex conjugates for a real input $`x`$. They look identical to any measurement with real effects. Their preparation costs differ because a processor can query $`U`$ and $`U^\dagger`$, while producing $`\bar U`$ on an unknown intermediate vector requires an additional operation. The key question is how much that operation costs when every letter and every output depends on one device.

## Reading paths

| Question | Route |
|---|---|
| How many calls buy a given joint fidelity for a conjugated column or both batches? | [Sharp threshold and proof map](threshold/README.md) |
| How should a query budget be divided between direct and conjugate copies? | [Unequal-batch theorem and optimal split](threshold/unequal.md) |
| What survives when only a classical record reaches the decoder? | [The exact limiting fidelity](threshold/classical.md) |
| How much quantum data must survive the last query? | [Memory threshold and the change of ordering](threshold/memory.md) |
| When is run count insufficient? | [Word length and the same-index counterexample](threshold/words.md) |
| Can a single query already reveal the difference in preparation quality? | [Qutrit certificates and the finite optimization](finite.md), then [the zero-call benchmark](zero.md) |
| How can the processor prepare a whole batch? | [Transfer, amplification and query allocation](attainment.md) |
| What prevents a better adaptive strategy? | [Independent inputs](gaussian-setup.md) → [derivative bounds](intervals.md) → [joint test](gaussian.md) → [one repeated draw](reuse.md) |
| What happens as the batch approaches the dimension? | [Exponential converse](exponential.md) |
| What changes for very many copies? | [Reference transport](transport.md) → [large-batch estimates](many.md) → [exceptional qubit scaling](qubit.md) |

**Notation.** A bare minus sign in a word means entrywise conjugation. The dagger denotes an adjoint query. Write $`P_z=|z\rangle\langle z|`$ for a unit vector, and $`d_m=\binom{D+m-1}{m}`$ for the dimension of the symmetric $`m`$-particle space. The expression $`F^\star`$ suppresses the choice of word. Equation numbers are local to each page, except that the three pages of Theorem 6 share one sequence.

## 1. Up to the dimension

Fix a real basis vector $`x`$, dimension $`D\ge2`$ and positive copy count $`k`$. Draw one unknown $`U`$ from Haar measure on $`\mathrm U(D)`$ and reuse that matrix in every call. One query is a forward or adjoint use, optionally controlled. The query direction may be chosen classically from previous outcomes. Each call can coherently bypass the oracle. The processor is fixed before the draw. Adaptivity, arbitrary exact known gates and unlimited private memory are allowed. The query budget $`Q`$ is worst-case over branches. All outcomes count, including failures. The processor has neither a conjugate port nor a classical description of $`U`$.

Write a fixed nonempty word in **application order**, $`U^+=U`$, $`U^-=\bar U`$, where the bar is entrywise conjugation. Set

```math
y=U^{\sigma_j}\cdots U^{\sigma_1}x,\qquad
F^\star(D,k,Q)=\sup_{\mathcal A}\mathbb E_U
  \langle y^{\otimes k}|\rho_{\mathcal A}(U)|y^{\otimes k}\rangle .
```

Here $`\rho_{\mathcal A}`$ is the physical output on all $`k`$ sites after discarding work. Write $`R`$ for the number of maximal runs of equal signs and

```math
a=R+\mathbf1_{\{\sigma_j=-\}} .
```

The symbols $`\asymp_j`$ and $`\Theta_j`$ permit positive multiplicative constants depending only on the fixed length. Logarithms are natural unless specified. All claims use the [same query model](../README.md).

### Sharp results for a conjugated column

For $`y=\bar Ux`$ the [sharp threshold](threshold/README.md) is $`2\sqrt{Dk}`$ to leading order for every fixed desired joint fidelity in $`(0,1)`$ when both $`D,k\to\infty`$. No condition on $`k/D`$ is needed. The result holds pointwise after randomization and extends to the joint output $`(Ux)^{\otimes k}\otimes(\bar Ux)^{\otimes k}`$. The [ordered derivative bound](threshold/derivatives.md) and the [harmonic algorithm](threshold/harmonics.md) establish necessity and sufficiency.

For $`m`$ direct and $`n`$ conjugate copies, [Theorem 4](threshold/unequal.md) identifies the cost through the minimum of $`(m-b)_+^2+4Db`$ over auxiliary conjugate counts $`b\ge n`$. The square root is the leading query budget in its stated growing regimes. The optimum can require producing surplus outputs. [Theorem 5](threshold/classical.md) gives the different law when the decoder receives only a classical record. At fixed fidelity its cost depends only on $`m+n`$ to leading order as $`D,m+n\to\infty`$.

At $`k=m+n`$ with $`k/D\to\infty`$, [Theorem 6](threshold/memory.md) charges the quantum data kept after the last query. The naive strategy saves the entire symmetric output. A better one jointly measures spare direct and conjugate copies, then stores fluctuations around the estimated ray. The [lower bound](threshold/memory-converse.md) allows adaptive strategies that never generate spare copies.

The sparse rate, fixed-count limit and critical profile require different quantifiers. The [theorem statements](threshold/README.md) give them together. For a fixed direct suffix $`U^s\bar Ux`$, appending or undoing it costs $`sk`$. This preserves the leading threshold and exponential rate for $`k=o(D)`$, but transfers the critical profile only for $`k=o(\sqrt D)`$.

### General words up to the dimension

**Theorem A.** For a word containing a minus, uniformly over integers $`1\le k\le D`$ and $`Q\ge0`$,

```math
\boxed{\displaystyle
(F^\star)^{1/k}\asymp_j
\min\left\{1,\frac{k}{D}+\frac{Q^a}{kD^{a-1}}\right\}.
}\qquad\text{(1)}
```

The constants depend only on fixed word length. Both bounds concern joint overlap. The algorithms for the lower estimate work for every individual unitary. Consequently the same order holds for the optimal worst-device guarantee on this range.

For an all-direct word let $`t=\min(k,\lfloor Q/j\rfloor)`$. Then

```math
\boxed{\displaystyle
(F^\star)^{1/k}\asymp_j (k/D)^{1-t/k}.
}\qquad\text{(2)}
```

At $`t=k`$ the optimum is exactly one. Before this point a matching construction uses exact copies followed by symmetric cloning.

**Meaning of sharpness.** For each fixed $`k`$, (1) determines the order of $`F^\star`$ itself with constants depending on $`j,k`$. For growing $`k`$, raising the two sides to the $`k`$th power leaves a factor exponential in $`k`$. When the right-hand side vanishes, the leading logarithm has relative error $`o(1)`$. Equation (1) alone does not identify the transition. Even at $`k=D`$ the [length obstruction](threshold/words.md) separates two words of equal index at the same budget.

For fixed $`k`$ and any word with a minus one may write the simpler equivalent

```math
F^\star=\Theta_{j,k}\left[
\left(\min\left\{1,D^{-1}+Q^a/D^{a-1}\right\}\right)^k
\right].
```

There is no assumption of independent trials. For example, a shared success flag can give a whole batch a score equal to the single-site score. A product bound requires a separate argument.

### Batches much smaller than the dimension

Assume $`k=o(D)`$. For $`a\ge1`$, define

```math
Q_0=(k^2D^{a-2})^{1/a}\quad(a\ge2),\qquad
G_a=(kD^{a-1})^{1/a}.
```

| Query range for $`a\ge 2`$ | Joint behavior, to the precision of (1) |
|---|---|
| $`Q\lesssim Q_0`$ | The $`k`$th root remains of order $`k/D`$. The symmetric mixed state achieves this without queries. |
| $`Q_0\ll Q\ll G_a`$ | $`-\log F^\star=ak\log(G_a/Q)+O_j(k)`$. |
| $`Q\ge C_j G_a`$ | The deterministic batch construction prepares all $`k`$ copies exactly with arbitrary exact known gates. |

The [sparse construction](threshold/sparse.md) gives explicit sufficient leading constants when $`k`$ diverges. In particular any fixed $`c\gt 2`$ suffices at $`Q\sim cG_2`$ for $`U\bar Ux`$. For $`\bar U Ux`$ any fixed $`c\gt 3`$ suffices at $`Q\sim cG_3`$. Only the first of these constants has a matching converse.

For a pair of words obtained by flipping every sign, let $`a`$ be the smaller index. At a sufficiently large fixed multiple of $`G_a`$ the easier batch is exact, and

```math
-\log F^\star_{\mathrm{harder}}=\frac{k}{a}\log(D/k)+O_{j,C}(k).
```

This follows by inserting the budget into the law for index $`a+1`$. This statement also covers $`a=1`$, using $`jk`$ direct calls on the easy side.

For $`k`$ comparable to $`D`$ the [exponential converse](exponential.md) is informative in addition to (1). For sufficiently small fixed $`c_j\gt 0`$ and $`Q\le c_{j}G_a`$, with $`a\ge2`$ and $`1\le k\le D`$, the two estimates together give

```math
-\log F^\star\asymp_j k\log\left(1+\frac{1}{k/D+Q^a/(kD^{a-1})}\right)
```

as $`D\to\infty`$. Indeed for small $`k/D`$ and small $`c_j`$, (1) gives both sides. For $`k/D`$ bounded below by a fixed word-dependent constant, choose $`c_j`$ small enough for the exponential bound at order $`k`$.

## 2. At or above the dimension

**Theorem B.** Set $`H=(D+Q)^2/(Dk)`$. For every fixed word, $`k\ge D\ge2j`$, positive constants depending only on $`j`$ give

```math
\min\{1/2,(c_j H)^{D-1}\}
\le F^\star
\le \min\{1,(C_j H)^s\},
```

where $`s=D-1`$ at $`j=1`$ and one can take $`s=D-2j+5/2`$ at $`j\ge2`$. Some words admit a larger exponent. Whenever $`D\to\infty`$, $`k/D\to\infty`$ and $`Q=o(\sqrt{Dk})`$ this pins down the leading logarithm,

```math
\boxed{\displaystyle
-\log F^\star=(1+o(1))D\log\frac{Dk}{(D+Q)^2}.
}\qquad\text{(3)}
```

There is no upper restriction on the growth of $`k`$. For $`Q\le c\sqrt{Dk}`$ with a sufficiently small absolute $`c`$, the combination with the [exponential bound](exponential.md) gives

```math
-\log F^\star\asymp_j D\log(1+1/H).
```

At $`Q`$ a sufficiently large constant multiple of $`\sqrt{Dk}`$, any fixed overlap strictly below one is achievable. Exactness for every draw, including the equivalent demand of zero Haar-mean error, costs $`\Theta(jk)`$ when $`k\ge D`$.

**Two letters have an additional term.** For each of the four two-letter words, $`D\ge3`$, $`k\ge D`$ and every $`Q`$,

```math
\begin{aligned}
&J=\min\{1,H^{D-1}+(D/k)^{D-3/2}\},\\
&c^D J\le F^\star\le C^D J.
\end{aligned}\qquad\text{(4)}
```

The second term reflects draws where the target returns unusually close to the prescribed input. It rules out a uniform pure power $`H^{D-1}`$ with a dimension-only prefactor. At fixed $`D`$ this is a two-sided order bound uniform in $`k,Q`$. At growing $`D`$ the factors $`c^D,C^D`$ matter. The precise power for arbitrarily large $`k`$ at fixed dimension and general longer words is left open.

**Qubits.** For every two-letter word at $`D=2`$, $`k\ge1`$ and $`Q\ge0`$, set $`t=\min(1,(Q+1)/\sqrt k)`$. Then

```math
F^\star(2,k,Q)\asymp k^{-1/2}+t^2\log(e/t).
```

At $`Q\asymp k^{1/4}`$ this exceeds the order of the best zero-query guess by a factor of order $`\log k`$. The proof localizes the oracle on the three-sphere and resolves the singularity of the square map.

## 3. Finite instances

The [one-query certificates and full finite formulation](finite.md) establish the qutrit separation, qubit equivalence and a semidefinite program for arbitrary finite budgets. The [zero-query optimum](zero.md) has a simpler form for all four two-letter words. Set $`d_k=\binom{D+k-1}{k}`$ and $`X\sim\mathrm{Bin}(2k+D-1,1/2)`$. The unique optimal density is $`P_x^{\otimes k}`$, and

```math
d_k F^\star(D,k,0)=\frac{\Pr(X\le k)}{\Pr(X=k)}
\asymp \min(1+k/D,\sqrt{D+k}).
```

Thus the improvement over the symmetric mixed guess changes scale around $`k=D^2`$. For fixed $`D`$ the optimum is asymptotic to $`\tfrac{\sqrt{\pi}}{2}\Gamma(D)k^{-D+3/2}`$.

## 4. Why the joint bound works

The following four steps connect the separate proofs.

### A joint test for independent devices

Use the [Gaussian setup](gaussian-setup.md), [interval estimates](intervals.md) and [joint test](gaussian.md). Keep one independent Gaussian matrix per sign run. The stabilizer average on independent Haar inputs gives an operator inequality for the twirled joint state on every hard tuple,

```math
\widetilde\rho\succeq\bar F P_y^{\otimes k}.
```

Here $`\bar F`$ is the original independent Haar mean joint fidelity. The phase on the orthogonal complement of the input kills cross terms with the target line. Test this inequality against $`Y^{\otimes k}`$, where $`Y`$ is the unnormalized Gaussian path vector. Its correlation with the ideal state is bounded below to the $`k`$th power by Jensen.

The upper estimate expands the squared partial amplitude and keeps every partial contraction. Splitting the Gaussian variables by the pattern of creation operators makes the opposite derivative orientations commute. Consecutive contractions between paths form open chains and cycles. Every cycle leaves one free dimension sum but removes one choice of partner. Ordered integration of derivative hits cancels the factorial cost of repeated variables. Finally, contracting $`t`$ surviving terminal labels into symmetric outputs costs at most $`\sqrt{\binom{d+t-1}{t}}`$. This is where the factor of $`k`$ in the denominator of (1) enters. The shared output state is never replaced by a product of its marginals.

### An exact transfer to repeated Haar inputs

An additive $`O(1/D)`$ collision error can exceed the entire joint fidelity. The [repeated-device proof](reuse.md) inserts random orthogonal subspace projectors at all $`jk`$ positions and reconstructs the whole power by interpolating in the reciprocal subspace rank. In the resulting sum, tensor permutations reconnect the paths. An auxiliary real Gaussian matrix counts the closed components by its ordinary Wick expansion. A second rank interpolation lets one bound scalar factors that may be correlated with the algorithm.

The resulting inequality, for $`u=k/D`$ sufficiently small, is

```math
F^\star_{\mathrm{rep}}(D,k,Q)
\le C_j^k\max_{0\le t\le k} u^t B_{k-t},
```

where $`B_m`$ bounds the independent joint fidelity in dimensions comparable to $`D`$ with at most $`2jQ`$ calls, with $`B_0=1`$. For the direct case an expansion by original query slots preserves the count $`\lfloor Q/j\rfloor`$ on a least-used device. This gives (1) and (2). The remaining range $`k\gtrsim_j D`$ uses the trivial upper bound one and the matching symmetric benchmark at the stated root scale.

### Achieving the joint probability

In [the batch construction and direct converse](attainment.md), if $`h`$ particles have already been transferred from a symmetric batch of $`t`$ source copies, the next exact transfer has squared singular value

```math
\frac{(t-h)(h+1)}{(D+t-h-1)(D+h)}.
```

Use a budgeted odd number of coherent invocations at each stage. If even one deterministic batch of $`k`$ prefix copies is too expensive, prepare that entire prefix batch on a success flag by recursion. Multiply the conditional success probabilities, returning a default on every failed branch. The factors $`h+1`$ supply a factorial essential to the resulting order. Symmetric cloning or a uniform guess covers small budgets. The procedure succeeds jointly and includes every failure in the score.

### More copies than dimensions

The [large-batch estimates](many.md) use [coherent transport](transport.md) and a rank bound. For qubits see [the local calculation](qubit.md). Condition on the first $`j-1`$ target directions exposed by a common Haar matrix. A remaining uniform direction parametrizes the final target. The span of a purified processor on that direction has bounded polynomial dimension after clearing a scalar denominator. Compare that rank with the spectrum of the actual product targets and integrate inverse moments of the residual length. This keeps the bound useful even for extremely large $`k`$. For two letters a separate local expansion near the return direction proves (4). In the opposite direction, prepare a batch of size of order $`Q^2/D`$ when affordable, then apply the symmetric cloner. This is sufficient for (3).

## 5. Interpretation and scope

Suppose the verifier measures the projector onto the desired state at every site and accepts only if every site passes. Without knowing the device, a processor can correlate its failures. For example, a mixture of the perfect product with probability $`p`$ and an orthogonal product with probability $`1-p`$ has both single-site and joint fidelity $`p`$. This example describes the score and presupposes access to the perfect component. It explains why the joint test needs its own proof.

For the mixed pair the difference is the state available **before** the conjugated run. In the easier order the source is a known basis state, so additional source particles cost no queries. In the harder order each source particle is itself an oracle output. For one requested copy, producing $`t`$ such particles and transferring one costs $`O(t+D/\sqrt t)`$ calls for $`1\le t\le D`$. Balancing those terms gives $`t`$ of order $`D^{2/3}`$. The converse shows that allowing arbitrary adaptive circuits cannot improve this exponent. At high copy count the cost of resolving the remaining unknown directions instead determines the leading logarithm.

For a single conjugated run one may always append direct letters at the cost of one call per letter per output. This accounts for the last-letter convention in the index. Exact preparation throughout means exact known gates are available, and the comparison uses the same draw as the verifier.

The [critical profile](threshold/profile.md) gives a variational answer for the conjugated column when $`k=o(D^{2/3})`$ diverges. The general [unequal-batch critical window](threshold/unequal.md), the [fixed-conjugate interior curve](threshold/fixed.md), the finer transition at larger batch sizes and the best leading constant for $`\bar U Ux`$ remain open. So does a uniform multiplicative estimate for the unrooted fidelity of general words throughout the growing-copy range. The finite program specifies the exact value variationally and may be very large. The fixed-length results do not cover growing word lengths, elementary gate cost, limits on peak workspace or implementation on arbitrary external input.

[Prior work and bibliography](../references/README.md) · [Reproduce the checks](../verification/README.md) · [Learning map](../learning/README.md)
