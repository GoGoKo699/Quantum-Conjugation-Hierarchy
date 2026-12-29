# From symmetric states to repeated unitary queries

[Milestone map](README.md) · [Full statements](../science/README.md) · [Verification](../verification/README.md)

## One device, two targets

A two-mode interferometer sends a particle into either arm with equal probability. Is this enough information to prepare its output for a second interferometer? Consider the unitary below, and inject the first basis state $`x=e_0`$.

```math
U=\frac{1}{\sqrt{2}}
\begin{pmatrix}
1&i\\
1&-i
\end{pmatrix}.
```

Apply the rightmost matrix first. Both $`U`$ and its entrywise conjugate $`\bar U`$ send $`x`$ to the same equal superposition. The second operation reveals a difference. Up to separate global phases,

```math
U\bar Ux\ \sim\ \frac{1}{\sqrt{2}}\binom{1}{-i},
\qquad
\bar U Ux\ \sim\ \frac{1}{\sqrt{2}}\binom{1}{i}.
```

Each detector in the original basis records probability $`1/2`$. A phase-sensitive detector projecting onto the first of these two vectors accepts it with certainty and rejects the other with certainty. Their inner product vanishes.

This example fixes one matrix to explain the test. In the optimization, a circuit is chosen **before** a Haar-random matrix is drawn. It may call the same matrix or its adjoint. It must prepare the specified output with no classical description of the matrix. Different targets for a particular draw can still have equal optimal mean scores. In fact the [qubit symmetry](../science/finite.md#model-checks-and-minimality) makes the two tasks equally difficult on average. A qutrit breaks that equality.

## What the joint detector counts

Let $`P_y=yy^\dagger`$ for a unit target $`y`$. The mean fidelity here is the expected probability that the projector $`P_y^{\otimes k}`$ accepts **all** $`k`$ sites. After tracing out private memory, let $`\rho(U)`$ be the entire batch state. The conditional score for a draw is

```math
F(U)=\mathrm{Tr}\!\left(P_y^{\otimes k}\rho(U)\right).
```

Consider two output sites and a unit vector $`z`$ perpendicular to $`y`$. Compare two hypothetical output laws, with $`P_z=zz^\dagger`$.

| Batch state | Each site passes | Both pass |
|---|---:|---:|
| $`((P_y+P_z)/2)^{\otimes 2}`$ | $`1/2`$ | $`1/4`$ |
| $`(P_y^{\otimes 2}+P_z^{\otimes 2})/2`$ | $`1/2`$ | $`1/2`$ |

The second law uses a common random bit. Even a classical correlation defeats any argument that simply multiplies marginal scores. These states illustrate the detector, without assuming an algorithm can prepare them for an unknown draw. The upper bounds must allow arbitrary entanglement as well.

## The educational source

Use **Aram W. Harrow, [The Church of the Symmetric Subspace](https://arxiv.org/abs/1308.6595v1)**, arXiv:1308.6595v1, 29 August 2013. This review develops the part common to the detector, the copying benchmark and the proof of the joint bound. The following page links target the [versioned PDF](https://arxiv.org/pdf/1308.6595v1).

| Read | Carry into the project |
|---|---|
| [§1, pp. 2–5](https://arxiv.org/pdf/1308.6595v1#page=2), especially Theorem 3 | Group strings by occupation counts. Product powers span the symmetric subspace. |
| [§1, Proposition 6, Eq. (7) and the following Gaussian calculation, pp. 5–6](https://arxiv.org/pdf/1308.6595v1#page=5) | Average uniform complex directions and separate the Gaussian radius from its direction. |
| [§§1.1–1.2, pp. 6–7](https://arxiv.org/pdf/1308.6595v1#page=6) | Distinguish a vector space from the operators acting on it. Compare the allowed pairings for real and complex Gaussian moments. |
| [§2.1, p. 8](https://arxiv.org/pdf/1308.6595v1#page=8) | Read the overlap of two product powers as a joint success probability in a measure-and-prepare strategy. |
| [§2.2, Eq. (24), pp. 8–9](https://arxiv.org/pdf/1308.6595v1#page=9) | Follow the symmetric cloning channel from a known number of input copies to a larger output batch. |

### Translating notation and assumptions

| In the review | Here |
|---|---|
| $`d`$, the one-particle dimension | $`D`$. A lowercase $`d`$ in the Gaussian proof denotes a smaller block size. |
| $`\phi`$ as a pure-state density | $`P_y`$ for the target ray. The ket or column $`y`$ denotes a vector. |
| $`\vee^n\mathbb C^d`$ and $`P_{\mathrm{sym}}^{d,n}`$ | $`\mathrm{Sym}^n(\mathbb C^D)`$ and its projector $`\Pi_n`$. |
| $`d[n]`$ | $`d_n=\binom{D+n-1}{n}`$, the sector dimension. |
| $`n\to n+k`$ in Eq. (24) | $`t\to k`$ here. The number of added registers is $`k-t`$. |
| An available input batch for estimation or copying | A processor with a budget of $`Q`$ calls. Any unknown input batch used by the cloner has to be produced within that budget. |

The review supplies the symmetric-space toolkit. The [literature account](../references/README.md) identifies the primary ingredients. The steps specific to the repeated oracle are developed in the project proofs.

## A benchmark and a better guess

The vector $`y^{\otimes k}`$ is unchanged by any permutation of its sites. For two qutrits the symmetric sector contains three equal-label basis states and three normalized sums of swapped, distinct-label pairs. Its dimension is six, compared with nine ordered states. Grouping longer strings by their occupations gives $`d_k`$.

For a uniform complex ray $`w`$, the average of its product projector is

```math
\mathbb E_w P_w^{\otimes k}=\Pi_k/d_k.
```

This is Harrow's Eq. (7). The average has trace one and is invariant under a common change of basis. The identity also gives a strategy even when the target distribution is unknown. Return $`\Pi_k/d_k`$ and the detector accepts with probability $`1/d_k`$ for **each** unit vector $`y`$.

If $`t`$ exact copies are already available, Werner's cloner acts on their symmetric sector as

```math
\mathcal C_{t,k}(\rho)=
\frac{d_t}{d_k}\,\Pi_k
\left(\rho\otimes I^{\otimes(k-t)}\right)\Pi_k .
```

To check the normalization, trace out $`k-t`$ sites in the moment identity above. Each removed factor has trace one, giving $`\mathrm{Tr}_{k-t}\Pi_k=(d_k/d_t)\Pi_t`$. This makes the map trace preserving on its input sector. Testing its output on $`y^{\otimes k}`$ removes both symmetric projectors, so the score for $`t`$ exact inputs is $`d_t/d_k`$. For a single exact qutrit copied to two sites this gives $`3/6=1/2`$.

### The qutrit baseline

For a repeated two-letter word the ray distribution favors a return to the input. With zero calls a processor can exploit that bias by preparing $`x^{\otimes k}`$. For example, the first component of $`U\bar Ux`$ is $`\sum_i U_{0i}\bar U_{i0}`$. At $`D=3`$ averaging its squared magnitude removes the cross terms by phase invariance. The fourth moment of $`U_{00}`$ contributes $`1/6`$. Conditional on $`p=|U_{00}|^2`$, the remaining row and column directions are independent and uniform in dimension two. Each of the other two terms contributes $`\mathbb E(1-p)^2/4=1/8`$, since $`p`$ has density $`2(1-p)`$.

The total is $`1/6+2/8=5/12`$, already larger than $`1/3`$. For two outputs, the [zero-query binomial formula](../science/zero.md#exact-binomial-formula-and-a-uniform-asymptotic) gives

```math
F^\star(3,2,0)=\frac{1}{6}\frac{1+6+15}{15}=\frac{11}{45}.
```

This exceeds both the uniform score $`1/6`$ and the square of $`5/12`$. Both target copies use the same draw. Proving optimality requires the [ordering of the sector eigenvalues](../science/zero.md#optimizing-over-arbitrary-zero-call-outputs), beyond computing the score of this particular guess.

## From a finite witness to a circuit

Giving the processor one call introduces a choice. With query output and input labels $`i`$ and $`a`$, the forward and adjoint coefficients are respectively $`U_{ia}`$ and $`\bar U_{ai}`$. A scalar replacement $`U\mapsto e^{i\theta}U`$ changes the two coefficients by opposite phases. The target projector is invariant. Integrating over $`\theta`$ removes the interference between the two query directions and a possible bypass. For one query, optimizing the branches separately therefore suffices.

A branch may retain a private vector for each combination of query indices and output label. Their matrix of inner products $`X`$ must be positive, and summing over the output label must preserve the input inner products. Conversely, an isometry realizes any such family. The Haar integral supplies a matrix $`R`$ for the score $`\mathrm{Tr}(RX)`$. A feasible $`X`$ certifies a lower bound, while a dual matrix dominating $`R`$ after extension by the output identity certifies an upper bound.

For a qutrit with one output, the [one-query bounds](../science/finite.md#certified-values) put the first target's optimum above $`0.50570765`$ and the second below $`0.50104168`$. Even the better direction for the second task loses. Together with the no-call and qubit symmetries, this gives the smallest mixed-order separation. The [verification guide](../verification/README.md) explains how to check the certificates without running an optimizer.

## An adjoint and a shared label

Now ask how a physical circuit can produce $`\bar Uv`$ from several exact copies of an unknown vector $`v`$. Label the source modes by $`i`$ and the target modes by $`r`$. A source annihilation $`a_i`$ removes one particle from mode $`i`$ with coefficient $`\sqrt{n_i}`$, while $`b_r^\dagger`$ adds one to target mode $`r`$ with coefficient $`\sqrt{m_r+1}`$. These are operations on symmetric occupation labels. No assumption about a physical bosonic platform is needed.

Create a target particle along with a label $`r`$, apply $`U^\dagger`$ to the label, then consume label $`i`$ by removing a source particle. The resulting unnormalized operator is

```math
L=\sum_{i,r}(U^\dagger)_{ir}b_r^\dagger a_i
 =\sum_{i,r}\bar U_{ri}b_r^\dagger a_i .
```

The order of the known maps is decisive. The target index was created first, so the matrix element of the adjoint appears with exactly the indices needed for conjugation. Acting on $`t-h`$ source copies of $`v`$ and $`h`$ target copies of $`\bar Uv`$ contributes $`\sqrt{t-h}`$ from removal and $`\sqrt{h+1}`$ from addition. After normalizing the two known label maps to isometries, the [transfer probability](../science/attainment.md#exact-transfer-and-the-zero-error-distinction) becomes

```math
s_h^2=\frac{(t-h)(h+1)}{(D+t-h-1)(D+h)}.
```

**A circuit with two qutrit outputs.** Take $`v=Ux`$, $`D=3`$ and $`t=k=2`$. Prepare two input copies with two forward calls. Try one adjoint call for each transfer, stopping on failure. Both squared singular values are $`1/6`$. The probability of preparing both target copies on the success branch is $`1/36`$. This probability is independent of the draw, so returning $`x^{\otimes 2}`$ on failure gives unconditional Haar score

```math
\frac{1}{36}+\frac{35}{36}\cdot\frac{11}{45}
=\frac{43}{162}.
```

The longest branch costs four calls. The [ordered-basis check](../verification/batch.py) independently tests the transfer factors. This intentionally simple circuit scores below even the best single call. The bottleneck is the small flagged amplitude.

To obtain exact output, attenuate each $`1/\sqrt{6}`$ to $`\sin(\pi/10)`$ with a known flag. A pair of reflections about the transported input space and the success space increases the success angle by twice its initial value. Two such rounds reach $`5\pi/10=\pi/2`$. Each transfer now uses five invocations, counting the inverses inside the reflections. The whole circuit costs $`2+2\cdot5=12`$ queries. This is a sufficient budget in the ideal known-gate model, with no optimality claim about the number twelve.

## Two orders, one budget

In the first order $`U\bar Ux`$, a source batch of $`x`$ is free. In $`\bar U Ux`$, the staged algorithm first prepares a batch of $`Ux`$. The [batch schedule](../science/attainment.md#budget-and-induction) prices those roles differently. For words with a conjugate letter and $`1\le k\le D`$, count sign runs in application order and add one when the final applied letter is conjugated. The resulting index $`a`$ enters the achievable contribution $`Q^a/(kD^{a-1})`$ to the root score.

Take $`k\to\infty`$, $`k=o(D)`$ and $`Q=\lfloor C\sqrt{kD}\rfloor`$ with any fixed $`C\gt 2`$. The [sharp threshold](../science/threshold/README.md) allows exact preparation of the first order for sufficiently large $`D`$. The final direct calls cost just $`k=o(\sqrt{kD})`$. For the second order $`a=3`$. Ignoring integer rounding at the level of scaling, its contribution is

```math
\frac{(C\sqrt{kD})^3}{kD^2}=C^3\sqrt{k/D}.
```

As $`k/D`$ tends to zero, this exceeds the baseline order $`k/D`$ but still tends to zero. The [matching upper bound](../science/README.md) gives $`-\log F^\star=(k/2)\log(D/k)+O_C(k)`$ for the second order. Multiplicative constants on the root become additive terms of order $`k`$ in the logarithm. For the second order the optimal constant at its own scale $`(kD^2)^{1/3}`$ remains open.

### Why taking the root can hide the answer

Take a single conjugated column. At $`Q/\sqrt{Dk}\to1`$ the optimal joint score is $`(e^{3/4}/4+o(1))^k`$ in the same sparse regime. The base is about 0.529. At ratio 2 the limiting root is one, even though the joint score can still tend to zero. To see what the root misses, consider $`k=o(D^{2/3})`$ and round $`2\sqrt{Dk}`$ to the nearest query. The [limiting score](../science/threshold/profile.md) at this particular budget is at least 0.6485748. A ratio alone cannot specify that budget to within $`o(\sqrt D)`$ calls.

The [harmonic algorithm](../science/threshold/harmonics.md) also explains why the original states can be kept. Before discarding anything the processor has overlap $`\sqrt w`$ with the entire direct and conjugate product, where $`w`$ is the retained weight. Testing both halves therefore gives probability $`w`$. Keeping fewer registers can only improve the score.

### Which mix makes the best use of the calls?

Give a direct and a conjugate copy equal value. With about $`2D`$ calls, try $`m`$ direct and $`n`$ conjugate copies in the middle branch of the [unequal-batch law](../science/threshold/unequal.md). Put $`z=(m-n)/D`$. At the leading boundary, $`z^2+4n/D=4`$, so

```math
\frac{m+n}{D}=z+2-\frac{z^2}{2}=\frac52-\frac{(z-1)^2}{2}.
```

Both endpoints $`z=0,2`$ give two outputs per dimension. At $`z=1`$ we gain half an output per dimension. The best mix is three conjugates for seven direct copies. The [circuit](../science/threshold/unbalanced.md) uses more forward calls than adjoints within each block, so the direct excess grows while the same block moves amplitude toward the conjugated target.

If the device is available today and the output is needed tomorrow, it matters what can be stored overnight. For $`k`$ outputs, keeping only an estimate of the ray gives [limiting score](../science/threshold/classical.md) $`1/e`$ at $`Q\sim D\sqrt{k}`$ when $`D,k`$ grow. The surprising part of the converse is that any classical record has the same ceiling, even if the decoder prepares all outputs jointly.

### What is worth keeping overnight?

Suppose $`k/D\to\infty`$ with $`D\to\infty`$ and $`Q\sim2.5\sqrt{Dk}`$. Keep one qubit per dimension plus the classical record. Ask first for all direct copies, then for half of each kind.

The [memory formula](../science/threshold/memory.md#1-the-memory-law) uses the entropy $`g(z)`$ of a thermal mode of mean occupation $`z`$. For all direct copies substitute $`x=3/4`$ and $`y=5/4`$. The occupations are $`1/4`$ and zero. For half of each substitute $`x=y=\sqrt{17}/4`$. The two occupations are equal.

```math
g(1/4)\simeq0.902410,\qquad
2g\left(\frac{5-\sqrt{17}}{2\sqrt{17}}\right)\simeq1.010237.
```

The same memory gives limiting success one in the first task and zero in the second. Measuring spare copies of opposite orientations together helps estimate the ray. Saving fluctuations of both orientations also takes space. Try $`Q\sim2.01\sqrt{Dk}`$ and $`1.7`$ qubits per dimension. The [ordering reverses](../science/threshold/memory.md#which-split-costs-more).

### Why the converse needs more than cloning

A general processor can interleave all calls and correlate failures. To rule out an improvement one needs three steps beyond the symmetric-space identities.

1. **Test every output together.** For independent devices the [Gaussian test](../science/gaussian.md) controls a full power of the test vector. The terminal contraction pays for a symmetric basis, while [repeated derivative hits](../science/intervals.md) require a separate time-ordering estimate.
2. **Recover the actual draw.** The [reuse argument](../science/reuse.md) inserts orthogonal subspaces in different layers and reconstructs the whole tensor power by interpolation. Its real Gaussian moment counts the ways paths can close. The actual device remains complex. An additive error of order $`1/D`$ could exceed the entire desired score.
3. **Change estimates as the batch grows.** When $`k`$ approaches $`D`$, the [sign argument](../science/exponential.md) detects exponential decay invisible to constant bounds on a root. For $`k\ge D`$, [transport near estimated directions](../science/transport.md) gives a construction, while the [residual sphere and its spectrum](../science/many.md) give an upper bound. The [qubit square map](../science/qubit.md) needs its own local calculation.

The [milestones](README.md) locate the dependencies of these steps. The [scientific account](../science/README.md) specifies where each comparison is uniform and which constants may depend on the word length.
