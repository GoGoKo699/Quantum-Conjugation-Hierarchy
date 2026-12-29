# Verifying the joint fidelity bounds

The [one-query separation](../science/finite.md) has a finite certificate. Every entry of its two moment calculations must agree exactly. The tests of the [general laws](../science/README.md) check individual mathematical steps in small instances. The proofs supply the uniform bounds in dimension and copy count.

## Run the suite

Use Python 3.10 or newer from the repository root. Choose one command. The full run includes the standard-library checks.

```sh
# Exact arithmetic and rigorous enclosures. No installation needed.
python3 -B verification/run.py

# Full suite, including numerical tests. Requires NumPy.
python3 -B verification/run.py --full
```

The [runner](run.py) starts each check in a separate process, limits BLAS threading, and stops on the first failure. It prints `All checks passed.` only after all selected checks pass. The full run fails if NumPy is unavailable. Both runs work offline. The numerical tests use fixed seeds. The reference environment uses Python 3.12.16 and NumPy 2.3.5. To reproduce one check, run the corresponding file directly with `python3 -B` and assertions enabled.

### Standard-library checks

| Script | Expected result | Mathematical question |
|---|---|---|
| [finite.py](finite.py) | 6 zero-query maximum-eigenvalue checks, 12 directional certificates, 2 strict qutrit gaps | Can any processor beat the proposed interval? |
| [weingarten.py](weingarten.py) | 30,184 entries agree exactly | Does a second derivation of the Haar moments give the same objective? |
| [batch.py](batch.py) | 15 qutrit transfers | Does insertion into ordered registers reproduce the symmetric transfer formula? |
| [gaussian.py](gaussian.py) | 119,743 matching lists, 5 repeated-mode cases, 255 batches and 22,200 stages | Do partial contractions, cycle counts and amplification factors survive finite tests? |
| [transfer.py](transfer.py) | 8,736 signed permutation cases and 4 rational projector inversions | Does the reconstruction for one repeated device recover the identity? |
| [zero.py](zero.py) | 208 spectra, 16,400 binomial cases and 8 crossover enclosures | Do the formulas for the best fixed guess agree? |
| [threshold.py](threshold.py) | 205 Jacobi distributions, 48 radial spectra, 1,512 reflection transfers and $`G(0)\gt 0.6485748`$ | Does the paired construction have the predicted mass, and what is certified at the center? |
| [branching.py](branching.py) | 104,328 branching blocks, 33,944 signs tested in spectral coordinates | Are both query directions, missing rows and the critical cancellation consistent? |
| [sharing.py](sharing.py) | 23,006 append transitions, 5,515 minima, 17 budgets, 60 Jacobi truncations | Do the signed append laws, auxiliary counts, optimal split and moment cutoff hold exactly? |
| [memory.py](memory.py) | 1 crossing bracket, 3 rate intervals at $`C=2.10`$, 2 opposite rate orderings and 2 one-qubit coefficients | Which splits fit the same memory budget? |

### Additional checks in the full run

| Script | Expected result | Mathematical question |
|---|---|---|
| [flow.py](flow.py) | 120 tilted steps, 1,329 packet rotations and 13 integrals | Are outgoing masses available and angular budgets respected at support boundaries? |
| [harmonics.py](harmonics.py) | 9 paired outputs and 30 sparse circuits | Does the physical encoding, query sequence and decoding work on complex amplitudes? |
| [derivatives.py](derivatives.py) | 108 shear tests, 68 mixed tensors, 20,432 weighted norms, 223 histories and 170 word tests | Do derivatives obey the degree cutoff, and do merging histories remain orthogonal? |
| [window.py](window.py) | 176 direct and 168 dual blocks, with 88 tests of the column identity | Do tensor coordinates give the same progress increments and signs as the proof? |
| [unbalanced.py](unbalanced.py) | 24 gradient tests, 6 traceless-tensor circuits, 2 packet translations and a two-level counterexample | Do the regularized bound and unequal forward and adjoint blocks survive independent coordinate tests? |
| [records.py](records.py) | 24 cap tests, 45 purity tests and 12 packet moments | Does the posterior bound include entangled decoders and does the measurement retain the last recurrence edge? |
| [memory_operators.py](memory_operators.py) | 144 localized energy tests, 108 negative controls, 64 block comparisons, 28 occupation tests and 765 Gaussian tests | Do the mixed derivative, phase cost and volume estimates agree with finite calculations? |

## Read the one-query certificates

Read the signs in **application order**. The word `-+` gives $`U\bar Ux`$ and `+-` gives $`\bar U Ux`$. For one Haar qutrit unitary, the optimum over both query directions lies in the indicated intervals.

| Outputs | `-+` | `+-` | Certified lower bound on the difference |
|---|---:|---:|---:|
| 1 | [0.505707660, 0.505707664] | [0.501041674, 0.501041678] | greater than 0.00466598 |
| 2 | [0.311290227, 0.311290237] | [0.308996740, 0.308996749] | greater than 0.00229347 |

For example, with one output the first lower endpoint exceeds the second upper endpoint by 0.004665982. The verifier subtracts exact rational objectives before rounding. The maximizing direction is forward for `-+` and adjoint for `+-`. At zero queries the corresponding optima coincide, at $`5/12`$ for one output and $`11/45`$ for two.

**Feasibility.** Each entry in `SEEDS` gives five integers. The [reconstruction](../science/finite.md) produces rational primal and dual matrices from these and the Haar moment. The verifier checks dimensions, symmetry, partial traces, normalization, positivity and both objective values on all ordered output coordinates. Fraction-free elimination after clearing denominators resolves even small pivots without a numerical tolerance. A feasible lower witness demonstrates attainability. A feasible upper witness bounds every processor allowed by the Gram representation, including complex strategies with private work.

**Independent integration.** The first computation conditions on rows and integrates the last occupied row in its orthogonal complement. The second independently expands the conjugated query times the actual target and sums permutation matchings. The permutation Gram matrix can be singular. All four Moore–Penrose identities are checked on the full space. The programs share the prescribed target, output indexing and definition of the score. The [one-call reduction](../science/finite.md) separately explains why averaging the global phase removes interference with the bypass and between the two directions. It also proves qubit equivalence at every budget.

## Check the construction and the converse

**Moving one particle.** In [the construction](../science/attainment.md), $`n`$ particles remain at the source and $`h`$ have reached the target. For $`D=3`$ the predicted squared singular value is

```math
s_h^2=\frac{n(h+1)}{(n+2)(h+3)}.
```

The ordered calculation in [batch.py](batch.py) takes a complex, nonsymmetric qutrit unitary $`U=N/9`$ and a source proportional to $`(1,1+i,2)`$. It inserts each possible label at each possible position in the source or target product, applies the adjoint on the label and divides the squared overlap by the two computed embedding norms. The calculation uses integer real and imaginary parts. At $`n=2`$ and $`h=1`$ the overlap squared must be $`1/4`$. Summing all insertion positions tests the factor $`h+1`$ that accumulates into a factorial in a batch.

The amplification check in [gaussian.py](gaussian.py) uses an integer cosine recurrence for the odd query counts and compares each attenuated success probability with the stage bound. All failure branches count.

**Repeated Gaussian coordinates.** The [joint test](../science/gaussian.md) projects the output registers to their symmetric sector. Path labels may remain unrestricted. In five cases spanning 332,096 label pairs, a direct occupation-basis norm agrees with the normal-ordered expansion. Retaining just the zero and maximal contractions gives a strictly smaller value in all five. The graph enumeration also checks that closing a cycle forces a partner. For arbitrary copy counts the [interval induction](../science/intervals.md) bounds multiplicities using ordered integration and disjoint propagation times.

**A single Haar draw.** The [reconstruction](../science/reuse.md) has to recover a whole tensor power. Even a small additive collision error could dominate the overlap being bounded. The checks compare a Wick pairing sum with a direct expansion in scalar moments and bound the signed rewiring sums by that result. The four projector tests extrapolate in reciprocal rank, solve the permutation Gram system and check that multiplication by the direct moment factor restores the identity. Keeping just the extrapolated coefficients misses this identity.

**Zero calls.** The [spectral proof](../science/zero.md) predicts a unique optimum on the input line. The checks compare the beta sum with the partial binomial row, verify unit trace with multiplicities and test strict ordering of the sector eigenvalues. At $`k=D^2`$ the ratio to the uniform symmetric guess divided by $`\sqrt{k}`$ approaches an integral. Directed rounding and integrated Taylor bounds enclose both quantities. At $`D=1024`$ the difference is below 0.003.

## Check the sharp threshold

**Harmonic weights.** The [paired construction](../science/threshold/harmonics.md) groups levels by their trace-free parts. For counts $`n`$ and $`n+b`$, set $`a=D-2`$. The verifier expands $`s^n`$ in $`P_j^{(a,b)}(2s-1)/P_j^{(a,b)}(1)`$, where $`s`$ is a squared inner product. The Jacobi coefficients are positive, sum to one and must recover both moments for either order of the counts. In the equal case, a second calculation forms the radial operator in the symmetric occupation basis and evaluates its polynomial spectral projectors on the initial vector. Agreement is required at **every** level. The controlled reflection test uses the scaled input $`(1,B\sqrt{(h+1)(D+h-1)})`$ to make the masses rational, including when part of the upper amplitude must bypass the reflection.

**Physical circuits.** The tensor simulation reconstructs the whole paired product for $`k=2`$ in dimensions 3, 4 and 5. Two edges share the middle level. The [sparse circuit](../science/threshold/sparse.md) also tests a source $`v=Ux`$ and run $`V=U^2`$ built from the same device. It tracks query directions, both flags, and the unnormalized successful output. Both kinds of circuit require errors below $`10^{-12}`$. The transport checks split quadrature at support boundaries and verify the nonnegative masses after each matching. They integrate the sparse rate and [radial cost](../science/threshold/transport.md) separately.

**Upper bounds.** The [ordered derivative](../science/threshold/derivatives.md) tests build matrix-unit generators in mixed tensor powers. The [chain](../science/threshold/chain.md) checks include 23 pairs of histories that reconverge at a common terminal level. Fourier differentiation of the entire [word projector](../science/threshold/words.md) checks the phase cancellation for words including seven successive conjugated letters.

**Critical window.** The [progress estimate](../science/threshold/window.md) uses the column identity

```math
D J_+P_l=(J_+e)b^\dagger+J_+P_l(R+DI)-S J_+P_l.
```

In dimension 21, the exact test enumerates both one-box rules through signature norm 10, including 64,132 blocks missing the distinguished row. In the numerical test, swaps and contractions on ordinary tensor coordinates reconstruct the two spectral projections independently of the rational residues. The identity must hold on all 88 eligible blocks within $`10^{-8}`$. Reversing both remainder signs must fail in 78 of them. At the [profile center](../science/threshold/profile.md), the separate lower certificate uses $`a=3/5`$, alternating series and Machin's formula for $`\pi`$. This certifies a lower bound, leaving the precise value open.

## Unequal batches and classical records

**Signed coupling.** [The exact test](sharing.py) checks 4,951 branching labels and 7,728 extra centers with no distinguished row. Direct appends preserve each residue in expectation. Conjugate appends shift the residues by a deterministic amount depending on the complement signature. The [one-call estimate](../science/threshold/potential.md) allows a correction at finite regularization. The numerical test includes a canceled pole and a missing-row example with gradient norm above 1.1. Forcing exact contraction there would fail. The finite difference remainder must be below $`0.55/D^2`$ on these specific examples.

**Unequal circuit.** In [six small tests](unbalanced.py), project onto the kernel of tensor contraction and build the generators before taking the tridiagonal compression. Apply actual adjoints to the encoded vector, expand the occupation register, then apply the forward calls. Require agreement with the [two basis changes](../science/threshold/unbalanced.md) to $`10^{-10}`$. For the [one-conjugate exception](../science/threshold/fixed.md), $`D=10^8`$, $`m=10^4`$ and $`Q=22049`$ give a computed joint lower bound above 0.99989. A separate 140-digit calculation compares adjacent packet amplitudes at $`n=4096`$, with $`D/n=1`$ and $`10^{80}`$. The one-step norm error times $`w^2/\varepsilon`$ lies in $`(0.98,0.99)`$ and $`(0.024,0.026)`$ respectively. These intervals are numerical regression checks. The many-block error estimate in Section 4.4 requires the analytic proof.

**Classical record.** The dimension-$`N`$ Jacobi matrix must recover every Haar moment through degree $`2N-1`$ and strictly miss the next one. The [numerical checks](records.py) compare two quadrature orders on a tilted density, form output projectors explicitly for complex rays, and compare the purity with a pairwise distance calculation. They also check the top eigenvector inequality for intersections of caps. The [sine packet](../science/threshold/classical.md) is tested by repeated multiplication, including the edge to the first unoccupied level. At $`D=k=1024`$ and last occupied level $`D\sqrt{k}/2`$ the moment is about 0.377071. This tests the measurement given a prepared packet. It does not identify the exact query budget for preparing it in finite dimension. Finite errors need not be monotone.

## Quantum memory after the last query

**Rates.** For the [memory law](../science/threshold/memory.md), integer square roots enclose the two radicals. Scaling each logarithm argument into $`1\le x\le2`$ gives $`0\le (x-1)/(x+1)\le1/3`$. The first 20 terms of the inverse hyperbolic tangent series and a geometric tail bound enclose the logarithm. Rational arithmetic then certifies opposite signs for the balanced rate minus the pure rate at 2.0945016355 and 2.0945016356. The proof establishes uniqueness. At $`C=2.10`$ the same calculation places the pure and balanced rates below 1.44 and the 90/10 rate above it.

**Energy.** The [converse](../science/threshold/memory-converse.md) uses the exact localized identity (10). On $`\mathrm U(2)`$ write $`v_0=\sqrt{x}e^{i\phi}`$ with $`x`$ uniform. For angular frequency $`\ell`$ the horizontal operator acts on radial amplitudes as

```math
\frac1k\left[-4\frac{d}{dx}x(1-x)\frac{d}{dx}+\ell^2\frac{1-x}{x}\right].
```

Weighted QR at Gauss–Legendre nodes builds the first five radial modes. The output line superposes matching transverse occupations in both groups. The test computes the mixed replacement from the occupations, maximizes the weighted score on the five modes and checks (10) and the signed commutator (12). Omitting the mixed replacement changes the normalized identity by more than $`10^{-6}`$ in all 108 mixed cases.

**Volume.** The [volume argument](../science/threshold/memory-volume.md) starts with the positive block inequality (16). Tests include noncommuting matrices and equality with a common second factor. For (20) the test integrates (19) to obtain the entropy and its derivative with respect to $`\log s`$. It compares the bound with the Gaussian norm ratio computed from the two thermal spectra. These samples test the constants. The optimization over all positive inputs requires the proof.

## What still depends on the proofs

For the [many-output bound](../science/many.md), small conditional lengths and the entire Taylor tail must be controlled in the tested norm. The [construction](../science/transport.md) accounts for particles left at the source and for the boundary of the occupation cutoff. The [qubit argument](../science/qubit.md) restricts each local box to its shell before using its density bound. A box crossing the singular point would invalidate that estimate.

The finite witnesses enclose the optima without identifying exact optimizer matrices. The [sharp threshold](../science/threshold/README.md) and its unequal-batch extension give leading asymptotics. With finitely many conjugates the general interior curve is open. The general word theorem compares $`k`$th roots up to constants. The optimal constant for $`\bar U Ux`$ and the dense-batch critical profile remain open.

[Scientific statements](../science/README.md) · [Learning route](../learning/README.md) · [Literature comparison](../references/README.md) · [Repository](../README.md)
