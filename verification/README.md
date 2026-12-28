# Verifying the joint fidelity bounds

The [one-query separation](../science/finite.md) has a finite certificate. Every entry of its two moment calculations must agree exactly. The tests of the [general laws](../science/README.md) check individual mathematical steps in small instances. The proofs supply the uniform bounds in dimension and copy count.

## Run the suite

Use Python 3.10 or newer from the repository root. The scripts need only the standard library and run offline with no solver, random seed, or input files. They were tested with Python 3.12.16.

```sh
python3 -B verification/run.py
```

The [runner](run.py) starts each check in a separate process, stops on the first failure and prints `All checks passed.` on success. To reproduce a single check, substitute its filename for `run.py` in the command.

| Script | Expected result | Mathematical question |
|---|---|---|
| [finite.py](finite.py) | 6 zero-query maximum-eigenvalue checks, 12 directional certificates, 2 strict qutrit gaps | Can any processor beat the proposed interval? |
| [weingarten.py](weingarten.py) | 30,184 entries agree exactly | Does a second derivation of the Haar moments give the same objective? |
| [batch.py](batch.py) | 15 qutrit transfers | Does insertion into ordered registers reproduce the symmetric transfer formula? |
| [gaussian.py](gaussian.py) | 119,743 matching lists, 5 repeated-mode cases, 255 batches and 22,200 stages | Do partial contractions, cycle counts and amplification factors survive finite tests? |
| [transfer.py](transfer.py) | 8,736 signed permutation cases and 4 rational projector inversions | Does the reconstruction for one repeated device recover the identity? |
| [zero.py](zero.py) | 208 spectra, 16,400 binomial cases and 8 crossover enclosures | Do the formulas for the best fixed guess agree? |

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

## What still depends on the proofs

For the [many-output bound](../science/many.md), small conditional lengths and the entire Taylor tail must be controlled in the tested norm. The [construction](../science/transport.md) accounts for particles left at the source and for the boundary of the occupation cutoff. The [qubit argument](../science/qubit.md) restricts each local box to its shell before using its density bound. A box crossing the singular point would invalidate that estimate.

The finite witnesses enclose the optima without identifying exact optimizer matrices. The small-copy result allows constants on the $`k`$th root. The leading logarithm and two-letter refinements have their own regimes. The limiting curve at a fixed multiple of the threshold remains open.

[Scientific statements](../science/README.md) · [Learning route](../learning/README.md) · [Literature comparison](../references/README.md) · [Repository](../README.md)
