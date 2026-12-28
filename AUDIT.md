# Adversarial audit of the joint law and qutrit separation

**28 December 2026 · Internal review.** The repeated-device bound survived separate reviews of the Gaussian argument, the reuse of one unitary, the high-copy regimes and the finite programs. The original two-output separation also holds for **one** output. A separate review of the qubit extension identified a necessary precision in the proof. Each local box must be intersected with its shell before applying the Jacobian bound. [The qubit proof](proofs/qubit.md) makes this explicit.

## What was challenged

| Potential failure | Resolution |
|---|---|
| Raising a marginal bound to the $k$th power | [The joint test](proofs/gaussian.md) twirls the full density and tests one tensor power. Only positivity of the block orthogonal to the target is needed. |
| Losing a factorial from repeated Gaussian coordinates | [The interval induction](proofs/intervals.md) counts repeated derivative hits with multiplicity. Time ordering contributes $1/h!$ for $h$ hits. The propagation times along a branch are disjoint. |
| Omitting partial contractions | Open chains and cycles are kept. Even open chains concatenate raw derivatives in increasing layer order. A cycle has one free label and a forced closing partner. Removing intermediate contractions fails the repeated-mode tests. |
| Assuming a false symmetry of the path labels | Only the output registers need symmetrization. The squared coefficient norm of the terminal pairing is the symmetric-sector dimension even for unrestricted labels. |
| Replacing one Haar draw by several independent ones | [The reuse proof](proofs/reuse.md) reconstructs the entire tensor power by interpolation. The hidden subspace calculation controls correlated scalar weights. An additive collision estimate would swamp small joint fidelities. |
| Losing the optimal direct query count under purification | The direct expansion keeps the original query slots. A least-used block is selected within each history before averaging that device. |
| Relying on free postselection or a transpose oracle | [Batch transfer](proofs/attainment.md) uses an adjoint on a label and known isometries. Costs include all amplification calls and scores include default outputs on failure. |
| Tail errors dominating very small overlaps | [The high-copy proof](proofs/many.md) bounds the Taylor tail in the tested norm and integrates conditional inverse moments. The truncated [construction](proofs/transport.md) accounts for residual source particles and the boundary of the occupation cutoff. |
| Qutrit separation due to dropping controls or work | In one call Haar phase averaging kills the three cross terms between forward, adjoint and bypass. The [Gram realization](proofs/finite.md) allows all ordered outputs and arbitrary purifying work. This phase argument is specific to the one-call reduction. |
| A spurious finite gap from singular moments or optimizer precision | Conditional row integration and permutation integration agree entrywise. Rational primal and dual matrices bound the complex optimum. No floating-point optimization runs during verification. |

## Replay

From the root run `python3 -B checks/run.py`, or run any individual file below with Python. The scripts use only the standard library. They were replayed on Python 3.12.16.

| Script | Checks |
|---|---|
| [finite.py](checks/finite.py) | Six zero-query spectra at the maximum, twelve directional primal/dual pairs, both exact gap bounds and every displayed interval. Five integers per directional witness determine the rational matrices. |
| [weingarten.py](checks/weingarten.py) | An independent expansion and Haar integral for all 30,184 entries. All four Moore–Penrose identities are checked before using the inverse on its support. |
| [gaussian.py](checks/gaussian.py) | 119,743 partial matching lists, five repeated-mode tests with omission controls, 255 amplification batches and 22,200 stages. |
| [transfer.py](checks/transfer.py) | 8,736 signed permutation cases and four rational projector inversions. |
| [zero.py](checks/zero.py) | 208 exact spectral cases, 16,400 convolution and relative-error cases, and eight crossover enclosures through $D=1024$. |

**Additional interventions during review.** In each of the four one-output directional cases, adding $10^{-30}$ to the first diagonal entry of the reconstructed primal failed the input trace test. The same change to the dual failed its partial trace. Pairing each certificate with the opposite direction failed positivity. A separate rational Schur-complement calculation agreed with the fraction-free checks. The table lists the tests included in routine replay.

## Scope of the verdict

The finite witnesses are computer-assisted proofs of strict inequalities. They enclose the optimal values and leave their exact algebraic forms open. The finite combinatorial checks are diagnostics for the general proofs. They cannot establish asymptotic theorems by enumeration.

The small-copy theorem is sharp up to constants on the $k$th root. The large-copy theorem gives a leading logarithm in its stated growing-dimension regime. Neither identifies a universal limiting curve at a fixed multiple of the threshold. All results concern a prescribed input, fixed word length and an ideal query model. See [the precise statements](RESULTS.md) and [the novelty assessment](RELATED.md).
