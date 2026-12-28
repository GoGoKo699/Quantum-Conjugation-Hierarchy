# Quantum Conjugation Hierarchy

**Does the order of a unitary and its complex conjugate matter if the only goal is to prepare a state?** Yes. The difference already appears with one query to a single Haar-random qutrit unitary and one output.

Fix a basis vector $x$. Draw one $U$ from Haar measure on $\mathrm U(D)$ and reuse it throughout. The processor can query $U$ or $U^\dagger$, including controlled uses. It has no conjugate oracle. It may use adaptive measurements, arbitrary known gates and unlimited private memory. All branches count. A bar means entrywise conjugation in the prescribed basis.

## The smallest mixed-order example

These are outward bounds on the optimal **mean joint squared fidelity** with $k$ copies of the indicated state. The cost is one call in the better direction, and the dimension is three.

| Target in matrix order | One output | Two outputs | Winning call |
|---|---:|---:|---|
| $U\bar Ux$ | [0.505707660, 0.505707664] | [0.311290227, 0.311290237] | $U$ |
| $\bar U Ux$ | [0.501041674, 0.501041678] | [0.308996740, 0.308996749] | $U^\dagger$ |

For one output the gap exceeds **0.00466598**. For two it exceeds **0.00229347**. With zero calls the two target distributions agree. On qubits known changes of basis make all four two-letter tasks equivalent for every copy count and budget. This proves minimality for the mixed pair in dimension, calls and positive copy count. The dimension refers to the unknown unitary. The processor's workspace is unrestricted.

[Proof, rational certificates and finite optimization](proofs/finite.md) · [Exact zero-query formula](proofs/zero.md)

## The joint law

For a fixed word of length $j$ in $U,\bar U$, let $y$ be its action on $x$. Write $F^\star$ for the largest Haar mean of $\langle y^{\otimes k}|\rho(U)|y^{\otimes k}\rangle$ after at most $Q$ queries. Arbitrary correlations among the outputs are allowed.

Read the word in **application order**, rightmost matrix first. Let $a$ count the runs of equal signs, plus one if the **last applied** letter is conjugated. For any word containing a conjugated letter and $1\le k\le D$,
$$
\boxed{(F^\star)^{1/k}\asymp_j
\min\left\{1,\frac{k}{D}+\frac{Q^a}{kD^{a-1}}\right\}.}
$$
The comparison constants depend only on fixed word length. This controls the leading log when the root tends to zero. A universal multiplicative estimate for the unrooted fidelity at growing $k$ and the exact limiting curve at the threshold remain open.

For example, $U\bar Ux$ has $a=2$ and $\bar U Ux$ has $a=3$. At $Q=\lfloor C\sqrt{kD}\rfloor$ for sufficiently large fixed $C$ and $k=o(D)$, the former can be prepared exactly while the latter has
$$
F^\star=\exp\left[-\frac{k}{2}\log(D/k)+O_C(k)\right].
$$
The two ideal states are complex conjugates, so a measurement with real effects gives the same probabilities on both. The separation concerns preparing the states coherently.

[Full statements and proof guide](RESULTS.md) includes all-direct words, [more outputs than dimensions](proofs/many.md), the [qubit logarithmic correction](proofs/qubit.md) and exact preparation costs.

## Reproduce the checks

With Python 3.10 or newer, run from the repository root.

```sh
python3 -B checks/run.py
```

Only the standard library is needed. The finite calculation uses rational arithmetic and two independent Haar integrals. The other checks test individual steps of the analytical arguments.

[Adversarial audit and test coverage](AUDIT.md) · [Literature and scope of novelty](RELATED.md) · [MIT license](LICENSE)

Research results after internal review. Publication priority and external peer review remain unestablished.
