# Normal ordering the Gaussian amplitude

The joint Gaussian test differentiates a single final state many times. We first give local rules on disjoint pieces of one path, then show that reusing variables across paths costs at most an exponential factor in the number of outputs.

Write $`D`$ for ambient dimension, $`d=\lfloor(D-1)/s\rfloor`$ for Gaussian block size, $`s=R\ge1`$ and $`1\le q\le d`$ for padded evolution time in the independent Gaussian proof. Put $`\eta=q/d`$. Constants can depend on $`s`$. Norms include Gaussian $`L^2`$, all private work and the direct sum over every free index. Use the weights $`\|u\|_{(r)}=\|(1+N/q)^{r/2}u\|`$.

Use the [Gaussian setup](gaussian-setup.md), with one active device per run. For an oriented edge, a derivative of the generator is $`d^{-1/2}`$ times a matrix unit. Call its bra vertex the source and its ket vertex the sink. Thus for $`\partial_{Z_r}`$ the source is $`V_{r-1}`$ on a plus and $`V_r`$ on a minus. The alternating signs ensure that both adjacent edges at every interior vertex have the same role there.

## Joint interval estimate for both derivative orientations

Take any family of nonempty edge-disjoint subintervals of the hard path. For each interval choose the original derivative orientation or the opposite orientation throughout. On each edge let $`z=Z`$ or $`z=\bar Z`$ accordingly, entrywise. Write $`D_e=\partial_z`$, $`A_e=\bar z-D_e`$, $`E_e=D_e+A_e`$ with the chosen orientation. Conjugating the derivative coordinate transposes the elementary matrix hit on the Hermitian generator, exchanging source and sink. The path order of index contractions stays fixed.

At each interior source allow either a corrected block

```math
F_{12}=D_{1}D_2+A_{1}D_2+D_{1}A_2=D_{1}E_2+A_{1}D_2
```

or a raw block $`D_{1}D_2`$. Use $`D`$ on remaining edges. Exterior labels are free, with distinct copies for different intervals even at a shared vertex. Denote the product of tests by $`P`$. Each endpoint contributes one of the following numbers.

* A source contributes $`+1/2`$.
* The original singleton root also contributes $`+1/2`$ when it is a sink.
* Every other sink contributes $`-1/2`$.

Let $`\mu`$ be the sum and $`L`$ the total number of edges. For $`r+L\le s`$ the simultaneous estimate is

```math
\boxed{\displaystyle \|P\Phi\|_{(r)}\le C_s q^{L/2}\eta^{\mu/2}.}\qquad\text{(A)}
```

The empty family has $`L=\mu=0`$. The same circuit state $`\Phi`$ may be taken at any time.

### Corrected blocks

For complete intervals (two positive endpoints) and boundary intervals (one positive, one negative), $`\mu`$ equals the number of complete intervals. Exchanging a Gaussian coordinate with its conjugate preserves total Hermite number and interchanges the two Wirtinger modes. Only one edge generator is active at a time. Its derivative is a quantum source bra and sink ket times $`d^{-1/2}`$ in either choice of orientation. The commutator estimate never identifies exterior labels belonging to different intervals.

More explicitly, use weighted propagation at $`L=0`$. Peel a boundary toward its ordinary sink, using index transposes if reversed. A singleton costs $`O_s(\sqrt q)`$. Otherwise its last pair expands as $`D_{1}E_2+A_{1}D_2`$. The first summand shortens by one edge and makes the interval complete, at matrix cost $`O_s(\sqrt d)`$. The second shortens by two edges at column and row cost $`O_s(q)`$, leaving a boundary or the empty singleton root. All other intervals remain present. Each removed edge supplies one weight.

If every interval is complete and $`L\gt 0`$, each summand kills the initial degree-zero state. In the forced evolution an endpoint hit changes $`(L,\mu)`$ to $`(L-1,\mu-1)`$ and costs $`d^{-1/2}`$ by extracting the quantum source bra contractively and inserting the exposed sink into the quantum ket. A hit on a corrected pair leaves the partner creation since $`F=EE-AA`$. Delete both edges, changing $`(L,\mu)`$ to $`(L-2,\mu-1)`$, with an empty piece possible only at the singleton root. The quantum bra supplies the source index and a boundary piece supplies the partner sink. The creation consumes both as a row at cost $`O_s(\sqrt q)`$ from weight $`r+1`$ to $`r`$. The other sink inserts isometrically into the quantum ket, and the hit costs $`d^{-1/2}`$. Both forcing terms are $`O_s(q^{L/2-1}\eta^{\mu/2})`$. The capped-weight propagation and integration for time at most $`q`$ prove (A).

Now allow intervals with two ordinary sinks. Induct on the total length of these intervals, keeping all others. Each has even length at least two. For the final pair $`D_{1}E_2+A_{1}D_2`$ the first summand leaves a boundary of length one less and costs $`O_s(\sqrt d)`$ for $`E_2`$. Shortening raises $`\mu`$ by one, as required. For the second summand at length at least four, the shorter interval again has two ordinary sinks. Apply the column $`D_2`$ then the row $`A_1`$ consuming the shared source and the old sink, at total cost $`O_s(q)`$. At length two there is no old sink to consume. Use $`D_2`$ as a column and $`A_1`$ as a matrix emitting the other ordinary sink, at total cost $`O_s(\sqrt{dq})=O_s(q\eta^{-1/2})`$.

### Raw blocks

Expand each raw source pair as $`D_{1}D_2=F_{12}-A_{1}D_2-D_{1}A_2`$. In one summand temporarily delete each displayed correction $`A`$ outside intact $`F`$ blocks. At most one edge at each source is deleted. The remaining pieces are corrected intervals, since each split source retains a lone $`D`$. Each original interval retains at least one edge. Adjacent deleted edges occur only in pairs meeting at an ordinary sink. Three cannot be consecutive. Apply the corrected estimate to all remaining pieces in weight $`r+`$ the number of deleted edges.

Reinsert the deleted creations as follows. Each group consumes just its attached endpoint labels, with all others as spectators.

| Deleted group | Increase in $`\mu`$ on deletion | Reinsertion cost |
|---|---:|---:|
| One internal edge | $`0`$ | $`O_s(\sqrt q)`$ |
| One edge touching an external singleton sink | $`0`$ | $`O_s(\sqrt q)`$ |
| One edge touching an external ordinary sink | $`1`$ | $`O_s(\sqrt d)`$ |
| Two adjacent edges | $`1`$ | $`O_s(\sqrt{dq})`$ |

An internal deletion leaves one source and one sink, supplying both indices of a creation row. At a singleton sink removal replaces the positive root by a positive source, and the one-valued index is implicit in the row. At an ordinary external sink removal replaces a negative sink by a positive source. A matrix consumes that source and emits the original free sink. A deleted pair leaves two positive sources. Use one creation as a matrix emitting the shared sink, then the other as a row consuming that sink and the second source. Each group of $`h`$ edges raising $`\mu`$ by $`u`$ costs $`O_s(q^{h/2}\eta^{-u/2})`$, canceling the change in (A). The budget $`r+L\le s`$ suffices throughout. There are boundedly many summands. This proves (A).

## Repeated variables and growing weights

Let each tested path have length at most a fixed $`s`$, and let the **total** length of all interval tests be at most $`n=sk`$. Let $`n\le q\le d`$ where $`d`$ bounds the edge dimensions and $`q`$ also dominates the padded evolution time. The ratio $`\eta=q/d`$ will be used below.

A physical edge variable can be reused in arbitrarily many tests. On each Gaussian coordinate family use just one derivative orientation, throughout all occurrences of that family. Independent copies of a family in the generator may be used in opposite orientations. The device may depend on a normalized sum of such copies with fixed real coefficients. The commutator hit is the corresponding elementary matrix times a coefficient of modulus at most $`1/\sqrt d`$. Distinct edges of an individual path are separate physical variables. Commuting the test through the generator obeys the ordinary product rule even when many factors hit the same variable, since the single hit is a constant matrix. Within a coordinate family the operators $`D=\partial_z`$ and $`A=\bar z-\partial_z`$ commute, including at identical entries.

Use the complete, boundary, two-ordinary-sink and raw intervals defined above. Every interval separately has alternating source and sink vertices. Each endpoint contributes $`+1/2`$ when a source or the singleton root, and $`-1/2`$ otherwise. Denote their sum by $`\mu`$, total edge count by $`L`$ and the product test by $`P`$. All exterior labels are independent free copies except one-valued root labels. Then uniformly over the circuit time,

```math
\boxed{\displaystyle
\|P\Phi\|_{(r)}\le e^{C_s k} q^{L/2}\eta^{\mu/2},
\qquad r+L\le n .
}\qquad\text{(1)}
```

The exponential constant occurs once for the entire family.

## Dependence of the weights

Write $`N`$ for total Hermite number and $`S_r=(1+N/q)^{r/2}`$. Consecutive weight ratios at levels $`h,h+1`$ are at most $`\exp(r/(2(q+h)))\le e^{1/2}`$. Thus the column and row costs from weight $`r+1`$ to weight $`r`$ are at most $`C\sqrt q`$ and matrix costs at most $`C\sqrt d`$, with a numerical constant independent of $`r`$. For example $`\sqrt{d+h}/\sqrt{1+h/q}\le\sqrt d`$. The relative commutator with an active generator is bounded by

```math
C\sup_{h\ge0}\frac{r\sqrt{1+h/d}}{q+h}\le Cr/q .
```

The same estimate holds with any finite cap on the weights, by the neighboring-level proof in the Gaussian setup. A normalized sum of independent Gaussian copies is just one orthogonal mode, with spectators. Thus a homogeneous propagator over time $`\Delta`$ costs at most $`\exp(Cn\Delta/q)`$. In any iterated Duhamel integral all such time segments are disjoint, and their product costs at most $`\exp(Cn)`$, even when the weights change. Domain justification by capped weights and then monotone convergence works at each finite $`d,k,q`$.

## Counting the recursive estimates

First reduce raw pairs to corrected pairs using the deletion rules above. There are at most $`3^n`$ terms. The rules for reinsertion use one weight per creation and cost an absolute constant per removed edge after accounting for its powers of $`q,\eta`$. They use commutation of tests and the row, column or matrix estimates with all other labels as spectators. These remain valid with variable reuse precisely because each family has a consistent orientation. Reduce two-ordinary-sink intervals next, then ordinary boundaries, by always choosing the first such interval in a fixed order. No factor counting the possible choices is needed. Each peeling step removes at least one edge. It has at most two successors and a constant cost after the powers of $`q,\eta`$ have been included.

For clarity, peeling toward an ordinary sink expands a final source pair as $`D_{1}E_2+A_{1}D_2`$. The first term shortens by one, raises $`\mu`$ by one, and costs $`C\sqrt d`$. The second shortens by two at cost $`Cq`$ with unchanged $`\mu`$, except for a two-ordinary-sink interval of length two. There it costs $`C\sqrt{dq}`$ and raises $`\mu`$ by one. A singleton boundary costs $`C\sqrt q`$. Each estimate is thus constant after dividing by $`q^{L/2}\eta^{\mu/2}`$.

When only complete intervals remain their nonempty product kills the initial constant. Each corrected pair term has an annihilator and every creation commutes with every annihilator in the test, even at repeated entries. Integrate the commutator over one earlier circuit time. A hit at an endpoint removes one edge and lowers $`\mu`$ by one, at cost $`1/\sqrt d`$. A hit inside a corrected pair removes two and lowers $`\mu`$ by one at cost $`C\sqrt{q/d}`$. The partner creation consumes the quantum bra index and the other boundary index as a row. We may commute it past all other tests. Dividing by the desired powers of $`q,\eta`$, the relative costs are

```math
d^{-1/2}q^{-1/2}\eta^{-1/2}=1/q,\qquad
C\sqrt{q/d}\,q^{-1}\eta^{-1/2}=C/q .
```

There are at most $`n`$ choices at each hit, including multiplicities.

Each complete branch has at most $`n`$ shortening or hit steps after raw reduction. For $`h`$ integrated hits the times are ordered even when boundary reductions intervene, since a boundary estimate is applied at the current time. The time volume is at most $`q^h/h!`$. After the bounds just proved, the sum of normalized costs is at most

```math
e^{Cn}\sum_{h=0}^{n}\frac{(Cn)^h}{h!}\le e^{C'n}.
```

Here the first exponential also covers all nonintegrated binary choices, placement of hit steps among reductions, bounded operator costs, raw reductions and homogeneous propagation. This proves (1). In particular the argument incurs neither a factorial from differentiation nor one exponential per weight change.

[Back to the scientific guide](README.md) · [Verification](../verification/README.md)
