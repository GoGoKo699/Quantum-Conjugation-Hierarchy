# Joint Gaussian test for independent devices

Here we establish the independent-device bound for the [transfer argument](reuse.md). We count partial matches among paths across the whole batch.

Use one retained letter per sign run, including a final plus. Write $`s=R`$, $`a=s+\mathbf1_{\{\sigma_j=-\}}`$, $`d=\lfloor(D-1)/s\rfloor`$ and $`\eta=q/d`$. In this note $`sk\le q\le d`$, with $`q`$ bounding the padded duration as in [the Gaussian setup](gaussian-setup.md). The goal is

```math
\boxed{\displaystyle
\overline F\le
\left[C_s\left(\frac{k}{d}+\frac d k\eta^a\right)\right]^k .}\qquad\text{(J)}
```

Here $`\overline F`$ is Haar mean joint fidelity for an arbitrary processor on the original independent tuple. The constant can depend on the time conversion if $`q`$ is expressed in queries.

## Analytic input and lower bound on the test

Use the Gaussian device exponentials with coupling $`1/2`$, retaining all runs, and write $`Y=d^{-s/2} Z_s\cdots Z_1x`$. All $`Z_r`$ entries below are in the target orientation, conjugated on minus letters. For the exact target $`y`$, the calculation with the forward sinc blocks in the Gaussian setup gives

```math
\begin{aligned}
&\mathbb E|\langle Y,y\rangle|^2\ge
\big|\mathbb E[\langle Y,y\rangle\langle y,x\rangle]\big|^2
\ge \rho_s^2,\\
&\rho_s=2^{-s}(11/12)^{s-1}(2/3).
\end{aligned}
```

This calculation uses the signs only through the overall phase and conjugated entries.

Apply the change of bases from [the Gaussian setup, §3](gaussian-setup.md). At every fixed hard tuple the rotation-averaged joint output satisfies

```math
\widetilde\rho\succeq\overline F P_y^{\otimes k}.
```

Indeed conditional on the primed tuple the phase on $`x^\perp`$ kills cross terms between $`x^{\otimes k}`$ and all sectors containing a nonzero number of factors in $`x^\perp`$. The surviving scalar block is the joint fidelity of the primed algorithm. Decode and integrate over the independent Haar primed tuple. For fixed rotations let $`\Phi`$ denote a purification of the output, projected on the symmetric subspace of its $`k`$ output registers. This known final contraction preserves all product tests with identical bras. By positivity and Jensen,

```math
\mathbb E_{\mathrm{rot}}\,
\| (\langle Y|^{\otimes k}\otimes I)\Phi\|_{L^2}^2
\ge\overline F\,\mathbb E|\langle Y,y\rangle|^{2k}
\ge\overline F\rho_s^{2k}.\qquad\text{(1)}
```

Use the simultaneous interval estimate in [intervals.md](intervals.md) as the analytic input. All intervals use the same circuit state. Gaussian coordinates may be repeated within one orientation. Distinct orientations use disjoint Gaussian coordinates. Each layer may use a fixed bounded number of Gaussian copies, with the actual generator depending on their normalized sum. Write $`P`$ for a product of corrected or raw interval tests with independent free endpoint labels, $`L`$ for total length, and $`\mu`$ for the total of endpoint contributions. Every source or singleton root contributes $`+1/2`$ and every ordinary sink $`-1/2`$. With $`N`$ the total Hermite number, use weights $`\|u\|_{(h)}=\|(1+N/q)^{h/2}u\|`$. The needed bound is

```math
\|P\Phi\|_{(h)}\le C_s^k q^{L/2}\eta^{\mu/2},\qquad h+L\le sk.\qquad\text{(2)}
```

Entries in one orientation all commute, including at repeated coordinates. A generator hit is counted with multiplicity at most $`sk`$, with the normalization of the sum of Gaussian copies only decreasing its coefficient. Similar repeated entries in the matrix and row bounds are composed one operation at a time. The growing-$`k`$ conclusion requires the exponential constant in (2).

## Split the Gaussian coordinates by path pattern

For an oriented entry $`z`$, let $`D=\partial_z`$, $`A=\bar z-D`$, $`E=D+A`$. Expand each path into whole source blocks. At a source pair write $`EE=F+AA`$ where $`F=D_{1}D_2+A_{1}D_2+D_{1}A_2`$. At a lone source use $`E=D+A`$. A path pattern specifies all the choices $`H`$ (corrected $`F`$ or lone $`D`$) and $`S`$ (creation). There are at most $`2^s`$ patterns. Bound each ordered list of $`k`$ patterns separately by the triangle inequality. The loss in squared norm is at most $`2^{2sk}`$ times the maximum.

For this list introduce $`b=1+2^s`$ independent standard complex Gaussian matrices per layer, one $`W_r`$ and exactly $`2^s`$ slots $`X_{r,p}`$, assigning one to every possible pattern and using independent dummy slots to fill the rest. Set $`Z_r=(W_r+\sum_{p=1}^{2^s} X_{r,p})/\sqrt b`$, including all dummy slots. Replace $`H`$ operators throughout by those in $`W`$, and $`S`$ operators in pattern $`p`$ by creations in $`X_{r,p}`$. Keep the state $`\Phi(Z)`$ on the original normalized sum.

**Conditional on $`Z`$, the mean of this new amplitude is exactly $`b^{-sk/2}`$ times the original pattern amplitude.** Expand into derivatives and multiplication by barred coordinates. All those operations commute, even on repeated entries. Each derivative on the state supplies $`b^{-1/2}`$ by the chain rule. The centered conditional residuals of the Gaussian copies are jointly circular complex Gaussians, so every positive-degree monomial solely in their conjugates has zero mean. This supplies $`b^{-1/2}`$ per multiplication as well. Conditional Jensen allows us to estimate the new squared norm with a loss $`b^{sk}`$.

The split has two purposes. Opposite derivatives remaining after normal ordering commute with every $`H`$ operator. Also, only occurrences of the **same pattern in the same layer** can contract. No independence across the $`k`$ output registers has been assumed.

## Normal ordering and counting

Use route labels $`\alpha`$ on the left and $`\beta`$ on the right, with every root fixed. Write $`P(\alpha)`$ for the product of output bras at the terminal labels. Before normal ordering the vector on either side has the factor $`A_S H P\Phi`$, summed over all its labels with normalization $`d^{-sk/2}`$. Commute the adjoints $`B=A^\dagger=\partial_{\bar X}`$ of the left creations through the right creations, using the canonical commutator. Each term corresponds to a partial matching in each layer and pattern between the left and right $`S`$ occurrences. A matched pair equates its input labels and its output labels. Unmatched occurrences, denoted by subscript $`0`$, give precisely

```math
d^{-sk}\sum_{\alpha,\beta}^{\prime}
\langle B_{0}(\beta)H(\alpha)P(\alpha)\Phi,\,
        B_{0}(\alpha)H(\beta)P(\beta)\Phi\rangle .\qquad\text{(3)}
```

The prime restricts the sum to labels obeying every matching equality. Each choice of partial matchings is counted once using distinguishable occurrences, including repeated coordinate values. The operations are legitimate on finite circuits by the polynomial growth and integration by parts argument of the Gaussian setup.

Let $`\ell`$ be the total number of matches. At each **internal** layer of vertices, form the bipartite multigraph on left and right paths whose edges are matches on either adjacent layer of edges. Color these graph edges incoming or outgoing. Each color is a matching, so connected components are isolated vertices, alternating open chains or alternating cycles, including cycles with two parallel edges. Let $`c`$ be the total number of cycles across internal layers. A cycle leaves a single common unused label, contributing $`d`$. Roots contribute one. At the terminal layer a match leaves one common label for the two output bras.

The number of partial matching lists at given $`\ell,c`$ is at most

```math
C_s^k k^{\ell-c}.\qquad\text{(4)}
```

Scan edge layers in increasing order, and within a layer scan the left occurrences in a fixed order. Record for each whether it is unmatched, matched closing a cycle with the preceding edge layer, or matched without closing a cycle. A closing match must join the two ends of its current open chain, so its right partner is forced. Every other match has at most $`k`$ choices. Each internal cycle is closed exactly once. The records contribute at most $`3^{sk}`$.

Let $`m_\alpha,m_\beta`$ be the numbers of paths with at least one match on each side. Each cycle uses a distinct vertex of degree two on each side. The number of such vertices on one side is the sum of the lengths of its nonempty consecutive matched runs minus their number. Consequently

```math
\ell-c\ge\max(m_\alpha,m_\beta).\qquad\text{(5)}
```

## The remaining label sums

An $`H`$ occurrence or output bra stays on its physical side in (3). An unmatched $`S`$ occurrence becomes $`B`$ on the opposite side. Sum the labels according to the following rules before Cauchy–Schwarz.

* At an isolated internal vertex, two $`H`$ entries or two $`B`$ entries contract in ordinary path order inside their vector. A switch gives one free endpoint on each side with the same label.
* Each nontrivial open chain has one unused adjacent occurrence at each end. For odd length the ends are on opposite physical sides and the two unused occurrences are in the same edge layer. They have the same pattern, so both are $`H`$ or both are $`B`$. They therefore give one free endpoint in each vector with a common label.
* For even positive length the ends are on the same physical side. Their unused occurrences are one incoming and one outgoing. Both edge layers contain a match of this same pattern. Hence both unused occurrences are $`B`$. In the opposite vector they **concatenate two raw intervals in path order**. The sum is an ordinary internal label of one longer interval. There is no trace cost. Concatenations strictly increase the edge layer, so they cannot form a closed path.
* At the terminal layer, an $`H`$ label contracts inside its vector with its output bra. An unmatched $`S`$ gives a common label between $`B`$ on one side and the output bra on the other. A matched $`S`$ gives a common label between the two output bras.

All common labels that remain occur once in each vector. Apply Cauchy–Schwarz with their direct sums and Gaussian $`L^2`$. The paths without any match stay intact. Their $`H`$ and $`B`$ pieces may occur in different vectors, and the endpoint exponents will be added over **both** vectors. No concatenation uses a path without any match.

## Bounding a matching term

Call paths with a match touched. In either vector omit for now each terminal $`H`$ run of a touched path ending in $`H`$. Apply (2) to all remaining intervals in that vector, with weight the number of omitted edges. The $`H`$ intervals are corrected, since matches can only occur on $`S`$. The $`B`$ intervals are raw with the opposite orientation, including those concatenated by the preceding rule. All the exterior labels in a vector are independent. The weight budget holds since at each edge layer the two sides have equal matched counts and identical counts of the two pattern choices before matching. Thus each vector contains a total of $`sk-\ell`$ surviving edges.

Apply the output bras as follows.

**Untouched terminal labels.** On untouched paths ending in $`H`$, coherently contract the terminal labels with the corresponding outputs. For $`t`$ such paths in this vector the norm cost is at most

```math
\sqrt{\dim\mathrm{Sym}^t(\mathbb C^d)}
=\sqrt{\binom{d+t-1}{t}}\le C^k(d/k)^{t/2}.
```

Indeed projecting the tensor of these $`t`$ outputs to the final block preserves its permutation symmetry. In an orthonormal symmetric basis the partial trace pairing uses only the corresponding number of basis terms, giving the square root by Cauchy–Schwarz. Explicitly, for a symmetric basis $`f_\nu`$ and ordered label basis $`|\mathbf a\rangle`$, the coefficients of the pairing have squared norm $`\sum_{\mathbf a,\nu}|\langle\mathbf a|f_\nu\rangle|^2=\dim\mathrm{Sym}^t(\mathbb C^d)`$. No symmetry on the path labels is required. The last inequality uses $`t\le k\le d`$ and $`(k/t)^t\le e^{k/e}`$, with cost one at $`t=0`$.

**All other outputs.** For every other output use its partial-bra column, of norm at most one. Contract backward through each omitted terminal $`H`$ run with ordinary transposed matrices after expanding its corrected pairs. Its initial endpoint is free because the path is touched and the preceding occurrence belongs to $`S`$. Each edge costs at most $`C_s\sqrt d`$ from weight $`h+1`$ to $`h`$. The constants are uniform under $`h\le sk`$ and $`q\ge sk`$ by neighboring weight comparison. Splitting Gaussian coordinates made these operations commute with all the preliminary tests.

Charge $`d^{-1/2}`$ from (3) to each surviving edge in each vector. After charging the cycles, the leftover factor is $`d^{-(\ell-c)}`$. The omitted runs are paid for by their own edge factors. Every other interval of a touched path has length $`L'`$ and endpoint weight $`\mu'\ge-1`$, so its normalized cost is at most $`C_s^{L'}\eta^{(L'+\mu')/2}\le C_s^{L'}`$ up to the common exponential constant.

On an untouched path every switch was at an original sink. Its $`H`$ and $`B`$ endpoint contributions cancel across the two vectors. The singleton root always contributes $`+1/2`$. The resulting normalized factor for **one physical path** is bounded, up to the shared exponential constant, by

```math
\begin{array}{c|cc}
 & H\text{ last} & B\text{ last}\\ \hline
- & (d/k)^{1/2}\eta^{(s+1)/2}&\eta^{s/2}\\
+ & (d/k)^{1/2}\eta^{s/2}&\eta^{(s+1)/2}.
\end{array}
```

Each is at most $`[(d/k)\eta^a]^{1/2}`$ since $`q\ge sk`$ and $`\eta\le1`$.

Write $`m=(m_\alpha+m_\beta)/2`$. Equations (3)–(5) now bound the sum at fixed $`\ell,c,m_\alpha,m_\beta`$ by

```math
\begin{aligned}
&C_s^k(k/d)^{\ell-c}[(d/k)\eta^a]^{k-m}\\
&\le C_s^k(k/d)^m[(d/k)\eta^a]^{k-m}\\
&\le C_s^k[k/d+(d/k)\eta^a]^k .
\end{aligned}
```

The possible counts, pattern expansion, Gaussian splitting and $`\rho_s^{-2k}`$ from (1) all cost at most a further $`C_s^k`$. This proves (J) using (2).

For $`a\ge2`$, choosing $`q=\max(sk,C_jQ)`$ and using $`d=\Theta_j(D)`$ yields

```math
\overline F^{1/k}\le
C_j\min\left(1,\frac{k}{D}+\frac{Q^a}{kD^{a-1}}\right).
```

If $`q\gt d`$ one of the displayed terms is already bounded below by a word-dependent constant. For fixed $`k`$ the proof uses only finite weights and gives $`O_{j,k}((1/D+Q^a/D^{a-1})^k)`$. For $`a=1`$ the padding to $`sk`$ makes (J) vacuous, so the small-budget all-direct problem calls for a different argument.

[Back to the scientific guide](README.md) · [Verification](../verification/README.md)
