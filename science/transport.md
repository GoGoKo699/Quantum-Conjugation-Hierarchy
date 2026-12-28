# Preparing large batches with a prescribed input

The goal is constant joint accuracy for arbitrarily many copies. Estimate a coarse reference for each intermediate state, then transport the remaining particles coherently. Only the query cost is charged.

For $`k\ge D`$ and any fixed $`0\lt \epsilon\lt 1`$, the algorithm prepares all $`k`$ sites within unhalved trace error $`\epsilon`$ of the product target for every draw, using $`O_{j,\epsilon}(\sqrt{Dk})`$ queries. A projected block means a known input embedding followed by a unitary and a known output projection. Known contractions admit such encodings by isometric dilation. Fresh ancillary flags give products. Preparing and unpreparing a selector with amplitudes proportional to square roots of absolute coefficients gives a linear combination normalized by their sum, including phases on the selected branches.

## 1. Estimating reference vectors

A direct unitary on a known unit vector gives a classical estimate of its output vector $`u`$ to Euclidean error $`\delta\in(0,1)`$, including its phase relative to the controlled call, with any fixed high success probability in $`O(D/\delta)`$ calls. Here is a direct proof with no logarithmic loss.

For a projected column $`v`$ of norm at most one, use a balanced reference with successful vector $`v`$ and orthogonal junk on its signal arm. On the reference and successful labels the effects

```math
2^{-D}\left(|0\rangle+\sum_i \omega_i|i\rangle\right)
          \left(\langle0|+\sum_i \omega_i\langle i|\right),
             \qquad \omega_i=\pm1 ,
```

sum to identity. Set the output to the zero vector on a junk outcome. The sign outcome has probability $`2^{-D-1}|1+\omega\cdot v|^2`$. The expected sign vector is $`\mathrm{Re}v`$, with each variance at most one. Use a phase-shifted arm for imaginary parts. With $`M`$ trials of each type the expected squared estimation error is at most $`2D/M`$.

Start with the zero estimate $`u_0`$ and use successive radii $`\delta_i=2^{-i}`$ through $`\delta_J\le\delta\lt 2\delta_J`$. Given $`u_i`$ in the unit ball, a direct call and a known preparation provide a projected column $`v=(u-u_i)/2`$. Choose the largest odd integer $`l`$ at most $`\max(1,1/(4\delta_i))`$. Then $`l\ge1/(12\delta_i)`$. Oblivious amplification using $`(l-1)/2`$ rounds gives

```math
w=\frac{\sin(l\arcsin(\|v\|))}{\|v\|}v
```

with the known overall sign chosen positive and the value at zero defined by continuity. Conditional on $`\|u-u_i\|\le\delta_i`$, one has $`\|(2/l)w-(u-u_i)\|\le\delta_i/96`$. This is exact at $`l=1`$. Otherwise $`l\arcsin(\|v\|)\le1/4`$ and the ratio of the two sinc functions lies in $`[1-1/96,1]`$. Estimate $`w`$ within $`1/100`$ and project $`u_i+(2/l)\widehat w`$ onto the unit ball. Metric projection is nonexpansive, so the new error is at most $`\delta_i/2`$. All operations are defined even on unsuccessful histories.

Take $`M_i=\lceil C D\,2^{(J-i)/2}\rceil`$. By the second moment bound and a union bound over stages, the total probability of any first failure is at most $`O(1/C)`$. The cost $`\sum_{i\lt J} O(2^i M_i)`$ is $`O(D/\delta)`$. This proves the estimation assertion.

The same proof applies to any projected column, including one complex scalar at cost $`O(1/\delta)`$, with the reference phase preserved. The final norm clipping is optional when a normalized vector is required. For a unit target, normalizing a successful estimate increases its error by at most a factor of two.

## 2. Large batches by restricting the number of excitations

Take $`k\ge D`$ and set $`\delta=c_0\sqrt{D/k}`$ for a small positive absolute constant $`c_0`$, say $`1/100`$. Estimate every ideal intermediate vector within $`\delta`$ at total cost $`O_{j,\epsilon}(D/\delta)=O_{j,\epsilon}(\sqrt{Dk})`$. Proceed sequentially on the known normalized estimates, using individual estimation accuracies $`\delta/(4j)`$. A minus letter on a known vector $`u`$ can be estimated by applying the direct unitary to $`\bar u`$ and conjugating the classical estimate. The usual triangle inequality at each ideal unitary then bounds the accumulated vector errors. Make all failure probabilities sufficiently small, depending only on $`j,\epsilon`$.

These classical estimates by themselves would give too much error in $`k`$ copies. They instead specify a known reference direction with only $`O(D)`$ expected particles outside it at any given step. The following construction transports the exact residual information coherently. All claimed costs are worst-case bounds, including for bad estimates, on which the vectors can be normalized with a default and the scalars clipped.

### A single letter in reference coordinates

Write $`U`$ for the present letter in its required orientation. Let the exact input and output be $`x`$ and $`y=Ux`$, and let their known unit references be $`u`$ and $`w`$, respectively. On the good estimation event $`\|x-u\|,\|y-w\|\le\delta`$. Define

```math
\begin{aligned}
&z=\langle w,Uu\rangle,\qquad p=\bar z/|z|,\quad c=|z|,\\
&U'=pU,\qquad v=(I-ww^\dagger)U'u .
\end{aligned}
```

Thus $`|z-1|\le2\delta`$, $`\|v\|\le2\delta`$, and $`U'u=cw+v`$. The global phase $`p`$ has no effect on the requested density matrices. With $`P_u=I-uu^\dagger`$ and $`P_w=I-ww^\dagger`$, put

```math
\begin{aligned}
&R=\exp\!\left(\alpha(|v\rangle\langle w|-|w\rangle\langle v|)\right),\\
&\alpha=\frac{\arccos c}{\sqrt{1-c^2}},
 \qquad V=R^\dagger U' .
\end{aligned}
```

The continuous value of $`\alpha`$ at $`1`$ is one. Then $`Rw=cw+v`$, so $`Vu=w`$. The complementary block $`V_\perp:u^\perp\to w^\perp`$ is a unitary with the formula

```math
V_\perp=P_w U'P_u-
         \frac{v\langle w|U'P_u}{1+c}.\qquad\text{(2)}
```

Indeed $`\langle v|U'P_u=-c\langle w|U'P_u`$ by orthogonality, and the restriction of $`P_wR^\dagger`$ to $`w^\perp`$ is $`P_w-vv^\dagger/(1+c)`$ there.

Estimate $`z`$ to additive accuracy $`\eta=\gamma/\sqrt k`$ with high fixed probability by the scalar case of Section 1, costing $`O_{j,\epsilon}(\sqrt k)`$ calls for fixed small $`\gamma\gt 0`$. In the minus orientation estimate its conjugate instead. Form estimates of $`p,c,\alpha`$ by the formulas above, clipping $`c`$ into $`[1/2,1]`$ and using a default phase at zero. On the good event all scalar errors are $`O(\eta)`$ because the displayed scalar functions are Lipschitz on these ranges, including $`\alpha`$ by its Taylor expansion at one.

Use hats for the operators formed by substituting these estimates into (2) and the generator of $`R`$, leaving $`U`$ itself quantum. The operator errors in $`V_\perp`$ and in the skew generator of $`R`$ are $`O(\eta)`$. In particular $`\hat v=P_w\hat p Uu`$ still has norm at most $`2\delta`$. We can encode $`\widehat V_\perp`$ and $`\hat v`$ up to fixed normalizations by a constant number of direct calls when $`U`$ is a plus letter. For a minus letter the same assertion holds for their entrywise conjugates. This follows term by term from (2), using known orthonormal bases of both orthogonal complements and conjugating all known maps when required. The norm bounds are uniform even on bad estimation events.

### Transport the particles outside the reference

Regard the $`k`$ copies as a symmetric state with one known reference mode and $`D-1`$ source modes in $`u^\perp`$. Relabel the reference mode as $`w`$ by a known identification and append empty modes for $`w^\perp`$. In these two sets of orthogonal modes use the exchange generator $`L-L^\dagger`$ with

```math
L=\sum_{h,i}(\widehat V_\perp)_{hi} b_h^\dagger a_i
```

for time $`\pi/2`$. It preserves the number of particles outside the reference. For exact $`V_\perp`$ it transfers the input symmetric power exactly to $`(Vx)^{\otimes k}`$, leaving the old modes empty. With the hats it is still unitary evolution. In the untruncated space the induced operation on a product power is the tensor power of the one-particle operation, also for nonunitary $`\widehat V_\perp`$. Indeed on the symmetric tensor space $`b_h^\dagger a_i`$ is the sum of $`|h\rangle\langle i|`$ over the $`k`$ particles, as is verified on occupation vectors. The different particle generators commute.

The one-particle generator on the two complements is $`\left(\begin{smallmatrix}0&-T^\dagger\\T&0\end{smallmatrix}\right)`$ for $`T=\widehat V_\perp`$. Estimated evolution may leave residual source particles. Keep the old modes as workspace and return a default on sectors with nonempty source at decoding. The same channel on the ideal state has no such residual and cannot increase the trace-distance error.

The one-particle difference in the skew generator is $`O(\eta)`$, giving $`O(\eta)`$ vector error by integration. Hence for the product input the unhalved trace error is $`O(\sqrt k\,\eta)=O(\gamma)`$ by

```math
2\sqrt{1-|\langle x_1,x_2\rangle|^{2k}}\le
                         2\sqrt k\,\|x_1-x_2\|
```

for unit vectors. This estimate uses the product structure, avoiding a worst-case operator bound that would grow linearly with $`k`$.

Restrict to at most $`M=\min(k,\lceil C D\rceil)`$ particles outside the reference, with large fixed $`C`$. The input count is binomial of mean at most $`k\delta^2=c_0^2D`$. For a binomial random variable of mean $`\mu`$, the probability of at least $`m`$ successes is at most $`(e\mu/m)^m`$ by a union bound over $`m`$ trials among all subsets. Thus the omitted squared norm is negligible uniformly for large $`C`$. On the retained sectors the dynamics is exact before simulation. Treat the discarded sectors by any unitary extension, at vector cost at most twice their initial norm. One may keep the sector decision coherent.

For a minus letter use the [reversed label block](attainment.md) with the known projected $`\overline{\widehat V_\perp}`$ and its adjoint. Its normalization is $`O(D+M)`$. For a plus letter apply the source annihilation column first and the target creation row last with $`\widehat V_\perp`$ between them. Both outer norms are at most $`\sqrt M`$ by the total number operator. Use the simulation lemma below on the projected skew generator multiplied by $`i`$, encoding the difference with its adjoint by a two-term selector. Simulate to any fixed error with $`O_{j,\epsilon}(D)`$ calls. Separate truncated Fock spaces for the two mode groups allow intermediate label transfers before the product conserves total occupation.

### Rotate the reference into its exact image

It remains to perform $`R`$ on all particles. Apply the estimated generator for time one,

```math
\hat K=\hat\alpha\left(\sum_h \hat v_h b_h^\dagger a_0
                  -\left(\sum_h \hat v_h b_h^\dagger a_0\right)^\dagger\right)
```

where $`a_0`$ lowers the reference mode. The full untruncated estimated evolution again has error $`O(\sqrt k\,\eta)`$ in joint trace norm on the ideal product input $`(Vx)^{\otimes k}`$. We can analyze each stage on its ideal input by trace contractivity.

Restrict the orthogonal modes to occupation at most $`M`$ as above. The reference may hold $`k`$ particles. For a minus letter apply the target creation column first and the available adjoint of the projected conjugate column $`\overline{\hat v}`$ to its label. For a plus letter use the direct projected $`\hat v`$ followed by the target creation row. The target maps have norms at most $`\sqrt{D+M}`$ and the reference annihilation has norm at most $`\sqrt k`$. Their products preserve total occupation. The block for $`i\hat K`$ therefore costs constant queries at normalization $`O(\sqrt{k(D+M)})`$. The simulation cost is $`O_{j,\epsilon}(\sqrt{Dk})`$.

There is a truncation issue here because this rotation changes the number of excitations. In the full estimated evolution the state is a product power at every time. Its one-particle component outside the reference has norm at most $`\delta+2\|\hat v\|\le5\delta`$, since $`Vu=w`$ and $`\hat\alpha\le2`$. Thus the excitation count is binomial of mean at most $`25c_0^2 D`$ at every time. If $`M\lt k`$, compare the full evolution with the one deleting just the two blocks coupling counts $`M`$ and $`M+1`$. The norm of this deleted coupling is at most

```math
2\|\hat v\|\sqrt{k(M+1)}
       = O\big(\sqrt{D(M+1)}\big)
```

using the exact one-mode creation norm in the direction of $`\hat v`$. Duhamel's formula bounds the vector error by this norm times the maximum square root of the probability of count at least $`M`$ along the full evolution. The binomial tail makes this uniformly small as $`C`$ increases. The artificial evolution above $`M`$ can then be replaced at a cost of twice the initial tail norm. If $`M=k`$ there is no omitted block. In particular no cutoff growing with $`\log k`$ is needed.

Taking $`C`$ large, $`\gamma`$ small, and all fixed simulation and failure tolerances small enough proves the upper bound for $`k\ge D`$ after composition over the fixed number of letters. The reference estimates can be made only once per step and no scalar depending on the unknown device has been used for free.

## 3. Simulation of the collective generator

Suppose the successful block of a unitary $`Q`$ is $`A=iG/\alpha`$, a Hermitian contraction, with $`G^\dagger=-G`$ and $`\alpha\gt 0`$. Use a fixed finite number of direct and adjoint calls per controlled $`Q`$. For $`h\ge0`$ and $`0\lt \nu\lt 1`$ one can apply $`e^{hG}`$ with clean isometry error at most $`\nu`$ using $`O(\alpha h+\log(2/\nu))`$ calls.

First replace $`Q`$ by the reflection

```math
S=\begin{pmatrix}0&Q\\ Q^\dagger&0\end{pmatrix}
```

and include the new flag in state $`|+\rangle`$ in the clean inclusion $`J`$. This gives $`J^\dagger S J=A`$. Put $`D=2JJ^\dagger-I`$ and $`V=SD`$. Since $`\tfrac12(V+V^\dagger)J=JA`$, applying the exponential of $`-i\alpha h(V+V^\dagger)/2`$ acts exactly as required on the clean inputs.

Write $`u=\alpha h`$, $`\delta=\nu^2/8`$. Truncate the exponential of $`-iu(z+z^{-1})/2`$ to Taylor order $`L\ge\max(2eu,\log_2(1/\delta))`$. Its error on the unit circle is at most $`\delta`$ by $`k!\ge(k/e)^k`$. Divide by $`1+2\delta`$ to obtain a strictly contractive Laurent polynomial $`p`$ of error at most $`3\delta`$. For $`p^*(z)=\overline{p(1/\bar z)}`$, there is an ordinary polynomial $`b`$ of degree at most $`2L`$ with $`bb^*=1-pp^*`$. Indeed, if the latter Laurent polynomial has support $`[-k,k]`$, multiply by $`z^k`$. The resulting polynomial has no zero at zero or on the circle, and roots occur in reciprocal conjugate pairs. Choose the roots inside the disk with multiplicity. The product with its starred partner agrees up to a positive factor fixed at $`z=1`$. A positive constant is immediate.

The matrix

```math
M(z)=\begin{pmatrix}p&-b^*\\ b&p^*\end{pmatrix}
```

is unitary on the circle. The ordinary polynomial matrix $`z^{2L}M(z)`$ has degree at most $`4L`$. For any such unitary polynomial $`F(z)=\sum_{j=0}^r F_jz^j`$ of degree $`r\gt 0`$, let $`P`$ project onto the range of $`F_r`$. The top Fourier identity $`F_r^\dagger F_0=0`$ gives $`PF_0=0`$. Thus $`(I-P+z^{-1}P)F(z)`$ is still polynomial and unitary, of degree at most $`r-1`$. Iteration expresses $`M`$ using $`O(L)`$ factors $`I-P+zP`$, a constant unitary, and an overall $`z^{-2L}`$. Set $`z=V`$ by spectral decomposition. Each factor uses one controlled walk in a known flag basis. The overall phase factor uses $`2L`$ inverse walks.

Projecting the flag onto zero yields $`p(V)`$ within $`3\delta`$ of the desired unitary. On clean inputs the full vector error is at most $`\sqrt{6\delta}\le\nu`$ by expanding the squared distance between two unit vectors. All gates besides the controlled walks depend only on known quantities.

[Back to the scientific guide](README.md) · [Verification](../verification/README.md)
