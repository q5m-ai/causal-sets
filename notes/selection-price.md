# The price of selecting ordinary flat spacetime

**Research draft.** Give a model the **exact four interval totals from
an ordinary 4D sample**. How much preference for the right histories is
still missing? We get two different answers for two different models.

1. **Uniform counting.** In one 4,096-event example, at most a
   $`2^{-589489}`$ fraction of the labelled orders with those totals can
   be realized *anywhere* in flat 3+1D. This allows **all** events to move.
   Giving the original gravitational action any positive weight cannot
   change the fraction within those totals.
2. **A link-based tensor selector.** We propose an asymptotically sharp
   curve for the best possible fit to the flat sampling law at a given
   score range. The median threshold is about **1.655 times the link count
   times the square root of the natural logarithm of the event count**.
   Below that range even an optimal extra score cannot get half the target
   probability mass in common. The limiting curve is a rescaled classical
   Kolmogorov distribution. Its logarithmic transform contains the Riemann
   zeta zeros.

The second result uses the **scored exterior powers** theorem of *Arithmetic
Tensor Geometry* (ATG). No primes or zeros are used to define the histories,
their link vectors or the optimization. But the arithmetic comes from the
**selector**, not uniquely from 4D geometry. The same curve works for other
sufficiently small target lists. The optimizing score is allowed to know
the desired law; this is a benchmark for what a physical theory would have
to achieve, **not a derivation of the right score**.

These are fixed-count terminal experiments, not next-event probabilities
consistent for every horizon. No claim of quantum suppression, fundamental
units, Lean proof, independent verification of the external theorem or these
arguments, or priority. In particular the calculations do not say the
physical universe chooses uniformly among orders or optimizes this tensor.

## 1. State exactly what is held fixed

Use N named events without any imposed birth ordering. Count each strict
order on these names once. Let $`N_j`$ be the number of intervals with j
strictly intermediate events and $`L=N_0`$ the number of links. Fix a finite
K and the record $`H=(L,N_1,\ldots,N_K)`$. Write $`\mathcal C_H`$ for the
set of all such orders. At K = 3 we know more than the unsmeared 4D BDG
action, which at common density is

```math
 A_\rho=\frac4{\sqrt{6\rho}}(N-L+9N_1-16N_2+8N_3).
```

Here we preserve **totals**, not the stronger per-event constraints of the
[local switch test](growth-switches.md). Nor do we keep the complete long
interval histogram as in [the report problem](future-records.md). In return
we get sharp leading constants and a sufficient as well as necessary score
range in one specific model.

Draw N independent uniform physical-volume points in a fixed flat diamond
and use strict chronology. Take H from the actual draw. The target $`\mu_H`$
is the law of the labelled order conditional on H, not the point mass on
the particular draw. It is invariant under renaming and supported on the
flat-realizable list. We prove estimates for deterministic sequences with

```math
 L\sim \ell N^{3/2},\quad 0\lt\ell\lt\infty,\qquad
 N_j=O(N^{3/2})\quad(1\le j\le K). \qquad\text{(P1)}
```

For the conditional flat law only use profiles of positive flat probability.
Section 2 gives (P1) in probability with $`\ell=\sqrt\pi/2`$. The conclusions
for the observed record are also in probability. Equivalently use the
deterministic results along almost surely converging further subsequences.
No assumption of independence *after* conditioning on H is needed.

## 2. The scale of a typical record

Compare [Glaser–Surya, §§3–4, especially (21)](https://arxiv.org/abs/1309.3403)
on the known mean asymptotics of interval abundances. Here is a direct
fixed-count derivation including the concentration needed below. For every
fixed j we propose

```math
 \frac{N_j}{N^{3/2}}\longrightarrow
 \frac{\Gamma(j+1/2)}{2j!}\quad\text{in mean square}. \qquad\text{(P2)}
```

This says nothing about convergence after the much larger cancellations
and rescaling in the BDG action.

Let T be the proper duration of the diamond. The squared proper time from
a uniform point to the upper tip, divided by $`T^2`$, is the product uv of
the two radial null coordinates (elapsed time to the tip plus and minus
radius, divided by T). The normalized density on $`0<v<u<1`$ is
$`12(u-v)^2`$ by the spherical volume element. Hence the product has density

```math
 f(t)=6(1-t^2)+12t\ln t,\qquad 0\lt t\lt 1.
```

For the first point x with product a, the fraction to its future is
$`a^2`$. Conditional on a second point y falling there, apply the same
formula from the bottom of that subdiamond. The unnormalized density of
$`s=\tau(x,y)^2/T^2`$ on **ordered** timelike pairs is therefore

```math
 g(s)=\int_s^1 a f(a) f(s/a)\,da,\qquad g(0)=6\int_0^1 a f(a)\,da=1.
```

The interior volume fraction is $`s^2`$. Multiply the binomial probability
of exactly j interiors in N minus two trials by $`N(N-1)g(s)\,ds`$ and
integrate. Put $`s=t/\sqrt N`$. The limit integral after scaling is
$`\int_0^\infty e^{-t^2}t^{2j}\,dt/j!`$. Bounded g and a constant times
$`e^{-ct^2}`$ for the fixed-j binomial probability give domination.

For the second moment, terms with a repeated tip index are
$`O(N^3 N^{-1/2})`$ or smaller by the single-pair estimate. For four
distinct tips do the same scaling for both pairs. To justify the joint
limit, parametrize each by its first tip, positive time lag, direction
and s. Changing the spatial radius r to s contributes $`T^2 r/2`$ to the
volume density, bounded on a fixed box. Almost every limiting pair of null
segments is disjoint, and no tip is on the other segment. Indeed after
fixing their displacements, intersection constrains the translation to a
set of dimension at most two in four dimensions. Boundaries of the diamond
and zero lags are null sets for these integrations. The two small diamonds
shrink to those segments, so eventually neither contains any of the other
tips and their interiors are disjoint. The remaining multinomial counts
then converge to independent Poisson variables with means $`t^2,t'^2`$.
Even before disjointness, demanding at most j of the remaining points in
each interval bounds the probability by $`C e^{-c(t^2+t'^2)}`$, using the
geometric mean of the two marginal bounds. Dominated convergence gives
the square of the first limit. This proves (P2) and simultaneous convergence
for a fixed list of layers.

## 3. Counting the orders with exactly these totals

Write $`s_H=|\mathcal C_H|`$. The link set determines an order by transitive
closure, so $`s_H\le\binom{N(N-1)}L`$. For the lower bound we need to realize
the *actual* other entries of H without spending many links.

**Exact construction.** For j positive, a complete three-level component
of widths a, j, b has ab intervals with j interiors and $`j(a+b)`$ links,
nothing else. To supply count c take $`a=\lfloor\sqrt c\rfloor`$ and
$`b=\lfloor c/a\rfloor`$, then repeat for the remainder, stopping at zero.
The remainder is smaller than $`\sqrt c`$, so the total cost in vertices
and links is $`O_K(1+\sqrt c)`$ (iterate or use induction). Keep components
disjoint and unrelated. This spends $`O_K(N^{3/4})`$ vertices and links.
Split all remaining vertices as evenly as possible into two antichains,
and put exactly k remaining links in **any** of the M possible cells from
the first to the second. Now

```math
 M\sim N^2/4,\qquad k=L-O_K(N^{3/4}),\qquad
 \binom M k\le s_H\le\binom{N(N-1)}L.
```

Every choice is a different labelled order. These components are a counting
argument, not a model of how spacetime forms. From the two binomial bounds,

```math
 \ln s_H=\tfrac12 L\ln N+O(L). \qquad\text{(P3)}
```

**How many could be flat?** The [Warren strict sign bound](https://doi.org/10.1090/S0002-9947-1968-0226281-1)
is $`(4edm/v)^v`$ for m polynomials of degree at most d in v variables,
$`m\ge v`$; see also [Lemma 36 here](https://arxiv.org/abs/2508.07119).
Use time differences and Minkowski squared separations for all unordered
pairs, hence $`m=N(N-1), v=4N, d=2`$. A small time contraction followed
by generic perturbation handles null or equal-time pairs without changing
strict chronology of distinct events. Thus for $`N\ge5`$ at most
$`[2e(N-1)]^{4N}`$ labelled orders can fit anywhere in Minkowski space.
This flat bound is also reported in the [indexed abstract of Vi](https://doi.org/10.5281/zenodo.25114668);
we do not claim it as new.

For a flat-realized H there is at least one such order. Thus the negative
logarithm of the flat fraction in the uniform law on $`\mathcal C_H`$ is
$`\tfrac12 L\ln N+O(L)`$, asymptotic in probability to
$`(\sqrt\pi/4)N^{3/2}\ln N`$. Forgetting names and instead using uniform
counting on isomorphism classes costs at most $`\ln(N!)`$ in the log ratio.
For nonnegative weights constant at fixed H, conditioning on a positive
H gives exactly the same uniform law. This includes fixed-count weights
based solely on the original action when $`K\ge3`$. It does **not** say H
itself remains typical after reweighting or that all complex phases add
constructively across different H.

## 4. A different question: the score range needed by ATG

Return to the [scored exterior powers construction (G2)–(G3)](growth-selection.md#3-from-a-tensor-extremum-to-a-probability-law).
Give **one alternative per order** in $`\mathcal C_H`$ with the rank-one
column 1. Its Euclidean position $`x_C`$ is the binary directed **link**
vector, one orthonormal axis per ordered pair. This placement, the count
constraint and reading optimizing copy frequencies as probabilities are
postulates. There is no spacetime embedding in the selector. Write

```math
 A_N=L\sqrt{\ln N},\qquad
 F(t)=\mathbb E\max_{C\in\mathcal C_H}(t_C+S x_C\cdot G),\qquad
 S^2=2\sum_{j\ge1}\xi_j/j^2.
```

Here G is a standard normal vector and the $`\xi_j`$ are independent
mean-one exponentials, independent of G. This $`A_N`$ is a **score unit**,
not the gravitational action $`A_\rho`$. The [external tensor theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7399-L7497)
identifies F with the limiting optimal spectral value plus score per copy
and supplies the finite error used below. The winner is almost surely unique
since all link vectors differ. Write $`Q_t`$ for its law. The same law is
the limiting optimizing frequency vector.

Measure success by probability mass in common, $`1-\mathrm{TV}(Q_t,\mu_H)`$,
with total variation equal to half the sum of absolute differences. Allow
**any deterministic extra scores** invariant under renaming, subject to
$`\max t-\min t\le u A_N`$ for fixed $`u\ge0`$. Denote the supremum of
success by $`J_N(u)`$. The proposed sharp response is

```math
 \lim J_N(u)=\Pr(S\le u)=J(u). \qquad\text{(P4)}
```

This also holds for the induced unlabelled distributions: invariant laws
are uniform over names conditional on the isomorphism class. The same limit
holds for optimizing **finite determinant sectors** at the copy schedule
in §5. Without the score constraint one can fit arbitrary positive masses;
there is no prediction of a unique physical distribution here.

### The random advantage of the competitors

Let $`Z_C=x_C\cdot G`$ and $`\mathcal F`$ be the support of the target.
Then in probability, and also in first absolute mean,

```math
 \frac{\max_{\mathcal C_H} Z_C}{A_N}\longrightarrow 1,\qquad
 \frac{\max_{\mathcal F}|Z_C|}{A_N}\longrightarrow 0. \qquad\text{(P5)}
```

Each variable is normal with variance L. The union bound with (P3) proves
the upper estimate at any factor above 1. The same bound with the much
smaller flat list proves the second estimate. No independence of order
scores is needed. For the first lower bound use the explicit construction
in §3. Keep the predetermined component links and take the k largest of M
**independent cell normals** on the remaining bipartite part. For every
fixed $`0<\epsilon<1`$, the expected number above
$`(1-\epsilon)\sqrt{\ln N}`$ is
$`N^{2-(1-\epsilon)^2/2+o(1)}`$, much larger than k, by the Gaussian tail.
A binomial bound gives enough with probability tending to one. The sum on
the predetermined links has variance $`L-k`$ and is negligible. This proves
the lower bound. Integrating the union tail above any sufficiently large
multiple gives uniform integrability of the scaled absolute maxima.

In particular, without extra scores the missing advantage over even the
**best** flat target, divided by $`A_N`$, differs from S by a quantity tending
to zero in probability. The same conclusion holds if all N use the same S.
The limiting mean advantage is $`\mathbb E S=\sqrt{2\pi}\ln 2`$ in these
units: a unit projection is logistic with mean absolute value $`2\ln 2`$,
versus $`\sqrt{2/\pi}`$ for the independent normal factor. Thus the unscored
per-copy spectral optimum itself is asymptotic to
$`(\pi\ln 2/\sqrt2) N^{3/2}\sqrt{\ln N}`$ for typical flat H.

### Why the bound is attainable, even for the whole target law

No scores of the allowed range can put a winner in the target support
when its deficit exceeds $`u A_N`$. By (P5) and continuity of S, this gives
the upper bound in (P4), even for scores which use names. The case u zero
is finished. Giving the entire target list a uniform bonus of $`u A_N`$
already attains the bound for **membership**, but might give the wrong
probabilities *within* the list.

To see that this need not cost more at leading order, optimize within the
support alone, using the noise law **conditional on** $`S\lt u`$. Choose offsets
b minimizing

```math
 \mathbb E\left[\max_{C\in\mathcal F}(b_C+S Z_C)\mid S\lt u\right]
          -\sum_{C\in\mathcal F}\mu_H(C)b_C.
```

For each N separately this continuous convex function is invariant under
constant shifts. With $`\max b=0`$ the first term is nonnegative by testing
a zero-offset coordinate. Every target mass on the list is positive, so
the objective goes to infinity with $`-\min b`$ and a minimizer exists.
Average a minimizer over all renamings by convexity, then shift it back to
maximum zero. Differentiating the unconstrained objective (ties have
probability zero) shows that this offset rule on the list gives **exactly**
$`\mu_H`$ under the conditional noise. This is the usual random-utility
convex duality argument; compare [Chiong–Galichon–Shum](https://doi.org/10.3982/QE436).

The offsets might have enormous range for rare events. Clip them from
below at $`-N^{-1/8} A_N`$. The clipped choices agree with the original
ones with probability tending to one conditional on $`S\lt u`$: by the flat
count and Gaussian union bound the largest absolute target noise is less
than half this clipping depth with high probability. A clipped entry then
cannot beat the zero-offset alternative. Now give all targets the clipped
offsets plus $`u A_N`$, and all other orders zero. For large N this respects
the range constraint. By (P5), on $`S\lt u`$ the within-list winner is also the
overall winner except with probability tending to zero (first exclude a
small neighborhood of u). Thus the subprobability contributed by this
event differs from $`J(u)\mu_H`$ in total mass of absolute errors by o(1).
This proves the matching overlap lower bound. The scores do **not** use
the realized S or G. They do use the supplied target probabilities.

## 5. Finite tensors, not just a random utility analogy

Let $`M_r(t)`$ be the optimal scored signed-determinant sector value at
r copies, and p any optimizing frequency vector. With $`\Delta`$ the
normalized mean width of the placement, the ATG finite bound gives
$`0\le F(t)-M_r(t)/r\le E_r=s_H\Delta\ln(r+1)/r`$. For any subset B
of alternatives add $`\delta>0`$ to all its scores. The original sector's
value per copy rises by $`\delta p(B)`$. The expected maximum rises by at
most $`\delta`$ times the probability that B gets within $`\delta`$ of the
winner. All distinct positions have distance at least one, so any pairwise
noise difference has logistic density bounded by 1/4, even after shifting
by the scores. The union bound on close pairs and the same argument on the
complement give

```math
 \mathrm{TV}(p,Q_t)\le s_H^2\delta+E_r/\delta. \qquad\text{(P6)}
```

No factor for the number of subsets is needed. This is uniform in t, so it
also controls the supremum over scores and any choice of maximizing sector,
even if the finite sector is not itself symmetric. For instance take
$`\delta=3^{-3N^2/2}`$ and $`r=3^{3N^2}`$. We have
$`s_H\le 3^{N(N-1)/2}`$ and polynomial mean width (radius at most N in at
most $`N^2`$ dimensions). The bound tends to zero. The schedule is a
sufficient one, not an efficiency claim. This step and the interpretation
of F as a spectral value use ATG. If one simply *postulates* its random
maximizer instead, the Gaussian, counting and inverse-score calculations
stand on their own.

## 6. Where the arithmetic enters

The common scale has the law of **twice** the Kolmogorov statistic (supremum
of the absolute standard Brownian bridge). The probability identity and its
zeta connection are classical; see [Biane–Pitman–Yor](https://doi.org/10.1090/S0273-0979-01-00912-0).
Here they govern how the optimal **distributional overlap** changes as one
can spend more score, not a goodness-of-fit statistic computed on spacetime
points. For $`u>0`$,

```math
 \begin{aligned}
 J(u)&=1+2\sum_{j\ge1}(-1)^j e^{-j^2u^2/2}\\
 &=\frac{2\sqrt{2\pi}}u\sum_{k\ge0}
       e^{-\pi^2(2k+1)^2/(2u^2)}.
 \end{aligned}\qquad\text{(P7)}
```

Indeed truncate the exponential sum for $`S^2`$ at m. Partial fractions of
its Laplace transform give the survival coefficient of $`e^{-j^2u^2/2}`$
as $`\prod_{k\ne j}k^2/(k^2-j^2)`$ over $`1\le k\le m`$, namely
$`2(-1)^{j-1}(m!)^2/((m-j)!(m+j)!)`$. These are bounded by 2 and converge
termwise. The second form follows by Poisson summation of the alternating
Gaussian. Together they give rapid decay at both ends for the distribution's
two tails and hence an entire moment transform. Integrate the first survival
series for $`\Re z>1`$ and continue:

```math
 \int_0^\infty u^z\,dJ(u)
 =2^{1+z/2}\Gamma(1+z/2)(1-2^{1-z})\zeta(z).
 \qquad\text{(P8)}
```

At $`z=1/2+i\gamma`$ the other factors are finite and nonzero. Thus the
missing frequencies of this **weighted log-score transform of the limiting
response** are exactly the critical-line zero ordinates. This equivalence
requires no Riemann hypothesis. We have not proved any zeros are on that
line by this argument, and no physical clock frequencies have appeared.

More generally, (P5)–(P6) and the calibration work for **any** invariant
target on a list of size $`\exp(O(N\ln N))`$ in the same set of orders.
This is an important negative control on the interpretation. The common
scale from ATG produces (P7); the geometry here supplies the scale of the
link count, a realizable small list and a concrete physical question. The
zeta signature is not evidence that the true law of gravity contains this
score mechanism.

## 7. Checks

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python selection_price.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_selection_price
```

[Code](../selection_price.py) and [tests](../test_selection_price.py).
Use trial zero from [the switches experiment](growth-switches.md#5-finite-certificates),
seed `[20270115, N, 0]`. Given the measured integer totals, the loss below
is the nonnegative whole-bit lower bound on minus log base two of the
uniform labelled flat fraction. Compare the **integer** binomial lower
count in §3 to $`[6(N-1)]^{4N}`$, using $`e<3`$. Zero is inconclusive.

| N | L, then layers 1, 2, 3 | M | k | Loss (bits) | Gaussian bounds |
| ---: | --- | ---: | ---: | ---: | ---: |
| 512 | 6,034; 1,778; 983; 602 | 19,182 | 5,636 | 0 | 0.412–0.948 |
| 1,024 | 18,615; 6,412; 3,931; 2,773 | 87,616 | 17,833 | 12,316 | 0.490–0.936 |
| 2,048 | 57,759; 21,700; 13,782; 10,173 | 383,161 | 56,270 | 119,340 | 0.543–0.925 |
| 4,096 | 180,733; 71,758; 46,863; 36,079 | 1,738,442 | 178,012 | 589,489 | 0.590–0.915 |

The last column brackets the **mean of the first ratio in (P5)**, rounded
to nearest, not the finite success probability. For k of M normals set
$`t=\Phi^{-1}(1-k/M)`$. The sum of the k largest is bounded above by
$`kt+\sum_i(G_i-t)_+`$, with expectation $`M\phi(t)`$ for standard normal
density $`\phi`$. The excess is at most the absolute count discrepancy
above t times $`|t|+\max_i |G_i|`$. By Cauchy–Schwarz, binomial variance
and integration of the Gaussian union bound the expected excess is at most
$`\sqrt k(|t|+\sqrt{2\ln(2M)+2})`$. Subtract it for a lower bound using the
construction, whose fixed links have zero mean noise. Use just the upper
estimate with $`L,N(N-1)`$ for all possible directed cells. Divide by
$`A_N`$. These sizeable finite effects caution against reading asymptotic
thresholds as calibrated parameters for 4,096 events.

The **limiting** 10%, 50% and 90% overlaps require normalized ranges
**1.142347, 1.655147 and 2.447696**. Independently compare the two series
with SciPy's Kolmogorov tail and high-precision theta values. To check the
transform, integrate by parts on log range x using
$`1+z\int e^{zx}(1_{x\ge0}-J(e^x))\,dx`$, truncating to −3 through 2.5.
Bracket imaginary-part sign changes at spacing 0.25 through frequency 26;
keep roots with complex residual below $`10^{-11}`$. The scan returns
**14.134725, 21.022040, 25.010858** without zero data. This is quadrature
of the predicted curve, not a finite tensor computation or an independent
observation in a sprinkling. It is not a certified or exhaustive zero search.
