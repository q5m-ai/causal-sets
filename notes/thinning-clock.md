# A field in an unmarked order, independent of its smooth geometry

**Research draft.** A candidate for the source in a gravitational balance
law must be able to change *without* changing the metric. Here is a
microscopic degree of freedom that can do that. It uses just the first
three interval counts, survives deletion at any fixed positive retention,
and disappears from every fixed-size uniform subsample in the dense limit.
The last two statements concern different limits.

The price is a change of ensemble. **This is not ordinary Poisson
sprinkling.** We construct local correlations; we do not explain their
origin or infer that real matter is made of them. There is no field label
in the measured order, but putting a free function in its law is substantive
extra input. The [balance calculation](arithmetic-balance.md) uses its
measured value, not fit that function to curvature. Neither argument is a
Lean proof or independently checked.

## 1. A count that survives a change of resolution

Use smooth four-dimensional geometry in the [buffered normal diamonds of
(A1)](local-link-response.md#1-statement). Draw n independent sites by
physical volume. Independently conditional on the sites, replace each site
x by an antichain of M events with identical external relations. Use every
comparison between ordered sites. Then erase site membership and positions.
For the main example use

```math
 \Pr(M=1,2,3\mid x)=(a(x),1-2a(x),a(x)),\qquad 0\lt a\lt 1/2.
```

Here a is smooth. Mean occupancy is **two everywhere**. Every finite order
obtained this way with generic sites also admits distinct nearby positions
in the original metric: all external relations have positive margins and
one can place each finite cluster on a sufficiently small spacelike disk.
This does not make those positions independent or typical. Independently
keep each event with the same probability $`0\lt r\le1`$, once for the entire
catalogue. For mean counts and macroscopic sampling this just changes two
to $`2r`$.

Write $`b_j`$ for the local probabilities of j survivors given at least
one, and $`f_j`$ for their falling factorial moments. Let $`N_j`$ count
ordered pairs with j strict interior events, $`L=N_0`$. The proposed local
readings in the dense limit followed by shrinking to x are

```math
 \begin{aligned}
 b_1&=2N_1/L,\\
 b_2&=2N_2/L-3b_1^2/4,\\
 b_3&=1-b_1-b_2,\\
 I&=f_1 f_3/f_2^2=3a/(1+a)^2,\\
 \psi&=\ln I .
 \end{aligned}\qquad\text{(S1)}
```

The first two equalities denote limits, not unbiased finite estimates.
For general occupancies up to three with positive probabilities the same
inversion works, with the original factorial ratio in place of the
expression in a. For the stated law the original three factorial moments
are $`2,2+2a,6a`$. Erasure multiplies moment j by $`r^j`$ and conditioning
on survival divides them all by the same number. Both cancel in I.
Conversely a monomial in these three moments ignoring both common scale
and retention has exponents satisfying $`\sum c_j=\sum j c_j=0`$. The
primitive integer solution is $`(1,-2,1)`$ up to sign. In log coordinates
these nuisance shifts span the kernel of this linear functional. We choose
this unit of log scale. Invariance alone does not fix the unit, demand a
monomial or identify it with arithmetic motion.

This gives **one freely variable scalar**: I has positive derivative on
this range, so the values and derivatives of $`\psi`$ can vary locally
independently of the smooth metric. In the iid control there is only one
event per site. Then $`b_1=1`$, both higher factorial moments vanish and
(S1) is **undefined**, not a spontaneously generated field. A constant
reference for that sector would be another convention.

### Why the count measures occupancy

Condition on the number m of surviving sites. They are iid with density
proportional to the survival probability times physical volume. This is a
smooth positive density. The surviving marks then have probabilities b
at their positions. Denote their mean by h. For two fixed sites with j
intervening **sites**, the endpoint multiplier is the product of the two
occupancies, and the number of interior **events** is the sum of the j
interior marks. The interior positions are iid from the restricted density.
For j up to two, conditional expected multipliers for the three counts are
therefore $`h(x)h(y)`$ times the coefficients through degree two of

```math
 (\bar b_1 z+\bar b_2 z^2+\bar b_3 z^3)^j,
```

where the bar averages over that interval. Larger j contribute nothing.

Here are details of the local limit, extending the [flat layer proof
(P2)](selection-price.md#2-the-scale-of-a-typical-record). Fix the lab
before taking m large. Use the coordinates of [(A2)](local-link-response.md#2-the-continuum-operator-and-the-individual-order-limit):
the interval probability is $`\sigma^2 c`$ with positive c bounded above
and below, $`\sigma`$ squared proper time, density bounded in
$`d\sigma`$ and the remaining bounded coordinates. Smooth density factors
can be inserted in the lifted unit diamond integrals for c and the bars:
the map back has a limit on the null face, and the denominator after
factoring out $`\sigma^2`$ stays positive. Set $`z=\sqrt m\,\sigma`$.
The j-site probability tends to $`e^{-cz^2}(cz^2)^j/j!`$ there. Integration
in z gives $`\Gamma(j+1/2)/(2j!\sqrt c)`$. Thus the same positive null
measure, including the endpoint multiplier and $`1/\sqrt c`$, occurs in
all three counts divided by $`m^{3/2}`$. Relative to layer zero the j-site
weights are 1, 1/2, 3/8. As the lab shrinks, the bars differ from the
local probabilities by at most their oscillation there. This gives (S1).

For concentration, square the sum with its bounded marks. Coincident
pairs cost $`O(m^{3/2})`$ and shared-tip terms $`O(m^2)`$ by integrating
two null widths conditional on the common tip. Indeed the union must have
at most four other sites, with probability bounded by a polynomial times
$`C\exp(-c_0 m\max(\sigma_1^2,\sigma_2^2))`$. For four different tips
use the same domination. Almost all limiting null segments are disjoint:
given one segment, generators hitting it are parameterized in the
normalized null bundle by a point on it, a sky direction and a backward
flow time. These four parameters give a null set in the six-dimensional
base and direction measure by smooth geodesic flow. The intervals collapse onto these segments, hence are eventually
disjoint for those parameters. The two fixed-count multinomial weights
tend to the product of Poisson weights, and conditional on counts the
marks in the two interiors are independent. This gives vanishing variance
after normalization. No finite-catalogue independence of overlapping
intervals is assumed.

### Endpoint readings in one catalogue

Within a fixed strict interval D from p to q use a lower cap: take all
x in D for which the strict count from x to q exceeds $`1-\epsilon`$
times the count in D. Reverse for the upper cap. Each cap is order convex.
At fixed $`0\lt\epsilon\lt1`$ replace counts by physical volumes in the dense
limit. To see this, condition on the endpoint sites. Every inner count is
a sum of independent bounded cluster sizes times inclusion indicators,
apart from at most the fixed sites. Exponential concentration and a union
bound give uniform absolute error $`o(n)`$ in probability. Squeeze the
caps between deterministic volume caps at neighboring thresholds. Counts
of each layer are monotone under these inclusions **because** the caps
are convex. The preceding null-measure argument works with both tips
restricted to a deterministic cap, using the original lab probability
for the interior. Level boundaries have zero limiting tip measure: the
volume varies strictly along timelike coordinate lines, and either tip
marginal of the null integral is absolutely continuous by using that tip
as the cone base. The cap has positive interior, and the closed caps
shrink to p by strict volume loss away from p on the closed diamond.
Thus taking $`\epsilon\downarrow0`$ after density gives the value at p;
likewise at q. No direction, site information or separate catalogue is
needed. Assign any fixed finite fallback on undefined finite estimates
when using bounded phase observables. This is harmless in the interior of
the model, not a method to infer a field in the iid control.

## 2. What the smooth measurement forgets

A uniformly selected fixed number k of events sees the ordinary smooth
order law, whatever a. More strongly this holds in total variation for
$`k=o(\sqrt n)`$ for the **unconditional** sample law. Draw proposals
uniformly among the $`3n`$ possible slots, accepting occupied retained
slots and ignoring repeats. Conditional on the order this samples without
replacement (on the negligible event of insufficient population use a
fallback). Until the first repeated **site** the proposals can be coupled
to fresh iid sites, each accepted with position-independent probability
$`2r/3`$. For the fresh process the number of proposals to k acceptances
has second moment $`O_r(k^2+k)`$, so the collision probability is
$`O_r((k^2+k)/n)`$. The accepted positions have physical volume law.
This applies within any fixed interval conditional on its endpoint sites,
with constants depending on its positive volume fraction. It is not TV
convergence of the entire order, nor of a growing subsample law conditional
on an already drawn catalogue.

Use this fact for the [constant-source link resolvent](link-spectrum.md#what-converges).
For example, from a strict interior of size m take a uniform subset of
$`\lfloor m^{1/3}\rfloor`$ events and **recompute** its links. At fixed
positive interior volume one may replace m in this sample size by its
mean: fluctuations $`O_{\mathbb P}(\sqrt n)`$ change the cube root by
$`o_{\mathbb P}(1)`$ and one can sandwich the random integer among three
deterministic sizes on the same random permutation. Each has the same
limit by the coupling and (A2). Averaging over all such subsets also works
by boundedness at fixed scales. This separates geometry from the clock
using one measured order. It does **not** assert that the full clustered
link operator is the ordinary one. Subsampling this sparsely **before**
reading the clock would destroy its signal.

## 3. Finite tests and a failure

[Code](../thinning_clock.py) and [tests](../test_thinning_clock.py).
The homogeneous pilot uses eight sets of sites per size, shared between
controls, seeds `[20270125, n, trial]`, adding stream 0 or 1 for the two
occupancy laws. Thin each realized order in place at half retention. The
first estimate uses (S1) without a bias correction. A second, deliberately
naive diagnostic takes the factorial ratio of the sizes of all classes
with identical strict past and future. It is **not** told the sites.

| Sites | Input | Mean layer I | Mean naive class I |
| ---: | --- | ---: | ---: |
| 512 | iid | .7821 | 42.2404 |
| 512 | low / half | .4728 / .5979 | 3.0304 / 3.6274 |
| 512 | high / half | .5553 / .6079 | 2.5042 / 4.2931 |
| 2,048 | iid | 1.0462 | 192.5292 |
| 2,048 | low / half | .4333 / .6452 | 1.5966 / 2.7313 |
| 2,048 | high / half | .5721 / .6384 | 1.4281 / 1.6044 |

Truth for low/high is .2479/.6122; iid has no clock. **Neither estimator
is reliable here.** For example the layer estimate orders the two full
2,048-site inputs correctly in 8/8 but the half samples in only 2/8.
Near-null count ratios converge slowly. Unrelated isolated events share
an empty past and future; even one large accidental class can dominate
the third factorial moment. We did not use these outputs to fit gravity.

### A separate bounded-class experiment

After the pilot, use the known support bound of three. Discard classes
larger than three in the **class** estimator, not the layer statistic.
For consistency on fixed interior compact sets, two distinct nearby sites
at coordinate distance d differ in their relations to a distinguishing
region of volume at least $`c d`$. Indeed sweep a patch of one null cone
inside the lab: to first order its normal displacement is the pairing
of the separation with the initial null covector times a smooth nonzero
factor. Null covectors span; choose one of finitely many patches with
uniformly positive absolute pairing on unit separations. Use compactness
and shrink the patches for a uniform strip. For distant sites the bound
away from zero follows by compactness and distinct chronological sets
inside the lab, also for a second point on the boundary. Equal classes
therefore have expected accidental site partners at most
$`C n\int_0^1 d^3 e^{-c n d}\,dd+O(n e^{-c'n})`$ per interior site.
Exhaust the interior by compacts. The fraction of sites affected tends
to zero; bounded class weights now suffice for the law of large numbers.
This reasoning would **not** justify unbounded third moments.

Use a flat diamond with tips at times −1 and 1 and
$`a=.25\pm .2t`$. Split **by order alone** into more successors than
predecessors and the reverse, omitting ties. Use classes in the whole lab.
By concentration the split tends to the two time halves: past and future
volume fractions there compare as the squares of
$`(1\pm t)^2-|X|^2`$. Mean absolute time is 1/5. Before conditioning on
survival the factorial moments are linear in a, so the two predicted
ratios are obtained at .21 and .29, namely .43030 and .52281, both before
and after deletion. The sign alternates by trial and is used only in scoring.
New seeds `[20270126, n, trial]` with a final 1 for the occupancy stream;
12 trials per size. These are **not** the same estimators or task as the
pilot.

| Sites | Retention | Mean low | Mean high | Correct direction |
| ---: | ---: | ---: | ---: | ---: |
| 2,048 | full | .43031 | .52005 | 12/12 |
| 2,048 | half | .44362 | .54161 | 11/12 |
| 8,192 | full | .43005 | .52309 | 12/12 |
| 8,192 | half | .43036 | .51698 | 12/12 |

This detects an imposed change of *local correlations* in a single flat
geometry. It neither verifies the continuum field equation nor establishes
that the clock exists in nature.
