# How strongly must a growth law prefer the right links?

**Research draft.** An ordinary 3+1D sprinkling contains many places where
one can exchange two causal links, without disturbing transitivity, anyone's
number of ancestors or descendants, **or any event's incoming or outgoing
counts in the four BDG layers**. As the sample grows, the vast majority
of the resulting orders do not fit in flat 4D at all. How does a proposed law know which choices go together?

- In twelve 4,096-event samples we certify **2,845 to 3,837 independent
  binary switches** per sample. All combinations in each family give
  different unlabelled orders. Keeping the old positions fixed, at most
  a $`2^{-654}`$ fraction can fit, even allowing the entire future to move
  on its side of the cut. This is a conservative counting bound, not a
  measurement of the fraction or of its probability under nature's law.
- We propose a high-probability lower bound of $`cN^{3/2}`$ switches. This
  beats the $`O(N\log N)`$ bits needed to list a flat order. It gives a
  **selection test**: even allowing couplings to depend on N, several broad
  classes of models assign probability at most $`\exp(-c' N^{3/2})`$ to a
  set whose flat sampling probability tends to one. This includes the
  [tensor growth family](growth-selection.md)
  even after any nonnegative terminal reweighting by the original action.
- The same obstruction applies locally across a smooth regular crossing
  under the conditions in §6. This is about obtaining the right distribution
  **within** a metric, not choosing between metrics.

The target is the **full finite-order law** at increasing sizes. Failure
in total variation does not preclude agreement on coarse observables, order
densities at bounded sample size, or a different notion of emergence. We
use positive probabilities or specified random maximization models, not a
Lorentzian quantum path sum. No Lean, independent proof audit or priority
claim. Sections 1–2 and the resulting elementary probability bounds do not
need Arithmetic Tensor Geometry (ATG). Section 4 tests what the scored
exterior-power proposal in the companion note actually selects, including
a finite signed-determinant bound (S6) using ATG. For a sharp **global**
count and the optimal response to extra scores when only layer totals are
fixed, see [the selection price](selection-price.md).

## 1. Free comparisons and protected counts

Let C be a finite strict order. Write $`x\prec y`$ for the order relation
and $`I(x,y)`$ for the set strictly between them. Fix a nonnegative integer
K. At each v keep the **incoming record**: number of predecessors and,
separately for $`0\le j\le K`$, number of predecessors x with
$`|I(x,v)|=j`$. Keep the outgoing record by reversal. K = 3 includes all
the layers of the original unsmeared 4D bracket
$`B=N-N_0+9N_1-16N_2+8N_3`$ and action $`4B/\sqrt{6\rho}`$ at fixed density.
In particular the incoming record fixes the [increment](causal-forks.md#1-separation-versus-a-common-successor)
at that event in **any** natural birth labelling. These records need not
fix the histogram of *longer* intervals.

Take disjoint pools A and B' with no relations from B' to A. Call all other
vertices guards. For $`x\in A,y\in B'`$, a cell xy is **free** if:

1. It is a link or an incomparable pair.
2. For **every** $`p\prec x`$ there are at least K + 1 guards strictly
   between p and y.
3. For **every** $`y\prec q`$ there are at least K + 1 guards strictly
   between x and q.

Any set of free cells can be set arbitrarily to present or absent. To see
this, a two-step path never uses two changed cells. A new two-step path
forces an unchanged long comparison by 2 or 3. A retained two-step path
could not have had a free cell for its conclusion. This proves transitivity.
All guards used in the test remain between the same endpoints, since
comparisons to a guard are never touched. Any change to an interior count
on a retained comparison uses some changed cell and therefore affects only
an interval with more than K interiors both before and after. Newly added
comparisons are links: an intermediate would require a path of two unchanged
comparisons since neither an arrow out of B' nor one into A is switched.

A **square** uses two rows x, w and two columns y, z, with all four cells
free and the following alternatives:

```math
 \begin{array}{c|cc}
  &y&z\\\hline x&1&0\\ w&0&1
 \end{array}
 \quad\longleftrightarrow\quad
 \begin{array}{c|cc}
  &y&z\\\hline x&0&1\\ w&1&0
 \end{array}. \qquad\text{(S1)}
```

This is a degree-preserving graph switch with extra interval safeguards.
One can also exchange just one column. A full switch preserves **both**
records at every vertex. A single-column exchange preserves all incoming
records but generally not outgoing ones. In a packing no two squares use
the same cell; shared vertices are fine. All choices commute. A natural
labelling with A before B' works for all choices, since there is no backward
path. If the rows are old and columns new at a cut, this keeps the entire
old order and the entire new-to-new order fixed. No alteration of an
already realized history is proposed.

Maximize the packing size over the pools to get an intrinsic invariant
$`M_K(C)`$. A packing of size m gives $`2^m`$ labelled full-switch orders,
hence at least $`2^m/N!`$ unlabelled ones. Section 5 improves this finite
certificate by making the endpoints identifiable.

**Contrast with [the report test](future-records.md).** There the
alternatives are all realizable in one metric, even when keeping the full
interval histogram. Here the larger family is made of **abstract orders**;
we keep finitely many layers but at every vertex separately, and ask why
a model would concentrate on the realizable alternatives.

## 2. Why there are so many switches

**Proposed bound.** For N independent uniform physical-volume events in the
open 4D Minkowski diamond with tips at times ±1, and every **fixed** K,
there is a constant $`c_K>0`$ such that

```math
 \Pr\{M_K(C)\ge c_K N^{3/2}\}\longrightarrow 1. \qquad\text{(S2)}
```

In fact rows can be below the waist and columns above it. We use coordinates
only to find witnesses, not to define a switch. The constants from this
proof could be extremely small. The numerical search uses a different,
less restrictive test than the sufficient configurations below.

**Four small boxes.** At time $`-s`$ center two row boxes at spatial
positions $`\pm\sqrt2 s\,e_2`$, and at time s center the two column boxes
at $`\pm\sqrt2 s\,e_3`$, say $`s=1/5`$. All four cross separations at the
centers are null. Take small fixed open boxes, A the union of the row boxes
and B' the union of the column boxes. Put $`h=N^{-1/2}`$. In each cell let
$`\delta=t_y-t_x-|X_y-X_x|`$. Ask that the two diagonal gaps be between
h and 2h, the other two between $`-2h`$ and $`-h`$.

For independent tips, the four-gap event in these boxes has probability
comparable to $`h^4`$. Given both row points, at each column the gradients
of the two gaps are independent by the distinct null directions. Use the
two gaps in place of two coordinates, with Jacobians bounded above and
below. For the lower bound restrict rows to smaller boxes so both zero
levels still intersect the interiors of the column boxes. The reverse
statement also holds. Given one tip, a single band at the other costs
$`O(h)`$ in volume. Constants below are uniform in the boxes.

**Make a cell free with probability bounded below.** In coordinates at x
take u and v to be elapsed time plus and minus displacement along the spatial
direction to y, and Z the two transverse coordinates. Then
$`x=(0,0,0),\ y=(D,\delta,0)`$ with D bounded above and away from zero.
Timelike displacement means both null increments positive with product
larger than the squared transverse displacement. Use a tube through the
whole sampling region

```math
 |v|\le Lh,\qquad |Z|\le L\sqrt h,
```

of volume $`O(h^2)`$ for a large fixed L. Require no further sample points
in the tube except K + 1 guards in **each** of the two boxes

```math
 D/3\lt u\lt 2D/3,\qquad |Z|\lt\epsilon\sqrt h,\qquad
 v/h\in(-5,-4)\ \text{or}\ (4,5).
```

The boxes are in the interior, outside the endpoint pools. For small fixed
$`\epsilon`$, negative-v guards precede y but do not follow x, and positive-v
guards follow x but do not precede y. A point between x and y would be in
the tube and cannot be a guard of either kind.

For $`p\prec x`$ write $`p=(-r,-d,W)`$, so $`|W|^2<rd`$ with r bounded.
If $`d\le C h`$, p lies in the tube for L sufficiently large, impossible.
Otherwise p precedes **all** the negative-v guards, since for such a guard

```math
 (r+u)(d+v)-|W-Z|^2\ge u d-C_1 h-C_2\sqrt{dh}>0
```

on taking C large first. The reverse argument for every successor of y
uses the positive-v guards, measuring v from $`\delta`$. This proves the
three conditions. The other two sampled endpoints are outside the tube by
box separation. For a square, the four lines have distinct directions at
each common tip, and their middle guard boxes are separated. For sufficiently
small h no required guard region meets another tube. The volume of each
required region is comparable to $`h^2=1/N`$, and the union of all four
tubes has volume $`O(1/N)`$. The multinomial probability for the exact counts
and no other points there is bounded below by a positive constant.

**Many successes, not just a large mean.** Count the successful ordered
four-tuples, one tip in each specified box. Their mean is comparable to
$`N^4 h^4=N^2`$. For pairs sharing tips, just bound the gap events. Given
the first tuple, completing a second with one tip fixed costs $`O(h^4)`$
(choose the other tip on that side, then two double bands); with two on
the same side also $`O(h^4)`$; with two adjacent tips $`O(h^3)`$ (one single
then one double); with three $`O(h^2)`$; with four at most one. Thus the
sum with overlaps is at most a constant times

```math
 N^7h^8+N^6h^7+N^5h^6+N^4h^4=o(N^4).
```

For disjoint tuples, the contribution to covariance per pair is
$`o(h^8)`$. Here are details since both tests use the **same** remaining
cloud. Use gap coordinates in both tuples, scaling each gap by h; the
Jacobian contributes $`h^8`$ times a bounded factor on fixed bounded sets.
For almost every limiting configuration, no tip lies on a line of the
other tuple, and lines from different tuples do not coincide. Indeed each
tip of a null quadruple has an absolutely continuous marginal in these
charts (one can instead leave that side free). A tube intersection then
has volume $`o(h^2)`$: along one line the length within $`O(\sqrt h)`$ of
the other tends to zero, and a cross-section costs $`O(h^2)`$. The finitely
many fixed tips therefore do not interfere for small h and with probability
$`1-o(1)`$ no remaining point is in overlapping tubes. For disjoint pieces
of total probability $`O(1/N)`$, the multinomial counts differ by $`o(1)`$
in total variation from independent Poisson counts with matching means:
couple the total binomial count to a Poisson, then allocate identically.
Changing N minus four to N minus eight changes the means by $`O(1/N)`$.
This proves asymptotic independence conditional on those tips up to an
additive $`o(1)`$ for the two tests. Dominated convergence in the scaled
charts gives the claimed covariance estimate. Thus the variance is
$`o(N^4)`$ and at least $`cN^2`$ squares succeed with high probability.

**Packing without a logarithmic loss.** With high probability every cell
belongs to at most $`C\sqrt N`$ candidate squares, even ignoring the guard
test. To check this, condition on the four box counts, then use independent
uniform positions in each box. Fix adjacent tips x,y and first expose the
opposite row box. At most $`C\sqrt N`$ rows w fall in y's single band, by
a binomial tail. Moreover, uniformly for any opposite column z, at most
$`C\log N`$ of those rows are in z's band too. Use an h-net for z with
bands enlarged by a constant factor, the double-band volume $`O(h^2)`$
and a binomial tail of bounded mean. Both failure probabilities beat any
specified inverse power of N with suitable constants.

Now expose the opposite column box. Each independent z contributes the
number of those rows w for which xz and wz both qualify. It is bounded by
$`C\log N`$ and has conditional expectation at most $`C\sqrt N h^2`$ by
summing double-band probabilities over w. A bounded-sum tail (scale to
$`[0,1]`$ and use the exponential moment) bounds the probability of more
than $`C'\sqrt N`$ completions by $`\exp(-c\sqrt N/\log N)`$. Union over
the four roles and all possible fixed tip indices. Greedily taking one
successful square now discards at most $`4C\sqrt N`$ squares at a time.
This proves (S2). No independence of square successes at shared cells has
been assumed.

## 3. Consequences for probability laws

A flat order on N labelled events in four dimensions has only
$`\exp(O(N\log N))`$ possible values. For example, specify time ordering
and the strict signs of the squared separations: $`O(N^2)`$ quadratics in
4N real variables. Apply [Warren's sign bound](https://doi.org/10.1090/S0002-9947-1968-0226281-1);
compare [Alon–Scheinerman on containment orders](https://doi.org/10.1007/BF00143892)
and [Vi's flat-order count](https://doi.org/10.5281/zenodo.25114668)
(indexed abstract).
Strict chronology allows a small time contraction to make null pairs
spacelike without losing any timelike comparison for distinct events. For
a typical set alone the mesh argument in §6 also suffices.

Let $`\mathcal T_N`$ be the flat-realizable orders with the packing in (S2).
Their flat sampling probability tends to one. The following models instead
satisfy, for some $`c>0`$ and large N,

```math
 \Pr_{\mathrm{model}}(\mathcal T_N)\le \exp(-cN^{3/2}).
 \qquad\text{(S3)}
```

It suffices to bound the mass of **each target** with m switches by
$`2^{-m}`$ per labelling, or even by $`N!\,2^{-m}`$ unlabelled. Select
a natural labelling with the rows before the columns. For covariant path
laws we may do this separately for each target, paying at most $`N!`$
for all labellings. The switched orders need not be typical, or flat, or
have the same automorphism group. **The model must include them in the
comparison**. Restricting the sample space in advance to manifold orders
could avoid the argument by inserting the desired selection.

**Equal record weights.** Each of the $`2^m`$ full switches has the same
mass if the law on labelled orders depends only on the per-event incoming
and outgoing records. This includes positive terminal weighting by **any**
function of the original action or first K + 1 layers, and any hard cut by
these data that leaves a nonempty ensemble. Fixed-count conditioning and
arbitrarily N-dependent parameters are allowed. With counting on unlabelled
orders instead, use the $`2^m/N!`$ distinct alternatives. More generally
factors bounded above and below by $`\exp(\pm O(N\log N))`$ cost only that
much in the exponent. In particular the generic classical sequential
growth path probability of [Rideout–Sorkin, §4](https://arxiv.org/abs/gr-qc/9904062)
is a product of functions of stage, predecessor count and number of linked
predecessors. The same comparison applies to mixtures of those products.
It does **not** apply automatically to history-dependent normalization
factors. For the earlier distinct obstruction via semiorder limits see
[Brightwell–Georgiou](https://doi.org/10.1002/rsa.20278). We do not
identify their notion of a continuum limit with total variation here.

**Even unequal probabilities.** Suppose the ratio in either direction
on every adjacent full switch of each comparison cube is at most
$`\exp(b_N)`$ on positive cubes (equivalently impose the two multiplication
inequalities, so a zero propagates). Summing by Hamming distance, one
vertex has probability at most $`(1+e^{-b_N})^{-m}`$. Thus (S3) survives
any fixed bound, and even to retain nonvanishing typical mass a uniform
bound would have to satisfy

```math
 b_N\ge \tfrac12\ln N-\ln\ln N-O(1). \qquad\text{(S4)}
```

This is a necessary size of a **uniform** odds allowance, not a required
bias on every link. A law can instead forbid combinations outright.

**Conditioning on the past.** For a prescribed cut with the witnessed rows
old and columns new, all alternatives keep the past and both counts. The
same bounds hold for laws of future extensions given that past if they
have the corresponding comparison properties there. By averaging, for
most sampled pasts the conditional flat probability of the good event
tends to one in probability. Equivalently sample fixed positive fractions
on either side, uniformly within each, and repeat §2 with two independent
clouds. For arbitrary cold starts without the required packings we make
no assertion.

## 4. What if the rule really uses the tensor geometry?

### First choose pair seeds, then close the order

The [growth family](growth-selection.md#4-a-consistent-family-with-no-embedding)
can already distinguish alternatives with identical interval counts. Its
probabilities need **not** agree on all full switches. Nevertheless it obeys
(S3), even after multiplying the path mass by any nonnegative terminal
weight of the **incoming** records invariant under natural labelling, with
positive finite normalizer. This includes an arbitrarily strong action
preference at fixed count.

Condition on the latent variables. In the seed formula the chance of a
seed in every column is nondecreasing in **one common ordering of the
rows**. In a square one of the two columns has its link at the lower-ranked
row. Switch just that column. If the two probabilities are $`p\le q`$,
this replaces $`p(1-q)`$ by $`q(1-p)`$. No other forced or forbidden
pair changes: affected longer intervals stay long. There is one such
nondecreasing exchange per square, and any subset works. All keep the
incoming records. Thus the sum over the **whole** $`4^m`$ column-exchange
family, including the original, is at least $`2^m`$ times its mass for
every latent draw. Integrate before normalizing; no single ordering has to
work for all draws. This includes deterministic thresholds, ties, and
mixtures. The comparison itself is elementary and only needs conditional
independence and the common row ordering.

### Put the gravitational score inside the tensor extremum

Here is a different model. Take as alternatives all strict orders C on a
named vertex set, or all extensions of the prescribed past at fixed count.
**Do not impose a birth ordering on the alternatives.** Give C any real
score $`t(C)`$ determined by both records and position

```math
 X_C=\sum_{i\prec_C j} v_{ij}
```

on a Euclidean flat. The sum over links only works as well. Here the vectors
are for **directed** pairs with a permutation-invariant Gram matrix; even
ordinary orthonormal incidence axes work. Additions to the position depending
only on unchanged records also cancel. This is an encoding hypothesis, not
physical embedding data. Use [ATG selection (G2)–(G3)](growth-selection.md#3-from-a-tensor-extremum-to-a-probability-law)
with one alternative per order. This is a terminal probability model, not
necessarily consistent across sizes. At fixed past require the same Gram
symmetry for the relevant pairs, not arbitrary past-dependent directions.

The position increment for a full switch is

```math
 d=v_{xz}+v_{wy}-v_{xy}-v_{wz}.
```

Such vectors for cell-disjoint squares are **orthogonal even when they
share vertices**. Indeed the inner product of a cell not in the square,
from the same row and column pools, with d is zero: the Gram entry is
constant for disjoint endpoints and changes by a constant when the row or
column agrees. Each row and each column sums to zero in d. Reverse pairs
cannot occur across these pools. All increments have the same norm
$`\sigma_N`$. Suppose it is positive. For a specified target to maximize,
all m Gaussian projections along its d vectors must be nonpositive. The
common positive S does not affect signs. They are independent fair signs,
so the probability is at most $`2^{-m}`$, even if ties elsewhere are broken
arbitrarily. For unique winners this is the tensor frequency by (G3).
When $`\sigma_N=0`$ the whole family has identical score and position;
a tie-breaking preference is **not** supplied by that limit.

**How large a new score would be needed?** Add an arbitrary deterministic
reward R, not restricted to the records. To win against its best switched
competitor, a target C must have

```math
 \max_{C'\text{ in cube}}(R(C)-R(C'))
 \ \ge\ S\sigma_N\sum_{i=1}^m (G_i)_+,
 \qquad G_i\ \text{independent standard normals}. \qquad\text{(S5)}
```

Take the subset with positive increments before comparing R. The sum has
mean $`m/\sqrt{2\pi}`$ and exponentially small lower tail below any fixed
smaller multiple of m by the exponential moment of its negative. Union
bound over the flat target list, fixing one packing per target **before**
the draw. Thus oscillation $`o(\sigma_N N^{3/2})`$ uniformly on those cubes
still gives vanishing typical probability, since $`S>0`$ almost surely.
The last conclusion need not be exponential after averaging over small S.
It is in the chosen spectral units, not a prediction of gravitational
coupling. A term huge in magnitude but constant on each cube buys nothing.

### A bound on the determinant sectors themselves

One need not interpret a random maximizer as a growth law to test the
**algebraic** prescription. In the preceding terminal order encoding with
$`\sigma_N>0`$ and only record scores, take any maximizing determinant sector
of [§3 of the companion note](growth-selection.md#3-from-a-tensor-extremum-to-a-probability-law)
at **finite** copy number r. Write s for the number of alternatives, and
$`k_C`$ for the number of copies assigned to order C. Over every field
covered by (G2), for large N and all positive integers r,

```math
 \frac1r\sum_{C\in\mathcal T_N} k_C
 \le \exp(-cN^{3/2})+\frac{s\Delta_X\ln(r+1)}{r\sigma_N}.
 \qquad\text{(S6)}
```

Indeed raise every target's score by $`\sigma_N`$. The old sector gains
that amount per target copy. The expected maximum F increases by at most
$`\sigma_N`$ times the probability that a target was within $`\sigma_N`$
of the original maximum. For a given target that requires
$`S\sum_i(G_i)_+\le1`$ by the same subset comparison as (S5). The normal
sum exceeds a fixed positive multiple of m except with exponentially small
probability. Also $`S^2\ge 2m^{-2}\sum_{j=1}^m\xi_j`$, so
$`\Pr(S<m^{-1/2})\le\Pr(\sum_{j=1}^m\xi_j<m/2)`$ is exponentially small
by the exponential moment of the negative sum. Union over the target list.
Apply the finite upper bound from (G2) at the raised scores and the lower
bound at the original scores. Divide their difference by $`\sigma_N`$ to
obtain (S6), without any uniqueness of maximizing sectors or winners.

For example, $`s\le 3^{N(N-1)/2}`$, so $`r=3^{N^2}`$ suffices to keep
exponential suppression when $`\Delta_X/\sigma_N\le\exp(o(N^2))`$, as for
orthonormal incidence axes (radius at most N in at most $`N^2`$ dimensions,
so normalized mean width is polynomial). This huge sufficient schedule is
not an algorithm or a physical number of copies. Unlike a bound on the
postulated random rule alone, (S6) needs a comparison between the spectral
values of the signed sectors and the expected maximum. This is where the
external ATG theorem does mathematical work.

### Choose one legal ideal at a time

For another example use (G3) freshly at each birth with positions given
by the ordinary binary incidence vectors of candidate past ideals, or of
just their maximal elements. The score can depend arbitrarily on the whole
current order and the candidate's incoming record, but not otherwise on its
identity. At each square use the **later-born column**. Both rows have
already appeared, since each links to one of these columns. A column swap
is a competing legal ideal at that step with equal score. All intervals
ending at that event already have their final interiors. For a specified
path the comparisons at one step use differences on disjoint pairs of
coordinate axes, hence independent signs. Fresh draws at different steps
give the same $`2^{-m}`$ path bound without requiring covariance. This
handles the stage normalizer by comparing at the **same parent**, not by
assuming it is a function of size. An arbitrary stochastic rule assigning
equal probabilities at that parent to ideals with the same incoming record
also passes this counting argument: there are $`2^k`$ distinct alternatives
if k comparisons are charged to that step. These laws therefore also satisfy
(S3) and fail to reproduce the target law.

## 5. Finite certificates

[Search](../growth_switches.py) and [tests](../test_growth_switches.py).
Generate a uniform diamond sample with seed `[20270115, N, trial]`, starting
at zero. Use times below −0.16 and above 0.16 only to suggest the pools.
Restrict the rows to nonminimal vertices with more successors than
predecessors, columns to the reversed condition. Write $`d(v)`$ for the
ordered pair of predecessor and successor counts. Keep only rows unique
in their degree group by the key consisting of $`d(v)`$ and
$`\sum_{p\prec v} d(p)`$; use successors for the column key. Under any
**full** switches every d stays fixed. In the first degree group no
incoming comparisons change; in the second no outgoing comparisons change.
Thus all keys used to identify endpoints remain invariant. An isomorphism
would have to match those endpoints individually, so every different
full-switch string is a different unlabelled order.

Use the other vertices as guards. Find all free cells by incidence products,
then greedily match opposite column patterns on pairs of rows, consuming
the four cells but not the vertices. The packing may depend on tie breaking.
No special four boxes or near-null offsets are imposed on the samples.

**A finite placement test.** Hold the actual old positions fixed and
allow each new position to move anywhere above the waist. At a column y
incident to k switches, each choice requires that exactly one of x and w
precede y. Put $`D(x,y)=(t_y-t_x)^2-|X_y-X_x|^2`$. The sign of
$`D(x,y)-D(w,y)`$ is forced **strictly**, even if the absent comparison
is null. This is affine in the four coordinates of y: all quadratic terms
in y cancel. There are at most $`A(k)=\sum_{j=0}^4\binom{k}{j}`$ strict
sign patterns, by the hyperplane region recurrence (each new hyperplane
splits at most as many regions as the arrangement restricted to it).

Each full-switch bit appears at two columns. Thus the number of feasible
strings is at most $`\sqrt{\prod_y A(k_y)}`$. Indeed take the uniform law
on feasible strings. By the entropy chain rule in a fixed bit order,
summing the entropies of the column projections counts each conditional
bit entropy at least twice: each projection conditions on fewer earlier
bits. Bound each projection entropy by the log of its support size. This
ignores all further constraints between the columns, so it is an upper
bound only. The reported loss is the integer floor of m minus the base-two
log of this bound, computed by integer products. Positions are fixed for
the specified old vertices; this test does not exclude arbitrary new
embeddings of the old order.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python growth_switches.py --trials 12
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_growth_switches
```

| N | Greedy squares, min–max | Fixed-past loss in bits, min–max |
| ---: | ---: | ---: |
| 512 | 0–51 | 0–0 |
| 1,024 | 49–171 | 0–8 |
| 2,048 | 396–1,027 | 27–178 |
| 4,096 | 2,845–3,837 | 654–1,111 |

Minima in different columns need not occur together. For instance trial 3
at 4,096 has 2,898 switches and loss 654. The family contains the actual
sample, so there is at least one placement. These are **not** exponent fits
or an estimate of the probability of a physical transition. The tests
recount all 64 column settings of three packed squares in one 384-event
sample and compare further joint assignments, including shared endpoints
and a different cutoff. They do not verify (S2).

## 6. Local transfer across a regular crossing

This extension uses the [smooth laboratory assumptions of R5](future-records.md#7-at-a-regular-vacuum-crossing),
not a simulation of collapse. Take a fixed finite list of smooth metrics
agreeing on the old side of a regular one-way sheet. Require a sufficiently
small common chart, comparison in larger convex normal neighborhoods and no
exterior shortcuts. In scaled coordinates center the sheet at the origin,
straighten it to $`t-X^1=0`$, and take a unit coordinate diamond. Condition
on fixed positive limiting proportions on either side and sample by
normalized physical volume separately. The common old sample works for each
metric. The counts in the records are local to this laboratory. We claim
(S2) and the probability test with a typical set in place of *all* flat
embeddings. No vacuum field equation is needed once these assumptions hold.

Choose the laboratory sufficiently small **once**. The scaled metrics and
geodesic comparison functions on larger fixed boxes are smoothly close to
flat. The four anchors in §2 have no displacement along axis 1, so the pools
stay on the required sides. Use the signed squared geodesic separation Q,
positive timelike, instead of the gap, with bands $`h<|Q|<2h`$ and the
same signs. The transverse Jacobians persist by smooth closeness, and the
implicit function theorem keeps the simultaneous zero levels in the boxes.
The volume densities are bounded above and below. It remains to control
tubes at h **arbitrarily smaller than the fixed metric perturbation**.

**Two normal frames per cell.** In orthonormal normal coordinates based at
x take the same null coordinates as in §2 with y written $`(D,\delta,0)`$,
now $`D\delta=Q(x,y)`$. Use a second time-reversed normal frame based at y
with x on its near-null axis. Frames can be chosen smoothly on the boxes
and agree with the corresponding flat constructions in the flat limit.
Take the union of the two bounded tubes $`|v|\le Lh, |Z|\le L\sqrt h`$.
Use the negative-v guard box in the x-frame with $`v/h\in(-B-1,-B)`$
for a fixed B larger than both possible $`|\delta|/h`$ bounds plus 2;
use its reverse in the y-frame. The two guard boxes are disjoint: the
first precedes y but is spacelike to x, the second follows x but is
spacelike to y. They are outside the endpoint pools and away from tubes
of the other lines, as in §2.

Here are details of the uniform estimates. For coordinates a and b in
one frame write $`Q(a,b)=Q_0(a,b)+E(a,b)`$ with $`Q_0`$ the flat formula.
On the common u-axis E and **all first derivatives** vanish. The axis is
a radial null geodesic, and first variation at either endpoint pairs its
tangent with the displacement by the flat pairing, by the Gauss lemma in
normal coordinates. Uniform second derivative closeness therefore gives

```math
 |E(a,b)|\le \eta(v_a^2+v_b^2+|Z_a|^2+|Z_b|^2)
```

with $`\eta`$ as small as needed on the bounded coordinate boxes. This
proves the guard signs by taking small transverse radius and small
$`\eta`$. For $`p\prec x`$ the normal-frame relation $`|W|^2<rd`$ is exact.
The extra error in the guard estimate of §2 is at most $`C\eta(d+h)`$,
absorbed by the positive linear term. Reverse for successors of y.

If $`x\prec a\prec y`$, the x-frame has $`u_a,v_a>0`$ and
$`|Z_a|^2<u_av_a`$. For $`u_a\le 3D/4`$ the positive sign of $`Q(a,y)`$
gives

```math
 (D-u_a)v_a+|Z_a|^2\le C h+\eta(v_a^2+|Z_a|^2+\delta^2),
```

so $`v_a=O(h)`$ and $`|Z_a|=O(\sqrt h)`$. Otherwise use the reversed
frame, where the corresponding u-coordinate is less than three quarters
of its axial length, by uniform closeness of the frame change to flat
reversal. The tubes therefore contain the entire intervening region.
The limiting tube axes are now null geodesics. Distinct axes have overlap
volume $`o(h^2)`$ by the same cross-section argument, since two different
geodesic segments in a convex normal neighborhood cannot share a subarc
without agreeing on their common continuation. This proves the needed
sparsity and noninterference for the second moment. Use the multinomial
comparison separately on each side, subdividing guard regions if needed;
the two physical intensities are both comparable to N. The packing proof
is unchanged.

Finally, with probability tending to one the N points can be rounded on
a coordinate grid of mesh $`N^{-4}`$ without changing the order. For a
fixed tip the volume with $`|Q|\le\epsilon`$ is $`O(\epsilon)`$ uniformly:
in its normal frame use bounded density and integrate the flat shell with
spatial radial weight $`r^2\,dr`$, substituting $`r^2`$. The slab of time
differences of that width has the same bound. Use a union bound over pairs
and bounded first derivatives of Q. Grid centers can lie in the larger
chart. This gives a typical list of only $`\exp(O(N\log N))`$ orders per
metric. Intersect each list with the packing condition; take a finite union
for any mixture of these metrics. This proves (S3) for those typical sets
under the respective model hypotheses. No common action **between**
branches, uniformity over infinitely many metrics, or selection of one
vacuum solution is implied.
