# Many futures with the same action, but their relations cannot be mixed

**Research draft.** Keep an ordinary sample of the past in flat 3+1D
spacetime, including its positions. Draw the rest of the events at normal
volume density, conditioning on count. How much of this particular future
is determined by its gravitational action?

- **Very little, even with much more than the action.** We propose a
  lower bound on the number of different unlabelled futures of the very
  same past with the *actual sample's* number of events and counts of
  intervals of **every** size. For one cut the bound grows faster than any
  fixed exponential in the total count. This is not just a very large class
  somewhere in the range of scores.
- **But there is a stringent consistency condition.** Divide the old events
  into three parts. Each part reports only which of its events precede the
  new ones. Forget all names and even the matching of new events across
  reports. There are large families of tied futures such that taking reports
  from different members is impossible by transitivity alone. The reports
  have **no shared entries**. No common random label or minimization rule
  is postulated.
- This supplies a target for the [arithmetic tensor test](tied-births.md#4-which-pair-based-rules-can-encode-the-minimizing-histories)
  directly from the requirement that there be *one consistent order*.
  We also bound models of the actual joint probability law. The two error
  models and the mathematical inputs are different.

The earlier [tied minima](tied-births.md) were restricted choices, and the
realizable version used very sparse futures. Neither restriction is made
here. Sections 1–6 compare finite histories **in the same flat metric**.
[Section 7](#7-at-a-regular-vacuum-crossing) transfers the argument to a
small laboratory at a regular horizon crossing, within each of finitely
many smooth futures and for their mixture. Even there the multiplicity is
of orders, not of vacuum solutions. Numerical checks are finite tests, not
verification of the asymptotic arguments. No Lean, independent review or
claim of priority.

**Related questions.** [Glaser–Surya, §4, Conjecture 1](https://arxiv.org/abs/1309.3403)
ask if interval abundances close to the flat profile suffice for a flat
continuum approximation, **not** for identifying a particular sampled order.
Our alternatives are all sampled in the same diamond, not counterexamples
to that conjecture. Their term “rigidity” is different from the absence of
vertex permutations used below. For the broader counting problem compare
[Alon–Scheinerman on containment orders](https://doi.org/10.1007/BF00143892):
flat causal comparisons can be expressed by strict containment of spatial
balls with radius equal to shifted time. Our problem fixes an actual past,
conditions on the sampled histogram and requires mixed reports to fail.

## 1. The experiment and the proposed bounds

Use N independent uniform physical-volume points in the open Minkowski
diamond D with tips at times ±1 on the central axis, and strict chronology.
Equivalently condition a homogeneous Poisson process on its total count.
Write P for the old region or its sample, F for the new region and m for
the number of new points. We use either of two cuts, ignoring null sets:

1. **Waist:** P is the lower half and F the upper half. The new volume
   fraction is $`\beta=1/2`$.
2. **Null:** F is the chronological future in D of the axial point at time
   $`-1+\tau`$, with $`0\lt\tau\lt 2`$ fixed. Its relative volume is
   $`\beta=(1-\tau/2)^4`$. P is the complement. The axial point is not
   inserted in the order. This past contains events outside the future cone,
   not necessarily earlier in the chosen time coordinate.

In both cases P is a past ideal. Split it independently into thirds by
assigning each old point a uniform color in 1, 2, 3. These are parts of a
calculation, not physical charges or three spacelike separated regions.
Conditional on the old positions, partition and m, the new positions are
independent uniform points in F. Hold these conditioning data fixed when
comparing futures.

**What a report contains.** For part i keep its induced old order and the
multiset of m subsets

```math
 S_i(y)=\{x\in P_i:x\prec y\},\qquad y\in F.
```

Empty sets and repeats count. There are no new-to-new relations in a
report. Take this object up to isomorphism: one old relabelling for the
whole report and an arbitrary permutation of its m columns. The three
reports can be relabelled independently. At comparison time we know the
common partitioned old order. A pair is **compatible** if the two reports
can occur together in any order extension with that old ideal and m new
events, even allowing a different embedding or no embedding. In particular
there must be a matching of the columns consistent with all old relations.
We can test compatibility without coordinates.

**Which scores are fixed?** Let $`N_j`$ count related pairs with exactly j
strictly intervening events. Choose one record H and its counting cost a:

| H fixed at the observed value | a |
| --- | ---: |
| First four counts (hence the original 4D BDG action at fixed density) | 0 |
| Entire vector of interval counts, including long intervals | 1 |

The first case also works for the action alone or no restriction. The
second fixes every linear interval-count action. It even fixes the mean
of any such action after independent uniform thinning of **the entire
order**: given j interior events, conditional on retaining both ends the
remaining number is binomial with j trials. This does not fix a realization
of the thinning. Multiplying the reference probabilities by **any** positive
function of this action leaves their conditional ratios at fixed H unchanged.
Likewise an action-only phase is identical throughout a class. This says
nothing about the relative weights of different classes or the typical H
after reweighting.

**Claim R1.** Put $`c=5\beta/3-a`$. If c is positive, for any fixed
$`0\lt\epsilon\lt c`$, with probability tending to one there are at least

```math
 d\ \ge\ N^{(c-\epsilon)N} \qquad\text{(R1)}
```

pairwise nonisomorphic full orders with the given old positions, the same
m, and the **observed** H. They have positive conditional sampling support
and can include the observed order itself. For any two different members,
**any** report from one is incompatible with **any different part's**
report from the other. Thus the Boolean table for joint feasibility,
restricted to these three lists of d reports, is exactly a common diagonal:
legal on equal indices and zero everywhere else. This holds for abstract
order feasibility, and also if we require the same embedding of P and H.

For the waist and four counts, c is $`5/6`$. For the null cut with
$`\beta=3/4`$, c is $`5/4`$ for four counts and **$`1/4`$ for the full
histogram**. These are sufficient exponents, not estimates of the optimum
or useful finite-size thresholds. One can take the maximum size of such
a family of abstract extensions over ideals and partitions of a given
unmarked order, requiring its observed H and including it. That invariant
needs no coordinates or distinguished cut. Here we prove the lower bound
by exhibiting cuts and retaining one actual embedding.

## 2. Identifying old events despite relabelling

The matching issue matters. Even completely different labelled sets of
relations could encode the same reports. We first give the probabilistic
argument that prevents this on interior sets.

**Rigidity lemma.** In one color with l points, fix a compact K in the
interior of the old region. With probability tending to one, every sampled
x in K is fixed by every automorphism of this color's induced order. In
fact the following data distinguish x from every other point z of the
color: its predecessor count and the histogram of predecessor counts of
its predecessors. Counts in this lemma are internal to one color.

Here is a proof with deliberately nonoptimal exponents. Condition on l,
so the points are iid in P. For $`x=(t,X)`$ let

```math
 p(x)=\frac{((1+t)^2-|X|^2)^2}{16(1-\beta)}.
```

This is the old probability of preceding x since its past in D lies in P.
For any fixed tolerance, all predecessor counts divided by l are within
that tolerance of p with exponentially high probability by conditioning
on one point and using Hoeffding. Also with high probability every pair
has Euclidean separation at least $`l^{-3/5}`$, by a union bound of order
$`l^2 l^{-12/5}`$.

**Where to compare two points.** Fix x in K and a competitor z. For nearby
pairs, interchanging x and z if necessary, there is an open cap of unit
spatial directions n with

```math
 t_x-t_z+n\cdot(X_x-X_z)\ge c_K |x-z|.
```

Indeed the maximum after choosing the orientation is the sum of the
absolute time difference and spatial distance. For separated pairs we can
keep x in K and require a fixed positive lower bound on a cap, or their
predecessor counts already differ on the concentration event. To see this,
if the maximum in that orientation is nonpositive then z is causally above
x; p increases strictly from an interior x even along a nonconstant null
segment. Compactness on pairs bounded away from the diagonal gives the
same alternative with strict uniform margins, using the closure for z.

Take 64 small, angularly separated patches on the past light cone of x
within that cap. In each vary R in a small positive interval and n in a
small open subcap, with center points
$`(t_x-R,X_x+Rn)`$. All patches are interior to P, also for a swap of
nearby points. Arrange their p ranges in disjoint bins with positive
margins. This is possible because along each generator the unsquared
numerator factor in p decreases with derivative
$`-2(1+t_x+X_x\cdot n)\lt0`$. Pick distinct values first, then shrink the
patches. Sizes and margins can be taken uniformly positive by compactness
(using unit pair directions at the diagonal). Use a smaller count tolerance
than all these margins. All choices here depend only on the two positions,
not on the remaining sample.

**Independent variation inside the bins.** Thicken each patch by replacing
R in the spatial displacement by a radius r within $`u=l^{-4/5}`$ of R.
Each strip has probability comparable to u. Its points cannot precede z:
projection along n gives the gap above, much larger than u. Reveal which
remaining points are in each strip, all positions outside them, and only
R and n inside. Except with exponentially small probability in lu, each
strip contains at least a constant times lu points. The hidden radii are
independent, with density proportional to $`r^2`$ on their intervals.
Whether such a point precedes x is the test $`r\lt R`$, with probability
bounded away from zero and one.

One must not assume the ranks of other points are independent of these
choices. Call a patch dirty if, for some revealed R and n of a strip
point, another point **outside all strips** (excluding the two tips under
comparison) lies strictly between
$`(t_x-R-2u,X_x+Rn)`$ and x. That auxiliary endpoint precedes every allowed
position. For a clean patch, changing its radii cannot change the counts
of any outside predecessors of x. Nor can it change those of predecessors
of z, by transitivity.

With high probability **simultaneously for every compared pair** at least
32 patches are clean. The auxiliary interval has four-volume $`O(u^2)`$
by the flat interval formula. A point in two such intervals for different
patches must be within $`O(u)`$ of x: at time $`t_x-v`$ its displacement Z
satisfies $`|Z|\le v`$ and $`n\cdot Z\ge v-2u`$ for two directions with
fixed angular separation. This is excluded by the pair spacing event. Thus
32 dirty patches would require 32 distinct strip points and 32 distinct
outside witnesses. Conditional on the two tips, the probability of such
a configuration is at most

```math
 C(l^2u^3)^{32}=O(l^{-64/5}),
```

by summing over indices and patches and integrating each disjoint pair of
points. This bound is for distinct witnesses, not a conditional independence
assertion given the spacing event. A union bound over the tips suffices.

Now reveal the dirty radii. For each clean bin, equality of the two
histograms on the count concentration event requires **one specified
sum** of its remaining independent membership bits. All outside contributions
to the compared histograms are fixed, and strip points stay in their own
bins on that event. We use concentration as an implication, not conditioning
on it. The largest atom of each sum is $`O((lu)^{-1/2})`$: multiply the
Bernoulli characteristic functions, bound the modulus by
$`\exp(-c lu(1-\cos t))`$ and integrate over $`[-\pi,\pi]`$. Independence
across 32 bins gives $`O(l^{-16/5})`$, still negligible after summing over
pairs. This proves the lemma.

## 3. Why most columns cannot be exchanged

Take a compact bulk B in the interior of F, of arbitrarily high relative
volume. Fix a small $`0\lt\eta\lt1/6`$ and put $`h=N^{-2/3+\eta}`$.
With high probability the old sample has the following property uniformly
for all y and z in B and any distinct parts i and j:

> If the column on i for y and that on j for z can be matched to a single
> new event, then $`|y-z|\lt h`$ in Euclidean coordinates.

It suffices to find an old event in part i below y and an even earlier one
in j **not** below z, or the reverse with the two roles exchanged. Use
only old events in a fixed compact interior set so the rigidity lemma makes
these contradictions survive all allowed old relabellings.

**Visible cones.** Each y has an open past null patch inside the old
region. At the waist cut take times just below zero. For the null cut,
follow the ray spatially outward along the direction of the new point
(any direction at the center), going to earlier times. It meets the
incoming boundary of D at elapsed time $`(1+t_y+|X_y|)/2`$ from the bottom
tip. Just before reaching that boundary along the ray it is inside D but
outside the future of the shifted bottom tip. An open patch works.

For nearby y and z choose a subpatch with R bounded away from zero on
which, after possibly swapping y and z together with their parts,

```math
 t_y-t_z+n\cdot(X_y-X_z)\ge c_B |y-z|.
```

On any open cap the absolute maximum controls the size of the four-vector:
a linear function plus a constant vanishing there has all coefficients
zero. Use a smaller cap of constant sign. For a swap the patch persists
by openness. All choices have uniform margins by a finite cover of B and
the sphere of displacement directions. For pairs away from the diagonal,
the old pasts have an open difference in one direction: otherwise their
open null patches in P would coincide, forcing the same tip. In this
case take two small timelike ordered boxes in that difference. Finitely
many choices suffice on compact sets of separated pairs.

**Two points near one generator.** In the nearby case use positions
$`(t_y-R,X_y+(R-d)n)`$ on the chosen patch. Use two R intervals of constant
width with a constant gap. At larger R (earlier) take part j, at smaller R
take part i. The positive inward offsets d lie in two intervals of lengths
comparable to h, below $`c_B h/2`$, with the earlier offset larger by at
least a constant times h. Thus both positions precede y and the earlier
one does not precede z, with slack. If directions agree, the earlier
precedes the later as well. This persists within an angular cell of diameter
$`c_0\sqrt h`$ for sufficiently small fixed $`c_0`$: the squared spatial
distance increases by at most a constant times the squared angle, versus
a positive squared-interval margin of order h.

There are at least a constant times $`1/h`$ disjoint angular cells of area
comparable to h. Each of the two boxes per cell has volume comparable to
$`h^2`$. For independent Poisson samples of the old colors with intensities
of order N, the probability a cell supplies both witnesses is bounded below
by a constant times $`(Nh^2)^2`$. Hence the miss probability for one pair
is at most

```math
 \exp(-c N^2 h^3)=\exp(-c N^{3\eta}).
```

All inequalities tolerate perturbations of the tips by a small multiple
of h. Use a net of polynomial size for the pairs, with the same argument
at separation $`h/2`$. The separated-pair boxes cost exponentially small
failure in N. Conditional on typical old color counts, use Poisson means
matching those counts and condition back, losing at most a polynomial
factor. Apply the rigidity lemma separately, not conditioned on witness
success. This proves the uniform property.

## 4. Counting alternatives at the actual score

Here and below, a slack term in an exponent can be made arbitrarily small
by **first** choosing the bulk fraction sufficiently close to one and
$`\eta`$ sufficiently small, **then** taking N large. Work with typical old
samples as above and $`m/N`$ close to $`\beta`$. Call a placement good if
all but a small fixed fraction of its m points are in B. Good placements
have probability tending to one.

Fix any part-i report with a good realization. Compare with a fresh random
part-j report, j different from i. For compatibility on another good draw,
a permutation of the m columns has to match all but a small fraction of
the points in balls of radius h about the fixed realization. This follows
from §3 even if the joint order purporting to match the reports has no
geometric realization. For any one permutation and selection of k such
matches the probability is at most $`(C h^4)^k`$ by independence. Thus for
any small slack s the probability of **good and compatible** is at most

```math
 m!\,2^m (C h^4)^k \ \le\ N^{-(5\beta/3-s)N},
 \qquad k\text{ just below }m. \qquad\text{(R2)}
```

Here k can be the floor of m times one minus twice the allowed bad fraction.
The coefficient comes from four dimensions times $`2/3`$, minus one for
the unknown matching. There is no union bound over all reports: this
inequality is uniform in the fixed good realization. For two independent
unconditioned future draws even a single close cross-pair is unlikely,
since $`m^2 h^4=o(1)`$; thus the unmatched fraction tends to one in
probability as the excluded bulk fraction is taken arbitrarily small. This
last statement uses all fixed interior witnesses, not just the simpler
finite test in §6.

**Condition on the observed H.** There are polynomially many four-count
records. For the entire histogram there are at most
$`\binom{N^2+N}{N}=N^{N+O(N/\log N)}`$ possibilities by the bound on the
sum of counts. Therefore except with vanishing probability the observed H
has conditional mass at least $`N^{-(a+s)N}`$: multiply that threshold by
the number of possible records. The conditional probability of a bad
placement is also small for typical H, by averaging over H and Markov.
Consequently (R2) for the good **subprobability** after conditioning is
bounded by $`p_*=N^{-(c-2s)N}`$. We have not assumed independence survives
conditioning.

**Extract the diagonal.** Among good draws at this H, select one triple
of reports and discard all triples having any different-part compatibility
with it. At most $`6p_*`$ mass is discarded per selection, including the
selected triple. In particular no column of the resulting table of
choices can reuse a whole report between members: a repeated report
would be compatible with the other two reports of either member. Start with the actual sample if good. Continue until the
remaining good mass is exhausted; there are finitely many report triples.
Every mixed triple from the resulting lists contains an incompatible pair.
The argument also works inside any subset of conditional mass bounded
below by a positive constant, starting inside that subset. Realizations with null coincidences can be
ignored, so each selected history has positive sampling support. Finally,
one unlabelled N-event order yields at most $`4^N`$ triples by assigning
vertices to the three old parts or the future. Keep one representative per
isomorphism type, preferring the actual draw. This loss and the fixed
factors are absorbed in the slack in (R1).

## 5. Two consequences for candidate rules

Use the [pair-index model](causal-forks.md#3-allow-hidden-pair-indices):
three local arrays, each processing an entire report, contracted around a
triangle, with L summands and at most R bits of total index dimensions in
any term. Internal arrays can be complex. The common past, partition and
observed record H can be supplied free. This is a restriction on how a
joint table is represented, **not** on all growth laws or algorithms.

**Recognizing consistency, allowing two errors.** The target is the
zero-one feasibility table. On the lists from (R1) it is exactly the
three-way diagonal Y of size d. This also works for a stricter Boolean
rule accepting a fixed positive conditional fraction of actual futures and
rejecting every nontransitive assembly, extracting the lists among its
accepted triples. There is no postulate that the three outputs must copy
one hidden label. Transitivity forces the zeros.

Apply the [finite arithmetic tensor theorem as in (B3)](tied-births.md#4-which-pair-based-rules-can-encode-the-minimizing-histories)
with $`\log_2 d`$ in place of the number of binary decisions. In detail,
allow the contracted X to have dyadic entries with b fractional bits and
$`Y=X+G+E`$ on the subtable, where G is entrywise divisible by $`2^q`$ in
the integers with no size bound. For $`b/q\to0`$, $`\lVert E\rVert_F=o(\sqrt d)`$
and $`\log L=o(N\log N)`$, it gives

```math
 R\ \ge\ (3c/2-o(1))N\log_2 N. \qquad\text{(R3)}
```

Take the slack arbitrarily small; equivalently take it tending slowly to
zero along the high-probability estimates. Absolute errors bounded on the
whole table restrict to at most those errors on the subtable. A relative
error guarantee using a much larger ambient norm need not suffice. This
step uses the recent arithmetic input; neither the norm error model nor
the modulus is a physical law. The unit auxiliary triangle is not three
locations in spacetime.

**Approximating the sampling law.** There is a separate obstruction even
without exact support or arithmetic errors. If the final table is a
probability law and its total variation distance to the true conditional
law stays bounded away from one, then

```math
 R+\log_2 L\ \ge\ (c-o(1))N\log_2 N. \qquad\text{(R4)}
```

For a single term the coefficient can be increased to $`3c/2`$. This
argument is elementary. To see it, marginalize to two parts. Let Q be the
model matrix, of rank r, with marginals u and v. Divide each entry by
$`\sqrt{u_i v_j}`$ on positive slices. The resulting matrix has operator
norm at most one by Cauchy–Schwarz for the joint law Q, hence squared
Frobenius norm at most r. Let w be the true second marginal **restricted
to good draws**, not renormalized. Discard columns where $`v_j>A w_j`$,
losing at most $`1/A`$ of good target mass. On good rows the compatible
columns left have total v mass at most $`A p_*`$ by (R2) after conditioning.
By Cauchy–Schwarz the overlap of the two laws is therefore at most

```math
 \Pr(\text{bad}\mid H)+1/A+\sqrt{r A p_*}.
```

Indeed the model mass on the remaining compatible cells is bounded by the
Frobenius norm above times the square root of their product-marginal mass.
Overlap cannot decrease by marginalization. Choose a sufficiently large
constant A. Each pair marginal must have rank at least a constant times
$`1/p_*`$. Its rank is bounded by $`L2^R`$ by expanding the hidden indices.
For a single term take a pair containing the leg with the least product of
incident dimensions, at most $`2^{2R/3}`$. This proves (R4). No assumption
about the signs of internal factors is needed.

There is no prohibition on a central sampler: drawing the locations once
and using them consistently works. This is not an entropy assigned to a
horizon, a derivation of the BDG weights or a selection between smooth
vacuum metrics. What is constrained is the separate generation of relations
to a **shared** future, even if its action is given in advance.

## 6. Finite checks

[Code](../future_records.py) and [regressions](../test_future_records.py):

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python future_records.py --trials 12
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_future_records
```

For speed, identify an old vertex within its part if its six integers
are unique: predecessor and successor counts, and sums of each of these
counts over predecessors and over successors. Ignore all other old
vertices. This is sufficient, not the full histogram test of §2. Make a
bipartite graph of possible column matches that violate no cross-part
implication on those identified vertices. Subtract its maximum matching
size from m. Positive deficit certifies incompatibility even after all
relabellings; zero does **not** certify compatibility.

**Two placements in one fixed past.** A search among upper-half positions
above a sample of 128 lower-half points found two positions for one new
event. Both have 13 predecessors. The full interval histograms are
**186, 26, 3, then zeros** in both cases; their original integer brackets
are both 129. But the [lower-endpoint histograms](tied-births.md#2-proving-that-the-extensions-are-distinct-without-labels)
differ: in one case 11 of the 13 predecessors had no predecessors of
their own and two had five each. In the other, ten had none and the
remaining three had one, two and seven. Of the eight ways to combine the
three partial reports, both original triples are possible and **all six
mixtures are impossible**.
This example was searched for, not a prevalence estimate. Unlike the
[impossible single placements](tied-births.md#6-what-is-possible-in-one-fixed-spacetime),
the new point need not follow the entire earlier sample. The regression
recounts all intervals directly. A separate check using exact rational
comparisons on the generated binary floating-point coordinates found the
same counts and a contradiction on identifiable vertices in every mixture.

**Two independent ordinary futures.** Take a waist cut and keep the old
sample. Draw another upper half at the same new count. Mix part 1 from the
original with part 2 from the redraw; there is no conditioning on H in
this diagnostic. Twelve trials per size give:

| N | Trials ruled out | Total new count across trials | Sum of deficits | Deficit range |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 0 | 780 | 0 | 0–0 |
| 512 | 1 | 3,091 | 1 | 0–1 |
| 2,048 | 12 | 12,248 | 1,711 | 90–188 |
| 4,096 | 12 | 24,571 | 9,430 | 719–862 |

These finite tests demonstrate the consistency check, not the asymptotic
exponents, the typical equal-histogram claim or the arithmetic theorem.

## 7. At a regular vacuum crossing

Here is a local transfer argument. It needs a smooth crossing, not small
curvature at a singularity. Apply it conditionally to **any fixed finite
list** of the [common smooth patches](vacuum-continuations.md#3-why-the-reported-collapse-is-different)
before arbitrary enlargement. The metrics agree on the old side. One can
use the same old sample for all of them. We do not need equality of all
their transverse derivatives, a change of tidal readings or a decoder for
the branch. The sampling and counts in this section are **local** to the
specified laboratory. Relations are ambient relations; the score counts
only sampled events in the laboratory, not exterior events.

**Claim R5.** There is a common sufficiently small **fixed** laboratory
where the experiment below has the following properties, with probability
tending to one. Use the **whole** interval histogram H. In each metric
the observed order belongs to a family as in (R1) of size at least
$`N^{N/8}`$. Each family keeps its own observed H and the common old
positions. On the extracted lists the arithmetic bound (R3) holds with
coefficient $`3/16`$ up to vanishing loss. The probability bound (R4) holds
with coefficient $`1/8`$ up to vanishing loss, also for a mixture of these
branches with a fixed prior independent of the old sample. For just the
four action counts replace $`1/8`$ by $`9/8`$ and $`3/16`$ by $`27/16`$.
These deliberately conservative constants have no invariant physical
significance. No claim of matching H **between** metrics is required.

**Common laboratory.** Straighten the regular sheet in common coordinates
with Minkowski metric at the crossing. In scaled coordinates put that point
at $`(t_0,0)`$ and the sheet at $`t-X^1=t_0`$, earlier side below it. Use
the **coordinate** diamond D of §1. Choose $`-1\lt t_0\lt0`$ to leave
three quarters of its flat volume on the new side, by continuity and
reflection. Sample $`m=\lfloor3N/4\rfloor`$ new points and the remaining
points on the old side independently by normalized physical volume in
each region. This conditions on both counts, not a claim about their
unconditional probabilities. The sheet is one-way, so P is an ideal.

Choose a larger common chart with no exterior causal shortcuts as in
[the crossing argument](horizon-orders.md#2-order-resolution-at-a-smooth-crossing).
After dividing lengths by the scale, the metrics on fixed larger boxes are
smoothly close to Minkowski as the scale decreases. Use larger convex
normal neighborhoods encompassing the comparison geodesics. This is
possible by the inverse function theorem for the exponential maps on a
small original chart and strong causality, taking the minimum size over
the finite list. The coordinate diamond itself need **not** be causally
convex. Use a fixed compact B in the interior of the new region with
relative physical volume greater than 0.995 in each metric; choose it
first for the flat limit with strict slack, then shrink the laboratory.

Every y in B has an exposed past null patch inside P in the flat limit.
Old interior points near the lower tip precede y. Old interior points near
the rim point $`(0,1,0,0)`$ are outside its causal past: the rim point is
null to the upper tip and y strictly precedes that tip. The old region is
convex in these coordinates, hence contains an open patch of the separating
cone. Work on finitely many smaller patches by compactness. They persist
under the smooth perturbation. We give the estimates needed at **arbitrarily
small** witness scales below: a fixed small metric error compared with
flat inequalities of size h would not suffice.

**Moving the two witnesses.** In orthonormal normal coordinates based at
the later tip y write an old point as
$`\exp_y(-R,(R-d)n)`$. Use signed squared geodesic separation, negative
for timelike. At zero offset, the derivative of this separation with respect
to changing y to z while holding the old point fixed is
$`2R\,g_y((1,-n),z-y)`$ to first order, expressing the variation in the
y-frame. This is the geodesic first variation formula. As in §3 the open
cap of covectors separates all displacement directions with a uniform
margin. Swap tips for the other sign. The quadratic remainder is uniform;
small offsets change the separation by at most a constant times their size.
This gives the required exclusion from the second past for nearby tips.
For separated pairs use the open differences in the flat limit and a
finite cover, shrinking the laboratory again if needed.

At the same direction the squared separation between the earlier and later
witnesses, at radii $`R_1>R_2`$ with fixed gap, has expansion

```math
 -2(R_1-R_2)(d_1-d_2)+O(d_1^2+d_2^2).
```

Indeed they lie on the same null geodesic at zero offset. First variation
there pairs the radial tangent with each endpoint perturbation, exactly as
in flat space by the Gauss lemma for the exponential map. Angular first
derivatives vanish there by the same lemma, so the additional Taylor cost
is bounded by a constant times squared angle plus squared offsets. Normal
coordinate densities are bounded above and below. Thus the angular cells,
volumes, strict margins and polynomial net proof of §3 work without any
scale-dependent choice of laboratory.

**Old relabellings.** In §2 replace p by the relative volume of the strict
past within the old laboratory. This is continuous by the zero volume of
null boundaries and increases strictly from an interior point along any
nonconstant causal segment in the chart: there is an open part of its
neighborhood outside its past but inside the later past. This supplies
both the separated-pair gap and distinct rank bins. Use the same normal
coordinates now based at x for the strips. Densities stay comparable,
so the membership probabilities remain bounded away from zero and one.
The first variation argument applies here too. For a separated competitor
not above x with uniform slack, choose the strips sufficiently near x.

For clarity, the dirty-patch estimate needs a thin-interval bound. Take
the auxiliary endpoint in x-normal coordinates at $`(-R-Cu,Rn)`$ for a
sufficiently large fixed C; it precedes the whole radial range by uniform
cone bounds. A point $`(-v,Z)`$ between it and x has
$`0\le v\le R+Cu`$, $`|Z|\le v`$. Write $`s=v-n\cdot Z`$. Then

```math
 2(R-v)s+c|Z-vn|^2\le C' u. \qquad\text{(R6)}
```

To see this, replace the auxiliary endpoint by $`(-R,Rn)`$ at a cost
$`O(u)`$ in signed squared separation. Expand in Z about $`vn`$. The
constant term is zero, the linear term is the displayed one by first
variation along the generator, and the spatial Hessian is uniformly
positive by smooth closeness to flat on the larger charts, including at
the diagonal. The normal time is temporal there. It follows that
$`|Z-vn|=O(\sqrt u)`$ and, for $`v\lt R`$,
$`s\le C''u/(R-v)`$. Transverse area is $`O(u)`$ and the longitudinal
width at most $`O(\sqrt u)`$, improved by the latter inequality. Integrating
in v gives volume $`O(u^2\log(1/u))`$, which adds only logarithms to the
dirty-patch union bound. In two angularly separated patches the first
bound forces $`v=O(\sqrt u)`$, then $`s=O(u)`$ in both since R is bounded
away from zero. This gives $`v=O(u)`$ as before. Thus the rigidity argument
survives on the requisite old compact sets.

**Rates and mixture.** Take $`\eta=1/120`$ in §3. With high probability
at most $`N/100`$ of the new points lie outside B. In (R2) take
$`k=m-2\lceil N/100\rceil`$. The negative exponent in units of
$`N\log N`$ tends in the bound to
$`(73/100)(79/30)-3/4>9/8`$. Subtracting the histogram cost leaves strict
slack above $`1/8`$. Apply §§4–5. The same old sample works for the finite
list by a union bound, without identifying the sets of tied alternatives
across branches.

For a mixture, the posterior mass of branches for which the conditional
estimates fail tends to zero in probability by averaging over H. If a
model has overlap bounded below with the conditional mixture, it must
then have overlap bounded below with at least one good component: overlap
with a sum of positive measures is at most the sum of the overlaps, and
there are only finitely many components. Apply (R4) to that component.
For the Boolean test, observed triples still supply ones and inconsistent
mixtures of reports are impossible in **any** branch. No assertion about
an atomless prior follows by this finite-list argument. The conclusion
concerns the consistency of histories through a regular crossing, not
which vacuum metric, if any, is realized.
