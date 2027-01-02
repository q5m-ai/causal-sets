# Which vacuum futures can share one discrete past?

**Conditional research draft.** There are two distinct tests:

1. **Can this future be added at all?** An infinite number of events
   between two fixed events violates local finiteness. In an ideal vacuum
   plane wave there is a sharp stopping boundary, even for adding **one**
   event to a typical infinite past. In the reported collapse construction,
   by contrast, the shrinking end has *finite* four-volume under the
   estimates specified below. The same sprinkled past then works for all
   the smooth patch continuations. Local finiteness does not choose one.
2. **Can a given growth law make three separated regions choose the same
   continuation?** Einstein's local equations do not demand this agreement
   in the patch construction. Conditional on a fixed past, a product law
   cannot generate a fresh common choice. With hidden pair indices, a
   recent arithmetic tensor theorem gives a quantitative obstruction that
   survives imperfect agreement. The bound is on the **joint law of the
   histories**, not on processing archives of measurements.

The [companion calculation](causal-forks.md) treats the complementary situation:
when several choices acquire a common successor, the unmodified discrete
BDG action itself can couple them. Neither note derives a physical
probability measure, proves cosmic censorship, or has been independently
reviewed or checked in Lean.

## 1. Local finiteness is about whole intervals

Use strict chronological order and a Poisson process of fixed positive
density per physical four-volume. Compact sets have finitely many points
almost surely. **Order** local finiteness instead requires finitely many
points between every sampled pair. It holds almost surely iff every open
chronological diamond has finite volume. Indeed, a countable dense set of
possible tips supplies larger diamonds covering all tip pairs by strict
timelike enlargement. Conversely, an infinite-volume diamond has infinitely
many points almost surely. Independent small boxes strictly before and
after its tips both receive points with positive probability, which is
enough to disprove almost-sure local finiteness. This argument alone does
not give failure with probability one. Noncompactness alone is not enough
either. See [Surya, §§3–4, especially pp. 12–13 and 25](https://arxiv.org/abs/1903.11544)
for the local-finiteness issue including the anti-de Sitter example and a
weaker, countability-only alternative. We do **not** use that alternative.

## 2. A sharp obstruction from a common flat past

Consider the entire transverse plane, all real v, and $`-\infty\lt u\lt U`$
with $`0\lt U\le\infty`$. For $`X\in\mathbb R^2`$ use

```math
 g=-2\,du\,dv+|dX|^2+X^{\mathrm T}H(u)X\,du^2,
 \qquad H=H^{\mathrm T},\quad \mathrm{tr}\,H=0.
```

Take H smooth, zero for $`u\le0`$, with future timelike curves increasing
in u. This is vacuum (the only possible Ricci component is minus the trace)
and the volume is ordinary coordinate volume. These **ideal infinite plane
waves** are not asymptotically flat collapse. The transverse extent and the
unbounded range of the other null coordinate matter. The focusing and
causal geometry are classical; compare [Flores–Sánchez, §§3,5](https://arxiv.org/abs/gr-qc/0410006),
[Harte–Drivas, §III F](https://arxiv.org/abs/1202.0540) and
[Hubeny–Rangamani, §4](https://arxiv.org/abs/hep-th/0211195).

**A shared development, not just matching derivatives.** Take
$`M=\{u\lt0\}`$ and in M the spacelike surface
$`\Sigma:\ u=-v-\sqrt{1+v^2}`$. It is complete: the longitudinal line
factor has length element $`\sqrt{2(1+v/\sqrt{1+v^2})}\,dv`$, nonintegrable
at both ends. It is Cauchy in M. Both null coordinates are nondecreasing
and $`u+v+\sqrt{1+v^2}`$ increases strictly along nonconstant future causal
segments. At a finite interior limit of both coordinates a causal path
also has a transverse limit by $`|\Delta X|^2\le2\Delta u\Delta v`$.
Thus the defining function changes sign on every inextendible path.

In fact M is the maximal globally hyperbolic development of these data.
Otherwise take a first exit on a timelike geodesic from the Cauchy
surface in a larger such development (in either direction). Its straight
portion in M has finite affine endpoint, necessarily at $`u=0`$ and in the
future. Points along it with $`u_n\uparrow0`$ are timelike above points
on $`\Sigma`$ with the same transverse coordinates and $`u=2u_n`$, for
large n: their v coordinates on the surface tend to minus infinity.
This contradicts compactness of the causal past of the exit on a Cauchy
surface. Equivalently one may take a point just beyond the exit. No
violation of Cauchy uniqueness inside M is involved.

Let $`F''=HF`$, $`F(0)=I`$, $`F'(0)=0`$. Write $`\tau`$ for the first
positive zero of $`\det F`$, infinity if none, using a smooth profile on
the entire line before restricting the domain. For a single typical Poisson
past in M the proposed criterion is

```math
 \begin{aligned}
 U\le\tau &: \quad \text{the full sprinkled slab is locally finite a.s.},\\
 U>\tau &: \quad \text{no point with }u>\tau\text{ can be added faithfully}.
 \end{aligned}\qquad\text{(V1)}
```

Faithfully here means retaining all the sampled past and its exact relations
to the new point in this geometry. The second line holds on a single
probability-one event for all such points. If H is not identically zero,
$`\tau`$ is finite, even for a nontrivial compactly supported pulse.

**Before focus.** Parametrize a timelike path by u. For a transverse path X
its required v increment is strictly larger than half of

```math
 Q(X)=\int (|X'|^2+X^{\mathrm T}HX)\,du
 =\int|X'-SX|^2\,du+[X^{\mathrm T}SX]_{\mathrm{ends}},\qquad S=F'F^{-1}.
```

Conversely positive slack suffices by integrating the pointwise bound on
$`v'`$. The second equality uses symmetry of S (the matrix Wronskian is
zero) and $`S'=H-S^2`$. For fixed endpoints before focus, S is bounded and
the square integral is bounded uniformly over connecting timelike paths.
Variation of constants bounds X, hence the negative part of $`v'`$, hence
v in both directions by the fixed endpoints. Every diamond is bounded and
has finite volume. The same coordinate Poisson cloud works simultaneously
for all profiles on their open pre-focus domains, using local finiteness
on all bounded coordinate sets. Also
$`(\mathrm{tr}\,S)'=-\mathrm{tr}(S^2)\le-(\mathrm{tr}\,S)^2/2`$
by vacuum. If F never becomes singular and H is
nonzero, S is somewhere nonzero, its trace becomes negative and the
inequality forces blowup in finite u, a contradiction.

**After focus.** For any $`b>\tau`$ a transverse variation supported
between some $`s\lt0`$ and b has negative Q. To see this, take a nonzero
$`w\in\ker F(\tau)`$, use $`F(u)w`$ on $`[0,\tau]`$ and zero from there to
b. Its form on $`[0,b]`$ is zero by integration by parts. Its bilinear
pairing with a bump Y supported inside $`(0,b)`$ is
$`Y(\tau)^{\mathrm T}F'(\tau)w`$. The derivative is nonzero by ODE uniqueness,
so a small perturbation makes Q strictly negative. Ramp up linearly from
zero at s to w at zero, at extra cost $`|w|^2/|s|`$. Take s sufficiently
negative. Piecewise smooth paths suffice, or smooth in the first Sobolev
norm with slack.

Adding arbitrary multiples of this variation to a path between **any**
endpoints straddling $`[s,b]`$ drives Q to minus infinity. Thus every point
before s precedes every point after b, regardless of v. Choose a rational
s sufficiently early. Almost surely there is an old point with u between
$`s-2`$ and $`s-1`$, $`v\lt0`$, $`|X|\lt1`$. Infinitely many old points with
$`s-1/2\lt u\lt s`$, $`v>5`$, $`|X|\lt1`$ follow it. These statements hold
simultaneously for all negative rational s by infinite volume and countability.
All those intermediate points precede the proposed point after b. This
proves the stronger second line of (V1), and a full Poisson future past
focus fails almost surely. No tensor hypothesis was used.

### Same open domain, two nonzero smooth continuations

Use the [smooth front](horizon-orders.md) $`h(u)=e^{-1/u}`$ for positive
u, zero otherwise, $`H=a h\,\mathrm{diag}(1,-1)`$ and $`U=3`$. The positive
component cannot focus for $`a\ge0`$. For the negative component solve
$`f''=-ahf`$, $`f(0)=1`$, $`f'(0)=0`$. The two sides can be certified by
hand:

- **Half strength passes.** Up to any first zero through 3, f lies in
  $`[0,1]`$. The maximum fall is at most half the integral of
  $`(3-u)u/(1+u)`$ from 0 to 3, since $`e^{-1/u}\le u/(1+u)`$. This is
  $`(15/2-4\log4)/2\lt1`$ (use the first two terms of the positive series
  for $`\log2=2\,\mathrm{arctanh}(1/3)`$). Thus no such zero exists.
- **Unit strength fails.** Test $`1-(u/3)^3`$ on $`[0,3]`$. Its derivative
  energy is $`3/5`$. On $`[1/2,3]`$ alone, the degree-five Taylor lower bound
  for the exponential gives weighted square integral at least
  $`14180575/5878656-(325/324)\log6>3/5+1/200`$; use
  $`\log6\lt9/5`$ by the degree-six positive exponential sum. The strict
  negative form persists with endpoint moved slightly below 3 and a long
  flat ramp. Hence focus is strictly before 3 by the square identity.

The critical amplitude is the reciprocal of the top eigenvalue of

```math
 \sqrt{h(s)h(t)}\,(3-\max(s,t)),\qquad 0\le s,t\le3.
```

Indeed minimize derivative energy divided by weighted square norm for
functions vanishing at 3. Compactness gives a minimizer, which may be
taken nonnegative. Its free boundary at zero is Neumann, and ODE uniqueness
makes it strictly positive before 3. Invert the negative second derivative
with those boundary conditions to get the displayed positive kernel.
Larger amplitudes give a negative test; an earlier zero at a smaller
amplitude would give a forbidden Rayleigh quotient by extension by zero.

[Implementation](../vacuum_continuations.py) and [tests](../test_vacuum_continuations.py):

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python vacuum_continuations.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_vacuum_continuations
```

| a | First front focus | First focus from a point at u = −1 |
| ---: | ---: | ---: |
| 0.1 | 6.91481538 | 10.34652777 |
| 0.5 | 3.72099032 | 4.95663736 |
| 1 | 2.90531782 | 3.69029666 |

These are numerical **null coordinates**, not observer times. A single
point source can miss the obstruction. Shooting gives critical amplitude
about **0.91229409**; independent midpoint kernel estimates at 64, 128,
256 and 512 nodes are 0.91222369, 0.91227649, 0.91228969 and 0.91229299.
The numbers depend on the chosen front, scale and cutoff. The obstruction
is global, not a singularity at the focus. A bounded laboratory sample
need never see it.

## 3. Why the reported collapse is different

For §§3–4 take the geometric estimates of *Vacuum gravitational
collapse I* as inputs, not independently verified facts. Use its
[Smooth futures theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L3322-L3418)
and [application](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L4382-L4399).
Use only the strongly causal patch extensions **before** arbitrary maximal
enlargement. They attach countably many disjoint, tapering, relatively
compact collars to the same maximal globally hyperbolic development M.
Their horizon bases have compact closure on the regular sheet in the
original passage; we can shrink the collars within solution charts. By
[the one-way patch construction](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L3922-L3996),
a path leaving M stays in a single patch. Thus we can even take the metric
of a **different** member in each patch. These hybrids agree on M, are
smooth vacuum, and inherit the same one-way and local strong causality
arguments. The simultaneous identification theorem for a common label is
not being asserted for hybrids.

**Past-shadow test.** For $`p\in M`$ and a compact part K of the regular
sheet in the original passage, ask whether the following subset of M has
finite physical volume:

```math
 S(p,K)= I^+_M(p)\cap\bigcup_{h\in K} I^-(h). \qquad\text{(V2)}
```

For each collar take K to include the closure of its base. If all these
tests pass, then one typical past sprinkling works for **every** choice of
patches. Indeed an interval ending in the new part has its entire earlier
portion inside this set for its starting point p, by first exit. The earlier
path to the sheet uses the common metric. Enlarge p to its past using a
countable dense set in M. These countably many shadows all have finite
counts almost surely. Intervals internal to M are already locally finite.
For the new side one can use a common Poisson rain on each coordinate
patch times a positive mark axis, retaining marks below the physical
intensity density. Smooth bounds on compact charts give finitely many
points per patch for each choice, simultaneously (use integer mark caps).
The sheet gets no points. This coupling avoids intersecting uncountably
many probability-one statements; it does not make the future orders equal.

**Volume check for this application.** The required estimates go beyond
the statement of *Smooth futures*. In particular the word “assume” in the
window criterion alone is not a verification. Here are the additional
manuscript inputs and how they enter:

1. Below the initial Cauchy surface, a path contributing to (V2) reaches
   that surface. The future shadow of p on it is compact by global
   hyperbolicity in M, so this portion lies in a compact causal hull.
2. Between the initial surface and the fold, the two cuts merge and agree
   on the outer leg. Away from the deep end the slab has bounded compact
   pieces with regular collars. At the deep end use **both** chambers,
   the contracting disk and the expanding annulus, with bounded coordinate
   volumes per unit clock window. See [cylinder](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L5262-L5275),
   [cuts](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L5396-L5421)
   and [gluing](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L23122-L23140).
   At depth n, use physical length scale $`L(n)=\exp(-n+o(n))`$ with
   uniformly bounded rescaled metric coefficients on these windows. Depth
   increases with the first clock and **against** the second. See
   [Gc3.1](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L21421-L21438),
   [Ih1.1 for the actual scale](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L20739-L20750)
   and [Ai2.1 for the annular comparison with the same drift](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L22276-L22288).
   The physical four-volume is bounded by a constant times
   $`\sum_n L(n)^4\lt\infty`$. No bound on the *number* of curvature peaks
   is needed.
3. For the upper development, use [Am2.2, compact physical past to the fold](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L23142-L23158).
   Bound the upper past of each regular physical horizon point above the
   fold by that of a slightly later point there, then take a finite cover.
   Near the spacelike fold itself use small upper collars and the same
   compact-past bound; points below the fold require no upper piece.
   No endpoint at conformal infinity is included. Compactness in a
   conformally rescaled metric alone would not bound physical volume.

These hypotheses give (V2). Thus the proposed answer for this family is
**not** that discreteness restores unique evolution. Unbounded curvature
can obstruct a *compact* diamond in a Cauchy enlargement while leaving
only finitely many sprinkled events there. We make no claim about all
vacuum extensions or a general implication from strong causality.

**A finite maximum with infinite mean.** There is a sharper consequence.
Take just the common deep contracting region. At fixed density the largest
absolute Kretschmann scalar $`|R_{abcd}R^{abcd}|`$ at its sampled points is
finite almost surely (take zero for no points), but has **infinite
expectation**. Indeed [An1.1, signals from the emitters](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L23206-L23219)
supplies disjoint balls along a subsequence of peaks, with fixed positive
rescaled radius, bounded nondegenerate rescaled metric, physical volume
at least $`cL_j^4`$ and scalar magnitude at least $`c' L_j^{-4}`$. If the
region has volume V, the mutually exclusive events “just one point in the
region, in ball j” have probabilities at least $`e^{-\rho V}\rho cL_j^4`$.
Each contributes the same positive lower bound to the expectation. This
uses the background curvature at the sampled locations, **not** an intrinsic
curvature estimator, a divergence of the BDG mean or evidence of infinite
curvature at an individual sampled point.

## 4. Which laws can coordinate the separated patches?

Suppose a rule proposes a **fresh common label** drawn independently of
the sampled past and uses that member of the smooth family in three
separate patches. This is a testable additional hypothesis, not part of
Einstein's equations. Compare a rule which, conditional on the same past,
generates the new regional orders using L sums of pair-index products of
budget R as in [§3 of the companion note](causal-forks.md#3-allow-hidden-pair-indices).
Here the **final table must be a probability law**; the factors may be
signed or complex. This is neither the assumption of independent pair
coins nor a claim about a particular quantum gravity model.

**Why the common label is recoverable locally.** Choose three distinct
regular patches and one fixed small open region straddling each sheet.
The regions can be chosen *independently of the label*. Use temporal local
coordinates and cones of slope strictly wider than all the local causal
cones. Take a small open double cone for the wider constant cone. It is
causally convex for the narrower cones; intervals between interior points
are confined to a compact subset of it by the wider cones and are closed
by the limit curve argument. For ambient comparisons, use the no-return
patches, larger temporal charts and compact uniform speed bounds as in
[the order-resolution argument](horizon-orders.md#2-order-resolution-at-a-smooth-crossing).
In particular for endpoints sufficiently close to a crossing there is no
outside shortcut. Use disjoint regions, and only their internal orders in
the test. Which region an event belongs to is specified; no clock, axis
or individual point marks inside a region are needed.

By paper I's exclusion of a local homothety near an attached point, two
labels give different sequences of finite **unlabelled** order laws in
*each* region. Apply [Braun, Theorem 1.4 and Lemma 2.10](https://arxiv.org/abs/2507.01907)
after rescaling to equal volume: these small regions are globally hyperbolic,
not just strongly causal. Random labelling gives the adjacency laws.
Do not apply that theorem to the entire extension. In a hybrid the local
law depends only on the region's label.

For any fixed finite list of labels, a finite set of order frequencies
therefore separates them. More generally, the map from the compact label
cube to the countable list of probabilities is a continuous injection:
use [smooth dependence](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L3657-L3690),
the summable controls and dominated convergence off null boundaries. Hence
any finite collection of disjoint compact label sets is separated by a
finite number of coordinates with positive margin. Frequencies of induced
suborders in a single growing sample converge to those coordinates: given
count, pairs of disjoint subsets are independent, and the overlapping
fraction for fixed subset size is $`O(1/n)`$. Counts go to infinity in
probability as density grows. For a Borel partition of the cube, take
compact subsets of the cells of arbitrarily large combined prior mass.
Thus each region can decode the cell with error tending to zero for any
fixed finite partition (take successively finer compact approximations).
This uses only the order in that region and does not presume conditional
independence of overlapping suborders.

**A bound on the law, not the decoder.** First take d equiprobable cells.
Let P denote the common past record on which the model is conditioned,
with its target marginal, independent of the new label. Require the pair
form at fixed P for the three local continuation records, with P available
to each local factor. Local grouping to decoded outcomes preserves that
form. It suffices to require it on all finite local groupings; for infinite
record spaces one needs well-defined contractions and marginalizations.
If the model and target joint laws (including P) differ by total variation
$`\delta`$ and the target probability of any decoding mistake is at most
$`\epsilon`$, then

```math
 1-\delta-\epsilon\le
 \left(\frac{L\,2^{2R/3}}{d}\right)^{1/3}. \qquad\text{(V3)}
```

To prove this, at fixed P write T for the generated probability table after
local decoding. Its overlap with uniform agreement is
$`r=\sum_i\min(T_{iii},1/d)`$, one minus total variation. Define the first
marginal $`p_i=\sum_{jk}T_{ijk}`$. Divide slice i by $`\sqrt{p_i}`$, leaving
zero slices zero. This is local and the resulting squared Frobenius norm is
at most $`\sum_i p_i=1`$. By Hölder,

```math
 \sum_{p_i>0}\frac{T_{iii}}{\sqrt{p_i}}
 \ge\left(\sum_i T_{iii}^{2/3}\right)^{3/2}
 \ge \sqrt d\,r^{3/2}.
```

Thus the cosine with the common diagonal has square at least $`r^3`$.
The [ATG correlation bound used in (F4)](causal-forks.md#3-allow-hidden-pair-indices)
gives $`d r^3\le L2^{2R/3}`$. Average over P. On the target side the decoded
table is within $`\epsilon`$ of agreement on average by coupling to the
actual cell. Total variation contracts under local decoding, giving (V3).
Using a raw Frobenius estimate on the unscaled probability law would miss
concentrated errors. The [projection argument for tied births](tied-births.md#4-which-pair-based-rules-can-encode-the-minimizing-histories)
also proves the ordinary cosine bound, so (V3) does not require the full
arithmetic theorem. The simultaneous-error extension there concerns
multiplicities of histories, not the probability law here.

Consequences for these specified models:

- For fixed R and L, a joint law approximable to vanishing total variation
  as the orders get dense can have **at most** $`L2^{2R/3}`$ points in the
  support of its fresh common choice. Indeed, for any d distinct support
  points partition into d cells of positive probability. For a sequence of
  good past records the conditional generated tables tend to the diagonal
  with those probabilities, since the mean conditional error tends to zero.
  Scale one leg by their fixed reciprocal probabilities. The cosine tends
  to one. Apply the same correlation theorem. This includes unequal masses.
- A product rule ($`R=0,L=1`$), including the positive action weights in
  (F1) with the specified product reference and no other coupling, can
  support only **one** such common choice. It can still generate independent
  choices in different patches. For an atomless common choice and bounded
  budgets, (V3) forces the joint distance to **one** by taking arbitrarily
  many equal-probability cells after the density limit.
- For d equiprobable alternatives, the leading $`(3/2)\log_2 d`$ budget
  with one term is attainable in the algebraic model when local continuations
  are independent given the past and label. Extract a diagonal by the
  progression-free construction, then apply the three local conditional
  kernels and the prior. This applies e.g. to the restricted experiment
  conditioning on the three local earlier orders in disjoint sampling
  regions. It is not an upper bound for arbitrary coupled records.

The paired indices are a hypothesis about how the **law** factors, not
literal signals after a crossing. Past randomness used as a shared seed,
nonproduct allowed histories, additional common degrees of freedom, or a
later region in which the alternatives meet change the question. No such
seed or common selection is forced by local finiteness. We have not
identified which continuation, if any, nature selects.
