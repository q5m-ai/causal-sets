# Can a causal set distinguish two futures of the same past?

**Research draft, 3+1 dimensions.** Suppose two smooth vacuum spacetimes
share a past but differ immediately beyond a Cauchy horizon, the limit of
what that past determines. Give an observer only the order of random events
in a small diamond straddling a regular crossing. No coordinates, frame,
tidal readings, or marked middle point. Here are three different answers:

- **Hold the diamond fixed.** For a specified pair of the futures below,
  the probability of picking the right one tends to one with enough events.
- **Zoom in while adding events.** Even a million times as many events at
  each halving of the duration eventually does no better than a coin toss.
  This holds for **every** order-based test, not just a particular signal.
- **Choose a fixed event cap first.** There are continuum many different
  futures with exactly the same order probabilities through that cap. The
  indistinguishable family can change with the cap.

These are conditional consequences of the smooth branching construction in
[Vacuum gravitational collapse I](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L3322-L3418).
The obstruction is at a **smooth passage**, not at the curvature singularity.
Section 3 translates the distinction into two arithmetic tensor costs.
Section 4 derives a computable, exponentially small signal in a different,
explicit vacuum metric. Nothing here verifies cosmic censorship or its
failure. Neither this argument nor the external proofs have been independently
checked here. No Lean or priority claim.

## 1. The physical inputs and two different horizons

Use the **strongly causal subextensions** of paper I, theorem *Smooth
futures*, before any maximal enlargement. Its smooth passage hypothesis
requires a one-way smooth null patch with the common development on the
past side. The [application to the collapse family](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L4382-L4399)
excludes one generator. Choose a common observer in the stated open
full-measure set, with crossing at proper time zero. We use:

1. Smooth metrics $`g_c`$, indexed by $`c\in[0,1]^{\mathbb N}`$, in a common
   crossing chart. They agree on the open earlier side. **No neighborhood
   of an attached horizon point** in one embeds by constant rescaling
   into another (part 2). Mere global nonisometry would not suffice.
2. For the simultaneous finite-cap assertion we also use continuity of the
   family in smooth norms on compact subcharts, from the [common patches
   and summable controls](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L3922-L4002)
   and [local solution dependence](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L3657-L3674).
   We do not infer this or part 2 from equality of the jets of a single
   tidal reading. See the authors' [formalization scope](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/390.md)
   and [branching declaration](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/MathematicalPhysics/VacuumCollapse/CosmicCensorship/CauchyHorizonBranching.lean#L332-L351);
   we rely on the **manuscript** for these precise inputs.

Take the open diamond $`D_c(r)`$ between observer times $`-r,r`$, small
enough for local convex normal coordinates. Use only causal curves in the
smooth passage. On a sufficiently small patch the diamonds have no outside
shortcuts: in the cited construction a segment crossing the sheet stays in
one patch after exit, and its earlier part stays in the larger temporal
chart. The common time coordinate and a uniform local speed bound then
confine it near the crossing. Compactness and smooth dependence give common
small sizes and normal neighborhoods (the geodesic endpoint map is uniformly
invertible near the diagonal). The diamonds are globally hyperbolic: closed
causal intervals between interior points are compact there. We make no
causality assertion about arbitrary maximal enlargements.

**A different question.** Is light from the end of a fall hidden behind a
black hole? [Paper VI, *Formation and concealment*](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-VI-Black-hole-formation-and-the-concealment-of-vacuum-singularities-December-30-2026/build/main.tex#L224-L262)
reports two thresholds $`B\lt C`$ for a late pulse at fixed auxiliary data.
At strengths between them a black region exists but the emitters can still
signal the whole sky. Above C both tails are hidden. The theorem supplies
isometric open regions containing the tails. Thus for two such choices,
one on each side of C, take corresponding sufficiently late regular events
and **the same small diamond** inside this overlap, causally convex in both
developments. Such diamonds exist by strong causality and the local isometry.
Its entire order law, including the Poisson count at equal density, agrees
at **every** resolution. Local data there cannot decide visibility at
infinity. This uses different initial data, not the branching of one past.
An event horizon is not a Cauchy horizon.

## 2. Order resolution at a smooth crossing

Let $`P_{c,r,n}`$ be the law of the unlabelled strict order of n independent
points in $`D_c(r)`$ with normalized physical volume. Equivalently condition
a Poisson sprinkling on n. Null ties have probability zero. For two distinct
labels write $`d_n(r)`$ for total variation distance, the largest difference
in probability of any order event. With equal prior odds the optimal chance
of a correct answer is $`(1+d_n(r))/2`$. For all sufficiently small r:

```math
 \begin{aligned}
 d_n(r)&\le C_m(n+n^2)r^m &&\text{for every integer }m>0,\\
 1-d_n(r)&\le A_r e^{-a_r n} &&\text{for some }a_r>0.
 \end{aligned}
\qquad\text{(H1)}
```

The second line is for a **fixed pair and fixed size**; it supplies no
uniform rate. The first implies that at $`n=O(r^{-K})`$ for any fixed K,
the advantage over guessing vanishes faster than any power of r. Shrinking
first and then increasing n gives distance zero; reversing the limits gives
one. This applies even if the choice of statistic changes with r and n.

**Zooming in.** In the common smooth chart every derivative of the metric
difference vanishes at the crossing by equality on the earlier side. Use
a common time coordinate and magnify space and time by $`1/r`$, dividing
the pulled-back metric by $`r^2`$. On a fixed box the rescaled metrics tend
smoothly to the same constant metric, with difference $`O_m(r^m)`$ in any
fixed smooth norm, for every m. The same estimates hold for the rescaled
tip positions, by the geodesic equation with shared initial velocity.

For clarity about near-null pairs, use the inverse exponential map based
at the first point and express the resulting vector in a smooth orthonormal
frame there. In these rescaled coordinates the vector for the second metric
differs by $`O_m(r^m)`$ uniformly: solve the geodesic ODE up to parameter
one and invert the endpoint map, whose derivative in initial velocity is
uniformly close to identity. Work on a slightly larger box for these
segments. The chronological test is positivity of time component minus
spatial norm. This Lipschitz function can change sign only in a strip of
width $`O_m(r^m)`$ in the vector's time component at each spatial vector.
The Jacobians are uniformly bounded, including at the vertex. The same
argument with either tip fixed gives a bound on the symmetric difference
of the two diamonds. The volume densities differ by $`O_m(r^m)`$ and
rescaled volumes stay bounded below. Thus the normalized one-point laws
differ in total variation by $`O_m(r^m)`$.

Couple each draw independently by taking the common part of the densities
first. The chance of any unmatched point is $`O_m(nr^m)`$. The common part
has bounded density, so a union bound on the pair strips costs at most
$`O_m(n^2r^m)`$. Discarding labels cannot increase this bound. It also
covers a Poisson experiment with at most polynomial expected count at the
same density in both branches: couple the common intensity and pay the
integrated intensity difference for unmatched events. A polynomial number
of independent repeats still does not help. No analyticity or particular
exponential rate follows from smoothness.

**Resolving a fixed pair.** Rescale each metric by a constant to give its
diamond volume one; this preserves the conditional laws. If all finite
laws agreed, uniform random labelling would give identical chronological
adjacency laws by exchangeability. [Braun, *Spacetime reconstruction by
order and number*, Theorem 1.4 and Lemma 2.10](https://arxiv.org/abs/2507.01907)
now applies: global hyperbolicity implies causal continuity and future
chronocompleteness, and the volumes agree. An isometry would give a
forbidden homothety of an open neighborhood of the crossing. Thus at some
finite k an order event has a probability difference $`\delta>0`$.
Partition a uniformly relabelled n-order into $`\lfloor n/k\rfloor`$
disjoint k-blocks. Their induced orders are independent in law because the
original points were independent. Threshold the frequency halfway between
the two probabilities. Hoeffding bounds each error by
$`\exp(-\lfloor n/k\rfloor\delta^2/2)`$. A randomized test cannot beat the
optimal unlabelled test. This proves the second line. Even the **exact
law** of a Poisson sample of any positive mean separates the fixed pair
by conditioning on k. That does not make one sparse realization useful.

**No uniform finite cap.** Prescribe any finite list of small radii and a
finite n. Map the cube of labels to the volumes and all order probabilities
at those radii up through n points, a finite vector in $`\mathbb R^D`$.
This map is continuous: the indicators converge off null cones and the
smooth densities on a common box are bounded, so use dominated convergence.
Restrict to a closed $`(D+1)`$-cube of controls. By the Hurewicz dimension-
lowering theorem for a closed map of compact metric spaces, some fiber has
covering dimension at least one (domain dimension is at most image dimension
plus maximal fiber dimension). A countable compact metric space has a clopen
ball basis and dimension zero; an uncountable compact metric space contains
a Cantor set. Thus continuum many branches agree **exactly**, even on the
listed volumes. They are locally inequivalent by part 2 above. This does
not give one pair agreeing at every n, or equality of the uncapped Poisson
laws. It concerns the listed marginal experiments, not arbitrary cross-window
observations.

For context, see [Bombelli, §III](https://arxiv.org/abs/gr-qc/0002053) and
[Chen's draft](https://doi.org/10.5281/zenodo.25737017) reporting finite-cap
counterexamples and fixed-pair separation. We do not claim those general
ideas as new. The extra inputs here concern *vacuum futures of one past*,
simultaneous matching and the shrinking-window rate. We consulted the
indexed abstract of Chen's draft, not a full proof.

## 3. Where arithmetic tensor geometry enters

Consider a yes/no question about the order, for instance whether two events
are related. What does it cost to compose arbitrary linear transformations
of a bank of records while preserving the two answer spaces? This is the
same block composition problem as [Signal twins, §3](signal-twins.md#3-arithmetic-tensor-geometry-a-cost-of-keeping-all-tied-channels),
but the blocks now arise from an observation, not a tied continuum gain.
The following is an **operational cost of processing** repeated records.
There is no assumption of prime or periodic structure at a horizon.

For M records with block sizes $`m_1,m_2`$, take the trace tensor of
multiplication in $`\mathrm{Mat}_{m_1}\oplus\mathrm{Mat}_{m_2}`$, omitting
empty blocks. Use the auxiliary triangle, units, matrix bases and error
model of (T5). First take the copy limit at this fixed M, then subtract
$`2\log_2 M`$ (the one-block rate), then send M to infinity in independent
records. If the answer probabilities are $`t=(p,1-p)`$, almost surely the
centered optimal rates are

```math
 \begin{aligned}
 F_0(p)&=\log_2(t_1^2+t_2^2),\\
 F_{\mathrm{av}}(p)&=\log_2 Z-\sum_{t_i>0}\frac{t_i^3}{Z}\log_2 t_i,
 \qquad Z=t_1^3+t_2^3 .
 \end{aligned}
\qquad\text{(H2)}
```

Indeed substitute the empirical frequencies in (T5) and use continuity.
The [two-error theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L276)
is needed for the **lower bounds** allowing an arbitrary entrywise error
divisible by $`2^{q_k}`$ and approximant denominator $`2^{a_k}`$ with
$`a_k/q_k\to0`$. The first rate permits no further error, the second also
allows vanishing relative Frobenius error. These are normalized spectral
prices, not memory use, physical entropy or costs of sampling. Ordinary
probability alone proves (H1), not this robustness assertion.

Let p and q be the two branch probabilities of the same question. Pool
equal numbers of records without retaining branch labels. With
$`C(p)=2^{F_0(p)}`$ the prices determine the full testing distance:

```math
 d_n(r)^2=\max_{\text{order questions}}
 \left[C(p)+C(q)-2C((p+q)/2)\right].
\qquad\text{(H3)}
```

The bracket equals $`(p-q)^2`$. It is important to use the pooled bank and
the same question. The individual prices alone cannot tell p from $`1-p`$.

There is also a **one-bit limit for both error rules**. Maximize the average
of the two separate centered rates minus the pooled centered rate, using
one F throughout. Both F lie in $`[-1,0]`$, with minimum at a fair split
and maximum at a certain answer. For the less immediate second case, set
$`p=e^x/(2\cosh x)`$. The derivative of $`(\log 2) F_{\mathrm{av}}`$ for
positive x is $`2(\tanh(3x)-\tanh x)-3x/\cosh^2(3x)>0`$, by integrating
the decreasing squared hyperbolic secant. Symmetry and the endpoint values
suffice. At fixed r use the separating tests in §2: the answers tend to
certainty in opposite directions, hence the maximum tends to one bit.
In the polynomial zoom it tends to zero faster than any power, since both
F have bounded derivatives in p. At an exactly matched cap it is zero.
These are limits of ideal archive prices, not an efficient search for a
question or a bound on the number of records required to estimate a price.

## 4. An explicit vacuum control: a signal smaller than every power

A local example lets us check that a signal really can survive beyond all
Taylor orders. This wave is **not** the collapse solution or a model of its
global causal structure. In fixed units take

```math
 ds^2=-2\,du\,dv+dx^2+dy^2+e h(u)(x^2-y^2)\,du^2,
 \qquad h(u)=\begin{cases}\exp(-1/u)&u>0,\\0&u\le0.\end{cases}
```

Here e denotes amplitude, $`|e|\le1`$. The transverse Laplacian of the
wave term vanishes, so this plane wave is Ricci flat. It agrees with flat
space before the front and to all orders there, but has nonzero tidal
curvature just after it for nonzero e. Use tips at $`u=v=\pm r`$ on the
central line. Let $`P_k`$ be the probability that k independent points
appear in a specified chronological order. For each fixed positive k,

```math
 \frac{P_k(e,r)}{P_k(0,r)}
 =1-2k(k-1)e^2 r^{10}\exp(-2/r)\log(1/r)
   +O_k(r^{10}\exp(-2/r)).
\qquad\text{(H4)}
```

In particular, the probability that **either** order holds for two points
is one tenth times the right side at $`k=2`$. The leading log coefficient
is **−4** at unit amplitude. This is a probability difference, not evidence
that one pair suffices to detect the wave.

### Jacobi reduction and cancellation

For related work on the Jacobi reduction and chain suppression see
[Pellegrin on symmetric waves](https://doi.org/10.5281/zenodo.25228661) and
[time-dependent profiles](https://doi.org/10.5281/zenodo.23632255) (indexed
abstracts). The calculation below targets a smooth but nonanalytic onset.

Write $`L=2r`$ and $`b_\pm(s,t)`$ for the two scalar solutions of
$`b''=\pm e h b`$ in t with $`b(s)=0,b'(s)=1`$. Set
$`D(s,t)=\sqrt{b_+(s,t)b_-(s,t)}`$. On short intervals both solutions are
positive after s. Let $`I_k`$ denote the **unnormalized** volume of ordered
k-tuples; $`P_k=I_k/I_1^k`$. For ordered cuts $`-r=u_0\lt\cdots\lt u_{k+1}=r`$,

```math
 I_k=\frac{(2\pi)^k L^{2k}}{(2k)!}
   \int \frac{\prod_{i=0}^k D(u_i,u_{i+1})}{D(-r,r)}\,du_1\cdots du_k .
\qquad\text{(H5)}
```

Indeed the metric volume density is one. On each segment, the required
increase in v exceeds the minimum of half the integral of
$`x'^2+y'^2+e h(x^2-y^2)`$ in u at fixed transverse endpoints. The
Dirichlet quadratic form is positive for short spans by Poincaré. The sum
of the minima is a quadratic form $`Q/2`$ on the transverse cut positions.
Integrating the v coordinates gives $`(L-Q/2)_+^k/k!`$. For either axis,
the Hessian of the segment minimum has mixed entry $`-1/b(s,t)`$ by the
initial slope needed to reach the endpoint. Eliminating an interior cut
between s and t at z composes the segment minima. Its Schur pivot is
$`b(s,t)/(b(s,z)b(z,t))`$ by the mixed entries. Thus the determinant
telescopes. Radial integration in the remaining $`2k`$ dimensions gives
(H5). In flat space the integral is $`L^{2k}/(2k+1)!`$; the normalized
segment lengths have the Dirichlet distribution with all parameters two.

On a segment J let G be the Green kernel of the negative Dirichlet second
derivative. Uniformly, with $`\ell`$ the segment length,

```math
 \log(D/\ell)=-\frac{e^2}{2}\int_{J^2}G(a,b)^2h(a)h(b)\,da\,db
                +O(r^8\exp(-4/r)).
```

To see this iterate $`b(s,t)=t-s\pm e\int_s^t(t-a)h(a)b(s,a)\,da`$.
The first coefficient after division by length is the integral of
$`G(a,a)h(a)`$. On $`a\lt b`$ the second integrand without h is
$`(a-s)(b-a)(t-b)/\ell=G(a,a)G(b,b)-G(a,b)^2`$. Taking logs cancels the
diagonal product and averaging signs cancels odd terms. Each iteration
costs at most $`L^2\exp(-1/r)`$ in relative sup norm, giving the remainder.

For the ratio of (H5) to its flat value, average the full-segment squared
kernel minus the sum over cut segments, extended by zero. Squaring the
small log correction costs only the same order as the remainder. Put
$`a=r-r^2 A, b=r-r^2 B`$, $`m=\min(A,B), M=\max(A,B)`$. The measure times
the two fields is $`r^4\exp(-2/r)`$ times the product of weights
$`w_r(A)=\exp(-A/(1-rA))`$ on $`0\le A\lt1/r`$, zero outside, and similarly
for B. These are bounded by $`\exp(-A)`$ and may be replaced by it with
$`O(r)`$ integrated error against fixed polynomial and log moments: split
at $`1/(2r)`$ and use $`1-\exp(-x)\le x`$ on the first part.

If the last segment has fraction Z of the length and $`Z>rM/2`$, both
points lie in it. Its Green kernel divided by $`r^2`$ is
$`m-rAB/(2Z)`$, versus $`m-rAB/2`$ on the full interval. Otherwise all
kernels are bounded by $`r^2 m`$, with at most one nonzero cut term.
The density of Z is $`2k(2k+1)z(1-z)^{2k-1}`$. The excluded part has
probability $`O_k(r^2 M^2)`$ and truncating the inverse first moment costs
$`O_k(r M)`$. The full first inverse moment is $`2k+1`$; the truncated
second is $`2k(2k+1)\log(1/r)+O_k(1+|\log M|)`$. Expand the two squares.
Against $`\exp(-A-B)`$ the moments of $`mAB`$ and $`A^2 B^2`$ are 5/4 and
4. Hence

```math
 \frac{I_k(e,r)}{I_k(0,r)}=1+e^2\exp(-2/r)
 \left[\frac{5k}4 r^9-k(2k+1)r^{10}\log(1/r)+O_k(r^{10})\right].
```

The ninth power cancels **only after volume normalization**. Subtracting k
times the one-point log correction gives (H4). The exponential scale here
comes from the chosen smooth front. We do not ascribe it to paper I.

### How much data would this take?

For the unit wave versus flat space, let p and q be the respective
comparability probabilities, $`\delta=|p-q|`$, and suppose we keep just
this answer for each **independently drawn pair**. With equal priors, let
$`m_*`$ be the least number of pairs for optimal success at least 75%.
The affinity $`A=\sqrt{pq}+\sqrt{(1-p)(1-q)}`$ multiplies over trials.
The distance of the two product laws lies between $`1-A^m`$ and
$`\sqrt{1-A^{2m}}`$: bound the common mass by the affinity, then apply
Cauchy–Schwarz to the difference of squares of the root densities. Hence

```math
 \frac{\log(3/4)}{2\log A}\le m_*\le
 \left\lceil\frac{\log(1/2)}{\log A}\right\rceil,
 \qquad m_*\asymp\delta^{-2}.
```

Indeed $`1-A`$ is half the squared distance of the two root probability
vectors and both probabilities approach 0.1. Thus this trial count is
comparable to the **reciprocal of the price contrast** (H3) at n = 2,
and $`r\log m_*\to4`$ by (H4). At r = 1 the numerical bounds are about
1.67 to 8.06 billion pairs. At r = 1/2 they are about 455 trillion to
2.19 quadrillion. These estimates use numerical probabilities, not certified
intervals. Counting all pairs in one large order as independent would be
wrong.

If all relations are kept instead, write $`n_*`$ for the corresponding
minimum **event** count. Disjoint pairs suffice for the upper bound below;
the lower bound uses all comparisons:

```math
 \tfrac12\le\liminf_{r\downarrow0}r\log n_*
 \le\limsup_{r\downarrow0}r\log n_*\le4.
\qquad\text{(H6)}
```

In coordinates divided by r the transverse potential coefficient is
bounded by $`r^2\exp(-1/r)`$ throughout the u range. All diamonds stay in
a fixed box: the fixed-tip transverse action controls the squared derivative
norm by Poincaré, hence also the maximum displacement, and the two segment
minima bound v. Between any two points of that box in the u range the
minimizers have bounded transverse displacement, uniformly even for short
segments. Indeed subtract the linear interpolant and invert the second
derivative with zero boundary data; the sup norm of this inverse is at most
length squared over eight. Evaluating each action on the other's minimizer
therefore changes the required v increment by at most
$`O(r^2\exp(-1/r))`$. A strip of this width in v controls both tip tests
and every pair test. The volume density is constant. As in (H1) the full
distance is at most $`O(n^2 r^2\exp(-1/r))`$, proving the lower bound.
We do not know the optimal exponent.

### Independent checks

Run `.venv/bin/python horizon_orders.py` and
`.venv/bin/python -m unittest -v test_horizon_orders`. The [code](../horizon_orders.py)
solves (H5) at finite amplitude by fundamental matrices. At unit amplitude
it gives two-point comparability 0.09999213234 at r = 1 and 0.09999998491
at r = 1/2, versus 0.1 in flat space. A second route integrates the **full
quadratic coefficient** in amplitude, not its log asymptote. For distances
$`a\le b`$ from the top in units of L, an end segment of fraction z covering
both contributes $`a^2(z-b)^2/z^2`$ in units of $`L^2`$, weighted by the
Z density. Reflect for the other end. For two cuts $`s\lt a\le b\lt t`$
from the top the middle contribution including its density is
$`120s(1-t)(a-s)^2(t-b)^2/(t-s)`$. Integrate t first. The field substitution
$`A=x/(1+rx)`$ permits exponential quadrature without forming tiny signals.

The [tests](../test_horizon_orders.py) compare the two routes by amplitude
extrapolation and refine both quadratures. For the quadratic coefficient
of the relative pair **loss**, after division by $`r^{10}\exp(-2/r)`$,
slopes against log inverse size from consecutive halvings at
$`r=2^{-10},2^{-12},2^{-14},2^{-16}`$ are 4.396, 4.149, 4.049 and 4.015.
This checks the coefficient 4, not the global collapse hypotheses, nor a
rate of convergence for an individual random causal set.
