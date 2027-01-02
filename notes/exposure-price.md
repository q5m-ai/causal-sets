# Does the cost of a consistent measurement force Einstein geometry?

**Proposed answer: it depends on who chooses first.** Take exactly the
same family of intervals, the same unknown probe responses and the same
arithmetic target. Allow one fresh uniform event and at most one binary
answer per exposure. In a local 3+1D calculation, if the instrument must
choose the interval **before** the event is revealed, there is a sharp
logarithmic penalty off Einstein. If it can choose **after**, that penalty
disappears. If the probe is one field common to the overlapping intervals
and can be read over the lab, the penalty disappears even before.

These are minimax root-mean-square (RMS) errors for M exposures. Use unit
packet normalization as below. Here L is the [null curvature residue](propagation-tail.md#3-which-arithmetic-class-contains-the-answer),
$`C=\mathrm{Ric}`$ at the point, W is a bounded load on events and
$`\sim`$ denotes ratio one for a nonzero leading term.

| Geometry | Interval first | Event first |
| --- | --- | --- |
| C not proportional to g | $`\sim L\ln M/(2\sqrt M)`$ | $`\sim\lVert W\rVert_2/\sqrt M`$ |
| $`C=\lambda g`$, nonzero | $`\sim\lambda^2/(3\sqrt M)`$ | $`\sim\lVert W\rVert_2/\sqrt M`$ |
| Ricci flat | Zero tangent target | Zero tangent target |

This converts a pole of a transported arithmetic measurement into a sharp
price for a randomized calibration, **without** assuming unbiasedness,
finite cost per volume, preservation of an arithmetic mass, or a cutoff
on the target. It also gives a counterexample to treating that price as a
law of nature. In both columns even the slower error **goes to zero**.

The protocol is new input, not an equation for a physical detector.
Geometry and the unperturbed response are given; only the response to
a bounded test is unknown. This is not the sample complexity of learning
a metric, the BDG action, the earlier [tensor selection price](selection-price.md)
or an entropy. Assume the preceding tangent calculation and the pinned
arithmetic inputs for their interpretations. Written research draft, not
independently reviewed or checked in Lean.

## 1. What is being measured?

In the unit tangent diamond write $`dP`$ for the product probability on
endpoint pairs, restricted to forward chronological pairs **without**
renormalizing. Write D for the interior, $`d\mu`$ for uniform lab volume,
$`s=\sqrt{u}`$ for the square root of its volume fraction,
$`y=-2\ln u`$. In [(T3)](propagation-tail.md#2-one-zoom-without-an-interval-cutoff)
the per-pair twice-forward profile is $`a_D H(x-y)`$ with
$`a_D=N(v)^2`$, $`H=\phi*\phi`$. Put

```math
 \begin{aligned}
 \Psi&=(\widehat H(\gamma))_\gamma,\qquad
 V_y=(e^{i\gamma y}\widehat H(\gamma))_\gamma/\lVert\Psi\rVert_2,\\
 Z(b)&=\int a_D V_y\int_D b(D,r)\frac{d\mu(r)}{u}\,dP .
 \end{aligned}\qquad\text{(E1)}
```

The vector uses the full middle packet including multiplicities, regarded
as a real Hilbert space with the real part of the inner product. Smooth
compact H and the zero count give square summability, and compact packet
injectivity gives a nonzero norm. The curve motion makes $`V_y`$ unit
and uniformly continuous in y: the norm of a change depends only on the
increment and tends to zero by domination. One may instead use any
nonzero finite bank, or add [synchronized comparisons](shared-clocks.md)
with square-summable fixed weights, normalizing the combined vector once.
The zero beat alone gives $`V_y=1`$. Thus arithmetic defines the target,
not an exclusive statistical advantage over scalar readings.

The unknown is a measurable real contrast $`|b(D,r)|\le1`$. This can model
an independent binary calibration test passed by a witness r in D. For
example the difference of two allowed gates is a signed contrast. A unit
contrast recovers the original packet up to the stated normalization;
that particular answer alone would be **known**. We ask for accuracy
uniformly over tests. The factor $`1/u`$ is forced here by the request
for the **conditional uniform mean** inside D: testing indicators of all
subsets determines that measure uniquely. Restricting first to a larger
interval and then to D gives the same answer. There is no analogous
requirement to square this factor.

Each of M independent lab draws produces one r, uniform even given the
past. The protocol may use randomness, earlier results and the known
catalogue, with free preprocessing. It names one interval D. It learns r
and, only on a hit $`r\in D`$, receives a fresh sign with conditional mean
$`b(D,r)`$. In the **interval-first** experiment D must be named before r;
in the **event-first** experiment it can use r but not the new sign. We
count uniform draws, including misses, not computer time. This is not
a time ordering of spacetime events. Both protocols can be run on recorded
orders. For each one take the infimum over policies and estimates of the
supremum over b of the RMS norm error for (E1).

These probabilities are consistent without a smooth-seam assumption. A
uniform random seed per exposure can realize the sign for any requested
interval by thresholding, including counterfactual choices. For one common
field below, even the sign is the same for all intervals containing r.

## 2. Choose the interval before the event

Define the truncated design integral and discarded amplitude

```math
 J(c)=\int_{s\ge c}\frac{a_D}{s}\,dP,\qquad
 D(c)=\int_{s\lt c} a_D\,dP. \qquad\text{(E2)}
```

The argument distinguishes D(c) from an interval. In particular
$`J(0)`$ is the quarter-weight mass of
F divided by $`m_{1/4}(H)`$, not its top mass. The inverse square root
comes from optimizing over misses. To see this, sample D proportionally
to $`a_D/s`$ on the retained set with respect to P. On a hit return
$`J(c)V_y`$ times the sign divided by s, otherwise zero. If the design
integral is zero, return zero. The hit probability is $`s^2`$, so the
mean is the retained target and the second moment is $`J(c)^2`$. Average
M copies. For the minimax RMS error R this proves

```math
 \sqrt M\,R\le \sqrt{J(c)^2+M D(c)^2} . \qquad\text{(E3)}
```

The density of $`a_D\,dP`$ in s is $`g_N(s)`$ from (T4). It is bounded,
continuous at zero and

```math
 g_N(0)=L=\frac9{56}\mathbb E_n[C((1,n),(1,n))^2].
```

Thus $`D(c)=O(c)`$. Off Einstein, $`J(c)\sim L\ln(1/c)`$; take
$`c=M^{-1/2}`$. For $`C=\lambda g`$, $`a_D=100\lambda^2s^2`$ and
$`J(0)=\lambda^2/3`$ by (T5) at −1. Use c=0 then. The truncation in the
first estimator is allowed bias at finite M, **not a cutoff in (E1)**.

### Why more clever policies cannot improve the leading constants

Here and below a short Bayesian information argument covers adaptive
and biased estimates. Use disjoint parameter bins, one parameter per bin,
with independent priors proportional to $`\cos^2(\pi h/(2d))`$ on
$`[-d,d]`$. Each has information $`\pi^2/d^2`$. In the submodels below
the target is linear in h with vector derivatives $`z_j`$. If $`S_j`$ is
the derivative of the joint log density of parameter and transcript,
then integration by parts gives
$`\mathbb E[(\widehat Z-Z)S_j]=z_j`$. Policy kernels do not depend on h
at a fixed transcript. Conditional sign scores have mean zero and involve
only the one chosen bin, hence are orthogonal across draws, bins and to
the prior scores. For the worst RMS error of each fixed policy and
estimator this gives

```math
 R_{\mathrm{policy}}^2\ \ge\ \sum_j\frac{\lVert z_j\rVert^2}{\mathbb E S_j^2}
 \ \ge\ \frac{(\sum_j\lVert z_j\rVert)^2}{\sum_j\mathbb E S_j^2}
 \qquad\text{(E4)}
```

where the expectations include the prior. Indeed project the error onto
the orthogonal scores, then use Cauchy–Schwarz. Bound the last denominator
uniformly before taking the infimum over policies. At each fixed M there are finitely many
parameters, the priors vanish at both ends and the sign probabilities
on hits stay away from zero. One may dominate transcripts using the same
policy at fair signs and differentiate the finite product of likelihood
ratios. Clip estimates to the known norm ball if needed. This is a
[van Trees argument](https://arxiv.org/abs/2402.06431).

Take $`c=(\ln M)^4/\sqrt M`$ for large M. Divide the retained range of y
into bins of length at most $`1/\ln M`$, using $`O((\ln M)^2)`$ bins.
In bin j put $`b=h_j/s`$ with $`d=c/\ln M`$, zero outside the retained
set. This uses only volume fractions, not a spatially patterned input.
Each trial has conditional information at most
$`s^2/(s^2(1-b^2))\le 1+o(1)`$ on its chosen bin, since the hit probability
is $`s^2`$. The total prior information is $`o(M)`$. The derivatives are
integrals of $`a_D V_y/s`$ over the bins. By uniform continuity each can
be approximated by a single unit vector times the scalar bin integral
with uniformly vanishing relative error. Thus the sum of derivative norms
is $`(1+o(1))J(c)`$. In the divergent case
$`\ln(1/c)\sim(\ln M)/2`$. In the convergent case use monotone convergence.
This proves both interval-first constants, even against the smaller
adversary depending just on relative size.

For the **zero beat** one bin suffices, at any $`0<c\le1`$. Taking
$`d=\rho c`$ gives a denominator per draw at most
$`1/(1-\rho^2)+\pi^2/(M\rho^2 c^2)`$. Minimizing over $`0<\rho<1`$ gives

```math
 \sqrt M\,R\ge\frac{J(c)}{1+\pi/(c\sqrt M)} .
```

## 3. Reveal the same event first

Put

```math
 W(r)=\int_{D\ni r}\frac{a_D}{u}\,dP,\qquad
 B(r)=\int_{D\ni r}\frac{a_D V_y}{u}\,dP . \qquad\text{(E5)}
```

W is bounded, **including off Einstein**. In the flat tangent coordinates
fix the displacement v of a pair. As the lower tip moves, containment of r
restricts that tip to the translate of a reflected diamond of relative
volume u. Restricting both tips to the lab can only shrink this volume.
The cancellation leaves the integral of the bounded amplitude over the
bounded displacement box, with a fixed normalization. See [one catalogue](same-history.md)
for actual curved labs and finite orders.

Given r, choose among containing pairs proportionally to $`a_D/u`$ in P.
Report $`W(r)V_y`$ times the observed sign, or zero for zero load. This
has the full target mean by Fubini and second moment $`\lVert W\rVert_2^2`$.
The upper bound on RMS follows. For sharpness truncate y at a fixed Y and
let $`W_Y`$ denote the load from the retained pairs. Use fixed narrow bins
in that range, now taking $`b=h_j W_Y(r)`$ and prior radius $`M^{-1/4}`$,
with zero response outside the range. The total information of the signs
is at most $`(1+o(1))M\int W_Y^2\,d\mu`$, **even knowing r when choosing**.
The prior information is $`o(M)`$. The sum of derivative norms in (E4)
approaches $`\int W_Y^2\,d\mu`$ as the bins narrow: replace the unit
vectors within each bin as before. Take M to infinity first, refine, then
let Y increase. The upper and lower constants agree. This lower bound is
for general interval-dependent responses, not the smaller size-only class.

### Force one probe value on every overlap

Allow the entire lab K as a calibration gate in either experiment. Suppose
conditioning a reading in any D on the witness lying in any smaller diamond
A gives the same sign mean as measuring in A. Comparing D and K through
A gives equal integrals of $`b(D,\cdot)`$ and $`b(K,\cdot)`$ over every
such A. Thus $`b(D,r)=b(K,r)=b(r)`$ almost everywhere in each D. Indeed
shrink ordinary timelike diamonds about each Lebesgue point in D; they
fit inside balls of bounded volume ratio. Measurability and Fubini give
equality for the integrated target too. On finite catalogues one can ask
for the same consistency on singleton witness bins, not necessarily
realizable as strict intervals. An interval choice can reveal nothing more than
one sign at the sampled r. Request the whole lab every time and report
$`B(r)`$ times that sign. Both optimal RMS constants are now precisely
$`\lVert B\rVert_2`$, at most $`\lVert W\rVert_2`$. For the lower bound,
partition r according to a finite approximation by unit vectors to the
direction of B. Use $`b=h_j\lVert B(r)\rVert`$ in cell j and repeat (E4).
The sum of derivative norms tends to $`\int\lVert B\rVert^2\,d\mu`$:
finite-valued unit directions suffice in mean with this weight by
separability (ignore the zero set). This proof grants the location or
identity of the witness to the instrument. It does not assign spacetime
coordinates to the order-only estimator.

So exact restriction consistency removes the logarithmic obstruction. A
classical bounded probe on a single common spacetime already satisfies
this consistency, independently of its Ricci tensor.

### How exact does agreement have to be?

There is a discontinuity. Instead of exact restriction, suppose each
interval may have a response differing from the lab field by at most
$`\delta(s)`$ pointwise, $`0<\delta\le1`$ nondecreasing. Still allow
access to the lab gate. In the non-Einstein case the proposed sharp
**interval-first** results include, for fixed nonnegative p,

```math
 \begin{aligned}
 \delta(s)=s^p &: \qquad \sqrt M\,R\sim \frac{L\ln M}{2(1+p)},\\
 \delta(s)=e^{-1/s} &: \qquad \sqrt M\,R\sim L\ln\ln M .
 \end{aligned}\qquad\text{(E6)}
```

For the upper bounds let c solve $`c\delta(c)=1/\sqrt M`$. On retained
intervals use the earlier importance design. On omitted intervals estimate
just the lab-field part, using B restricted to those intervals. Give this
part a fraction $`1/\ln(1/c)`$ of the draws, rounded up. Its scaled RMS
is $`O(\sqrt{\ln(1/c)})`$ by (E5); the scaled bias from ignoring the
remaining differences is $`O(\sqrt M c\delta(c))=O(1)`$. The leading
cost is $`J(c)\sim L\ln(1/c)`$.

For the lower bounds set the lab field to zero and use the size-bin
submodel with the larger c solving
$`c\delta(c)=(\ln M)^4/\sqrt M`$ and radius $`d=c\delta(c)/\ln M`$.
The signs satisfy the bound, the prior information is still negligible,
and the derivation of (E4) applies. For each displayed choice the two
values of $`\ln(1/c)`$ have ratio tending to one: for the second, taking
logs gives $`1/c+\ln(1/c)\sim(\ln M)/2`$. This proves (E6). More generally,
any positive allowance bounded below on every fixed retained range rules
out a bounded scaled error: use (E4) there first with shrinking priors,
then take c to zero. This concerns a worst case with **arbitrary**
interval dependence inside the allowance. It does not follow from a
small measurement error added to a fixed common field.

## 4. Checks and scope

[Code](../exposure_price.py) integrates the displacement density, without
the pole formula. For the zero beat it uses $`c=\ln(M)/\sqrt M`$ below
and $`1/\sqrt M`$ above. The following are numerical evaluations of the
bounds, not confidence intervals, certified enclosures or needed lab sizes.

| M | Conformal scaled RMS bounds | Einstein scaled RMS bounds | Conformal upper design J / ln M |
| ---: | ---: | ---: | ---: |
| 1e4 | 4.867–16.712 | .1550–.3294 | 1.7871 |
| 1e8 | 18.226–29.051 | .2846–.3333 | 1.5709 |
| 1e16 | 39.947–52.690 | .3071–.3333 | 1.4285 |
| 1e32 | 85.301–100.028 | .3197–.3333 | 1.3571 |
| 1e64 | 178.094–194.747 | .3264–.3333 | 1.3214 |

These are the [same controls](propagation-tail.md#6-checks): the last
column tends to 9/7, the Einstein bounds to 1/3. [Tests](../test_exposure_price.py)
include independent pair integration and direct enumeration of witnesses.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -W error exposure_price.py
.venv/bin/python -W error -m unittest -v test_exposure_price
```

For context see [Mou et al.](https://arxiv.org/abs/2301.06240) on limited
overlap and minimax rates; [Li, part V](https://doi.org/10.83249/yv3q-ng81)
studies statistical designs for translated SAC readings with unknown
spectra and Gaussian noise. Here the spectrum is fixed and both policies
can adapt to **earlier** results. The distinction is access to the current
witness, not adaptation to previous trials. The exact constants above
require the stated hit channel and noise model. The ordinary estimation
inequalities are not new arithmetic. What the [arithmetic comparison](shared-clocks.md)
adds is a way to identify a profile despite positive interpolation; its
first pole now also prices a specified access restriction. Neither
protocol is forced by the order.
