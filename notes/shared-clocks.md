# Can two synchronized arithmetic clocks tell the difference?

**Yes, with an important quantifier.** Run two arithmetic phases on the
*same* log scale before averaging. Their beat gives a reading that need
not be present in either separate average. In the local causal experiment:

- The full set of these comparisons determines the actual nonnegative
  profile, even among arbitrary finite positive measures. **Neither pure
  mass needs to be imposed.** Even one sequence of beats tending to zero
  suffices.
- Conversely, fix **any finite number of reference clocks**. Even comparing
  each with *every* zeta clock, measuring the whole original packet,
  the total and the action on constants, and repeating this through any
  finite depth of size resolution can be reproduced by smooth nonnegative
  substitutes for a non-Einstein signal. The substitutes cannot be chosen
  once and for all as the references increase.
- The actual slow profile itself gives consistent joint observations at
  **every** resolution. The arithmetic clocks identify it; they do not
  make it decay faster. Existence of one smooth synthetic arithmetic
  cohomology (SAC) seam is still an extra demand.

These are proposed results about a [specific transport and composition](propagation-tail.md)
in smooth 3+1D geometry, not an assertion about all observables of a causal
set. Assume its local limits and the cited arithmetic inputs. Written draft,
not independently reviewed or Lean-checked. No claim of priority.

## 1. Share the scale, not just the endpoints

Use the notation of [(T1)–(T3)](propagation-tail.md#1-transport-and-composition).
For a chronological pair with strict interior D of relative volume u, take
**two** integration variables z,t in the original log window. The scale
sample in the twice-forward convolution is

```math
 x=z+t-2\ln u,\qquad
 dF_K(x)=\mathbb E\!\int f_D(z)f_D(t)\,\delta_{z+t-2\ln u}(dx)\,dz\,dt .
```

We write the same letter for a density and its measure. Use all ordered
pairs with the old zero conventions. On an order with n elements use the
actual strict count divided by n. This formula is a signed quadrature in
general. The tangent after dense sampling, then zooming with the common
normalization of (T3), is **positive**:

```math
 F_I(x)=\int_I k(y)H(x-y)\,dy,\quad y=-2\ln u,\quad
 H=\phi*\phi,\quad k(y)=\tfrac14 e^{-y/4}g_N(e^{-y/4}).
```

Here I is any set of displacements as in [the reporting problem](reporting-threshold.md#1-a-closure-question-without-a-prescribed-cost),
$`\phi=w h`$ in log coordinates is nonpositive and nonzero, and F without
subscript means all y. In particular the real x may be negative but is
bounded below by −2. All absolute moments with exponential rate less than
1/4 exist. The action on constants and the top action, when finite, are
$`m_-,m_+`$, integrations with $`e^{-x/2},e^{x/2}`$, respectively.

For the trivial type of the arithmetic tensor curve, remove the known
factor $`e^{x/2}`$ from middle motion. The remaining unitary $`U_x`$ acts
by $`e^{i\gamma x}`$ at ordinate $`\gamma`$. Use a pair of modes of
this **same motion**. The ordinary reading and the synchronized reading
of an input G are

```math
 \begin{aligned}
 A_\gamma(G)&=\int e^{i\gamma x}\,dG(x),\\
 B_{ij}(G)&=\int e^{i\gamma_i x}\overline{e^{i\gamma_j x}}\,dG(x)
             =\widehat G(\gamma_i-\gamma_j).
 \end{aligned}\qquad\text{(C1)}
```

This uses the [middle motion and its weight](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3068-L3101)
and the [separate actions on tensor powers](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11639-L11672).
It is an **additional readout**: the mean of a tensor of phases at one x,
not a tensor of two means and not an operation on the already averaged
middle operator. Equivalently take the two opposite frequencies in
separate factors. No change in the bilinear cyclic contraction, no claim
that a single motion or the infinite two-clock matrix is trace class.
Here a clock is a scale-dependent phase in the processing of the record,
not an observer measuring elapsed proper time.

One can obtain the real and imaginary cross terms by squaring sums of
the phases with relative factors 1 and i. This is not the cross term
from measuring $`\widehat f_D(\gamma_i)`$ and $`\widehat f_D(\gamma_j)`$
with *separate* window variables. For a gap q the shared reading uses
$`u^{-2iq}\widehat f_D(q)^2`$ per pair. It needs no added directions or
event labels. The convergence in integrable norm in (T2)–(T3) gives
convergence of **all** these entries with even the supremum error bounded
by that norm. It does not give convergence of unbounded test functions.

## 2. Two clocks suffice, but the references must be allowed to change

**Proposed uniqueness.** If a finite nonnegative measure G gives the same
complex beats as F along any sequence of nonzero gaps tending to zero,
then $`G=F`$. This works for any of the restrictions $`F_I`$ too. In
particular one cannot replace a non-Einstein F by a smooth seam while
respecting all synchronized readings, even without the reporting bound
(R1), without separate size reports and without knowing the pure masses.

**Availability of slow beats.** Here is a way to see this using only
[SAC compact packet injectivity](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2023-L2107).
Even the distinct ordinates with $`\widehat\phi(\gamma)\ne0`$ cannot be
uniformly separated. Otherwise adjoin 0 to that set, preserving positive
separation. Take an even smooth real compact bump b of integral one.
The matrix with entries $`\widehat b(R(\gamma-\gamma'))`$ on this enlarged
set has diagonal one and off-diagonal absolute column sums uniformly
less than one for large R. Indeed on either side the kth distance is at
least k times the separation, and the transform decays quadratically.
Invert on absolutely summable sequences by a geometric series, with target
the unit vector at zero. The solution coefficients c are real and even by
symmetry. Thus

```math
 p(x)=R^{-1}b(x/R)\sum_{\gamma'} c_{\gamma'}e^{-i\gamma' x}
```

is continuous, compact, of integral one and vanishes **in transform** on
the original active set. Then $`p*\phi`$ is smooth compact with zero
packet but nonzero integral, a contradiction. By discreteness and symmetry
we can take arbitrarily close distinct positive ordinates. No simple-zero
or pair-correlation conjecture is needed.

**Why positivity matters.** If G is already a smooth seam, its transform
and that of F are holomorphic in a common open strip, so the identity
theorem suffices even for signed seams. For a general positive G we must
*derive* a strip. Continuity at zero first gives equal total masses. For
$`l\ge1`$ use the real nonnegative remainder

```math
 0\le r_l(t)=(-1)^l\left(\cos t-\sum_{j=0}^{l-1}
                  \frac{(-1)^j t^{2j}}{(2j)!}\right)
           \le \frac{t^{2l}}{(2l)!} .
```

Start with $`1-\cos t`$ and integrate twice for each step. Inductively,
using equality of earlier even moments and the real beats at q, the
integrals of $`r_l(qx)/q^{2l}`$ agree. The F integral tends to its moment
of order $`2l`$ divided by $`(2l)!`$. Fatou gives finiteness on G; now
domination gives equality. Summing the positive series for $`\cosh(ax)`$,
$`0<a<1/4`$, gives exponential integrability on G too. Use the complex
beats and the identity theorem, then Fourier uniqueness for finite
measures. The real beats alone would not distinguish a reflection.

There is a useful finite consequence. For a non-Einstein F the minimum
**required bound** on $`m_-+m_+`$ for positive reports matching the mass
and the first n comparisons of such a sequence tends to infinity. If not,
the exponential bound gives tightness; a weakly convergent subsequence
matches each beat, hence converges to F. Lower semicontinuity would give
F finite upper mass, contradicting [(T4)](propagation-tail.md#3-which-arithmetic-class-contains-the-answer).
This is a compactness argument, **not** a uniform numerical error guarantee.

## 3. How far can a finite bank be fooled?

**Proposed converse.** Fix a non-Einstein tangent and any finite Y. Keep
all reports for $`0\le y<Y`$ exactly, through arbitrary subdivisions.
Treat the remainder $`y\ge Y`$ as one bin. Fix finitely many reference
ordinates. One nonnegative smooth-seam family, additive on this algebra
of sets, can simultaneously match:

1. **Every** single ordinate and the beats of **each fixed reference with
   all ordinates**, including the zero gap;
2. both the total mass and the action on constants;
3. even any prescribed **finite** list of further real exponential
   moments $`m_b`$ with $`b<1/4`$.

The top mass is not prescribed. The substitutes for the last bin can be
arbitrarily close to the original in total variation, and agree on an
arbitrarily long initial x range. They need not be physically realizable.
This is stronger than saying finitely many numbers admit a quadrature:
there are already infinitely many frequencies here. It does **not** cover
all pairwise gaps between variable references, nor the single simultaneous
family for *all* size subdivisions in [R1](reporting-threshold.md).

**Construction.** Write P for the true last bin. It is supported to the
right of $`Y-2`$, has derivative bounds of rate 1/4 and is bounded below
by a positive multiple of $`e^{-x/4}`$ for all sufficiently large x by
(T4). Choose $`0<\eta<1/4`$ above every requested b, and B greater than
1/2 and every $`|b|`$. Let $`\Lambda`$ consist of all nonzero requested
frequencies and their negatives. It is a finite union of subsets of
translates of the ordinate set and its reflection. It has logarithmic
unit-interval counts, is discrete and stays away from zero. These
constants can depend on the references.

Use [positive Hermite interpolation, including estimate (6.4)](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L1778-L1897)
with one label, the nonzero nodes $`\Lambda`$, rates $`\eta,B`$ and a
fixed half-line far enough to the right, with room constant one. We use
simple data (one value per distinct node). **The theorem does not promise
an exact match at zero.** The following reserve argument repairs that gap.

- Construct a nonzero smooth nonnegative test Z on that half-line of
  decay B with zero data on $`\Lambda`$: add a fixed nonnegative bump to
  the positive interpolation of its negative. This is the [null-addition
  device in SAC](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2352-L2367).
  For distinct requested powers $`b_i`$ (include 0 and −1/2), use as many
  translates $`Z_j(x)=Z(x-j)`$, starting at j=0. Their moment matrix is
  $`V_{ij}=m_{b_i}(Z)e^{jb_i}`$, invertible by the Vandermonde formula.
- All $`Z_j`$ together are bounded by a constant times P. Subtract a
  small **fixed** positive multiple of each, leaving a nonnegative R.
  Split R with a smooth cutoff into a compact head and a tail beyond L,
  with transition length one. Replace the tail by a positive interpolant
  on the same fixed half-line. The input tail tends to zero in every
  rate-$`\eta`$ derivative norm. By (6.4) the output tends to zero in every
  rate-B derivative norm. Both have vanishing requested moments in the
  limit, since they are supported on a fixed right half-line.
- Now restore the reserves with their old coefficients **plus**
  $`V^{-1}`$ times the vector of original-tail minus replacement-tail
  moments. The adjustments tend to zero, so all coefficients are positive
  for sufficiently large L. This fixes every requested moment exactly and
  leaves all nonzero data unchanged. The compact head plus the interpolant
  and adjusted reserves is a smooth seam. The total variation error tends
  to zero. The fixed half-line could have started arbitrarily late.

Use this report for the terminal bin and add the actual compact profiles
on the resolved part. This also deals with an adaptively chosen finite
list of cuts and references on the transcript of the true measurements:
the same answers reproduce that path for a fixed deterministic protocol.
It gives no common replacement for all transcripts. The quantitative
positive interpolation input is what lets us control the adjustment while
matching an infinite set, not just a finite moment problem.

## 4. A numerical comparison with a model imposed

With the extra geometric model [(T5)](propagation-tail.md#4-a-pole-that-cannot-be-hidden-on-the-arithmetic-spectrum),
a single complex beat and the total mass give the real quadratic numerator
at $`(5-4iq)^2`$, its conjugate and 25. The mass is
$`\widehat\phi(0)^2 M(0)`$. Interpolate at 16 to get the residue L.
This is **not** the preceding model-free uniqueness result. Testing the
first 40 positive ordinates, the closest consecutive pair is 34 and 35.
For the window of [(A4)](arithmetic-history.md#6-reproducible-diagnostics):

| Input | Offset | Absolute gain from complex entry | Gain from total mass |
| --- | ---: | ---: | ---: |
| Native first line | 14.134725 | 1.07e20 | 1,626 |
| Beat 2 minus 1 | 6.887314 | 1.51e13 | 1,601 |
| Beat 35 minus 34 | 0.845124 | 19,197 | 1,475 |

Here all three rows use the zero-gap mass, not the opposite-leg error
unit of (T5). The last complex reading is about 0.000746 − 0.002001i
for the conformal control and 0.0000166 − 0.0000891i for the Einstein
control, giving residues 18/7 and zero. [Tests](../test_shared_clocks.py)
also use direct displacement quadrature and run a pair of phases at each
sample of the convolution on a small finite order. These gains assume the
same absolute input errors, not the same noise or implementation cost.
Ordinary low-frequency probes could use the same offsets without zeta.
This is **not** a successful finite-order recovery of the field equations.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -W error shared_clocks.py
.venv/bin/python -W error -m unittest -v test_shared_clocks
```

For adjacent questions compare [Li, *Sampling and Spectral Recovery in
Synthetic Arithmetic Cohomology*](https://doi.org/10.83249/yv3q-ng81)
(unknown spectrum from length readings) and [Liu, §5.1](https://doi.org/10.83249/mvtd-rz28)
(translated-profile sensitivity). Here the spectrum is fixed, the unknown
is a distribution of scales, and the extra input is synchronization. The
actual non-Einstein F is one perfectly consistent answer, on a genuine
smooth geometric example. A positive measure of finite mass defines all
these bounded experiments. **Nothing about agreement requires a finite
response to the unbounded weight** $`e^{x/2}`$.
