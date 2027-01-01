# The same action, different next events

**Research draft.** In a flat four-dimensional diamond, we find many ways
to change the past of the **next** event without changing the gravitational
score of the resulting order. They are not just renamings. More surprisingly,
we can arrange the legal decisions in triples so that the two opposite
settings tie for the lowest score and **every partial switch costs more**.

In 12 ordinary samples of 32,768 events, the smallest certificate had 44
such triples. That one certifies at least **17,592,186,044,416** different
unlabelled extensions tied at the bottom of the tested family. We never
enumerated that many orders. Section 2 gives a short, checkable certificate.

**Limits.** This is a minimum over an explicitly selected set of births,
not all possible births. Each adds one event to the *same* finite causal
set. They are legal as orders, not necessarily placements of one point in
the same continuum geometry. We do not assume that nature minimizes an
action. No Lean, independent review or claim of priority.

## 1. A decision that cannot be changed one switch at a time

Use the [original integer BDG bracket and birth formula](causal-forks.md#1-separation-versus-a-common-successor).
Fix a past ideal J in a finite order C. The next event y has past J plus
any subset of some chosen elements minimal outside J. A triple of such
options gives eight choices. An earlier element x is active if its number
$`h_x`$ of successors in J is at most three. It sees a switch if it
precedes the option. Turning on s of the switches x sees changes its
contribution by $`w(h_x+s)-w(h_x)`$, with $`w=(-1,9,-16,8)`$ followed by
zeros. Each switch also adds a link into y worth −1.

For example, suppose a layer-2 root sees all three and four additional
active elements of layers 0, 0, 1 and 3 see only A. No other active element
sees any of them. Subtract the birth cost with all three off:

| A | B | C | Change in integer bracket |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | **0** |
| 1 | 0 | 0 | 10 |
| 0 | 1 | 0 | 23 |
| 1 | 1 | 0 | 1 |
| 0 | 0 | 1 | 23 |
| 1 | 0 | 1 | 1 |
| 0 | 1 | 1 | 14 |
| 1 | 1 | 1 | **0** |

Indeed the single changes are 23 for each switch plus
$`10+10-25-8=-13`$ for A. Each pair contributes an additional −32 and the
triple an additional 40. The normalization $`4/\sqrt{6\rho}`$ at fixed
density is common and positive. No choice of phase or residue was used.

More generally allow any triple with **exactly two complementary minima**.
We only combine triples with disjoint sets of active ancestors, so their
changes add **exactly**, even if they share older inactive ancestors. They
need not satisfy the more restrictive clean-root rule of the [three-way
interaction test](causal-forks.md#2-an-irreducible-interaction-and-two-coprime-tests).
For m such triples, with all other options off, the $`8^m`$ settings give
exactly $`2^m`$ minimizing choices. Each has a strict one- and two-switch
barrier within this family, since a partial flip of any triple raises its
cost. The switches compare alternative pasts for one birth; they are not
an evolution that revises already established links.

A counting argument alone would say much less. An integer with only
polynomially many values on exponentially many inputs must repeat, but
not necessarily at the minimum or between isolated alternatives.

## 2. Proving that the extensions are distinct without labels

For a finite order let $`d(v)`$ be its number of predecessors. For each
integer k, count the related pairs whose **lower** endpoint has k
predecessors:

```math
 H_k(C)=\sum_{v:\ d(v)=k}|\mathrm{Fut}_C(v)|,\qquad
 H_k(C+y)-H_k(C)=|\{v\prec y:d(v)=k\}|. \qquad\text{(B1)}
```

Old predecessor counts do not change, and y contributes no outgoing pair.
No marking of the new event is needed to compute the left-hand histogram.
When we exchange complementary minima, the vector of changes **modulo two**
is the sum of the three unit vectors indexed by the three old predecessor
counts. It does not matter which switches are going up or down. Form one
such column per triple. Rank r over the two-element field certifies at least
$`2^r`$ distinct histograms and hence that many nonisomorphic orders. Hold
any redundant triples at one minimum if desired. The parity is only a
certificate: the tied action values agree as **integers**.

## 3. How many independent ties are present?

Let $`D(C)`$ be the maximum certified rank above over all J and packings.
The definition uses only the unlabelled order. For N independent uniform
physical volume samples in a flat 3+1D diamond we propose, with probability
tending to one,

```math
 cN^{3/4}\le D(C)\le C_0 N^{3/4},\qquad c>0. \qquad\text{(B2)}
```

**Packing.** The antichain upper bound and independent-box method are as
in [the clean triple proof](causal-forks.md#4-why-ordinary-four-dimensional-orders-contain-many-such-choices).
Use tips at time ±1. Take boxes along the waist in a fixed spatial annulus
of radii 0.10 to 0.20, with spacing at least 13 in unit-intensity coordinates.
Use J below time zero. Retain the guards of that proof at time −1 and
radius 2. For clarity, the contents replacing the rest of a successful
box are below. Coordinates are local in the same rescaled units. Each row
means one point in a small open ball about each listed position.

| Time | Spatial locations |
| ---: | --- |
| −0.10 | Origin and $`(0.18,s,0)`$ for $`s=-0.06,-0.02,0.02,0.06`$ |
| −0.04 | $`(0,0,\pm0.05)`$, $`(0.235,0.02,0)`$ and $`(0.235,0.06,s)`$ for $`s=-0.005,0,0.005`$ |
| +0.04 | Equilateral triangle of radius 0.08 in the first two coordinates, A on the positive first axis |

Distances give exactly the five active contributions in §1: among the four
extra parents the last two have one and three successors in J respectively.
None at −0.04 precedes a switch. The [fixture test](../test_birth_choices.py)
checks strict margins for every pair of centers. Require no other events in
the box. The guards exclude interference by earlier active ancestors even
for these new positions: a predecessor at time $`-u\le-5`$ has radius at
most $`u+0.2`$ as before. The same binomial tail and conditioning argument
therefore gives a positive constant times $`N^{3/4}`$ disjoint triples with
high probability. The constant from this proof could be extremely small.
These boxes are existence witnesses, **not** how the trials in §5 are made.

**Eliminating collisions.** We still need independence in (B1). Return to
unscaled coordinates. All switches above lie in a fixed slightly larger
annulus away from radius zero, in a time slab of thickness $`O(N^{-1/4})`$.
Between boxes the spatial separation is at least $`c_1N^{-1/4}`$. We show
that among *all* sampled pairs satisfying these restrictions there are
only $`o(N^{3/4})`$ equal-predecessor-count collisions in probability.
We do not condition the estimate on success of any boxes.

Given two such unrelated points x and z, each of the other $`N-2`$ samples
contributes 0 or ±1 independently to the difference of their counts. Its
mean is $`p(x)-p(z)`$, where the flat interval volume formula gives

```math
 p(t,X)=\frac{((1+t)^2-|X|^2)^2}{16}.
```

On the annulus the radial derivative is bounded away from zero in modulus.
If the absolute mean exceeds $`K\sqrt{\log N/N}`$, Hoeffding makes a tie
probability at most $`N^{-4}`$ for fixed sufficiently large K. Otherwise,
for fixed x, second time and second direction, the allowable radial range
is $`O(\sqrt{\log N/N})`$.

Even there the tie probability is $`O(N^{-3/8})`$. In fact the probability
$`\alpha`$ of a nonzero contribution is at least a constant times the
spatial separation. Slice the two past cones between times −0.25 and −0.20.
Their balls are unclipped and have volumes bounded below. Integrate spatial
position minus the second center against the difference of the two ball
indicators: the result is the first volume times the center displacement.
The integrand on the symmetric difference is uniformly bounded. Integrate
in time. Also $`1-\alpha`$ is bounded below, e.g. by the volume fraction
well above both points. The squared characteristic function modulus for
one contribution is at most $`1-2\alpha(1-\alpha)(1-\cos t)`$ by expanding
the square. Fourier inversion on $`[-\pi,\pi]`$ therefore bounds every atom
of the sum by $`O((N\alpha)^{-1/2})`$, as required. Comparable pairs have
strictly different counts and need not be included.

Allowing both slab thicknesses, the expected number of collisions is at most

```math
 O\left(N^2 N^{-1/2}\sqrt{\frac{\log N}{N}}N^{-3/8}+N^{-2}\right)
 =O(N^{5/8}\sqrt{\log N}).
```

By Markov, discard boxes involved in inter-box ties at negligible cost.
The remaining columns have disjoint supports and each is nonzero (three
entries before parity reduction). This proves (B2). Even restricting to
exactly half the triples on, rounded down, leaves exponentially many
extensions of C with the **same number of predecessors of y**. For the
identical motifs in this proof they also have identical counts in **each
of the original four BDG layers**: changes to these counts come solely from
the displayed active pattern and the optional links. We make no such claim
for larger intervals, which can involve inactive ancestors.

## 4. Which pair-based rules can encode the minimizing histories?

Split the decisions into three columns as in [the pair-index model](causal-forks.md#3-allow-hidden-pair-indices).
Each term contracts three local tables over three hidden pair indices;
R is the largest log base two of the product of the three dimensions,
L the number of terms. Group a certified set of m independent triples.
Within each triple flip local bit conventions to call one minimizing pattern
000 and the other 111. No mixing of columns is needed. The **indicator of
all minimizing births** is then exactly

```math
 Y=\sum_{i=1}^{2^m}e_i\otimes e_i\otimes e_i.
```

This agreement is derived from the action, unlike the separately hypothesized
[common label law for smooth vacuum patches](vacuum-continuations.md#4-which-laws-can-coordinate-the-separated-patches).
The restriction to minimizing births would itself be a physical postulate.

**Ordinary approximation has a simpler proof.** The cosine estimate in
(F4), also used in (V3), follows here without recent mathematics. Each
term has a leg with product of incident dimensions at most $`2^{2R/3}`$
by the geometric mean. Its output on that leg lies in a subspace of at
most this dimension. Group these subspaces by chosen leg and orthogonally
project onto their spans. The sum X of the terms lies in the range of
the commuting projection
$`I-(I-P_1)(I-P_2)(I-P_3)`$, with each projection acting on its own leg.
This projection is bounded above by their sum. On the unit common diagonal
the individual squared projection norms are ranks divided by $`2^m`$.
Cauchy–Schwarz yields squared cosine at most $`L2^{2R/3-m}`$. This also
works after separate unitary changes. The use of the ATG correlation
theorem there is valid but not essential.

**The simultaneous arithmetic test.** Can an algebraic rule beat the budget
by counting histories only up to a modulus, while also tolerating small
numerical errors? This is where we use the stronger
[ATG planar two-error theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L307)
as an external research input. Allow the *contracted* table X to have
entries in $`2^{-b}\mathbb Z`$ and write

```math
 Y=X+G+E,\qquad G\in 2^q\mathbb Z\ \text{entrywise},\quad
 \epsilon=\frac{\lVert E\rVert_F}{2^{m/2}},\quad
 s=\log_2(1+3\epsilon)+\frac{b}{b+q}.
```

Here $`b\ge0,q\ge1`$ are integers. The norm of G is unrestricted. This
permits, for example, comparing the multiplicity of each history modulo
$`2^m`$ with a dyadic table using $`o(m)`$ fractional bits and total squared
residual $`o(2^m)`$. It is **not** just low average error over all $`8^m`$
settings: an all-zero predictor would pass that much weaker test. These
are errors on counts, not uncertainty in the physical metric.

For $`s\lt1`$ the finite theorem gives

```math
 R+\frac32\log_2 L\ \ge\ \frac32 m-
 \frac{3ms+(3/2)\log_2 3}{1-s}. \qquad\text{(B3)}
```

Use the unit equilateral auxiliary placement: the target functional is
$`3m/2`$, diameter one, half-perimeter $`3/2`$, number of entries
$`2^{3m}`$. The left side bounds the approximant functional by the local
restriction and direct-sum rules. The elementary projection above cannot
simply drop G, which can have arbitrary size and rank. For subexponentially
many terms, $`b/q\to0`$ and vanishing relative norm error, (B3) still costs
at least $`3m/2-o(m)`$. The progression-free construction in the companion
note attains the leading rate with one term, even exactly. This is about
representing a joint support table, **not** about how hard it is for a
central computer to compare three strings.

## 5. Unmodified flat samples

[Search](../birth_choices.py) and [checks](../test_birth_choices.py):

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python birth_choices.py --trials 12
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_birth_choices
```

Use a new seed series, the waist cut and untuned volume draws. Enumerate
candidate triples sharing an active ancestor, try low-degree roots first,
keep complementary strict minima greedily without sharing active ancestors,
then certify (B1) by binary elimination. Row order can break search ties;
the maximum in (B2) is invariant. No geometric witness positions are used.

| Events | Orders | Greedy triples, total | Certified rank per order: min / max |
| ---: | ---: | ---: | ---: |
| 512 | 12 | 20 | 1 / 3 |
| 2,048 | 12 | 71 | 4 / 8 |
| 8,192 | 12 | 190 | 12 / 20 |
| 32,768 | 12 | 580 | 44 / 57 |

The certificate retained every packed triple in these runs. In the first
512-event example three triples give 512 settings. The regression evaluates
them all, checks exactly eight minima, then independently recounts the
whole action and checks eight distinct histograms. Larger counts rely on
the disjointness and rank proof. These are lower bounds from selected
subfamilies; neither a measurement of entropy nor evidence that spacetime
evolves by minimizing this score.
