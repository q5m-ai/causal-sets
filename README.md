# Causal Sets

Research into how continuum spacetime geometry, gravitational action, and
possibly dynamical laws can emerge from discrete causal order.

This repository now has two deliberately separated layers:

1. **A rigorous continuum-limit proof program** whose checked base cases concern
   the four-dimensional Benincasa–Dowker–Glaser (BDG) causal-set action and
   whose strategic target is the general boundary and joint conjecture.
2. **An exploratory emergence program** collecting conceptual notes,
   visualizations, and research questions about causal growth, quantum
   histories, and automaton-like dynamics.

The first layer contains mathematical claims with explicit verification status.
The second is a research agenda, not an assertion that an automaton model or a
complete causal-set dynamics has been found.

> **Research status:** private, unpublished, and not peer reviewed. Formal
> verification checks the encoded statements; it does not establish novelty,
> physical applicability, or assumptions that have not yet been formalized.

## Why “emergence”?

A causal set begins with very little: discrete elements, causal order, and local
finiteness. A successful theory must explain how familiar continuum structures
appear at larger scales—including manifold structure, topology, Lorentzian
metric, dimension, locality, and the geometric field described as gravity in
general relativity.

The current proofs study one controlled part of that bridge. Given causal sets
obtained from increasingly dense Poisson sprinklings into specified continuum
regions, does the discrete BDG action recover the expected continuum geometric
term? This is a necessary consistency test, but it runs from a known continuum
target toward its discrete approximation. It does **not** yet derive spacetime
or gravity from unconstrained microscopic dynamics.

The longer-term question is complementary: can covariant causal growth or
rewriting rules make manifold-like causal sets and their effective physics
emerge without assuming a background lattice, global clock, or preferred
frame?

## Program 1 — BDG continuum limits

[The analytic proof draft](notes/first-attempt.md) studies the flat-space
specialization of [Conjecture 1′, equation (11)](https://arxiv.org/html/2501.00139v2#S2.E11)
in Dowker–Liu–Lloyd-Jones:

```math
 \lim_{\rho\to\infty}\mathcal A_\rho(M)
 =\int_J\coth\theta\,dA,
 \qquad
 \mathcal A_\rho=\frac{l_p^2}{\hbar}\,\mathbb E S^{(4)}_\rho.
```

In **3+1-dimensional Minkowski space**, the draft gives arguments for these
restricted classes, pending independent mathematical review:

1. **One-null-tip regions**, including a causal diamond with `T>0` cut by
   the null plane `t-z=-a`, retaining `t-z>-a`, with `0<a<T`. The limiting
   normalized mean action is `π a (2T-a)`, equal to the joint area.
2. **Spacelike graph caps with a planar future boundary**, under the stated
   regularity, strict-spacelikeness, and transversality assumptions. The limit
   is `∫∂Ω 1/|∇h| dA = ∫J coth(θ) dA`.
3. **A connected variable-angle family:** unequal-axis ellipsoidal graph caps,
   with explicit limit `2π b₁b₂b₃/a`.

The argument performs the complete future-point integral before taking the
limit. This avoids an unjustified coordinate-local approximation for nearly
null pairs, which can have small interval volume despite large coordinate
separation. The graph-cap argument then uses a signed approximate identity and
the coarea formula.

### Machine-checked boundary

[The Lean layer](formal/README.md) uses pinned Lean 4.19.0 and mathlib. It now
proves the concrete kernel normalization and tails, exact four-dimensional
admissible graph-cap and concrete null-cap action reductions, explicit ellipsoid
height-integration formulae, and the **general deterministic graph-cap boundary
limit**, alongside the original concrete limits:

```lean
theorem AdmissibleGraphCap.graphCapLimit {h : Spatial → ℝ}
    (hh : AdmissibleGraphCap h) : GraphCapLimitGoal h
```

```text
ellipsoidLimitGoal : EllipsoidLimitGoal
nullCapLimitGoal   : NullCapLimitGoal
```

The original restricted **two-face deterministic and expected-action goals**
now also have unconditional Lean proofs, without changing `AdmissibleTwoFace`,
the action, the region, or the induced-area target:

```lean
theorem twoFaceLimitGoal : TwoFaceLimitGoal
theorem twoFaceExpectedLimitGoal : TwoFaceExpectedLimitGoal
```

These cover genuinely curved future faces in the stated four-dimensional
two-graph class, not the unrestricted conjecture or individual sprinklings.

The separate [controlled conformal pilot](formal/CONFORMAL_ACTION.md) now
constructs the curved finite-volume Poisson law and proves its exact
finite-density expectation equals the independently defined restricted-volume
BDG integral. It retains the original two-face coordinate regions and flat API.
A nonconstant admissible conformal factor has independently calculated nonzero
scalar curvature; no curved continuum limit or bulk/joint coefficient is
claimed by this finite-density result.

All public theorems and definitions pass a transitive axiom audit permitting
only Lean’s standard foundations. The general graph-cap and original ellipsoid
proofs retain the whole signed kernel, including its negative tail; the null
proof derives the exact causal-interval cancellation and normalized Gaussian
concentration.

The [dimension-indexed prerequisite layer](notes/dimension-kernels.md) now also
proves the actual signed integrals, parity-dependent tails and moments, unit
reduced-kernel mass, and a fixed-regulator weighted flat local coefficient in
every integer dimension at least two. The bilocal theorem retains all future
partners and assumes neither mass nor convergence. The separate
[finite-geometry bridge](formal/DIMENSION_INTERVALS.md) now proves actual
causal-interval volumes, Lorentz and positive-dilation action transport, and
unchanged 4D coordinate/measure compatibility in the same dimension range.
The separate [dimension-indexed Poisson bridge](formal/DIMENSION_EXPECTATION.md)
now constructs the genuine finite-order action and proves its exact expectation
using actual restricted interval volume, then specializes to that flat action
under ambient causal convexity. It calibrates the dimensionless 2D action and
transports the unchanged 4D action and probability law through the proved
coordinate map. No global two-face limit or sample-wise convergence follows
from that finite-density bridge alone; independent human mathematical review
remains outstanding.
The [dimension-indexed two-face geometry package](notes/dimension-two-face-geometry.md)
now supplies a written region/stratum and intrinsic-area proof, with chart
compatibility, finite target, Lorentz/dilation transport, exact 4D identification,
and the named smooth 3D pilot. That delivery is conventional geometry plus
regressions, not a new Lean geometry theorem. The later formal packages below
now prove the pilot's deterministic/expected goals; broader dimensional goals
remain open.
The follow-on [smooth 3D formal geometry](formal/PILOT3_GEOMETRY.md)
now proves that exact pilot's whole region/strata, intrinsic canonical joint
area with Borel-overlap compatibility and finite-atlas gluing, signed collar
coarea, right-sided density regularity and spatial divergence. It retains the
actual signed causal overlap, compact perturbation tubes and existing Poisson
specialization, and includes admissible disconnected/annular controls, regular
2D endpoint counting, and exact compatibility for every original 4D C³ member.
The [compiled integration interfaces](formal/PILOT3_INTEGRATION.md) do not
supply the separate long/short analytic estimates or a new pilot action limit.

The [3D direct-origin short package](notes/dimension-three-short.md) derives
that same pilot's actual fixed-cutoff short limit conventionally, retaining
the point cancellation, fractional radial responses, future Hessian and
partition derivatives. Its derivative-controlled remainder and independent
target identification have executable regressions, **not new Lean proofs**.
The shared geometry port, long estimate and global assembly remain separate;
this short result does not close the pilot's full-action or expected goals.
The [dimensional long-null analysis](notes/dimension-long-null.md) now derives
actual signed disintegration and fixed-cutoff long cancellation in writing for
every `SmoothPilot3`, including translated contacts and exceptional directions.
Its bounded 5D/6D transfer uses a separately named C⁴ class and a proved regular
small fixed cutoff. That written delivery is not a Lean specialization or a
full pilot limit. The subsequent [actual 3D long formalization](formal/PILOT3_LONG_NULL.md)
constructs the canonical density and full signed disintegration, derives its
contact-uniform averaged jet, and proves normalized long cancellation for
every `SmoothPilot3` at every fixed positive cutoff. It keeps exact/approaching
contacts, completely closing fibres, all components and positive-height critical
points. The [actual 3D short formalization](formal/PILOT3_SHORT.md) separately
proves the direct-origin short response, derivative-controlled remainder and
intrinsic coefficient, at every sufficiently small fixed positive cutoff.

The subsequent [smooth 3D assembly and coverage audit](formal/PILOT3_LIMIT.md)
combines both actual producers at one common fixed positive cutoff, then uses
the separately proved finite-density expectation identity. `Pilot3Limit.lean`
proves the unchanged `Pilot3DeterministicGoal` and `Pilot3ExpectedGoal` for
exactly `SmoothPilot3`. Standalone regressions retain genuinely curved future
faces, interior critical points, whole disconnected/annular regions and the
unchanged 4D calibration. This is a smooth combined-budget **flat 3D** result,
not the all-dimensional C³ candidate, an independent-envelope dimensional
extension, or a curved/null/mixed theorem. #81/#24 coverage and independent
human review remain open; no rate or sample-wise convergence is implied.

The **concrete ellipsoid geometric interpretation** is also checked separately:
its joint is a smooth regular level with nonzero Euclidean gradient, its angle
lies on the strict positive branch with `coth θ = 1 / ‖∇h‖`, and its variable-angle
surface integral equals `2π (∏ bᵢ) / a`. The surface measure uses a global
sphere-to-ellipsoid parameterization with a checked tangential Jacobian. Unequal
axes give distinct weights on one connected joint; `(a,b) = (1/4, ![1,2,3])`
has weights `2` and `6` at two axis endpoints and integral `48π`.
`SphereSurface.lean` and `EllipsoidHausdorff.lean` now identify this measure
with canonical normalized Euclidean Hausdorff area, including explicit
ambient/subtype transport and absolute integrability. The same `48π` value
is checked independently in both the canonical angle and reciprocal-gradient
integrals, without changing the original ellipsoid hypotheses.

The **general graph-cap exact reduction** is now checked at every positive
density: `AdmissibleGraphCap.graphReduction` proves the unchanged
`GraphReductionGoal h` from `continuumMean`. Bounded positivity and strict
Euclidean Lipschitz control of `max 0 ∘ h` suffice for complete future slices,
causal convexity, compact domination, and vertical Fubini. The API separately
records C³ regularity near the closed positive region and a nonzero differential
only on its zero-level boundary; positive-height critical points remain allowed.
The original ellipsoids instantiate it without stronger hypotheses. A quartic
height profile also instantiates it and has a checked interior critical point.
`GraphCollar.lean` additionally proves that the Euclidean joint is compact and
measurable, and that some uniform positive-height band has no critical points.
Each point of this band has an ambient C³ regular neighborhood and a local
height-flattening chart. `GraphAngle.lean` derives the normals, strict slope
bound, and positive-branch angle identity for every admissible cap.
`GraphSurface.lean` defines a Euclidean Hausdorff surface target, proves its
finiteness and both boundary weights' absolute integrability, and equates their
integrals. `HausdorffGraph.lean` proves the local two-sided Euclidean
Hausdorff comparison of a C¹ graph with its tangent image.
`PlanarIsodiametric.lean` proves the sharp Euclidean planar isodiametric
inequality by two perpendicular Steiner symmetrizations. Together with the
existing disk-covering direction, `HausdorffPlane.lean` proves normalized planar
Hausdorff measure equals Lebesgue measure on every set, including sets of
infinite measure. `HausdorffDensity.lean` supplies closed-ball density uniqueness.
`HausdorffLinear.lean` proves exact tangent-image area on arbitrary sets, using
intrinsic orthonormal range coordinates and the Euclidean Haar determinant.
`HausdorffArea.lean` proves the variable-Jacobian scalar-graph area formula by
local distortion, local finiteness, absolute continuity, and shrinking-ball
ratios. `HausdorffAreaLocal.lean` localizes it to open C¹ domains of continuous
graphs and derives the signed integral identity. `GraphDensity.lean` defines
canonical level measures and height density, proves finiteness and absolute
integrability on a noncritical band, and identifies the zero-height value with
the boundary integral. `GraphAtlas.lean` constructs a finite controlled atlas
of a whole smaller closed collar with smooth subordinate partition weights.
`GraphChartTransport.lean` and `GraphSliceTransport.lean` prove ambient and
canonical level-measure transport with the same checked Jacobian.
`GraphAtlasRepresentation.lean` supplies both finite-sum representations on
fixed chart domains, joint continuity of the local data, and a uniform
integrable dominator. `GraphDensityRegularity.lean` uses dominated convergence
and the overlap-aware sum to prove continuity, measurability, and a uniform
bound for the canonical density on a nonnegative collar, including its
right-hand boundary value. Negative heights have zero canonical density;
two-sided continuity is not claimed. `GraphCoarea.lean` derives **global collar
coarea** with explicit absolute integrability and the signed `planeKernel`
specialization. `GraphEndpoints.lean` derives both endpoint replacements
without excluding unrelated exterior zeros. `KernelCollar.lean` reuses the
one-sided signed-rescaling work from draft PR #29. `GraphLimit.lean` combines
that analytic collar limit with coarea and density regularity on the **same
constructed collar**, and the vanishing spatial remainder from `GraphTail.lean`.
It proves the unchanged `GraphCapLimitGoal h` and identifies the limit with both
canonical boundary integrals. Coarea is used only in the noncritical collar;
no global density regularity is assumed. Independent regressions recover the
original unequal-axis ellipsoid value and retain the quartic's interior critical
point in the tail domain. No admissibility hypothesis is added.

The **separate Poisson-expectation bridge is now proved**, through merged
PRs #44, #46, and #47. The finite sprinkling probability law and the normalized
discrete BDG action are constructed independently of `continuumMean`.
`FiniteSprinkling.expectation_eq_continuumMean` identifies their exact
finite-density expectation with that unchanged deterministic integral for
measurable finite-volume causally convex regions at positive density.
`ExpectedLimits.lean` then transfers the ellipsoid, admissible graph-cap,
and null-cap limits under their original hypotheses. See the
[probability API](formal/FINITE_POISSON.md), [discrete action](formal/DISCRETE_BDG.md),
and [expectation bridge](formal/EXPECTATION_BRIDGE.md).

The null result starts from the unchanged four-dimensional `continuumMean` and
proves the exact logarithmic weight, support, endpoint, absolute integrability,
and density limit under exactly `0 < a < T`. Its expected-action version has the
same hypotheses and algebraic `nullJointArea` target. Arbitrary null boundaries
and a general induced-null-joint area interpretation remain open.

The [ambient covariance and scaling API](formal/ACTION_TRANSPORT.md) also
proves affine time-oriented Lorentz invariance of the unchanged finite-density
action, allowing translations and spatial orientation reversal. Independent
positive dilation gives the second-power action factor and fourth-power density
transformation. Both identities transfer through the existing expectation
bridge. A translated boost of the original unequal-axis ellipsoid and explicit
inverse/dilation checks serve as calibrations, not new curved-face limits.
The [spacelike joint geometry layer](formal/JOINT_GEOMETRY.md) now proves the
induced Lorentzian area and positive two-normal angle for the stated two-graph
subclass, including compact-joint finiteness, absolute integrability, chart
overlap compatibility, affine Lorentz transport, and area dilation scaling.
It recovers the unchanged planar measure and boundary integral exactly.
A boosted unequal-axis joint retains `48π`, while its ambient Euclidean
spacetime area is an explicit negative control. This is geometry, not a new
two-curved-face action-limit theorem.

These results complete the mathematical implementation of the restricted
four-dimensional program, **not** the unrestricted conjecture, a convergence
rate, variance or concentration bounds, convergence in probability, or
almost-sure convergence of individual sprinklings. The
[acceptance and gap-history audit](formal/ACCEPTANCE.md) records the checked
contracts and scope for [tracker #1](https://github.com/q5m-ai/causal-sets/issues/1).

### Strategic direction beyond the checked base cases

Closing issue #1 is the minimum milestone for Program 1, not its final research
target. The follow-on program aims to prove a precise general form of Conjecture
1′, or to replace it with a corrected theorem if its unrestricted formulation
is false. The first qualitative step is to remove the planar-future-boundary
restriction and prove covariant joint localization for two general smooth
spacelike boundary faces in four-dimensional Minkowski space. The later stages
address arbitrary dimension, curved spacetime, and null or mixed joints.

This direction prioritizes a general mechanism over accumulating more explicit
profiles. Restricted families remain valuable as checked base cases and
regressions, but they do not close the general-theorem target. The theorem's
admissible regions, regularity, boundary strata, action regime, angle
conventions, and mode of random convergence must be stated precisely before a
proof can be claimed.

See the [general-conjecture roadmap](notes/conjecture-roadmap.md), the
[general contract and scope gate](notes/general-contract.md), and
[tracking issue #24](https://github.com/q5m-ai/causal-sets/issues/24).
The scope gate separates the general curved/dimensional target from the proved
restricted cases, specifies null/mixed and steep-face pilots, and records
[source-review limitations](notes/general-contract-literature.md). It is a
research contract, not another limit theorem.
The [first two-face contract](notes/two-face-contract.md) now specifies a
restricted global two-graph class, an independent Lorentzian-area target,
nonplanar examples, and explicit geometric/asymptotic goals. The separate
[two-face geometry integration](formal/TWO_FACE_GEOMETRY.md) proves the
region/stratum contract and connects every admissible region to the exact signed
overlap and Poisson-expectation APIs. The [joint-geometry proof](formal/JOINT_GEOMETRY.md)
proves the area and planar-target goals, including intrinsic chart meaning and
transport. The separate [long-null theorem](formal/LONG_NULL_GAP.md) proves
actual-overlap regularity and signed long-pair cancellation at every fixed
positive cutoff. None of these geometric or finite-density identities alone
establishes the full two-face limit.

The [regulated tangent-wedge calculation](notes/regulated-tangent-wedge.md)
now derives the local positive-angle coefficient using a compact first-endpoint
weight and an independently specified bounded regulator. Lean checks its exact
signed action reduction, regulated limit, and scalar error estimate. The proof
notes separately explain invariant area, uniformity away from zero angle, and
exact artificial-complement subtraction with cross-patch partners retained.
This local result does not prove curved-face stability or the two-face limit.

The separate [short-displacement stability argument](notes/curved-face-stability.md)
gives a conventional proof for the unchanged two-face class at a fixed small
coordinate-displacement cutoff. It derives a local C³ overlap extension,
retains the signed logarithmic cancellations and quantifies the normalized
curved-versus-wedge error. Spatial source weights have a generally nonzero
cutoff-derivative term; it cancels only in the complete partition. This argument
awaits independent mathematical review; its full weighted error estimate is
not asserted as a Lean theorem. Lean checks the exact short/long and
source-partition identities separately.

The [two-face assembly](notes/two-face-limit.md) now also has an **end-to-end
Lean proof of both original limit goals**. Its checked route subtracts the
planar cap with the same height rather than formalizing every weighted-wedge
estimate. It derives the actual local C³ overlap difference and its two-jet,
controls the nearly-null remainder, evaluates the signed logarithmic response,
and proves the spatial divergence identity and independent target
identification. One common fixed positive cutoff combines this short limit
with the checked long-null theorem; the separately proved Poisson bridge then
transfers the result to expectations. The original class and all goal
definitions are unchanged. No shrinking-cutoff uniformity, convergence rate,
unrestricted-conjecture result, or sample-wise convergence is claimed.

### Fixed-null mixed estimates and written expected-action assembly

The [fixed-null mixed pilot](notes/null-mixed-estimates.md) derives the signed
unit joint coefficient directly for a smooth spacelike lower face beneath a
null cone. Its conventional proof gives an explicit weighted near-cone bound,
uniform tip control, and the generator-derivative term needed for source
partitions. Discarding the complement of a shrinking joint collar is a proved
localization-route obstruction, not a counterexample to the full action.
The [nonplanar sine diagnostics](results/null-mixed.md) retain all future
partners. The [written assembly for #84](notes/null-mixed-assembly.md) now
proves the complete region/stratum geometry and global induced-area limit,
then uses an exact positive-density Poisson identity to obtain the expected-action
limit. Independent finite-order and positive-layer quadrature regressions
check the normalization without defining expectation from the reduced action.
This is a written proof, not a new Lean-checked mixed-region theorem or an
independently reviewed result. Arbitrary null/mixed boundaries, curved and
dimensional extensions, and sample-wise convergence remain open.

### Independent-face enlargement

The [independent-face enlargement audit](notes/independent-face-extension.md)
derives a larger fixed 4D class in writing, with independent strict causal
bounds and the same intrinsic area/angle target. A steep capsule lies outside
even transported old presentations. Its same-height planar reference is not
causally convex and has the wrong causal overlap formula. This is a rigorous
obstruction to that comparison route, **not** a counterexample to the full
conjecture or a new enlarged-class limit. The audit records surviving local
jets, replacement long-ray margins and the bounded
[direct-origin proof task #97](https://github.com/q5m-ai/causal-sets/issues/97).
The [partial direct-origin analytic backend](notes/direct-origin-short.md) now
checks the absolute short basis responses and a conditional remainder transfer
in Lean. That backend alone is not a geometric limit theorem; #97 stays open.

The separate [Lean geometry package for #106](formal/INDEPENDENT_FACE_GEOMETRY.md)
now encodes that independent-envelope class and proves its region, strata,
positive-angle/induced-area geometry and finite-density Poisson equality.
It includes every old member and the genuinely steep symmetric capsule,
retains interior critical points, and exposes slope-independent height-atlas
and divergence prerequisites. The separate [actual class-E short proof](formal/INDEPENDENT_SHORT.md)
now derives the raw/envelope agreement, absolute overlap two-jet, measurable
derivative-controlled remainder and actual density decomposition. It proves
the short-action limit to the unchanged intrinsic target at every sufficiently
small fixed positive cutoff, including the steep and variable-angle members.
The [class-E long proof](formal/INDEPENDENT_LONG_NULL.md) supplies actual signed
long cancellation at every fixed positive cutoff. The subsequent
[#109 assembly and complete #97 acceptance map](formal/INDEPENDENT_LIMIT.md)
combine these producers at one common fixed positive cutoff and then apply
the separately proved Poisson bridge. They give unconditional deterministic
and expected-action limits for exactly class E, without changing the old
contract or using the inadmissible planar reference. The steep capsule,
variable-angle members and interior critical points are retained. This is
still a restricted flat 4D global two-graph theorem, not a general curved,
null/mixed, other-dimensional or sample-wise result; independent human review
remains outstanding under #94/#86. PR #104 owns final integration to `main`.

### Controlled curved proofs and their verification boundary

The [fixed-geometry conformal pilot](notes/curved-bulk-pilot.md) derives an
exact curved interval-volume formula and the candidate bulk response of a
second-jet model, with explicit curvature conventions and endpoint derivative
terms. It proves a conventional signed estimate for smooth interior long-null
sectors and an obstruction to dropping macroscopic nearly-null partners by
absolute bounds. The actual boundary-truncated unweighted remainder remains
open. This is analytic feasibility work for #73, with symbolic/numerical
regressions, **not** a Lean-verified curved limit or an expected-action theorem;
#93 owns the canonical curved finite-density API.

The subsequent [sharp-cutoff contact analysis](notes/curved-remainders.md)
for #74 gives the actual phase-straightened amplitudes and moving-contact
terms. On that fixed curved pilot, even the normalized **signed** long fibre
has no density-uniform integrable first-endpoint dominator. This obstructs
one order of averaging, not the complete action limit. Contacts must instead
be averaged, or explicitly subtracted and restored, before signed domination.
That partial, non-Lean delivery does not close #74 or supply its corrected
long and actual short contracts or supported bulk theorem.

The [contact-averaged long proof](notes/curved-contact-long.md) now derives
actual fixed-cutoff signed long cancellation for the original two-face class
with exactly that polynomial density, including smooth endpoint weights.
It integrates source time before seeking dominated jet control and retains
both moving-boundary contributions. This is a conventional written proof with
independent executable regressions, not a new Lean theorem or independent
human review. The raw-first-endpoint obstruction remains valid; that long-only
result does not supply the short or bulk theorem.

The [interior short/bulk proof](notes/curved-interior-short.md) now derives the
actual signed short remainder uniformly on compact interior source supports,
retaining the entire second jet, both endpoint measures and all moving-diagonal
terms. Combined with the already proved averaged long result, it gives the
supported half-curvature response with an independently calculated scalar and
the original normalization. Nonconstant endpoint fields retain their
wave-operator terms. These are written theorems with separate executable regressions,
**not new Lean proofs** or independent human review. That interior-only
package left the actual boundary-collar short term explicit.

The [boundary-collar handoff](notes/curved-boundary-collar.md) now restores the
whole bulk integral and proves the actual signed single-face estimate, using
only the original C³ face regularity. Its exact full/face/corner identity
retains both measures, all partners and the nonzero single-face joint flux;
no collar is dropped by small volume. It discharges #74's bulk/non-joint
producer obligations and handed #75 a precisely normalized actual corner
functional, leaving its weighted tangent comparison and joint limit open at
that stage. Finite partitions, cutoff compatibility and both spacetime boundary
fluxes are explicit. These are written results with separate regressions,
not new Lean proofs or independent human mathematical review.

The subsequent [curved joint-corner proof](notes/curved-joint-corner.md) supplies
that weighted comparison for the same fixed polynomial density and original
C³ two-face class. It retains the actual curved phase, both measures, moving
corner boundaries and the compensating single-face joint flux. Independent
normal/Gram geometry identifies the limit with induced curved joint area times
the positive-angle weight, including unequal-axis nonzero-curvature and
varying-angle examples. Signed errors are summable at one common fixed cutoff;
no same-chart partner restriction or shrinking-cutoff argument is used.
This is a **written theorem**, with separate symbolic/numerical checks, not a
new Lean result or independent human review. That producer leaves the complete
assembly and expectation transfer to the following package, rather than
asserting them as part of its joint-only theorem.

The [controlled curved assembly](notes/curved-assembly.md) now combines these
actual bulk/collar, joint and contact-averaged long producers at one common
fixed cutoff. It proves in writing that the complete canonical action tends
to the whole half-curvature integral plus the variable-angle induced joint
integral, for exactly the original C³ two-face class and `Omega(t)^4=1+t^2`.
It then discharges that fourth-root factor's geometric hypotheses and applies
#93's **curved** positive-density expectation identity; the flat bridge is not
reused as a curved theorem. An unequal-axis member has nonconstant positive
scalar curvature, strictly positive bulk and angle weights 2 and 6 on one
joint. All cross-chart partners, single-face fluxes and the collar complement
are retained. This is a **conventional written deterministic/expected theorem**
with separate executable regressions, not a new Lean asymptotic theorem or
independent human review. The coverage comparison leaves #81/#24/#86 open for
general metrics, dimensions and strata; no rate, shrinking-cutoff uniformity
or individual-sprinkling convergence is implied.

### A geometric test for rough joints

The [normal-tube argument](notes/normal-tube-limit.md) treats a different
class in every dimension from two up: bounded causally convex regions in
smooth conformally Minkowski spacetime, with one smooth spacelike face and
**any** achronal opposite graph. Only smooth spacelike germs on the closed
projection of the first face are required. A finite mean limit exists exactly when the area
of the thin exit strip on the smooth face has a finite linear density. That
density adds to the half-curvature bulk; at regular contacts it gives the
angle-weighted joint or null screen area. A fixed roof with accumulating
null creases has finite rim area but no finite limit. These are written
arguments with [finite checks](test_normal_tube.py), not new Lean theorems,
independent review, or a resolution for two null faces or general metrics.

### Timelike boundaries: a different scaling

The [timelike perimeter argument](notes/timelike-boundary.md) addresses
Conjecture 2 in Minkowski space. In every dimension from two up it derives
the leading mean coefficient for bounded finite-perimeter regions in the
**embedded** regime, and a strictly larger **isolated** coefficient for
rectangular boxes whose spatial widths are at least their duration. The
[3D cube diagnostic](timelike_cube.py) tests why fitting four finite densities
can underestimate the limiting coefficient. These are written arguments and
numerical checks, not new Lean proofs, independent review, or a general
isolated-wall theorem.

A [rough-boundary extension](notes/timelike-reciprocity.md) derives the
embedded response when translation loss follows a fractional power law.
It uses rank-one Langlands (Artin) reciprocity to construct connected regions
of equal volume and smooth timelike area whose leading means differ by an
explicit quadratic L-value times a geometric and kernel factor. Infinitely
many spacelike caps give these examples **infinite perimeter**. The written
argument and [numerical checks](test_timelike_reciprocity.py) do not change
the regular-wall result.

The [boundary spectrum draft](notes/boundary-spectrum.md) instead uses
shrinking shelves with **finite perimeter** in flat 2+1 dimensions. Equal
wall terms cancel. The proposed next oscillation in the difference of
embedded means vanishes at zeros of zeta or a quadratic L-function, depending
on the pattern. The recent critical-line results constrain the taper; a
separate conditional interpretation via synthetic arithmetic cohomology
links the missing modes to the earlier rough-boundary family. This is not a
universal spectrum, a statement about individual sprinklings, or a new Lean
proof. Run `.venv/bin/python boundary_spectrum.py` for the geometry-only
scan and see the [finite checks](test_boundary_spectrum.py).

[What happens without the pattern?](notes/ordinary-diamonds.md) A complementary
written argument finds a strictly rising mean and no zeros in the log-density
slope transform for flat causal diamonds. For diamonds in smooth conformally
flat patches, and locally for short diamonds in smooth metrics, it excludes a
persistent oscillation of the shelf type at any power of density. This is not
a universal no-go claim. Run `.venv/bin/python diamond_spectrum.py` for the
flat and expanding de Sitter controls and see the [tests](test_diamond_spectrum.py).

**Research direction:** Test recent mathematics for predictions about the
unchanged causal-set observable. Identify the step that needs the new result,
then check it from the geometry without feeding in the predicted answer.
Separate features of chosen boundaries from universal physical claims.

## Program 2 — dynamics and automaton-like growth

The exploratory question is whether causal-set dynamics can be represented as
an asynchronous, label-independent growth or graph-rewriting system:

```text
discrete event + causal dependencies + covariant update law
                         ↓
       histories with emergent geometry and physics
```

The Game of Life is a useful intuition for emergence from simple rules, but not
a direct model. Ordinary cellular automata assume a spatial lattice, global
clock, simultaneous updates, and fixed local neighborhood. Those assumptions
would build in structures that causal set theory is meant to explain.

A viable causal analogue would need to preserve partial order and local
finiteness, avoid physical dependence on birth labels, support Lorentzian
rather than lattice locality, and ultimately admit quantum amplitudes or a
quantum measure over histories. One possible bridge to Program 1 is to ask
whether the BDG action can weight legal histories through an amplitude such as
`exp(iS)`.

The [split-diamond gluing test](notes/diamond-gluing.md) asks what a cut must
retain to recover the BDG action of a history from its two pieces. In a round flat 4D
diamond, the intervals straddling the widest slice contribute minus its rim
area in the limit of the normalized **mean** action. The test reconstructs the
finite-order correction from crossing links; it does not define an amplitude.

[Signal twins](notes/signal-twins.md) asks what the order alone tells us
about propagation. In an ordinary flat 1+1D diamond the continuum massless
retarded response has equal-strength groups indexed by odd products. Gentle
curvature separates the pairs at rates that distinguish the two odd residue
classes modulo four. Using recent arithmetic tensor results as inputs, the
draft derives a two-error cost for composing transformations within the tied
groups and a spectral prediction for a weighted bias in their splitting.
This is **not** the BDG action, an imposed boundary pattern, or a result
about 3+1D. Run `OPENBLAS_NUM_THREADS=1 .venv/bin/python signal_twins.py --trials`
for the numerical checks, including independent fixed-count sprinklings.
Neither this draft nor the external proofs have been verified here in Lean.

[Two futures of the same past](notes/horizon-orders.md) takes a different
3+1D input: the recently reported smooth vacuum continuations across a
Cauchy horizon. Conditional on that construction, a specified pair becomes
distinguishable from the full order at fixed diamond size, yet even a
polynomial increase in event count cannot compensate for zooming in on the
crossing. The draft relates this to two arithmetic tensor costs. A separate
plane wave gives an explicit pair signal smaller than every power of the
size; it is **not** a collapse simulation. Run `.venv/bin/python horizon_orders.py`
and see the [checks](test_horizon_orders.py).

[The radar echo spectrum](notes/echo-spectrum.md) joins these questions in
one **marked** 3+1D experiment. Send and return comparisons on a clock,
with directional selection, give paired modes sensitive to signed vacuum
tides. Conditional on the cited arithmetic and branching inputs, each
arithmetic line carries the same tidal history up to a known multiplier.
The frequencies themselves do not distinguish futures. For a specified pair,
any two post-crossing times in the common interval leave a shared blind
axis; almost every triple leaves none. This is about ideal signed amplitudes,
not three individual echoes. The draft also predicts a limiting ratio of
0.22741 between two processing-cost contrasts, not a fraction of gravitational
energy. Run
`OPENBLAS_NUM_THREADS=1 .venv/bin/python echo_spectrum.py --scan` and see the
[optical and spectral checks](test_echo_spectrum.py).

[Which vacuum futures can share one discrete past?](notes/vacuum-continuations.md)
moves from detecting a future to asking whether it is admissible. In an
ideal infinite plane wave, focusing can make even one more event impossible:
there would be infinitely many old events between two events. Under the
cited collapse estimates the shrinking end instead has finite volume, so the
same sprinkled past works for all the smooth patch continuations considered.
This does not choose one. An arithmetic tensor bound constrains rules that
make separate regions share a new random choice through pairwise variables.

[What can a new event depend on?](notes/causal-forks.md) returns to the
**original discrete 4D BDG action**. With the past fixed it adds across
unrelated future pieces, but a shared successor can introduce a genuine
three-way interaction. The draft derives a sharp leading pair-index budget
for an action sign test and exhibits many simultaneous triples on ordinary
unmarked diamond orders. Legal births are not necessarily placements in
one fixed embedding. Neither draft derives physical transition probabilities.

[The same action, different next events](notes/tied-births.md) finds families
of legal births with exponentially many tied minima of the original score.
A parity check certifies that the resulting orders differ even without labels.
The minima are **restricted to the tested decisions**, not global. On the
largest samples those single births cannot be placed in the fixed embedding.
Keeping the earlier half fixed instead leaves many realizable continuations
with equal event counts and whole actions. The note separates an elementary
proof of the ordinary tensor bound from the stronger
arithmetic test allowing simultaneous numerical and divisibility errors.

[Many futures with the same action](notes/future-records.md) drops the
minimum assumption and returns to ordinary, fully populated futures. In one
fixed 128-event past, two placements of one more event give **identical
counts of intervals of every size** but different orders. Divide the past
into three parts and report only their relations to that event. Of the
eight ways to combine the reports, only the original two are possible.
The draft gives a typical-sample argument for large families like this,
plus separate bounds on recognizing consistency and sampling the joint law.
It also proposes a local transfer to regular vacuum crossings: the same old
sample can be used for a fixed finite list of branches. The tied orders are
within each metric; the argument does not select a metric.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python birth_choices.py --trials 12 --classes
OPENBLAS_NUM_THREADS=1 .venv/bin/python future_records.py --trials 12
OPENBLAS_NUM_THREADS=1 .venv/bin/python causal_forks.py --trials 12
OPENBLAS_NUM_THREADS=1 .venv/bin/python vacuum_continuations.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_birth_choices test_future_records test_causal_forks test_vacuum_continuations
```

[Can a tensor rule choose the next event?](notes/growth-selection.md)
uses a different ATG result, on scored exterior powers, to construct
consistent next-event probabilities. This needs a proposed encoding and
selection principle. The rule can favor a fork over two separate pairs
even though every interval count agrees. Simply normalizing the BDG weight
after each birth instead makes the answer depend on birth order. Neither
causality nor the tensor theorem singles out a physical law.

[How strongly must a growth law prefer the right links?](notes/growth-switches.md)
tests that candidate against ordinary 4D sampling. In each of twelve
4,096-event samples at least 2,845 binary link exchanges preserve the
incoming and outgoing BDG layer counts of **every** event, in all
combinations. Most combinations cannot fit the fixed past. The draft
argues that several model classes fail to recover the full order law even
with arbitrary terminal action weighting. It also gives a finite ATG bound
on optimizing determinant sectors and a local smooth-crossing argument.
This does not exclude coarse emergence or a quantum dynamics.

[The price of selecting ordinary flat spacetime](notes/selection-price.md)
fixes just the four observed totals. Counting all labelled orders at those
totals, in one 4,096-event example even allowing **all** events to move
leaves at most a $`2^{-589489}`$ fraction realizable anywhere in flat 4D.
For a different, link-based ATG selector, the draft gives a sharp limiting
curve for how much extra score is needed to fit the conditional sampling
law. Its transform contains zeta zeros. This arithmetic belongs to the
model, not uniquely to spacetime. The optimal score can use the desired
law; nothing here derives that law from the past.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python growth_selection.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python growth_switches.py --trials 12
OPENBLAS_NUM_THREADS=1 .venv/bin/python selection_price.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_growth_selection test_growth_switches test_selection_price
```

[The integers heard by a constant source](notes/link-spectrum.md) removes
that selector. Give each event equal weight and subtract backward from
forward propagation on the links of an ordinary 3+1D causal diamond.
The draft predicts strengths 1, 1/2, 1/3, … in the flat limit and derives
the same zeta cancellations by a different transform. With extra Gaussian
probes this sector also reproduces the full joint noise law of the tensor
model. It does not derive that model's choice of histories.

[Curvature fills the missing frequencies](notes/link-curvature.md) predicts
a nonzero first change at each fixed cancellation in a de Sitter family.
Simulations up to 32,768 events show a change in the leading peak but **do
not resolve the zeros** in the one-order frequency test. This concerns a
source-weighted wave spectrum, not the gravitational action or a physical
measurement.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python link_spectrum.py --trials 12 --large
OPENBLAS_NUM_THREADS=1 .venv/bin/python wave_response.py --sample
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_link_spectrum test_wave_response
```

[Held-out curvature measurements](notes/curvature-readout.md) distinguish
strong expansion, but overestimate its size and **fail** to confirm the
32/27 relative-mode prediction. In [a vacuum wave](notes/vacuum-links.md),
two passes over the links give a proposed flatness test for plane waves.
The finite comparison holds the old ideal, total event count and physical
volume fixed. It measures a completed order, not the future from the past.

[What a small diamond measures](notes/local-link-response.md) and
[A finite arithmetic cost for a history](notes/arithmetic-history.md)
ask the reverse question. In a smooth 4D setting, the draft proposes
that a finite local mean of a specified arithmetic length per volume is
**equivalent to vacuum Einstein with a possible cosmological constant**.
The order of limits matters: admitting arbitrarily thin intervals before
zooming would exclude vacuum waves. The cost and limits are additional
postulates. The same first curvature information occurs in ordinary volume
geometry; the arithmetic papers supply a cohomological interpretation and
a test of what extra reports can conceal. No fundamental law is inferred.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python curvature_readout.py --size 8192 --trials 24
.venv/bin/python vacuum_link_limit.py
.venv/bin/python vacuum_links.py --matched --size 8192 --trials 16
.venv/bin/python arithmetic_history.py --zeros 80
.venv/bin/python -m unittest -v test_curvature_readout test_vacuum_links test_arithmetic_history
```

[Does arithmetic require the Einstein condition?](notes/propagation-tail.md)
removes the assumed finite cost and interval cutoff from a **conditional**
calculation. Compose two arithmetic readings of each interval. In the
local limit the resulting profile decays at rate 1/4 outside Einstein
vacuum, 3/4 in Einstein vacuum with nonzero cosmological constant, and
vanishes in Ricci-flat geometry. The smooth-seam threshold in synthetic
arithmetic cohomology is 1/2. But the arithmetic theory does not require
the actual averaged profile to meet it.

- [One consistent set of reports](notes/reporting-threshold.md): even
  matching every arithmetic frequency in every size band can hide the
  difference. Preserving the action on constants closes that loophole.
- [The uncut cost](notes/uncut-cost.md) diverges even on flat samples.
  [Enforcing the rule before the zoom](notes/arithmetic-gluing.md) can
  still exclude vacuum waves. No physical law of closure is derived.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python microscopic_cost.py --trials 12
.venv/bin/python propagation_tail.py
.venv/bin/python arithmetic_gluing.py --zeros 80
.venv/bin/python -W error -m unittest -v test_microscopic_cost test_propagation_tail test_arithmetic_gluing
```

[Can synchronized measurements remove the assumption?](notes/shared-clocks.md)
Two arithmetic phases run at the **same** scale give a beat. Beats tending
to zero determine the whole positive profile, without assuming either
arithmetic mass. Yet any finite set of references, even compared with all
zeta lines, can be fooled at any fixed finite size resolution. This uses
positive interpolation with an extra moment correction. Agreement identifies
the actual signal; it does **not** force it to be a smooth seam.

- [The exposure price](notes/exposure-price.md) of a specified calibration
  has a sharp logarithmic penalty off Einstein if an interval must be
  selected before a random event. Reveal the event first, or require one
  common probe field on every overlap, and the penalty disappears.
- [One history](notes/same-history.md) supports the common readings even
  off Einstein. A finite-order calculation separates catalogue density
  from the number of calibration draws.
- [Vacuum waves and measurement budgets](notes/wave-exposure.md) gives a
  simultaneous local regime after dense sampling, and a proposed sharp
  crossover in a controlled plane wave. This is not a law selecting a
  physical continuation.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python shared_clocks.py
.venv/bin/python exposure_price.py --trials 8
.venv/bin/python wave_exposure.py
.venv/bin/python -W error -m unittest -v test_shared_clocks test_exposure_price test_link_spectrum
```

[A candidate balance law](notes/arithmetic-balance.md) asks whether a
single arithmetic length can generate *both* curvature and a source.
Compare the link response in the two endpoints' scale units. Its leading
Lorentz trace gives the Einstein–Hilbert and free scalar kinetic terms.
**Stationarity is a new postulate.** The relative sign depends on the
scale convention; this is not a derivation of matter from independent
sprinkling or an identification with the BDG action.

- [The thinning clock](notes/thinning-clock.md) varies independently of
  the metric in a clustered, unmarked order. The first three layers work
  in the proposed limit but gave unreliable finite estimates. A different
  bounded-class test detected an imposed gradient after deletion.
- [A sharp light-ray constraint](notes/null-excursion.md) limits the
  change of that ratio on the middle affine third of an achronal null
  segment to a factor of about 1.052 **in this model**. Smooth scalar
  plane waves approach the bound. Consistent but nonstationary catalogues
  can violate it.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python thinning_clock.py --trials 8
.venv/bin/python thinning_clock.py --gradient --trials 12
.venv/bin/python arithmetic_balance.py
.venv/bin/python null_excursion.py
.venv/bin/python -W error -m unittest -v test_thinning_clock test_arithmetic_balance test_null_excursion
# Optional ball enclosures; does not change the project environment.
uv run --no-project --with python-flint==0.8.0 python scripts/verify-balance.py
```

For the broader dynamics problem see:

- [Emergence and dynamics: current learnings and roadmap](notes/emergence-roadmap.md)
- [Viewing notes from the Fay Dowker / Curt Jaimungal conversation](notes/fay-dowker-interview-notes.md)
- [Discussion #12: order-invariant automata](https://github.com/q5m-ai/causal-sets/discussions/12)

## Interactive explainer

[`site/index.html`](site/index.html) is a build-free visual introduction
to:

- discrete events and causal partial order;
- manifold, topology, and metric as emergent continuum concepts;
- causal diamonds, links, light cones, and Lorentzian nonlocality;
- a toy observer represented as a causal process across alternative histories;
- canonical, path-integral, and stochastic quantization;
- the continuum-limit calculation studied in this repository.

Open it directly, or serve only the site directory:

```sh
python3 -m http.server 8000 --directory site
```

Then visit <http://localhost:8000/>. Choose [Reciprocity](site/reciprocity.html)
to compare two regions with equal volume and timelike wall area, shift their
pulses, and build the predicted gap in their scaled embedded means one prime
at a time. Serve the page over HTTP for the controls; the static example
works without JavaScript. See the [draft argument](notes/timelike-reciprocity.md)
for why these infinite-perimeter regions differ from ordinary smooth walls.

In [Spectrum](site/spectrum.html), select **Tune to dip**, move the taper
away from 3, then switch from one side to two. The browser scans translated
shelf overlaps rather than importing a table of zeros. The final panel
compares the detected frequencies with independent readings from Reciprocity.

In [Signal twins](site/twins.html), switch between 256 and 4,096 dots and
select **Sprinkle again**. The first experiment uses only the sampled order
to measure the gap. The arithmetic panels below use the continuum formulas,
not a fit to those dots. At [Radar echoes](site/twins.html#echoes), try to
find a common blind axis in three rotations of a local vacuum wave and
compare two tensor error rules. Serve over HTTP for the interactive controls.

## Evidence and claim discipline

| Label | Meaning here |
|---|---|
| **Exploratory** | A question, analogy, or proposed direction; not a result |
| **Drafted** | A written analytic argument awaiting independent review |
| **Numerically checked** | Reproducible finite-density or symbolic evidence |
| **Machine checked** | The stated Lean declaration compiles and passes the axiom audit |
| **Established** | Reserved for independently reviewed or published work |

Distinct proof programs should remain independently auditable. A deeper result
may supersede an earlier argument without erasing its provenance. Numerical
agreement and visualization never substitute for proof, and machine checking
never substitutes for validating that the formal statement matches the intended
physics.

## Repository map

- `notes/first-attempt.md` — analytic boundary-limit proof draft and scope.
- `notes/conjecture-roadmap.md` — staged route from issue #1 to the general theorem.
- [Dimension-indexed kernel prerequisites](notes/dimension-kernels.md) — action
  normalizations, checked signed integrals, parity-dependent tails/moments and
  a checked regulated weighted local coefficient; not a higher-dimensional
  two-face limit.
- [Dimension-indexed two-face geometry](notes/dimension-two-face-geometry.md) —
  written finite geometry and intrinsic targets, the `SmoothPilot3` contract,
  all-component examples and dimension/regularity obligations; no new limit.
- `notes/general-contract.md` — general coverage matrix, independent candidate
  theorem, null/mixed taxonomy, obstruction tests and downstream contracts.
- `notes/general-contract-literature.md` — checked source passages, normalization
  differences, dimensional/curvature qualifications and unresolved attribution.
- `notes/null-mixed-estimates.md`, `null_mixed.py` — fixed-null weighted estimates,
  tip/complement accounting and nonplanar diagnostics for the selected mixed class.
- `notes/null-mixed-assembly.md`, `mixed_poisson.py` — written global deterministic
  and expected-action proof for that class; independent finite-order/layer checks.
- `notes/curved-assembly.md`, `curved_assembly.py` — written controlled conformal
  4D bulk-and-joint deterministic/expected theorem and separate finite
  certificates; not a new Lean continuum-limit theorem or general curved result.
- `notes/references.md` — sources, attribution, and novelty boundaries.
- `notes/emergence-roadmap.md` — synthesis of conceptual learnings and next questions.
- `notes/fay-dowker-interview-notes.md` — provisional viewing notes and study prompts.
- `formal/` — Lean proofs, admissible graph-cap API, explicit targets, audit,
  and reproduction guide.
- `calculations.py`, `check_symbolic.py` — deterministic numerical and symbolic checks.
- `RESULTS.md` — reproducible finite-density tables.
- [Two-face diagnostics](notes/two-face-diagnostics.md) — controlled deterministic
  experiments, cancellation/refinement checks, and limitations; not a new theorem.
- `site/` — standalone interactive explainer.

## Writing mathematics on GitHub

Follow [the math authoring guide](notes/github-math.md) for Markdown files,
issues, PRs, and comments. Use fenced `math` displays and dollar/backtick inline
math; GitHub does not render all LaTeX delimiters or macros. Run
`python3 check_markdown.py` before publishing and check the browser preview,
not just the Markdown API. Repository agent instructions are in
[`AGENTS.md`](AGENTS.md).

## Reproduce the computational checks

Requires Python 3.11+ and the pinned packages in `requirements.txt`:

```sh
uv venv .venv
uv pip install --python .venv/bin/python -r requirements.txt
.venv/bin/python check_symbolic.py
.venv/bin/python check_markdown.py
.venv/bin/python -m unittest -v
.venv/bin/python reproduce.py
```

Without `uv`, create a standard virtual environment and install from
`requirements.txt`. Lean reproduction instructions and the exact checked
boundary live in [`formal/README.md`](formal/README.md).

Downloaded source articles, local environments, and build products are ignored.
No third-party article text is committed.
