# What if we impose the arithmetic rule before the zoom?

[The propagation-tail test](propagation-tail.md) distinguishes the actual
arithmetic profile from its values on the arithmetic spectrum. Its local
test needs **no small-interval cutoff**, but still extracts a tangent
before testing the tail. Here are two attempts to dispense with that
choice. Both run into an obstruction from regular vacuum waves.

1. Requiring the actual forward profile to be a smooth seam in every
   small lab, for every nonnegative window, selects **constant sectional
   curvature**, not general Einstein vacuum.
2. Even allowing signed subtractions in place of the previous positive
   mean does not fix everything. On a nontrivial vacuum plane wave, the
   matched product per volume has **no** scalar distributional extension
   across the light cone respecting its isometries and changes of units,
   without extra data. This is stronger than divergence of an integral.

Draft arguments subject to the same geometric and manuscript assumptions
as the [propagation-tail calculation](propagation-tail.md) and [(A9)](arithmetic-history.md#4-remove-the-cutoff-first-the-price-of-allowing-very-thin-intervals).
Neither condition is part of the arithmetic theorems. No priority,
independent proof check, physical observation or gravitational dynamics
is claimed.

## 1. Fixed laboratory, moving arithmetic support

Keep K fixed after dense sampling. Use (T1)–(T2), in particular the actual
balanced twice-forward profile $`F_K`$, not a replacement with the same
packet. Write the ordered-pair measure locally in lower endpoint p,
exponential separation $`(d,rn)`$, $`s=d^2-r^2`$ and sky direction n as
$`b(p,d,n,s)\,dp\,dd\,dn\,ds`$. In fixed lab units
$`u=s^2 c(p,d,n,s)`$ with c bounded above and away from zero by the
[uniform lift in (A2)](local-link-response.md#2-the-continuum-operator-and-the-individual-order-limit).
Include the domain indicators in b. Its radial factor is proportional to
r; it is bounded and has a limit $`b_0`$ almost everywhere on the null
face, excluding cuts and boundary coincidences of measure zero. Use
buffered charts and finitely many direction patches. Write $`c_0`$ for
the limiting volume factor and $`f_0`$ for the limiting test on this
null segment, given by the plane wave in (A9).

Put $`s=e^{-x/4}z`$ in (T2). The argument of the convolution is now
$`4\ln z+2\ln c`$, so z stays in a fixed compact subinterval of the
positive half-line. The convolution is uniformly bounded. For fixed d
positive apply (A9) and continuity of the cone response; the axial
coordinate of the other tip in the limiting wave can be rescaled without
changing its normalized response. Equivalently use the smooth lift at
zero boost parameter in (A2): the limiting metric depends only on the
central null ray, not the timelike approach with the same leading axis.
By dominated convergence, then changing z to the convolution argument,

```math
 \lim_{x\to\infty} e^{x/4} F_K(x)
 =\frac14\int b_0 c_0^{-1/2}\,m_{1/4}(f_0)^2\,dp\,dd\,dn .
 \qquad\text{(G1)}
```

In particular there is no cancellation between disjoint positive and
negative readings on the sky in this coefficient. If null Ricci or the
trace-free null tidal form is nonzero, the short-segment calculation
in (A9) supplies an open patch with nonflat limiting second moment. The
limiting resolvent differs somewhere in the open log window by analyticity.
Choose a nonnegative bump around such a scale. On a smaller patch the
mass is nonzero and the density positive. One such window is enough to
fail the all-window test. Conversely a space form has a duration-only
response, $`f_D=O(s)`$ with all fixed scale derivatives. The same
substitution gives $`O(e^{-3x/4})`$ also for the derivatives of $`F_K`$.
This proves the proposed fixed-lab classification, with the same local
quantifiers and null-screen argument as (A9). Merely requiring consistency
of the mixed spectral data still does not impose (G1) as a law.

## 2. Could the divergent cost be subtracted covariantly?

There is another way to use [Part IV's motion rule](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3068-L3101).
Move the target alone by $`\tau=\ln(V_0/V_D)`$ for a common volume unit
$`V_0`$, instead of the symmetric motion in (T1). The middle entry becomes
$`e^{\tau/2+i\gamma\tau}\widehat f_D(\gamma)`$. Compose with the opposite
of that transported kernel. For a real profile the opposite has the
adjoint middle operator. Half the **middle trace**, divided by $`V_0`$,
is now exactly $`E(D)/V_D`$ from (A5). It is not the full intersection
number: the latter has two pure terms and the negative of the trace.
The arithmetic rule explains the inverse volume **given that choice of
legs and dictionary**. With the symmetric motion the half trace would be
just $`E(D)`$ before division by the common unit.

Allow a scalar distribution in the upper endpoint, fixed lower endpoint,
agreeing off the cone with this per-volume answer on chronological pairs
and zero on spacelike pairs. This allows arbitrary signed contact terms
on the cone, even normal derivatives. Require isometry covariance and
weight $`c^{-2}`$ under constant metric rescaling $`g\mapsto c g`$, as
for the off-cone value. The extension has no external lab, clock or unit
argument left. These are extra requirements for this proposed repair.

### An exact wave obstruction

Use [the local plane waves and Jacobi action](vacuum-links.md#2-integrate-out-the-transverse-disks)
with lower tip $`p=(a,0,0)`$ and upper coordinates $`(t,v,X)`$. Work in a
short open t range above a, with invertible Jacobi matrix. Write
$`l=v-S`$ for the slack above the minimum transverse action S. The
following local isometries fix p:

```math
 X\mapsto X+b(t),\qquad
 v\mapsto v+b'(t)\cdot X+\tfrac12 b'(t)\cdot b(t),\qquad
 b''=H b,\quad b(a)=0.
```

Substitute into the metric; the cross terms cancel. The same endpoint
term is added to S, so l stays fixed. The two initial slopes span all
transverse translations at fixed t. In coordinates $`(t,l,X)`$ an
invariant distribution must therefore be independent of X: its two
transverse derivatives vanish, using the inverse Jacobi matrix. This also
applies to any possible contact terms. There is a homothety
$`(v,X)\mapsto(c v,\sqrt c X)`$, taking $`l\mapsto c l`$ and the metric
to c times itself. Thus the remaining scalar distribution in l must be
homogeneous of degree −2.

Off the cone the answer is precisely $`A(t)l_+^{-2}`$ with
$`A(t)=E(D_{t,1})/(\pi F(a,t))`$, using the longitudinal volume factor
of (V2) and any unit-slack interval at this t. For a smooth nonzero
vacuum wave choose a with nonzero H. For sufficiently short positive
separations the second-moment change from (V4) and (A9) has nonzero
leading term of order $`(t-a)^4`$. Thus A is positive on an open interval
for any fixed nonzero window by analyticity and compact packet positivity.

But $`l_+^{-2}`$ has no such homogeneous extension. In the Laurent
expansion of $`l_+^{-2+z}`$ at zero, the residue is $`-\delta'(l)`$:
subtract the constant and linear Taylor terms of a test at zero. Hence
$`(l\partial_l+2)`$ applied to the constant term gives $`-\delta'(l)`$.
Any other extension differs locally by a finite sum of delta derivatives
with coefficients in t. On derivative j this Euler operator acts by
$`1-j`$; it cannot cancel the first derivative. Smear in t where A is
positive. This proves the obstruction even for a signed repair. A fixed
subtraction scale or preferred frame changes the problem. Nothing here
says that vacuum radiation is physically impossible.

## 3. What goes wrong when two readings are matched?

For clarity, examine just the tangent in a flat displacement chart away
from the vertex, $`s=d^2-r^2`$, with $`N(v)=S s-6C(v,v)`$ as in (T3).
Use future separation and absorb constant units and the common phase of
the lab size. A single target-motion **middle** line is proportional to

```math
 \widehat\phi(\gamma)\,N(v)\,s_+^{-1-2i\gamma}.
```

This admits homogeneous continuation: subtract the value of a transverse
test at zero and continue its constant term as $`1/z`$ for $`s_+^{-1+z}`$;
$`z=-2i\gamma`$ is never zero. The resulting bounds for compact tests
are uniform away from zero frequency, so the rapid decay of the compact
smooth packet permits summation. This does **not** define a product of
singular distributions or extend the pure entries.

Now give the two target motions additional shifts $`a/2,-a/2`$ before
matching one with the opposite of the other. The middle half trace off
the cone has the common positive normalization $`24/(\pi720^2)`$ times

```math
 K(a)N(v)^2s_+^{-2},\qquad
 K(a)=\tfrac12\sum_\gamma |\widehat\phi(\gamma)|^2 e^{i\gamma a}.
 \qquad\text{(G2)}
```

The common oscillation in s has disappeared. At a zero lag
$`K(0)=Q_*`$. The continuation of $`N^2 s_+^{-2+z}`$ has residue
$`-N^2\delta'(s)`$, using transverse test densities including their
Jacobian. Its highest normal coefficient at $`v=(1,n)`$ has magnitude
$`36 C(v,v)^2`$. The residue vanishes exactly in the Einstein case:
there $`N=10\lambda s`$. This is a statement about the pole of this
continuation, not a prohibition of arbitrary subtractions in any lab.
For example using $`(s/d^2)^z`$ instead of $`s^z`$ preserves radial
homogeneity of the finite part but introduces a chosen time coordinate.
The obstruction in §2 required the **exact** wave symmetries.

### A trace can hide the pole of a whole class

The real continuous K changes sign. It has positive value at zero and
long-run average zero because the Fourier series converges absolutely
and has no zero frequency. Its mean square is positive by grouping equal
ordinates and averaging termwise. A nonnegative K would give mean square
at most $`K(0)`$ times its mean, a contradiction. At a root the trace
pole vanishes but the **operator** multiplying the geometric singularity
has diagonal entries $`|\widehat\phi(\gamma)|^2 e^{i\gamma a}`$, with
trace norm $`2Q_*>0`$ independent of a. Equivalently its balanced compact
profile is the translate of $`\phi*\check\phi`$. [Compact propagation](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11807-L11841)
identifies a nonzero supported class, not a zero correspondence. The
additional shifts are a comparison of processing scales, not a separation
between wave arrivals or a dynamical phase.

## 4. Checks and precedents

[Code](../arithmetic_gluing.py), [tests](../test_arithmetic_gluing.py).
Polarize [(A4)](arithmetic-history.md#1-from-the-flat-cancellations-to-one-length)
between the tangent and its translate. The pole term acquires
$`\cosh(a/2)`$, the gamma integrand $`\cos(au)`$ at frequency u, and the
prime autocorrelation is averaged at $`\ln n\pm a`$. Through absolute
lag 1/4 the prime powers 8 and 9 can now also contribute. For the window
in that note:

| Log lag | 0 | .05 | .10 | .15 | .20 | .25 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Relative middle trace | 1 | .754019 | .141154 | −.531812 | −.938149 | −.891452 |

One sign change is at about .11000324 (scale ratio 1.11628). Grids
128–1024 agree to eight places. At these six arguments and the computed
root the absolute K discrepancy against a separate sum over the first 80
positive ordinates is below $`10^{-17}`$. This is quadrature agreement,
not certified accuracy or a finite-order observation.

For the conformal example of (T5) at $`d=1`$ we have $`N=24(1+s)`$.
Suppress constant factors, retaining radial weight $`\sqrt{1-s}`$. At
the first positive ordinate the continued single integral of
$`(1+s)\sqrt{1-s}\,s^{-1-2i\gamma}`$ from zero to one is approximately
$`-.00799079+.00865272i`$ by two beta functions, checked against endpoint
subtraction. For the matched integral,

```math
 \int_\epsilon^1 (1+s)^2\sqrt{1-s}\,\frac{ds}{s^2}-\frac1\epsilon
 =\tfrac32\ln(1/\epsilon)+O(1).
```

Dividing the cutoff by four changes this remainder by 2.078466 at .01
and 2.079442 at $`10^{-8}`$, approaching $`3\ln 2`$. Tests also compare
whole sampled plane-wave orders before and after the exact symmetries,
using the Jacobi endpoint action.

The distribution methods are classical. Compare [Bär, Ginoux and Pfäffle,
§1.2](https://arxiv.org/abs/0806.1036) for Riesz continuation and
[Nikolov, Stora and Todorov, §4.4](https://arxiv.org/abs/1307.6854) for
scaling residues; the transverse argument here is away from the apex,
not renormalization just at the origin. [Hollands and Wald](https://arxiv.org/abs/gr-qc/0111108)
allow logarithmic scaling in a different, locally covariant field problem.
For a different causal-set finite part compare the [indexed Maxwell-kernel
abstract](https://doi.org/10.5281/zenodo.25258038). We do not transfer a
field-theory renormalization prescription to the causal order.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python -W error arithmetic_gluing.py --zeros 80
.venv/bin/python -W error -m unittest -v test_arithmetic_gluing
```
