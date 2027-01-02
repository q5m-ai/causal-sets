# Does arithmetic require the Einstein condition?

**No, but it gives a sharper conditional test.** There is no need to
postulate a finite mean cost per interval volume, or even to choose a
relative interval cutoff, for the calculation below. Compose two arithmetic
readings of the **same** interval and average their profiles. At first
curvature order in each reading, the long tail of the result has one of
just three forms. Synthetic arithmetic cohomology (SAC) already has a
threshold **between** the two nonzero rates.

| Geometry at the base point | Tail at large arithmetic time x | Actual profile a smooth SAC seam? | Same mixed operator from a compactly supported profile? |
| --- | --- | --- | --- |
| Ricci not proportional to the metric | Positive constant times exp(−x/4) | No | No |
| Ricci a nonzero multiple of the metric | Positive constant times exp(−3x/4) | Yes | No |
| Ricci zero | Identically zero | Yes | Yes |

These are proposed results for the **twice-forward arithmetic composition**
(T2), not two propagation steps on the spacetime links. In all three rows
the averaged middle operator is trace class, **and some smooth SAC seam
has exactly that operator**. That last statement uses simultaneous positive
interpolation at the entire arithmetic spectrum. It is why merely asking
whether the spectral data are arithmetically admissible does not work.
A [sharp consistency threshold](reporting-threshold.md) shows how much
one more arithmetic reading must be allowed to change to preserve this
loophole across **all** interval sizes at once.

The distinction is between requiring the **specific profile produced by
the order** to stay in a class under averaging and limits, and asking if
the resulting numbers admit **some** representation in that class. Neither
the arithmetic papers nor causal transitivity require the first. So this
removes the previous *cost* assumption from a characterization, **not the
need for a physical principle**. Both smooth Ricci-flat futures in the
[wave experiment](vacuum-links.md#two-smooth-futures-of-one-past) pass
both local tests. Neither selects a future.

Written research draft, not independently reviewed or checked in Lean.
Assume the local geometric arguments in [the small-diamond calculation](local-link-response.md)
and [the history test](arithmetic-history.md), and the hypotheses of the
pinned arithmetic manuscripts where invoked. Smooth 3+1D geometry, the
link observable and its reference are inputs. This is not the BDG action,
a derivation of gravity, an RH argument or a claim of priority.

## 1. Transport and composition

Use the [unmarked constant-source response](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-spectrum.md#what-converges)
of the strict interior D of each ordered chronological pair in a small
laboratory K. Use all ordered pairs; unrelated and reversed pairs contribute
zero. Use physical volumes in the continuum, event counts on a finite
order. As in [(A3)](arithmetic-history.md#1-from-the-flat-cancellations-to-one-length),
use the flat response R, and now fix a **nonnegative**, nonzero smooth
window w supported in $`[-1,1]`$. Set

```math
 \begin{aligned}
 f_D(x)&=w(x)(R_D(e^x)-R(e^x)),\\
 u&=V_D/V_K,\qquad \tau=-\ln u,\qquad
 \widehat f(z)=\int f(x)e^{izx}\,dx .
 \end{aligned}\qquad\text{(T1)}
```

The use of arithmetic time to compare volume units is a **dictionary**,
not an identity proved by number theory. The normalized volume density on
D is $`1/u`$ times the laboratory density. Match that ratio to the motion
modulus $`e^\tau`$. The times then add under nesting, with no preferred
frame. Composition alone would also allow a constant times log volume.

Here is the precise arithmetic input. Use the rational trivial type of
[The arithmetic tensor curve II](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L178-L266)
with the marked system and admissible tensor price there. In
[Part IV, absolute kernels and transformations](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2824-L3030),
a smooth compact real profile $`p(x)=e^{-x/2}f(x)`$ gives a degree-two kernel
on the arithmetic square. Its two pure entries are the masses
$`m_{\pm1/2}(f)`$, where $`m_a(f)=\int e^{ax}f(x)\,dx`$. Its middle
operator acts by $`\widehat f(\gamma)`$ with the multiplicities of the
critical-line zeta ordinates. Smooth compact tests give trace class by
two integrations by parts and the zero count. The **absolute** mixed
space is the trace class. Having [compact graph propagation](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11807-L11841)
is stronger: in the manuscript's generated coefficients a supported class
comes from a continuous compact profile. Absolute classes in this note
use [the complete-power identification](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11639-L11672).

Use the norm-preserving motion on the middle space. Indeed moving the
source and target by times b,c translates f by $`c-b`$ and multiplies it
by $`e^{(b+c)/2}`$. Specifying relative motion $`\tau`$ and no change of
middle norm forces $`b=-\tau/2,\ c=\tau/2`$. The transported balanced
function is $`f_D(x-\tau)`$. Its middle entries just acquire phases.
[Composing kernels](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3126-L3170)
multiplies the corresponding entries, i.e. convolves the balanced profiles.
Write $`\check f(x)=f(-x)`$ for leg interchange on real balanced functions.
With the endpoint expectation **outside** the composition, form

```math
 \begin{aligned}
 F_K(x)&=\mathbb E\big[(f_D*f_D)(x-2\tau)\big],\\
 B_K(x)&=\mathbb E\big[(f_D*\check f_D)(x)\big].
 \end{aligned}\qquad\text{(T2)}
```

In the first line both copies point the same way on the **arithmetic
square**; in the second one copy is interchanged before composition.
Thus the middle entries average $`u^{-2i\gamma}\widehat f_D(\gamma)^2`$
and $`|\widehat f_D(\gamma)|^2`$, respectively. A cyclic contraction of
two identical kernels is not a squared norm. Neither operation reverses
causal time. Both are invariant under relabelling and time reversal of
the input order. The second profile always fits in $`[-2,2]`$; the first
can extend indefinitely to the right. No energy, positive cost, inverse
volume weight, spacetime direction or ordinate table is required to form
either **profile**.

### Meaning of the averaging limit

On N events use the induced interior order in each reading, set empty
interiors to zero, use $`u=|D|/N`$ otherwise, and divide the sum by
$`N(N-1)`$. All finite outputs are compact; the support of the first is
contained in $`[-2,2+2\ln N]`$, not one fixed compact set.

Take dense uniform sampling first. At fixed K the profiles converge in
probability in integrable norm, also for each fixed derivative. Indeed the
spectral probability formula bounds every fixed log derivative on the
original window, uniformly in the order. Condition on a pair and the
interior count as in [(A5)](arithmetic-history.md#2-which-mean-which-order-of-limits).
For almost every chronological pair the limiting u is strictly positive,
the shift converges and the profiles converge by (A2). Translation preserves
integrable norms; domination gives vanishing expected average error. For
the remaining continuum pair function, approximate in mean norm by a
finite-valued function and apply the disjoint-pair variance bound to each
indicator. Two derivatives also suffice for trace-norm convergence of the
middle operators. **No such argument controls the exponentially weighted
pure entries.** We are not taking a limit in the full supported category.

## 2. One zoom, without an interval cutoff

Shrink a lab of duration T about a point in a fixed unit timelike direction.
Use a buffered, causally convex normal chart without cuts or exterior
shortcuts, as in (A1). In the flat unit lab write the pair displacement
as $`v=(d,rn)`$, with n a unit spatial direction, and set

```math
 \begin{aligned}
 s&=d^2-r^2,\qquad u_0=s^2,\qquad C=\mathrm{Ric},\qquad S=\mathrm{tr}_g C,\\
 N(v)&=S s-6 C(v,v),\qquad
 \phi(x)=w(x)h(e^x),\qquad h=R+tR'-R^2 .
 \end{aligned}
```

Here N with an argument is a quadratic form, not an event count. Include
only forward timelike displacements, without renormalizing their mass
of 1/20. For each such limiting pair (A1) gives
$`720 f_D/T^2\to N(v)\phi`$. In integrable norm with all fixed derivatives,

```math
 \begin{aligned}
 (720/T^2)^2 F_{K_T}(x)&\longrightarrow
 F(x)=\mathbb E\big[N(v)^2(\phi*\phi)(x+4\ln s)\big],\\
 (720/T^2)^2 B_{K_T}(x)&\longrightarrow
 B(x)=\mathbb E[N(v)^2](\phi*\check\phi)(x).
 \end{aligned}\qquad\text{(T3)}
```

The common normalization extracts the first variation on each leg. It
scales neither leg by a power of the *inner* volume. For both finiteness
and support tests it makes no difference to use $`1/V_{K_T}`$ in place
of $`(720/T^2)^2`$ since their ratio tends to a positive constant.

**Uniform bound needed here.** We do not apply the unbounded-boost version
of (A1). In lab units take normal coordinates at each lower endpoint in a
smooth lab frame. The metric differs from flat by $`O(T^2)`$ in every
fixed smooth norm on buffered boxes, uniformly over base points. Apply
[the normal-coordinate lift](ordinary-diamonds.md#3-local-extension-beyond-conformal-flatness)
with the plus axis along the displacement and factors
$`d+r, d-r, \sqrt{d^2-r^2}`$ in these coordinates. The lifted unit-diamond
metric **still** differs from flat by $`O(T^2)`$: the Taylor divisions for
the plus-plus and mixed components there use at most two more derivatives
of the original perturbation, and the Gauss vanishings are exact. The
initial-ray argument there supplies coverage. Now the [smooth-test
residual and strip bounds](local-link-response.md#3-why-the-scalar-variation-exists)
on the lifted fixed lab give $`R_D-R=O(T^2)`$ on the window. In detail,
the residual on the flat solution is bounded in mean square norm by a
constant times the perturbation size; apply the bounded inverse and use
the same size bound for the volume and domain error on the smooth solution.
A small complex neighborhood gives the derivative bounds. Only the **bound**
is uniform, not the Ricci expansion over boosts. Translation preserves
these integrable norms. Pull endpoints into the fixed buffered lab, extend
by zero outside and apply dominated convergence; boundaries and exactly
null separations have measure zero. This proves (T3) subject to those
local geometric estimates. No simultaneous finite-N zoom rate is claimed.

## 3. Which arithmetic class contains the answer?

[SAC I, profiles and seams](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1893-L1944)
requires the balanced function and all derivatives to decay at **some
rate strictly greater than 1/2** for a smooth seam. Test the actual
thickness $`e^{-x/2}F(x)`$. This threshold is from the arithmetic paper,
not fitted to the examples.

Let $`g_N(s)\,ds`$ denote the flat pair measure weighted by $`N(v)^2`$.
From [(A7)–(A8)](arithmetic-history.md#3-zoom-first-a-conditional-einstein-equation)
its value at zero is

```math
 L=\frac9{56}\,\mathbb E_n C(k,k)^2,\qquad k=(1,n).
```

Indeed the pair density in d,s after sky averaging is
$`48\sqrt{d^2-s}(1-2d+s)^2`$ on $`\sqrt s\lt d\lt(1+s)/2`$; at zero
multiply by $`36d^4 C(k,k)^2`$ and integrate. It gives a bounded continuous
$`g_N`$ at zero. If L vanishes, testing n and −n shows the time-space
block vanishes and the spatial quadratic form is constant on the sphere.
Thus $`C=\lambda g`$, and then $`N(v)=10\lambda s`$ exactly. The unweighted
pair density tends to one, so now $`g_N(s)\sim100\lambda^2s^2`$ if
$`\lambda\ne0`$.

The displacement $`y=-4\ln s`$ has weighted density
$`e^{-y/4}g_N(e^{-y/4})/4`$ on the positive half-line. Convolve with
$`\phi*\phi`$ as in (T3). For the two nonzero cases the result is

```math
 \begin{aligned}
 F(x)&\sim \tfrac14 J\,m_a(\phi)^2 e^{-ax},\\
 (a,J)&=(1/4,L)\quad\text{or}\quad (3/4,100\lambda^2),
 \end{aligned}\qquad\text{(T4)}
```

respectively. Derivatives have the same rate by differentiating the
compact factor. Neither leading coefficient can disappear with our
nonnegative window. To check the sign, put $`b=\pi t`$. Then

```math
 -\frac{b^4\sinh^2 b}{3}h(t)
 =b^4+2b^2+(b^2+3/2)\cosh(2b)-3b\sinh(2b)-3/2 .
```

The terms through degree six vanish. For $`j\ge4`$ the coefficient of
$`b^{2j}`$ is $`2^{2j}(j-3)(j-1/2)/(2j)!>0`$. Hence $`h(t)\lt0`$ for
positive t. This proves the seam column of the table. On a connected
open region the contracted Bianchi identity makes the proportionality
factor independent of position: the vacuum Einstein equation with possible cosmological
constant. No linear Weyl signal occurs in (A1), so vacuum waves survive.

**Comparison with the old postulate.** By positivity of $`\phi*\phi`$
the upper pure mass of the actual F is exactly

```math
 m_{1/2}(F)=m_{1/2}(\phi)^2\,\mathbb E[N(v)^2/s^2].
```

This recovers the previous unsigned integrability test, up to a constant,
from composition and the arithmetic half weight. The phase cancels instead
in B and its masses are always finite. Smoothness of the actual F is not
a consequence of bounded middle operators. Equivalence to the earlier
criterion is not an independent explanation of its physical necessity.

### Two distinctions which use the arithmetic inputs

1. **Another smooth seam always exists.** Even the slow tail has every
   derivative bounded with exponential rate 1/8. Use [SAC I, positive
   interpolation](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2275-L2312)
   at the trivial level, input F, rates 1/8 and 1, and a half-line with
   room constant one. It gives a nonnegative balanced function of rate
   one having **all the same packet entries**, not just the same energy.
   It need not give the original masses, volume transport or causal
   responses. In particular the original infinite upper mass cannot be
   preserved by a smooth seam. This is a replacement, not an addition to
   the observed profile. [Even simultaneous nonnegative replacements](reporting-threshold.md#3-why-every-strictly-larger-allowance-works)
   respecting subdivisions exist, with a sharp bound on the allowed
   growth of the lower mass.
2. **No compact replacement exists unless Ricci is zero.** This holds
   even for a signed replacement and even if we forget both masses.
   A transform calculation proves it below. With Part IV it means the
   absolute mixed operator cannot come from *any* compactly propagated
   class of the specified kind. For Ricci flat the zero profile works.
   This is a statement about the full operator, not a scalar trace.

## 4. A pole that cannot be hidden on the arithmetic spectrum

Write $`M(z)=\mathbb E[N(v)^2s^z]`$, initially for $`\Re z>-1`$.
With $`a=d-r, b=d+r`$, the ordered pair measure becomes
$`12(b-a)^2(1-a)^2(1-b)^2\,da\,db`$ on $`0\lt a\lt b\lt1`$.
Write the sky mean of $`N(v)^2`$ as $`A d^4+B_1 d^2r^2+C_1 r^4`$.
It is an even polynomial by reflection. Extend to the full square with
half weight. Integrating the monomials against $`(ab)^z`$ gives, with
$`t=(z+5)^2`$,

```math
 \begin{aligned}
 D(t)&=(t-16)(t-9)(t-4)(t-1)^2t,\\
 M(z)&=\frac{144}{D(t)}\left[A(t^2-13t+27)
                 +3B_1(2t-7)+75C_1\right],\\
 \widehat F(q)&=\widehat\phi(q)^2 M(-4iq),\qquad
 \widehat B(q)=|\widehat\phi(q)|^2 M(0)\quad(q\text{ real}).
 \end{aligned}\qquad\text{(T5)}
```

For example for the three monomials integrate
$`6(b-a)^2(1-a)^2(1-b)^2`$ times the respective monomial, replacing
$`a^i b^j`$ after expansion by $`1/((z+i+1)(z+j+1))`$.
The pole at −1 has residue $`(A+B_1+C_1)/224=L`$ if nonzero. In the
Einstein case $`M(z)=14400\lambda^2/((t-4)(t-1)^2 t)`$ with first pole
at −3, residue $`100\lambda^2`$. These are poles of a **continued
transform**, not divergent integrals being used as ordinary values.

Suppose a continuous compact balanced G has the same middle operator as F.
By the trivial-type harmonic realization their transforms agree at every
ordinate. Clear the full polynomial denominator of (T5). The difference
is the transform of a compact distribution: apply constant-coefficient
differential operators to G and to $`\phi*\phi`$. It vanishes at every
ordinate. Convolve the distribution with smooth compact approximate
identities. Their products in frequency still vanish there; the
[SAC compact packet bound](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2023-L2107)
makes each smoothed function zero. Thus the distribution is zero. This
forces equality of the **continued** transforms, impossible for entire
$`\widehat G`$ since $`\widehat\phi(-ia)=m_a(\phi)\ne0`$ at the first
pole in (T4). Extra compact labels cannot help: average over the label to
get a compact trivial component. This proves the last column. The compact
uniqueness step also has a classical exponential-type zero-count route;
the positive replacement with unbounded support is a different theorem.

### One complex line and one real line in the tangent model

At any positive q with nonzero reference transform, (T5) gives the real
quadratic numerator at three distinct arguments: $`25`$ from B,
$`(5-4iq)^2`$ from F, and its conjugate. Interpolate at 16 and divide by
$`8D'(16)`$ to recover L. This does **not** need a zero of zeta; it can
use one if only the arithmetic packet is supplied. Nor does it identify
a general Ricci tensor. It uses the geometric model for the profile,
whereas interpolation in §3 shows that unmodelled profiles can have the
very same lines. It is an extremely unstable inversion in the numerical
example below.

## 5. What is and is not forced

- The arithmetic norm on the middle space, the trace ideal and the
  natural motion law **allow** the non-Einstein case. All finite catalogs
  obey the supported-class rule. In the limit the forward mixed entries
  still converge absolutely, but the concrete seam can be lost. Even
  requiring every admissible spectral reading to come from a smooth seam
  does not repair the implication, by §3. [SAC rank ultralimits](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1553-L1609)
  start with bounded lengths; they do not manufacture that bound.
- The two compositions use exactly the same transport. The reversed-leg
  profile is compact for **every** metric. A single lab can carry both
  readings, but requiring closure for the forward *profile*, or for all
  profiles including that one, adds a rule. Replacing log volume by
  $`c\tau`$ for positive c divides both nonzero rates by c. At c below
  1/2 both pass the seam test; at c at least 3/2 neither nonzero row
  passes. No arithmetic identity supplied the volume dictionary.
- The zoom in (T3) is a weak limit before testing arithmetic decay; it
  does not require the finite-lab continuum answer to be a smooth seam.
  Interchanging these operations can still exclude waves, as shown in
  [the light-cone checks](arithmetic-gluing.md). Conversely taking every
  microscopic cost *before* dense sampling fails [even for flat space](uncut-cost.md).
  The new test avoids this divergence by transporting phases, not by
  proving an exchange of the previous limits.

## 6. Checks

[Code](../propagation_tail.py) and [tests](../test_propagation_tail.py).
Use the window in [(A4)'s numerical check](arithmetic-history.md#6-reproducible-diagnostics).
Compare the actual local conformal example $`\Omega=1+z^2`$ at its
origin, $`C=\mathrm{diag}(-6,2,2,2)`$, against $`C=g`$. Their values of
$`M(0)`$ are 289/175 and 1/21. The conformal residue is 18/7. This smooth
non-Einstein metric is a counterexample, not a formal choice of an
unrealizable tensor.

Direct quadrature integrates on $`ab=e^{-y/4}`$ in the square above using
$`-\ln a`$, then convolves twice with the windowed tangent. No poles or
fitted frequencies are used. The table shows $`\ln(F(x)/F(x+4))/4`$.

| x | Conformal | Einstein |
| ---: | ---: | ---: |
| 12 | .332423 | .601889 |
| 24 | .259472 | .733624 |
| 48 | .250024 | .749892 |
| 96 | .250000 | .750000 |
| Limit | 1/4 | 3/4 |

Depths 48 and 80 agree at displayed precision. At 96 the profiles scaled
by their predicted exponentials are .00707352190 and .281941729, versus
.00707352189 and .281941732 from (T4). At the first positive ordinate
the computed conformal forward entry is about
$`(1.980-0.760i)10^{-16}`$ and the reversed entry $`1.1414\times10^{-7}`$.
The forward absolute error gain in the residue inversion is about
$`1.07\times10^{20}`$. Even a tiny absolute error can overwhelm the
answer. These are **continuum checks**, not a recovered frequency or a
field-equation measurement in a finite sprinkling. Tests include direct
sky quadrature with complex polynomial integration weights, small-order
composition, reversal and relabelling.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python -W error propagation_tail.py
.venv/bin/python -W error -m unittest -v test_propagation_tail
```
