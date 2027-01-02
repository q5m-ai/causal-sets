# How far can the clock change along a light ray?

**Proposed sharp bound.** Assume the [candidate arithmetic balance law
(B7)](arithmetic-balance.md#4-stationarity-and-a-test-that-fails).
Consider a light ray that stays on the causal boundary: no timelike curve
beats it between the outer endpoints. Along its **middle third in affine
parameter**, the [thinning ratio I](thinning-clock.md) cannot change by a
factor larger than **1.051965**. This is a statement about an ideal
continuum measurement in the model, not an observed limit on matter,
a restriction on frequency shifts of photons or a clock accuracy claim.

The geometric theorem works without arithmetic, for any canonically
normalized scalar and the corresponding positive coupling. The arithmetic
calculation supplies the proposed observable, sign and normalization.
The sign matters: an oppositely coupled scalar can defocus instead.

## 1. Four points and a bound independent of expansion

Take an achronal future null geodesic segment in smooth 3+1 dimensions
and normalize its affine parameter u to run from 0 to 1. Choose inner
positions $`0\lt a\lt b\lt1`$. Use $`\psi=\ln I`$, with the prime below
meaning differentiation along the segment. Only
$`\mathrm{Ric}(k,k)\ge K(\psi')^2`$ is needed, $`k=d/du`$, $`K>0`$.
For example an extra source satisfying the null energy condition is
allowed. Put $`R=b(1-a)/(a(1-b))`$, the indicated affine cross ratio.
Then the proposed bound is on **total variation**, not only net change:

```math
 \left|\ln\frac{I(b)}{I(a)}\right|
 \le\int_a^b|\psi'|\,du
 \le\sqrt{2/K}\,\mathrm{arcosh}\sqrt R .
 \qquad\text{(N1)}
```

For the middle third $`R=4`$. For the middle half $`R=9`$ and the limiting
factor is about 1.07016. Neither bound applies to the entire ray up to its
outer endpoints. Affine fractions are not generally fractions of an
observer's coordinate time. A complete achronal null line has constant
clock, by sending both outside endpoints away from a fixed inner segment.

**Context.** Compare [Herderschee and Wall, §2, (5)–(12)](https://arxiv.org/abs/2510.01554).
They bound field excursion using the ratio of expansions with same-sign
endpoints. Here there are no expansion data, no choice of surrounding
congruence and no sign restriction on its expansion. We use the classical
null index form; compare [Fewster and Kontou, §2.2, (19)–(20)](https://arxiv.org/abs/1907.13604),
translating conventions and fixing both endpoints. No priority claim.

### The test function

For any real $`f\in H^1_0(0,1)`$ the two parallel orthonormal screen
directions with displacement f give, on adding their index forms,

```math
 K\int_0^1 f^2(\psi')^2\,du
 \le\int_0^1 f^2\mathrm{Ric}(k,k)\,du
 \le 2\int_0^1 (f')^2\,du .
 \qquad\text{(N2)}
```

Indeed an achronal null segment has no interior conjugate points. Apply
fixed-end nonnegativity on slightly shorter segments to compact tests,
then use density; a conjugate pair at the outer ends is allowed. Thus by
Cauchy–Schwarz it suffices to find a positive test with
$`\int_0^1(f')^2\int_a^b f^{-2}=(\mathrm{arcosh}\sqrt R)^2`$.

Put $`t(u)=\ln(u/(1-u))`$, $`w=t-(t(a)+t(b))/2`$, $`l=\ln(R)/2`$,
$`c=e^{-l}`$ and $`h=\sqrt{1-c^2}/2`$. The inner range is $`[-l,l]`$.
Write $`f=\sqrt{u(1-u)}\,g(w)`$. Substitution and one integration by
parts give

```math
 \int_0^1(f')^2du=\int_{\mathbb R}(g'^2+g^2/4)dw,\qquad
 J=\int_a^b f^{-2}du=\int_{-l}^l g^{-2}dw .
```

Here g prime is a w derivative. Choose the positive square root of
$`g^2=1-c\cosh w`$ inside. Outside continue it by
$`g(l)e^{-(|w|-l)/2}`$. The first derivative matches since
$`c\sinh l=1-c\cosh l`$. Thus f is linear in the two outer ranges and
vanishes at 0 and 1. Direct differentiation gives

```math
 -g''+g/4=h^2 g^{-3}\,1_{|w|\le l},\qquad
 -f''=h^2 f^{-3}\,1_{[a,b]} .
```

In particular $`\int(f')^2=h^2 J`$. Substituting $`z=\tanh(w/2)`$
in J gives

```math
 hJ=2\,\mathrm{artanh}\sqrt{(1-c)/(1+c)}
    =\mathrm{arcosh}(1/c).
```

This proves (N1), including the constants. No optimization hypothesis
is needed; the examples below prove optimality.

### Where the allowance goes

There is an exact nonnegative remainder. Put $`V=\int_a^b |\psi'|`$,
$`W=\mathrm{Ric}(k,k)-K(\psi')^2`$ and let E be the sum of the two
index forms in (N2), i.e. twice the Dirichlet integral minus the Ricci
integral. Then

```math
 \begin{aligned}
 2(hJ)^2-KV^2={}&J E+J\int_0^1 f^2 W\,du
   + KJ\int_{[0,1]\setminus[a,b]} f^2(\psi')^2\,du\\
 &+KJ\int_a^b \big(f|\psi'|-V/(Jf)\big)^2\,du .
 \end{aligned}\qquad\text{(N3)}
```

This is obtained by expanding the last square. At saturation both
individual index forms vanish. Polarizing each zero against arbitrary
endpoint-fixed screen variations in the nonnegative form shows that both
fields must be Jacobi fields. Thus the tidal matrix on the screen must be
scalar, with no trace-free part, wherever f is positive. Equality also
requires the field speed to vanish outside and to be proportional to
$`f^{-2}`$ inside. It has jumps, so for strict inner points and a smooth
field the bound is a **supremum**, not a maximum. Near equality (N3)
controls the indicated weighted errors, not the pointwise Weyl tensor.

## 2. Sharpness within the coupled theory

Use a plane wave with two transverse coordinates Y:

```math
 ds^2=-2\,du\,dv+|dY|^2-\kappa(u)|Y|^2du^2,\qquad
 \kappa=\tfrac K2 (\psi')^2 .
```

Every smooth scalar depending on u alone solves the wave equation here.
The only Ricci entry is $`\mathrm{Ric}_{uu}=2\kappa`$, so (B7) holds.
Start with the piecewise profile
$`\psi'=\sqrt{2/K}\,h f^{-2}1_{[a,b]}`$. It attains (N1) formally and
$`f''+\kappa f=0`$ with f positive on the interior. For compact tests y,
integration by parts gives

```math
 \int_0^1 (|y'|^2-\kappa |y|^2)du
       =\int_0^1 f^2 |(y/f)'|^2du\ge0 .
```

Nonnegativity extends to zero boundary values by density. Smooth the
**speed** from below by multiplying by smooth cutoffs supported inside
$`(a,b)`$ and tending pointwise to one there. The potentials decrease
relative to the extremal one, so the inequality persists. The axis
$`Y=v=0`$ is achronal from 0 to 1: integrating the timelike inequality
would require positive v increment for any transverse return, by exactly
this quadratic form. The excursions approach (N1) by domination. Translate
$`\psi`$ by a constant to keep $`e^\psi`$ strictly between zero and 2/3;
(S1) then gives a smooth occupancy law on the whole segment. Local labs
suffice for the clock measurements. No claim about the volume of an
arbitrary large plane-wave diamond is needed.

Conversely increasing the piecewise speed by any fixed factor greater
than one makes the quadratic form on f negative. Sufficiently narrow
smooth tapers preserve that strict inequality. Following the resulting
transverse path and adding a small positive constant to its required v
slope to make the net change zero gives a timelike shortcut. This tests
promptness, **not** the creation of an event horizon or singularity.

A variable clock on the very same *flat* background can violate (N1)
without any shortcut: take $`\psi=-2+.3u`$ over the unit ray. Its change
on the middle third is .1. This is a legitimate local (S1) law and even
a free wave, but is not a stationary metric of (B3). Agreement between
all the measurements does not enforce the proposed backreaction.

## 3. Can one phrase the bound in terms of order and volume?

Here is a continuum prescription in a buffered causally convex normal
lab containing the four points and small extensions. It presupposes a
regular geometry and a chosen ray; it does not find exact null pairs in
a finite sprinkling. Let $`\tau`$ be the positive timelike distance.
It can be recovered up to common units in this lab by the following
chain test on its measured order. For timelike tips take the supremum
over finite chronological chains between them, all steps of interval
volume at most $`\eta`$, of the sum of $`(24V/\pi)^{1/4}`$ over steps;
then let $`\eta\downarrow0`$.

Indeed for a step of coordinate time span d in a small lab the relative
error of this proxy to proper time is $`O(d^2)`$ **uniformly**. Use the
[boosted unit-diamond volume estimate](wave-exposure.md#1-a-uniform-error-in-lab-units)
with normal coordinates at the lower tip, scaling by d and bounded
coordinate speed. The summed absolute error is bounded by a constant
times $`\eta^{1/4}\sum d^2`$, which vanishes because the sum of time
spans is fixed. Actual lengths sum to at most the distance; partition
the maximizing geodesic to approach it. This is a continuum supremum,
not an unrestricted sum of noisy volume estimates at finite density.

Call the four points P, A, B, Q. Approach P from its timelike past by
P' and Q from its timelike future by Q', each on a fixed timelike
geodesic (identifiable by equality of additive distances). First
variation of squared interval, smooth here across the null cone, gives

```math
 R=\lim\frac{\tau(P',B)^2\tau(A,Q')^2}
                 {\tau(P',A)^2\tau(B,Q')^2}.
```

For example moving P a proper time $`\delta`$ into the past with future
unit tangent U gives squared time to position u equal to
$`-2\delta u\,g(U,k_P)+O(\delta^2)`$. At Q replace u by $`1-u`$ and
use the other tangent. The endpoint calibrations cancel separately.
Thus one can state (N1) using ratios, causal boundary membership and
local layer readings. Neither affine parameters nor physical seconds
need to be supplied in that setting. This is not a finite-resolution
claim or a global construction through cut points.

## 4. Checks

[Jacobi shooting](../null_excursion.py) starts at zero with unit
slope, integrates the two transverse equations and continues linearly
outside the cuts. For the middle third, the piecewise extremal field gives
endpoint displacement below $`2\cdot10^{-14}`$ in absolute value. Factors
.99 and 1.01 give +.015218 and −.015194. For smooth tapers, use a rise
$`e^{-1/x}/(e^{-1/x}+e^{-1/(1-x)})`$ over the given fraction of the
inner width at either end. Bracket a zero of endpoint displacement
between amplitude factors .8 and 1.3:

| Taper | Factor | Integrated log change there |
| ---: | ---: | ---: |
| .1 | 1.081533 | .047940 |
| .02 | 1.015740 | .050117 |
| .005 | 1.003914 | .050524 |
| .001 | 1.000782 | .050632 |
| Piecewise limit | 1 | .050659 |

As an anisotropic control, add +1 and −1 to the two wave matrix entries
on the inner span, keeping Ricci and the scalar unchanged. At the
piecewise limiting speed the two endpoint values become +.050214 and
−.048560: one direction already focuses early. A positive endpoint alone
would not prove absence of earlier zeros. The [tests](../test_null_excursion.py)
also check displaced and short inner ranges and the largest eigenvalue
of a quadrature for the Dirichlet Green operator with kernel
$`\sqrt{\kappa(u)\kappa(v)}(\min(u,v)-uv)`$. These are continuum checks,
not observations or a simulation of a dynamical causal set.
