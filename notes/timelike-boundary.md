# Timelike BDG action: a perimeter law and an isolated-wall correction

**Written arguments for [#26](https://github.com/q5m-ai/causal-sets/issues/26),
not independent review or new Lean theorems.** All dimensions here are
integers $`d\ge2`$. In Minkowski space the embedded calculation works for
every bounded set of finite perimeter. The isolated calculation below is for
rectangular boxes with all spatial sides at least the duration, and for the
corresponding slab per unit transverse volume. It does **not** settle isolated
curved walls, arbitrary holes or the full timelike conjecture.

The geometric idea is to measure the first-order loss of overlap under each
translation. One cannot just insert this first variation into the position
integral: the signed cone kernel is not absolutely integrable there. Instead
we first pass to a bounded Fourier multiplier. For isolated walls a second
calculation is necessary **inside** the kernel, before passing to the limit.

## 1. Observable and statements

Use the [minimal-layer normalization](dimension-kernels.md#2-actual-action-coefficients-and-finite-density-expectation)
$`a=a_d,\beta=\beta_d,c=c_d,K=K_d,m=\lfloor d/2\rfloor+1`$. Put
$`\varepsilon=\rho^{-1/d}`$. In both regimes the scaled deterministic mean is

```math
 \varepsilon\mathcal A_\rho(M)=\frac1\varepsilon\left[a|M|-
 \beta\varepsilon^{-d}\int_{M^2}\mathbf1_{p\preceq q}
 K(\varepsilon^{-d}V(p,q))\,dp\,dq\right].
```

The order is the closed ambient order. Embedded V is the volume of the full
ambient interval; isolated V is the volume of its intersection with M. Removing
the endpoints does not affect volume. The expectation identifications are
separate, in §7. Compare Dowker–Liu–Lloyd-Jones (DLL),
[§§2.4–2.5 and (12)](https://arxiv.org/html/2501.00139v2#S2.E12),
[the slab and (38)](https://arxiv.org/html/2501.00139v2#S4.E38) and
[the simulations](https://arxiv.org/html/2501.00139v2#S5).

**Embedded theorem.** Let M be bounded Borel, with Euclidean distributional
perimeter measure $`dP=|D\mathbf1_M|`$ finite, and Euclidean outward polar
normal $`n=(n_0,n_x)`$ so $`D\mathbf1_M=-n\,dP`$. Then

```math
\begin{aligned}
 \lim_{\rho\to\infty}\varepsilon\mathcal A^{\mathrm{emb}}_\rho(M)
 &= b_d\int\sqrt{(|n_x|^2-n_0^2)_+}\,dP,\\
 b_d&=\frac{\beta\pi^{(d-3)/2}\Gamma(1+1/d)\Gamma(m+1-(d+1)/2)}
 {2d\,m!\,c^{1+1/d}}.
\end{aligned}
```

At a smooth boundary, the cofactor formula for the restricted Minkowski
metric gives precisely this multiple of Euclidean surface measure on timelike
pieces, zero on spacelike and null pieces. The integral uses the essential
boundary, insensitive to null-volume modifications. For a piecewise smooth
boundary with edges of zero perimeter measure it is the timelike area,
including all components. For a Euclidean 3-ball of radius R the belt gives
$`\pi^2 R^2/\sqrt2`$, not the whole sphere area. This is a leading-order
statement only: zero here does not imply a finite unscaled limit.

**Isolated box theorem.** For
$`M=(0,T)\times\prod_{i=1}^{d-1}(0,L_i)`$, $`0\lt T\le\min_i L_i`$,

```math
 \lim_{\rho\to\infty}\varepsilon\mathcal A^{\mathrm{iso}}_\rho(M)
 =b_d^{\mathrm{iso}}\,2T\sum_{i=1}^{d-1}\prod_{j\ne i} L_j,
 \qquad b_d^{\mathrm{iso}}>b_d .
```

The coefficient is the positive integral in §6. The results also apply to
Poincaré images by change of variables, and to the infinite slab in DLL §4
**per unit transverse volume**, as specified below. No infinite Poisson sum
is used. The two coefficients are not assumed universal on other classes.

## 2. The embedded multiplier really is bounded

Use $`\widehat u(k)=\int e^{-ik\cdot x}u(x)\,dx`$ with the ordinary Euclidean
pairing. Let $`F=F_d`$ be the **spatially integrated** unit-density causal
slice. We use its [proved tails, Mellin transform and signed moments](dimension-kernels.md#4-a-dimension-dependent-reduced-kernel-and-its-normalization):
F has absolute moments through order three, $`\beta\int F=a`$ and
$`\int tF(t)\,dt=0`$. For $`\Re z\ge0`$ set

```math
 L(z)=\int_0^\infty e^{-zt} F(t)\,dt,
 \quad Q(z)=a-\beta L(z),
 \quad |Q(z)|\le C\min(|z|^2,1).
```

The bound follows by Taylor subtraction with integral remainder on the right
half-plane, and absolute slice integrability. It is **not** a bound obtained
by integrating the absolute value of the original spacetime kernel.

The time Laplace and spatial Fourier transform of
$`\mathbf1_{t\ge|x|}K(c(t^2-|x|^2)^{d/2})`$ equals
$`L(\sqrt{z^2+|k_x|^2})`$ for $`\Re z>0`$, using the root of positive real
part. To prove it first take real positive z and spatial frequency $`i b e_1`$,
$`|b|\lt z`$. A real boost reduces the exponent to a time Laplace exponent,
with unit volume Jacobian. The absolutely damped integral and the formula
are holomorphic for complex b in $`|\Re b|\lt z`$; there $`z^2-b^2`$ avoids
the negative real axis and zero. Continue to imaginary b, rotate spatially,
then continue in z for fixed real frequency. This uses no undamped spacetime
Fubini or division by the light-cone symbol.

Damp the time lag by a positive exponential, apply Plancherel to the resulting
integrable convolution kernel, and remove damping. The physical pair integral
is on a bounded set. On the Fourier side L is uniformly bounded up to the
imaginary axis, and $`|\widehat{\mathbf1_M}|^2`$ is integrable. Taking the
real part gives exactly

```math
\begin{aligned}
 \varepsilon\mathcal A^{\mathrm{emb}}_\rho&=\int B(k)\,d\nu_\varepsilon(k),\\
 B(k)&=\Re Q\!\left(\sqrt{|k_x|^2-k_0^2+i0\,k_0}\right),\\
 \int f\,d\nu_\varepsilon&=\frac1{(2\pi)^d\varepsilon}
 \int f(\varepsilon k)|\widehat{\mathbf1_M}(k)|^2\,dk .
\end{aligned}
```

The root is real nonnegative on the spacelike side and imaginary of sign
$`k_0`$ on the timelike side. B is continuous, even, and bounded by
$`C\min(|k|^2,1)`$. There is no extra factor two: the convolution used the
future cone once, not both time orders.

## 3. From translation loss to timelike area

For each fixed Euclidean vector z, Plancherel for the translation difference
and the indicator identity $`|u-v|^2=|u-v|`$ for binary values give

```math
 \int (1-\cos(k\cdot z))\,d\nu_\varepsilon(k)
 =\frac{|M\,\triangle\,(M+\varepsilon z)|}{2\varepsilon}
 \longrightarrow \frac12\int |n\cdot z|\,dP.
```

Indeed the translation quotient in $`L^1`$ is at most the total variation
of the directional derivative, by mollifying and integrating along the
segment. The reverse liminf follows by testing the distributional limit
against smooth functions of absolute value at most one. The right side
therefore also bounds the left side at every scale.

The corresponding limiting measure off zero is

```math
 \int f\,d\nu=\frac1{2\pi}\int dP(y)
 \int_{\mathbb R} f(rn(y))\,\frac{dr}{r^2} .
```

This follows from $`\int_{\mathbb R}(1-\cos(ra))\,dr/r^2=\pi|a|`$.
For detail, invert any even smooth test compactly supported off zero, using
its zero value at the origin to write it as a superposition of cosine
increments. The Fourier weight is rapidly decreasing, and the preceding
bound is linear in z. This proves vague convergence (odd tests vanish;
positive smooth majorants bound compact masses). To pass to B, average the
increment bound over centered Gaussian z with covariance $`R^{-2}I`$:

```math
 \int\min(1,|k|^2/R^2)\,d\nu_\varepsilon\le C P(\mathbb R^d)/R .
```

Thus the high tail at R costs $`O(1/R)`$ and the low tail at radius r costs
$`O(r)`$ against B, uniformly. The same holds for the limiting measure. This
is the step that controls nearly null displacements without requiring a
higher derivative of the covariogram.

On a time-normal ray, the radial integral of B against $`dr/r^2`$ is zero:
use the cosine identity, absolute first slice moment and $`\int tF=0`$.
Null normals give zero pointwise. On a space-normal ray substitute
$`r\sqrt{|n_x|^2-n_0^2}`$ for r. The coefficient is

```math
 \frac1\pi\int_0^\infty Q(r)\frac{dr}{r^2}
 =-\frac\beta\pi\int_0^\infty t\log(t)F(t)\,dt=b_d.
```

Integrate by parts first; the boundary terms vanish by the Q bounds.
In $`Q'(r)`$ subtract $`e^{-r}`$ from $`e^{-rt}`$ against $`tF(t)`$.
The absolute inner integral with measure $`dr/r`$ is then $`|\log t|`$.
The final evaluation differentiates the slice Mellin formula at exponent 2,
where the reciprocal Gamma factor has derivative $`-1/2`$. Duplication and
$`c=\pi^{(d-1)/2}/[2^{d-1}d\Gamma((d+1)/2)]`$ reduce the value to DLL (38):

```math
 b_d=\frac{(2\sqrt\pi\,d\,\Gamma((d+1)/2))^{-1/d}}
 {\Gamma(1/2+1/d)}\begin{cases}1&d\text{ odd},\\ \pi/2&d\text{ even}.\end{cases}
```

This proves the embedded result without extending the finite time triangle.

## 4. What isolation changes at a rectangular wall

Compare the **actual** isolated and embedded pair integrals; the point cancels.
For each set S of spatial walls let $`V_S`$ be the full interval clipped by
those half-spaces only. Expand by Boolean differences, with the density
argument temporarily suppressed:

```math
 K(V_{\mathrm{all}})-K(V_{\varnothing})=
 \sum_{S\ne\varnothing}\Delta_S K,
 \qquad \Delta_S K=\sum_{U\subseteq S}(-1)^{|S|-|U|}K(V_U).
```

There is no time clipping between two actual endpoints. A difference
vanishes unless the full diamond crosses every selected wall. A diamond of
time lag t has spatial extent at most t in each axis: the whole diamond
lies within distance $`t/2`$ of its spatial midpoint (use the two endpoint
balls and the triangle inequality). Thus it cannot cross opposite walls
since $`t\le T\le L_i`$. When it crosses a wall, both endpoint distances to
that wall are already less than T. In those axes the opposite endpoint
constraints can be omitted, **only in that difference**.

For k selected walls with distinct axes use inward distances as coordinates.
Let $`p=d-1-k`$ and let z denote the relative displacement in the p remaining
spatial directions. Their common translation contributes exactly
$`\prod_{j\notin S}(L_j-|z_j|)`$, with j indexing the unselected axes.
A boost tangent to all selected walls removes z, leaving time lag
$`s=\sqrt{t^2-|z|^2}`$ without changing the wall distances or physical
volumes. Use scaled endpoint distances $`sX,sY`$. In the unit-lag frame write
$`a'=Y-X`$, $`\tau=\sqrt{1-|a'|^2}`$, $`v_U`$ for the clipped unit-lag
volume and $`v_0=c\tau^d`$ for the full one. The active domain is

```math
 \mathcal D_k=\{X,Y\ge0,\quad |a'|\lt1,\quad
 X_i+Y_i\lt\sqrt{(a'_i)^2+\tau^2}\quad(1\le i\le k)\}.
```

Indeed a further boost tangent to wall i alone reduces the diamond to normal
motion of duration $`\sqrt{(a'_i)^2+\tau^2}`$; its minimum normal coordinate
is half the difference of the two sides of the displayed wall inequality.
Define

```math
 B_k(s)=s^{2k}\int_{\mathcal D_k}
 \sum_{U\subseteq S}(-1)^{k-|U|}K(s^d v_U)\,dX\,dY .
```

Expand the translation product, selecting l factors of $`-|z_j|`$. In the
pair difference rescale all relative lengths and wall distances by epsilon.
Up to the remaining side lengths and the sign $`(-1)^l`$, each contribution
to the **scaled** action is exactly

```math
\begin{aligned}
 &-\beta\varepsilon^{k+l-1}\int_0^{T/\varepsilon}
 (T-\varepsilon t) F_{kl}(t)\,dt,\\
 F_{kl}(t)&=\int_{|z|\lt t}\left(\prod_{j=1}^l|z_j|\right)
 B_k(\sqrt{t^2-|z|^2})\,dz .
\end{aligned}
```

For p zero take $`F_{k0}=B_k`$. The power counts one lag, p tangent
differences, **two** sets of k distances, l powers and the pair normalization
$`\varepsilon^{-d-1}`$. No face or edge has yet been discarded.

## 5. Why simultaneous walls and cap errors do not enter the coefficient

First, $`2^{-k}v_0\le v_U\le v_0`$: coordinate reflections into the positive
orthant can only decrease distances to either endpoint and have multiplicity
at most $`2^k`$. For small $`\tau`$ choose i with $`|a'_i|`$ bounded below.
The fraction lost to that single wall is at most $`C\tau^d`$. In fact put
$`b=\sqrt{(a'_i)^2+\tau^2}`$ and make the single-wall boost above, reversing
endpoint order by time reflection if necessary. From the nearer endpoint
use null coordinates along the normal, with ranges $`b-|a'_i|,b+|a'_i|`$.
Divide each by its range to get $`U,V\in[0,1]`$. On the excluded part the
long-coordinate fraction V is at most $`(b-|a'_i|)/(b+|a'_i|)=O(\tau^2)`$.
The normalized density after transverse ball integration is proportional to
$`\min(UV,(1-U)(1-V))^{(d-2)/2}`$, proving the bound also in 2D.

Pair the terms of the Boolean difference with and without i. The same lost
volume bounds their change even in the presence of other clips. The kernel
derivative and the orthant lower bound therefore give
$`|\Delta_S K|\le C\tau^d e^{-c'(s\tau)^d}`$ for some positive $`c'`$,
absorbing polynomial factors. At fixed displacement the ranges of the nearer
endpoint distances have widths at most $`\tau/2`$, and at most $`C\tau^2`$
in axis i. The radial displacement measure near the unit sphere is bounded
by $`C\tau\,d\tau`$ times angular measure. Consequently

```math
 |B_k(s)|\le C\begin{cases}s^{2k}&s\le1,\\ s^{-p-4}&s\ge1 .\end{cases}
```

Indeed the large-s bound integrates $`s^{2k}\tau^{d+k+2}e^{-c'(s\tau)^d}`$;
away from the sphere there is exponential decay. This bound holds for the
integral of the **absolute difference**, not necessarily the individual
terms.

For p positive, polar integration gives, with a finite angular constant,

```math
 F_{kl}(t)=C_{pl}\int_0^t s(t^2-s^2)^{(p+l-2)/2} B_k(s)\,ds.
```

Let $`N=\max(0,1+\lfloor(p-k)/2\rfloor)`$. Every moment
$`\int_0^\infty s^{1+2j}B_k(s)\,ds`$ with $`0\le j\lt N`$ vanishes. The
absolute-difference estimate permits Fubini in this order. At each fixed X,Y
the individual scales are positive and the Mellin zero has index
$`k+1+j\le m`$. This is not separate absolute integration over the singular
angular ends of each unclipped term.

Expand the radial power at zero in $`s^2/t^2`$ through N terms on
$`s\le t/2`$, subtracting the zero moments on the full half-line. The next
absolute moment exists since $`2N\le p+1`$. The upper half (including the
integrable square-root singularity when $`p+l=1`$) and polynomial tails
cost $`O(t^{l-4})`$. The lower remainder costs $`O(t^{p+l-2-2N})`$.
Hence $`F_{kl}(t)=O(t^{k+l-3})`$ at infinity, also valid directly for p=0;
at zero local integrability follows from the small-s bound. All terms with
$`k+l\ge2`$ vanish after scaling, at worst $`O(\varepsilon\log(1/\varepsilon))`$.
The sole surviving term per wall has $`k=1,l=0`$, is absolutely integrable
in t **after** spatial integration and has limit multiplier
$`-\beta T\int_0^\infty F_{10}(t)\,dt`$. This controls the actual finite
time cap; dropping it before cancellation would not be justified.

## 6. Evaluation of the wall term

For one wall let $`v_1`$ be the actual clipped volume. With $`p=d-2`$,
$`x=(d+z)/2`$, the Mellin transform of the integrated slice is

```math
\begin{aligned}
 \widehat F_{10}(z)&=\frac{\pi^{p/2}\Gamma(2-x)}{\Gamma(1-z/2)}
 \frac{\Gamma((d+z)/d)}{d}\prod_{i=1}^m(1-x/i)\,I(z),\\
 I(z)&=\int_{\mathcal D_1}\left(v_1^{-(d+z)/d}-v_0^{-(d+z)/d}\right)dX\,dY .
\end{aligned}
```

For p positive start at $`-d\lt\Re z\lt2-p`$: exchange the radial integrals
absolutely, giving the beta factor times the Mellin transform of $`B_1`$ at
$`p+z`$. For p zero the Gamma ratio is one and the same expression follows
directly. The scale difference is absolutely integrable in the needed strip
by §5; equivalently near zero proper time the integrand of I is bounded
on compact substrips by $`C\tau^{-\Re z}`$ against $`O(\tau^3)d\tau`$.
Use
$`\Gamma(2-x)\prod(1-x/i)=(1-x)\Gamma(m+1-x)/m!`$.
Both sides are now holomorphic for $`-d\lt\Re z\lt2`$ by the slice estimates
and this cancellation. Evaluate at 1; in particular a zero times a pole
in odd dimensions must **not** be replaced by zero. The resulting formula is

```math
 \frac{b_d^{\mathrm{iso}}}{b_d}=1+(d-1)\int_{\mathcal D_1}
 (1-(X-Y)^2)^{-(d+1)/2}\left[(v_1/v_0)^{-1-1/d}-1\right]dX\,dY.
```

The integrand is positive on the interior. This proves strict excess after
all cancellations; pointwise monotonicity of the original signed kernel would
be false. For direct computation set $`a'=|X-Y|`$, $`h=2\min(X,Y)/(1-a')`$.
Both labels together give measure $`(1-a')\,da'\,dh`$ on the unit square.
In the null coordinates of §5 the lost set is
$`V\lt(1-a')(U-h)/(1+a')`$. Integrate the displayed ball density, splitting
at $`U+V=1`$. Its full integral is $`\mathrm B(d/2,d/2)/(d/2)`$.
[`timelike_boundary.py`](../timelike_boundary.py) evaluates this ratio and
the remaining square integral. In 2D the loss is simply
$`(1-a')(1-h)^2/[2(1+a')]`$. Integrating first in h and then setting
$`u=\sqrt{(1-a')/(1+a')}`$ reduces the **ratio** to
$`\int_0^1(1-u^2/2)^{-1/2}du=\pi/(2\sqrt2)`$, so
$`b_2^{\mathrm{iso}}=\pi^{3/2}/8`$.

| Dimension | Embedded | Isolated box (quadrature) |
| --- | ---: | ---: |
| 2 | 0.62665707 | 0.69604100 |
| 3 | 0.40285237 | 0.47252567 |
| 4 | 0.61519217 | 0.74702072 |
| 5 | 0.37738602 | 0.46962418 |
| 6 | 0.57048118 | 0.72318991 |

DLL (13) quotes 0.6959 for the isolated 2D value without an error estimate.
The [regressions](../test_timelike_boundary.py) check the clipping fraction
against direct spacetime volumes, and integrate the signed 3D slab difference
with the actual finite time cap, independently of the Mellin step. At duration
1000 in density-one units the increment per wall area is about 0.06967290
versus 0.06967329 from the limit. The **cube** discrepancy is tested in §8.

## 7. Infinite transverse slab and original-law expectation

At every fixed density the scaled box expression is separately affine in
each spatial width in the stated range. This follows from §4 for the difference,
and directly from $`\prod(L_i-|z_i|)`$ for the embedded term (the point is
multilinear as well). The coefficient of the product of all widths **except**
$`L_1`$, leaving $`L_1`$ fixed, is the slab expression per unit transverse
volume: it retains exactly terms with no transverse wall and replaces the
transverse translation factors by one. Equivalently integrate the source
transverse coordinate over one unit cell and retain all partners in the
infinite slab. Since coefficient extraction is a finite difference at fixed
widths, it commutes with the proved limits. The slab answer is $`2T`$ times
the respective coefficient. There is no interchange of two unbounded limits.

Finally use a Poisson sprinkling of intensity $`\rho`$ on a finite bounding
box containing all required intervals for the embedded regime, or on M for
the isolated one. For the slab unit-cell observable only a finite buffer is
needed since no time lag exceeds T. Count points in M and ordered distinct
pairs with both endpoints in M (source in the cell for the slab), counting
intermediate points in the specified regime. These Borel counts have finite
moments by the Poisson count bound. The one-point mean is density times the
source volume. By reduced two-point Mecke the expected layer with j interior
points is the integral over the indicated ordered causal pairs of
$`\rho^2 e^{-\rho V}(\rho V)^j/j!`$. Endpoints and the diagonal are null for
these volume integrals. The finite signed sum with the original factorials
and normalization therefore gives exactly the deterministic action, not
an assumed flat interval law in the isolated case. All conclusions transfer
to means only, not to individual orders.

**Gluing consequence.** Cut a box along one spatial coordinate, leaving both
pieces in the proved width range. In either regime the scaled mean defect
(whole minus parts) tends to **minus twice the appropriate coefficient times
the timelike cut area**. The exterior areas add; each piece acquires one
new wall. In the embedded regime keep the same ambient sprinkling; in the
isolated regime restrict to each piece and count its own intervals. Unlike
[the spacelike diamond cut](diamond-gluing.md), this is not an order-ideal
partition: isolated same-side layers can change as well. This conclusion
concerns the leading divergence, not the constant term of a spacelike cut.

## 8. Why the 3D cube fit needs a finite-density comparison

DLL §5.2 reports **0.428 ± 0.008** from a two-power fit, not consistent with
0.47253 if interpreted as the asymptotic coefficient. What would the same
powers give on the four densities in [Fig. 9](https://arxiv.org/html/2501.00139v2#S5.F9)
using the predicted finite means rather than the limit?

For the Poisson model, DLL (16)–(17) at thinning fraction p is the conditional
mean of the original action at effective density $`p\rho`$ after independent
retention. A point survives with probability p; a pair needs both endpoints
and the interior count is binomial. Multiplying by the effective normalization
gives exactly the point and pair powers $`p^{2/d},p^{1+2/d}`$ in (16).
Poisson thinning therefore identifies **means**, not fluctuations, at finite
density. This argument does not apply to conditioning the original cardinality
to be fixed instead of Poisson.

[`timelike_cube.py`](../timelike_cube.py) integrates the **unscaled** unit
cube mean, including the four edges where two spatial walls meet:

1. The angular integral of the translated spatial square at radius r is
   $`2\pi-8r+2r^2`$ for $`r\le1`$. This gives the embedded column with the point.
2. For each single clip, integrate the remaining tangential translation and
   time factor first. At fixed s, substitute $`|z|=\sqrt{t^2-s^2}`$. The two
   signs and normal Jacobian give the weight
   $`2s^3[\mathrm{arcosh}(1/s)-\sqrt{1-s^2}-(1-s)^2/2]`$ multiplying the
   unit-lag wall difference. The last term is absent in the infinite slab.
3. For each double clip use §4 with k=2 and no tangential displacement. The
   exact remaining lag weight is $`t^4(1-t)`$. Add back the common loss before
   applying K: for positive unit-lag spatial endpoints X,Y this overlap is
   the integral of $`[1-|X+w|-|Y+w|]_+`$ over the positive quadrant in w.
   In polar coordinates the outer radius solves a quadratic: with midpoint
   m and difference a, the ellipse is
   $`|w+m|^2-(a\cdot(w+m))^2\le(1-|a|^2)/4`$. The code integrates the
   radial distance primitives and both displacement sign classes. Omitting
   this common loss does not give the physical clipped volume.

| Effective density | Embedded | Single differences | Double differences | Isolated total |
| ---: | ---: | ---: | ---: | ---: |
| 100 | 6.1835 | 0.6194 | 0.0323 | 6.8351 |
| 200 | 8.1395 | 0.9202 | 0.0179 | 9.0776 |
| 400 | 10.5944 | 1.3057 | 0.0045 | 11.9045 |
| 800 | 13.6832 | 1.8045 | −0.0067 | 15.4810 |

An unweighted least-squares fit to powers one-third and minus one-third,
dividing the first coefficient by four, gives **0.43224**. This is close
to DLL's fit even though the limiting formula gives **0.47253**. Thus a fit
over this range can substantially underestimate the coefficient *without any
sampling noise*. These are new deterministic quadratures, not the paper's
raw data, a replication of its sampling procedure, or a proof of the size of
its statistical errors. The last digits are refinement checks, not enclosures.

```sh
.venv/bin/python timelike_boundary.py
.venv/bin/python timelike_cube.py
.venv/bin/python -m unittest -v test_timelike_boundary
```

No assertion of novelty, peer review, general isolated universality, a
subleading corner formula or resolution of [Conjecture 1′](general-contract.md)
follows from these results.
