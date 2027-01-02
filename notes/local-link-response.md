# What a small diamond measures in a general metric

**Proposed local calculation**, for review. This is about the normalized
link commutator, not the BDG action. It gives the input to the
[arithmetic history test](arithmetic-history.md). The surprise here is also
a limitation: to first curvature order the **whole** constant-source scalar
response sees just one combination of Ricci curvatures. The same combination
already occurs in the classical small-diamond **volume** formula.

## 1. Statement

Use signature $`-+++`$, de Sitter scalar curvature $`12H^2`$. Fix a smooth
four-dimensional Lorentzian metric, a point p, a future unit timelike U and
the open interval D from p to $`\exp_p(TU)`$. Use sufficiently small T in a
causally convex normal neighborhood with a larger normal chart and no cuts
or exterior shortcuts. Write S for scalar curvature and both curvatures at p.
Take the dense sampling limit **first**, with uniform physical volume. Use
the [source resolvent (L5)](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-spectrum.md#what-converges), with the
normalization (L1) based on actual point count, also off flat space. For
positive t the proposed formula is

```math
 \begin{aligned}
 R_D(t)&=R(t)+T^2 a(U) h(t)+o(T^2),\\
 R(t)&=\frac{3(\pi t\coth(\pi t)-1)}{(\pi t)^2},\qquad
 h=R+tR'-R^2,\\
 a(U)&=\frac{S-6\,\mathrm{Ric}(U,U)}{720}.
 \end{aligned}\qquad\text{(A1)}
```

The expansion holds with t derivatives on compact positive scale intervals,
uniformly for base points and velocities in compact subsets of the unit
timelike bundle. **Not** uniformly in unbounded boosts. The second moment
has relative variation $`T^2 a(U)`$; the fourth has $`23/10`$ times that
variation, by expansion at zero (the operators below are uniformly bounded).
For the second coefficient use $`m_2=\pi^2/15`$, $`m_4=2\pi^4/315`$ and
$`3-m_2^2/m_4=23/10`$.

In particular de Sitter gives $`a=H^2/24`$, agreeing with (C3) since
$`\kappa\sim H^2 T^2/4`$. Compare [Gibbons and Solodukhin, §2 and
(73)](https://arxiv.org/abs/hep-th/0703098) and [Khetrapal and
Surya](https://arxiv.org/abs/1212.0629):

```math
 \frac{24\,\mathrm{Vol}(D)}{\pi T^4}=1-4a(U)T^2+o(T^2).
```

This is a cross-check, not how we evaluate the spectrum. In particular no
proper-time measurement enters the finite resolvent. The agreement at this
order does **not** extend to all orders. On the [constant vacuum wave
(V4)](vacuum-links.md#4-quantitative-checks) the leading ratio of fractional
second-moment to fractional volume changes is $`-11/21`$, not $`-1/4`$.

## 2. The continuum operator and the individual-order limit

Rescale exponential coordinates and lengths by T to fixed tips 0 and
$`e_0`$. The metric on a buffered box is flat plus $`T^2`$ times the normal
coordinate curvature polynomial plus $`O(T^3)`$ in any fixed smooth norm.
Write $`d\mu`$ for normalized volume, $`\sigma(x,y)`$ for **positive**
squared proper time inside the cone and $`b(x,y)`$ for interval volume as a
fraction of the outer volume. Then $`b=\sigma^2 c`$, with c bounded above
and away from zero and with smooth cone values in the following coordinates.

At y take a smoothly varying orthonormal frame and past exponential
coordinates $`x=\exp_y(-d, r n)`$, $`|n|=1`$, $`r^2=d^2-\sigma`$. Write
$`d\mu(x)=J_y(d,r,n) r\,dd\,d\sigma\,dn/2`$ (positive measures). For
$`\sigma>0`$, boost and scale the interval to unit duration using the
[uniform lifted metric](ordinary-diamonds.md#3-local-extension-beyond-conformal-flatness)
argument: take $`v=d+r`$, $`b_0=\sqrt{(d-r)/(d+r)}`$ so that the null and
transverse scaling factors are $`v,vb_0^2,vb_0`$. In normal coordinates the
only apparent divisions by zero in the pulled-back metric are the ++ and
transverse-plus entries. The Gauss identity sets the perturbations of
both to zero on the plus axis, and its transverse derivative sets the first
transverse derivatives of the ++ entry to zero. Taylor division removes
$`b_0^2`$ and $`b_0`$, respectively. The remaining unit interval volume is
smooth also at $`b_0=0`$ and $`v=0`$, by the radial null-cut argument there.
Divide by the outer volume to get c. This also gives smooth dependence of
these factors on smooth changes of a near-flat metric. Choose finite boxes
and frame patches before shrinking T, with room for the exponential maps
and normalized diamonds. This step uses the written local argument in that
note, not an independently certified curved-volume theorem.

Let $`x_0=\exp_y(-d,dn)`$. The incoming operator integrates the input on
the portion of that cone inside D, against

```math
 \frac{\pi d J_y(d,d,n)}{12\sqrt{c(x_0,y)}}\,dd\,dn.
 \qquad\text{(A2)}
```

Subtract its outgoing version to define B. In fact (A2) follows directly by
putting $`z=\sqrt N\,\sigma`$ in the binomial empty-interval integral in
(L4). The Gaussian majorant times bounded d is integrable, the omitted
apex and rim have zero measure, and cone rows have uniformly bounded total
mass. The two cone operators are adjoints in physical probability measure:
take bounded continuous test functions on both sides and pass to the limit
from the transpose identity for the mean link sums. Hence by the row bounds
and Schur's test B is bounded on the physical square-integrable space and
skew adjoint. This is a link-derived cone law, **not** an assertion that a
general curved Green function has no tail.

For a deterministic bounded continuous input the empirical squared row
error tends to zero in mean. Here is the dependence check. In the two-tip
integral the union volume fraction is at least the average of the two
fractions. Use the same two Gaussian majorants with relaxed exponent. At
almost every limiting pair the two generators from y are distinct. The
limiting tips are unrelated, by the achronality of the normal cone and
strict timelike shortcut for a broken null path. Each thin interval
concentrates on its generator: in the lifted coordinates above its uniform
probability has bounded density on a fixed box; in the original coordinates
only the plus coordinate survives, with no atom at the common tip. Discard
an arbitrarily small terminal fraction, after which the two tubes separate.
Thus N times the intersection fraction tends to zero, and the joint empty
probability tends to the product. The repeated-tip term is
$`O(N^{-1/2})`$. This proves the claim by dominated convergence, reversing
time for the other side as in [the plane-wave proof](vacuum-links.md#3-the-individual-order-limit).

For fixed t approximate $`(I+tB)^{-1}1`$ in mean square by deterministic
continuous functions. On a sample, use each such function in the resolvent
equation: the empirical residual norm converges in probability to the
continuum residual norm by the row result and the law of large numbers.
The skew inverse has norm at most one. Taking the scalar average, then
letting the approximation error tend to zero, proves convergence in
probability to $`R_D`$. It does not assert operator norm convergence.
All finite and limiting scalar functions are averages of
$`(1+t^2\lambda^2)^{-1}`$ against probability measures. Uniform derivative
bounds on compact positive intervals, a finite net and difference quotients
therefore also give convergence through any fixed number of t derivatives.

## 3. Why the scalar variation exists

A cone moves with the metric. Formally differentiating a bounded-operator
kernel as though it were an ordinary function could give a wrong answer.
The following residual calculation only differentiates **smooth tests**.
It also gives continuity of the scalar response under small smooth changes
of any sufficiently near-flat metric: use continuous approximate solutions
as above in a common buffered chart. Cone integrations on them converge
by dominated convergence off the boundaries, as do the residual norms.
The outer tips can move smoothly as well, by first normalizing their charts.

Set $`\epsilon=T^2`$, and use the smooth flat solutions
$`f_\pm=(I\pm tB_0)^{-1}1`$ from (L5), extended across the boundary by the
same exponential divided difference. These are smooth even at the axis by
reflection. On the moving domain let $`e_\pm=(I\pm tB)f_\pm-1`$. Then
$`\|e_\pm\|_2=O(\epsilon)`$. To see this, move each receiving point to a
flat-diamond point at distance $`O(\epsilon)`$ if necessary, using the
radial cut. Compare (A2) in the two metrics at the same d and n. The smooth
factors and positions change by $`O(\epsilon)`$. On the past cone only the
lower-tip condition remains to check. Its indicator can change only when

```math
 \left|y^0-d-|Y-dn|\right|\le C\epsilon,
```

with $`Y`$ the spatial part of y. Squaring the two inner terms shows the
angular fraction is at most $`C\min(1,\epsilon/(d|Y|))`$ using uniform
cosine in three spatial dimensions. The d factor gives a bound
$`C\epsilon/|Y|`$, square integrable. Reverse at the upper tip. This also
works in a complex neighborhood of each fixed positive t and near zero.

Use the bilinear pairing (no conjugation for complex continuation). By the
left and right resolvent identities,

```math
 R_D=\int(f_++f_--f_-f_+)\,d\mu
       -t\langle f_-, B f_+\rangle_\mu+O(\epsilon^2).
```

Indeed the remainder is $`\langle e_-,(I+tB)^{-1}e_+\rangle`$. The inverse
is uniformly bounded on these neighborhoods, near zero by the Schur bound.
The displayed smooth-test integrals have first variations linear in the
metric perturbation. For clarity, write the double integral with incoming
cones only by antisymmetrizing the tests. For fixed d,n integrate y in the
buffered box with just the two indicators: y precedes the upper tip and
$`x_0(y)`$ follows the lower tip. The other conditions follow by transitivity.
At the flat metric $`x_0(y)`$ is a translation. The two boundaries are
translated null graphs, smooth off their vertices; they intersect in
surface measure zero for almost every d,n. The perturbed graphs move by
$`O(\epsilon)`$ in position, with first variation off their vertices by the
geodesic equation (the map to $`x_0`$ is a near-translation). Thus their
swept volumes divided by $`\epsilon`$ are uniformly bounded. Integrating
along the time axis on each graph gives the usual linear boundary term
by dominated convergence: exclude their vertices and intersection, then
exhaust the graphs. Equivalently the product of the two indicator changes
has integral $`o(\epsilon)`$ for each generic d,n. The uniform strip bound
allows integration in d,n. The single integral and volume normalization
use the same argument. This proves differentiability along the stated
families, with convergence of the quotient locally uniform in t, also for
derivatives by analyticity. Uniformity on compact chart and velocity
families follows by taking converging subsequences in the same bounds.

The coefficient is consequently a rotationally invariant **linear**
functional of the Riemann tensor at p. Spatial rotations and reflections
leave only the traces of the time-space and spatial sectional blocks,
equivalently S and $`\mathrm{Ric}(U,U)`$. It suffices to find two linearly
independent responses.

## 4. Two calibrations, one shape

The [de Sitter calculation](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-curvature.md#2-a-rank-one-variation-inside-the-wave-space)
(C3) gives the response $`h/24`$ per $`H^2 T^2`$ for curvature pair
$`(12,-3)`$ in units of $`H^2`$. For the other calibration take
$`\Omega=1+\epsilon z^2`$ in conformal time z from 0 to 1. This is the
rescaled short-diamond family of $`1+z^2`$ at the lower tip, with
$`T^2=\epsilon+O(\epsilon^2)`$ in original units. The Ricci pair there is
$`(12,-6)`$ by the conformal Ricci formula. Importing the de Sitter
conformal **propagator** here would not be justified.

On a collapsing near-null interval the flat volume fraction along the
limiting segment has density $`6l(1-l)\,dl`$ in affine fraction l. This is
the one-null-coordinate marginal in the boosted unit diamond, or the flat
slice density in (V2). Thus the first variation of its **relative volume**
is four times
$`3(z^2+z'^2)/10+2zz'/5`$, the average of squared time on the segment
from $`z'`$ to z. On the radial unit square of (L2), let
$`z=(x+y)/2`$, $`g=\sqrt6(y-x)`$, $`m=\int z^2 g^2=4/15`$. Each endpoint
in the unitarily transformed cone operator contributes $`\Omega^2`$;
divide by the square roots of the relative interval and outer volumes.
The source and the multiplier of the flat skew kernel therefore vary by

```math
 \dot g=2(z^2-m)g,\qquad
 M(z,z')=\frac75(z^2+z'^2)-\frac45 zz'-2m.
```

Here is an integration recipe for the whole t dependence. Put
$`k=2\pi t`$, $`q=e^{-k}`$,
$`p_k(x,y)=\sqrt6(e^{-kx}-e^{-ky})/(1-e^{-k})`$ and denote $`p_{-k}`$ by n,
$`p_k`$ by p in this calculation only. The first source term integrates
over the square. The cone term integrates over $`0\lt a\lt x\lt1`$ and
$`0\lt b\lt y\lt1`$ with $`z'=(a+b)/2`$; the omitted subsquares integrate
to zero by antisymmetry as in (L2). Differentiating the scalar resolvent
gives

```math
 \begin{aligned}
 \dot R={}&\int (p+n)\dot g
 -k\int M(z,z')\big[n(x,y)p(a,b)-p(x,y)n(a,b)\big],\\
 ={}&\frac{-4}{5k^4(q-1)^2}\big[k^4 q+2k^2(q^2+4q+1)\\
 &\qquad\qquad +12k(q^2-1)+12(q-1)^2\big]=\frac{h(t)}{15}.
 \end{aligned}
```

For example, expand the bracket and integrate a,b first, then x,y. Each
variable uses $`I_j(c,u)=\int_0^u x^j e^{cx}\,dx`$, equal to
$`u^{j+1}/(j+1)`$ at zero c, and otherwise
$`I_0=(e^{cu}-1)/c`$, $`I_j=(u^j e^{cu}-jI_{j-1})/c`$. The
[direct rectangle quadrature](../test_arithmetic_history.py) checks the
first line at five scales independently of this simplification. Solving the
two scalar linear equations gives (A1).

## 5. Consequences and boundaries

- At a single point the coefficients recover the Ricci tensor if actual
  directions and scales are supplied. For example take the rest direction
  and both unit boosts $`\sqrt2 U\pm e_i`$ along each of three orthonormal
  spatial axes. Then $`S=36(14a(U)-\sum_{i,\pm}a(\sqrt2 U\pm e_i))`$.
  Polarize the remaining quadratic form. This is **not** an unmarked
  reconstruction of the frame. The next note needs no such frame in the
  finite statistic.
- Apply the [scale difference and transform](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-spectrum.md#4-a-convergent-frequency-test-not-a-divergent-negative-moment)
  (L7) to the **tangent** in (A1). At a critical-line zero s the result by
  (C4) is $`-3a(U) C_p(2-s)(s+3)\zeta(s+2)/\pi^2`$. The multiplier of
  $`a(U)`$ is nonzero. This does **not** interchange an unbounded-scale
  transform with the small-diamond limit in a general metric. Below we use
  bounded scale windows instead.
- An isotropic scalar source has lost linear Weyl information. This is why
  a fixed-direction short laboratory and a highly elongated one need not
  give interchangeable answers. Neither (A1) nor the two conformal checks
  prove the general sample-wise BDG conjecture.
