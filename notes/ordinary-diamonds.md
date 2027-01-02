# Does an ordinary causal diamond have missing frequencies?

**Research draft, not independently reviewed or Lean-verified.** No, in the
following specific sense. In the [shelf experiment](boundary-spectrum.md) a
frequency is **built into the widths**. For almost every setting a wave
survives in the difference of two mean actions as density increases. At a special
frequency its coefficient vanishes. An unpatterned diamond has no such dial.
We can still ask two testable questions:

1. Does its response to density pick out any missing frequencies? In flat
   spacetime the full mean rises strictly to the rim area. The Fourier
   magnitude of its slope in log density decreases strictly, with **no
   zeros** (D1–D2). Monotonicity of the mean alone would not prove that.
2. Could there be a smaller, persistent wave hidden behind the leading
   terms? For diamonds in a smooth conformally flat patch, including smooth
   spatially flat expanding models, and for sufficiently small diamonds in
   general smooth metrics, the large-density expansion has only **real
   powers and logarithms** (D3–D5). This also holds for fixed differences,
   so cancelling common leading terms cannot expose a wave of the shelf type.

The second test also works for ordinary boxes and finite analytic cuts with
full ambient intervals (§4). These are exclusions for specified models, not
an assertion about nature. They use classical analysis, not a critical-line
theorem. They do not exclude finite-range transients, contributions smaller
than every power, or fluctuations in individual sprinklings.

## 1. Flat control at every density

Take the open chronological interval between two timelike-separated events
of proper duration T, with no tip events added. Use the [original coefficients,
normalization and kernel](dimension-kernels.md#2-actual-action-coefficients-and-finite-density-expectation).
Write $`q=d/2`$, $`m=\lfloor q\rfloor+1`$, $`\nu=m-q`$,
$`N=\rho c_dT^d`$ (expected count), $`J=S_{d-2}(T/2)^{d-2}`$ (rim area),
and $`R(N)=\mathcal A_{\rho,d}/J`$. The diamond is causally convex, so the
embedded and isolated intervals coincide. This calculation reorganizes the
[diamond power-integral series](dimension-kernels.md#5-regulated-local-coefficient-and-example-compatibility);
see also [Buck et al., §4](https://arxiv.org/html/1502.05388v2#S4).

Let U and W be independent beta variables with parameters $`(\nu,q-\nu)`$
and $`(1,d-2)`$, respectively. A zero second parameter means the constant
one. Write $`X=UW`$, and let $`P(a,z)`$ be the regularized lower incomplete
gamma function. For every integer $`d\ge2`$ the proposed identity is

```math
\boxed{R(N)=\mathbb E\,P(1/q,N X^q)},\qquad
\mathbb E X^p=\frac{(\nu)_p(1)_p}{(q)_p(d-1)_p}.
\tag{D1}
```

Here $`(a)_p=\Gamma(a+p)/\Gamma(a)`$ and $`\Re p\gt-\nu`$ suffices. These
auxiliary random variables only represent an integral. They do not replace
the Poisson process. In particular $`R(0+)=0`$, $`R(\infty)=1`$ and the
rise is strictly monotone. In 2D the **unnormalized** answer is
$`2(1-e^{-N})`$, including both rim points.

**Coefficient check for all dimensions.** In a unit flat diamond let
$`M_n`$ be the average of $`\tau^{dn}`$ from one tip, and define $`Q_n`$
for the kernel expansion:

```math
 M_n=\frac{\Gamma(d)}{(n+1)(1+qn)_{d-1}},\qquad
 Q_n=\frac{(1+qn)_m}{m!}.
```

Indeed use $`0\lt u=t-r\lt v=t+r\lt1`$ and integrate
$`d(d-1)(uv)^{qn}(v-u)^{d-2}`$, first in $`u/v`$, then in v. The kernel
recurrence gives coefficient $`(-1)^n Q_n/n!`$. Integrating first over the
future partners of each source, then over sources, gives $`M_n M_{n+1}`$:
the inner diamond's volume contributes one extra power. Divide by the
point term $`a_dc_d^{1-1/q}T^{d-2}N^{1/q}`$. The coefficient of
$`(-N)^k/k!`$ in the remaining series is one for k zero, and for positive k

```math
 \frac{\beta_d}{a_d}k Q_{k-1} M_{k-1} M_k
 =\frac{\mathbb E X^{1+qk}}{(1+qk)\mathbb E X}.
```

This follows by cancelling gamma factors with
$`\beta_d/a_d=\Gamma(m+1)\Gamma(q)/(\Gamma(1+\nu)\Gamma(d))`$.
The point term divided by J is $`N^{1/q}\mathbb E X/\Gamma(1+1/q)`$.
Expanding the exponential in P now gives (D1). All series interchanges
are absolutely convergent at fixed finite N. For the numerical reductions,
conditioning on U gives the density of X on the unit interval:
$`t^{-1/2}-1`$ in 3D and $`2(t-1-\log t)`$ in 4D.

**An all-density frequency check.** Put $`x=(\log N)/d`$, the same log
inverse-spacing variable as for the shelves up to an additive constant.
For an independent unit-rate gamma variable G of shape $`1/q`$, (D1) is
the distribution function in x of $`(\log G)/d-(\log X)/2`$. Thus for
$`s=\sigma+i\gamma`$, $`0\le\sigma\lt2`$,

```math
 \int_{\mathbb R} e^{-sx}\,dR(e^{dx})
 =\frac{\Gamma((2-s)/d)}{\Gamma(2/d)}
   \frac{(\nu)_{s/2}(1)_{s/2}}{(q)_{s/2}(d-1)_{s/2}}.
\tag{D2}
```

Every gamma argument has positive real part. In fact the modulus decreases
strictly with $`|\gamma|`$: use the product
$`|\Gamma(a+iy)/\Gamma(a)|^2=\prod_{j\ge0}(1+y^2/(a+j)^2)^{-1}`$
for positive a. In each beta ratio the numerator starts no farther right
than the denominator. The first gamma factor alone gives strict decrease.
At zero tilt this tests the change in mean per unit x, without an arbitrary
finite observation window. This transform is **not** the shelf coefficient.
The following separate argument tests directly for the type of asymptotic
term used there.

## 2. Smooth expansion: a test for a hidden wave

Take a diamond with compact closure inside a chart with metric
$`g=\Omega^2\eta`$, smooth positive $`\Omega`$ on a neighborhood, and no
external causal shortcuts. Require the full coordinate diamond and its
subintervals to be the physical ones. This includes spatially flat FLRW
in conformal time away from singular endpoints. Translate and boost the
coordinate tips to 0 and $`T e_0`$. Use $`d\mu_g=\Omega^d\,dx`$ and the
actual interval volume V, not a constant times a power of geodesic duration.
In the [original action](general-contract.md#2-independent-action-order-and-geometric-target)
the pair integral is the inverse Mellin integral of

```math
 \begin{aligned}
 &\rho^{-z}\Gamma(z)\prod_{i=1}^m(1-qz/i)\,Z(z),\\
 Z(z)&=\int_{0\prec p\prec y\prec T e_0} V(p,y)^{-z}\,d\mu_g(p)d\mu_g(y).
 \end{aligned}
\tag{D3}
```

The initial line is $`0\lt\Re z\lt2/d`$, justified below. Lightlike pairs
have product volume zero by the cone coordinates. The one-point term and
the prefactors $`\rho^{2/d}`$ and $`\rho^{1+2/d}`$ only shift real powers.
The finite-density equality to the Poisson mean follows separately by the
one- and two-point Mecke identities: the number inside each marked interval
is Poisson with mean $`\rho V`$, and all layer counts are bounded by the
square of the total count. The endpoint convention does not add events.

**Two nested diamonds.** In a direction on the spatial unit sphere use
null coordinates $`X^\pm=X^0\pm X^\parallel`$ and transverse coordinates.
Let L, with its direction implicit, be the map

```math
 L(v,b)X=(v X^+,\,v b^2 X^-,\,v b X^\perp),\qquad 0\lt v,b\lt1.
```

It is a boost times $`vb`$. Its image of the unit diamond D is the interval
from zero to $`L(v,b)e_0`$. These tips fill D: their time and radius are
$`v(1\pm b^2)/2`$, giving volume element
$`2^{2-d} v^{d-1} b(1-b^2)^{d-2}\,dv\,db\,d\omega`$.
Use $`L_1=L(v,b)`$, $`L_2=L(w,c)`$ with independent directions. Set
$`y=T L_1e_0`$ and $`p=y-T L_1L_2e_0`$. The second tip parametrization
runs over **all** past partners p in the first interval. In particular

```math
 V(p,y)=(T v b w c)^d\int_D\Omega(p+T L_1L_2 X)^d\,dX.
\tag{D4}
```

The last integral is smooth and bounded above and away from zero on the
closed parameter cube, even as a boost becomes singular. No inverse boost
is differentiated. Use local angular frames and a finite partition on the
spheres. The first Jacobian for y, the factor $`(T v b)^d`$ for the partner
chart and its own polar Jacobian give Z as an integral of

```math
 v^{2d-1-dz} b^{d+1-dz} w^{d-1-dz} c^{1-dz}
 B(z,v,b,w,c,\omega_1,\omega_2).
\tag{D5}
```

B is smooth up to all faces, entire in z, with each spatial derivative
polynomially bounded on closed vertical strips. This uses positivity in
(D4); the only z dependence is a positive smooth factor raised to $`-z`$.
The claimed initial line follows, including absolute Fubini with the
exponentially decaying gamma factor in (D3).

For a variable r with factor $`r^{a-1-dz}`$, subtract its Taylor polynomial
through degree k in the amplitude at zero. Its terms integrate to denominators
$`a+j-dz`$ for $`0\le j\le k`$; the remainder converges for
$`d\Re z\lt a+k+1`$. Apply the four Taylor-plus-remainder operators in
succession, keeping mixed remainders (bounded by the corresponding mixed
partial derivatives). Thus all candidate poles to the right are **real**:
$`(a+j)/d`$ for $`a\in\{2d,d+2,d,2\}`$, $`j\ge0`$. Repeated factors can
give logarithms. On each pole-free vertical line the continuation still
has polynomial growth. Shift (D3) to arbitrarily large real part L avoiding
these poles; the remaining pair integral is $`O(\rho^{-L})`$ by gamma decay.
Consequently neither the mean nor any fixed finite linear combination of
such means can have a nonzero term of the form
$`\rho^a\cos(\gamma\log(\rho)/d+\phi)`$ with real $`\gamma\ne0`$ at
any algebraic order. This does **not** identify the surviving coefficients
or prove monotonicity in curvature.

## 3. Local extension beyond conformal flatness

Here is a further written argument for the **same real-pole test**, not a
reduction of general curved spacetime to the conformal case. Fix a timelike
geodesic and take a sufficiently short, then fixed, diamond along it in a
smooth spacetime inside a causally convex normal neighborhood with unique
connecting geodesics. Work in a larger such chart with a buffer. There is
no claim uniform in unbounded boosts of the initial geodesic or beyond cuts.

Use orthonormal exponential coordinates at the first tip and rescale lengths
by the duration T. On any fixed coordinate box the resulting metric tends
smoothly to Minkowski as T tends to zero. The tips are 0 and $`e_0`$.
Two facts allow repetition of the preceding change of variables:

1. **Radial endpoint range.** In a normal chart with metric h close to flat,
   rays from zero are $`t(1,r\omega)`$, $`0\le r\le1`$. The far boundary
   is a smooth function of r and direction, including at the axial tip in
   these variables. Indeed put $`t=1-r\ell`$. The signed squared geodesic
   separation from $`e_0`$ vanishes to order at least two in r. After
   division by $`r^2`$ it is smooth, and in the flat case equals
   $`\ell^2-(1-r\ell)^2`$. Its derivative in $`\ell`$ at the root
   $`1/(1+r)`$ is 2 uniformly. Smooth dependence of the geodesic equation
   and the implicit function theorem give the perturbed past-null root.
   Earlier interior ray points are before the tip and later ones cannot be,
   by causal transitivity and strict timelikeness on rays with $`r\lt1`$.
   The axial and null rays follow by continuity for the integration bounds.
   Thus with $`r=(1-b^2)/(1+b^2)`$ the upper bound on v is a smooth positive
   function of b and direction close to one. Rescale v by this bound; it
   changes only a smooth positive factor in (D5).
2. **Uniform lifted metric.** In these normal coordinates consider
   $`(vb)^{-2}L(v,b)^*h`$ on a fixed box. Its only apparent singular
   components are $`h_{++}(LX)/b^2`$ and $`h_{+A}(LX)/b`$ for transverse A.
   The normal-coordinate Gauss identity
   $`h_{ij}(Z) Z^j=\eta_{ij} Z^j`$ gives $`h_{+j}=\eta_{+j}`$ on the plus
   axis. Differentiating that identity transversely there also gives
   $`\partial_A h_{++}=0`$, first off the origin and then by continuity.
   Taylor division in b therefore removes both singularities smoothly:
   the minus argument is quadratic and the transverse argument linear in b.
   The result extends jointly to $`v=b=0`$ and stays smoothly close to flat
   as the original rescaled metric tends to flat. No division by v remains.

Apply the lift to the first diamond from zero to y. In the lifted metric
its tips are 0 and $`e_0`$; the axis is still a unit geodesic by the normal
chart construction. Reverse time and take normal coordinates at $`e_0`$,
using a frame transported along this axis. In those coordinates the other
tip is $`e_0`$ again. Apply the radial range and lift a second time to the
interval from y back to p. The remaining volume in the twice lifted metric
is smooth and strictly positive: integrate its smooth volume density with
the radial bound in step 1 over a fixed cube. All these assertions hold
for smooth parameter families. Only finitely many boxes are needed: start
with a box containing the final unit diamond with margin, and at each prior
stage allow a larger fixed box for the bounded linear maps, translations and
normal charts. On such boxes the exponential maps and their inverses are
smooth perturbations of the flat charts by the geodesic ODE and inverse
function theorem. Take T small after fixing the boxes. For positive lift
parameters the computed null cuts are physical: the rays map to geodesics
in the original convex neighborhood and no alternative exterior paths are
available. To check coverage without assuming the inverse boost is bounded,
take any interior point and its timelike geodesic from the relevant base
tip. Pull back just its initial tangent. Its ray reaches the computed far
cut within the box. The original point must be earlier on this same ray,
since a point at or past that cut cannot chronologically precede the far
tip. The argument applies also with reversed time at the second step.

The two volume scalings are therefore exactly the powers in (D4) times a
positive smooth factor, with the same endpoint Jacobian powers as (D5).
The contour argument is unchanged. This local extension is especially in
need of independent review; it is not needed for the expanding example.

## 4. Ordinary finite cuts versus accumulating shelves

In the conformal setting of §2 consider instead a relatively compact region
whose membership near each point of its closure is a finite Boolean
combination of real analytic sign conditions in the flat coordinates.
Assume all contributing intervals fit in the conformal chart with a compact
buffer and the full ambient causal structure there. Use **embedded**
interval volumes, or isolated ones only with causal convexity. This includes
flat boxes, balls cut by planes, and any fixed finite shelf truncation.

In displacement coordinates $`y=p+L(v,b)e_0`$ use a fixed upper bound on v
large enough for every pair. The phase is $`(vb)^d`$ times a positive smooth
function as in (D4), now with just one L. The endpoint restrictions are
locally analytic sign tests in p, v, b and analytic angular coordinates.
Resolve the product of their nontrivial defining functions and the coordinate
boundary factors including v and b by real analytic embedded resolution
([Bierstone–Milman, Theorem A](https://arxiv.org/pdf/alg-geom/9709028#page=11)).
Locally the total transform is a monomial times a nonvanishing analytic unit;
so is each factor, and the absolute Jacobian on each orthant is a monomial
times a smooth unit by the blowup formula. Away from the null exceptional
sets the map is one-to-one. Use a finite smooth partition upstairs over the
compact support. Each sign condition is constant on each open orthant,
so what remains has factors $`r^{a-1-hz}`$ with positive integer a and
nonnegative integer h. Taylor subtraction as in §2 again yields only real
poles. Smoothness, not analyticity, suffices for the positive conformal
factor, which is not among the sign tests.

There is no uniformity in the number of cuts. The infinite shelves in the
experiment fail the local finite sign condition at their accumulation: a
line at the spine edge already encounters infinitely many alternating open
intervals. This explains why a finite drawing of shelves is not itself the
asymptotic construction.

## 5. A direct 3+1D expanding control

In conformal time from 0 to 1 set $`\Omega(t)=1/(1-Ht)`$. Compare H zero
with $`H=1/2`$ (de Sitter expansion; the scale factor doubles). For endpoints
at times t and $`t+T`$, coordinate distance r, put
$`s=T^2-r^2`$, $`D=(1-Ht)(1-H(t+T))`$, $`z=H^2s/(4D)`$. The physical
interval volume is

```math
 V=\frac{4\pi}{3H^4}\left[\log(1+z)-\frac z{1+z}\right]
  =\frac{\pi}{24}\frac{s^2}{D^2}\,{}_2F_1(2,2;3;-z).
```

Use the second form at zero. To see the first, in the de Sitter hyperboloid
embedding the invariant inner product in units of the squared radius (sign
chosen positive at coincidence) is $`1+2z`$. Indeed in flat slicing with
scale factor A and comoving spatial vector x the null embedding coordinates
are $`A/H`$ and $`-1/(AH)+HA|x|^2`$, with spatial vector $`A x`$ and
ambient form $`dX^+dX^{-}-|dX|^2`$. Take minus the ambient inner product
times $`H^2`$. By a de Sitter isometry align the timelike pair on the time
axis. Its proper duration $`\tau`$ satisfies $`\cosh(H\tau)=1+2z`$.
The aligned interval has conformal tips at 0 and $`(1-e^{-H\tau})/H`$;
integrate its flat spatial ball volumes with weight $`(1-Ht)^{-4}`$,
splitting at the conformal midpoint. This gives the first expression. The
second follows by integrating $`z/(1+z)^2`$ from zero. The flat expanding
patch is a future set, so alignment of the full interval loses no partners.

For each future displacement the allowed **source** set is the coordinate
diamond with tip $`(1-T,-\mathbf r)`$. Integrate in its boosted unit-diamond
coordinates: at unit time a put $`m=\min(a,1-a)`$ and let u be axial
position divided by m. The normalized flat measure is
$`32m^3\,da\,3(1-u^2)\,du/4`$, $`-1\lt u\lt1`$. Source time is
$`(1-T)a+r\,m\,u`$ up to reversing u. Multiply the flat pair measure by
$`D^{-4}`$ for the endpoints, and use $`K_4(\rho V)`$ with the physical
volume above. This is a signed pair quadrature, not a fit to a limit.

| Expected events | Flat mean / rim | Expanding mean / rim |
| ---: | ---: | ---: |
| 1 | 0.17947 | 0.18607 |
| 10 | 0.43621 | 0.44914 |
| 100 | 0.70262 | 0.73324 |
| 1,000 | 0.86596 | 0.92911 |
| 10,000 | 0.94473 | 1.03547 |

Use $`\rho=N/V_{\mathrm{whole}}`$ and the physical rim area
$`\pi/(1-H/2)^2`$ separately for each model. One is not an upper bound in
curved spacetime. These five samples **cannot** rule out an oscillation;
that is the role of §§2–3. Reproduce with `.venv/bin/python diamond_spectrum.py`
and `.venv/bin/python -m unittest -v test_diamond_spectrum`. The [tests](../test_diamond_spectrum.py)
compare [the calculations](../diamond_spectrum.py) with the signed kernel,
independent volume integration, the flat cap and quadrature refinement.
These checks are numerical, not proofs of the curved estimates.
