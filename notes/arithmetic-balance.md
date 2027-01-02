# Can one arithmetic length generate both sides of a field equation?

**Proposed conditional derivation.** Yes for one scalar field in a chosen
model. No law of nature follows from measurement consistency. We take a
link spectrum in each interval and let its endpoints read that **same**
spectrum in two local units. We measure a single cohomological length of
their average. The change of the common signal measures curvature. The
loss of agreement measures a gradient. We do **not** start with a curvature
minus stress residual and square it.

There are three distinct claims:

1. [A microscopic model](thinning-clock.md) lets the local units vary
   independently of the smooth metric in an **unmarked** order. It is not
   ordinary independent sampling. One can instead supply a scalar field.
2. The unique frame-independent linear contraction of the leading pair
   signal gives, up to scale, scalar curvature **minus** a positive
   multiple of the signed squared field gradient. The relative sign is a
   calculation with the arithmetic spectrum, not fixed by positivity.
3. **If we postulate stationarity** of the integral of that limit under
   local variations, we obtain the Einstein equation sourced by a free
   massless scalar and the scalar wave equation. A consequence is a
   [limit on changes of the clock along prompt light rays](null-excursion.md).

We assume smooth four-dimensional spacetime, the cluster sector if using
(S1), the scale dictionary and coherent comparison below, and continuum
stationarity. No derivation of these inputs, Newton's constant, general
matter or a rule selecting a future is claimed. This is a new functional,
not the BDG action or a proof that varying a finite order commutes with
taking limits. Written arguments, conditional on the linked drafts and
arithmetic manuscripts; not independently reviewed or Lean-checked.

## 1. From a determinant pressure to one length

Use the probability measure of [link strengths seen by the constant
source](link-spectrum.md#1-which-spectrum), not the full spectral trace.
For a nonzero strength $`\lambda`$ and real log scale x, give two equal
rank-one columns unit separation in a whole Euclidean spectral flat and
scores zero and $`2(x+\ln|\lambda|)`$. The [ATG scored exterior-power
theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7462-L7481)
and its [unit logistic projection](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7692-L7810)
give the limiting optimal log value per copy, with $`O(\ln(m+1)/m)`$
absolute error at m copies. With Z that projection, the value is

```math
 \mathbb E\max(0,2x+2\ln|\lambda|+Z)
   =\ln(1+e^{2x}\lambda^2).
```

Indeed differentiate in the second score and use the limit at minus
infinity. Give the zero mode value zero. Average against the source
measure of D to obtain $`F_D`$. Half the **second** x derivative is

```math
 P_D(x)=\tfrac12 F_D''(x)=-\partial_x R_D(e^x),\qquad
 R_D(t)=\int\frac{d\nu_D(\lambda)}{1+t^2\lambda^2}.
 \qquad\text{(B1)}
```

The finite optimum is piecewise linear: take the limit first. For smooth
compact tests the same derivative statement holds distributionally with
error bounded by half the pressure error times the integral of the absolute
second derivative of the test. No sector frequencies are postulated as
probabilities. The scores compare **squared** rescaled response strengths.
They are chosen, not forced by ATG. The elementary resolvent on the right
also defines this profile without the determinant interpretation.

Let $`U_b f(x)=f(x-b)`$ and use the [balanced arithmetic motion and
unitary middle action](propagation-tail.md#1-transport-and-composition).
Identify multiplying a local scale unit by $`I>0`$ with time
$`\psi=\ln I`$. One motivation is the primitive thinning invariant
[(S1)](thinning-clock.md#1-a-count-that-survives-a-change-of-resolution).
Endpoint values are measured **before** using any metric field equation.
For the two tips p and q use the common weight one half, required for a
linear unbiased average invariant under exchanging them. Subtract the
flat length *after* squaring, not the flat profile before squaring:

```math
 \begin{aligned}
 Q(f)&=\tfrac12\sum_\gamma |\widehat f(\gamma)|^2,
 &\widehat f(z)&=\int f(x)e^{izx}\,dx,\\
 J(p,q)&=Q\!\left(\frac{U_{\psi(p)}P_D+U_{\psi(q)}P_D}{2}\right)-Q(P).
 \end{aligned}\qquad\text{(B2)}
```

Use both signs and multiplicities of zeta ordinates, and P the flat
profile. Apply the same smooth cutoff to both profiles **before**
translation, as specified below. Under the [arithmetic tensor curve and
SAC two-axis theorem](arithmetic-history.md#what-the-arithmetic-papers-supply),
Q is half the middle Hilbert–Schmidt square and the length in degree one
for the seam with balanced profile f and one adjusted width zero. These
lengths in (B2) are nonnegative, their **difference** need not be. This
is neither a count of matter particles nor an energy condition.

**Why a shift rather than random clock noise?** In the class of additive
scale errors with probability law m, demand unchanged Q for the flat
calibration P after convolution with m. This is an extra no-loss
requirement. Since $`|\widehat m|\le1`$ and P has *every* arithmetic line
active by (B5) below, equality forces modulus one on each. For two iid
errors their difference d then satisfies $`e^{i\gamma d}=1`$ almost surely
simultaneously at all lines. The [compact packet argument](shared-clocks.md#1-share-the-scale-not-just-the-endpoints)
gives distinct gaps tending to zero. Thus d vanishes almost surely and m
is a point mass. Equivalently a nonzero d would make the difference of a
compact bump and its translate an invisible compact packet. This does not
fix the shifts themselves. Their continuity and additivity under changes
of multiplicative units permit any constant times log; we fix one.

## 2. Taking a scalar without putting in a frame

Use a small lab of duration T as in [(A1)](local-link-response.md#1-statement).
All expectations include all ordered pairs of independent volume points;
assign zero to nonchronological pairs. Denote the square root of the
relative interior volume by s. At each base point form

```math
 \mathcal L=\lim_{B\to\infty}\lim_{T\downarrow0}
  \frac{2800}{T^2}\,\mathbb E[(1-10s)J_B(p,q)].
 \qquad\text{(B3)}
```

Use $`P_D(x)w(x/B)`$ and $`P(x)w(x/B)`$ in (B2), with smooth compact w
equal to one at zero. No inverse inner volume. One can replace the outer
$`T^2`$ by $`\sqrt{24V_{\rm lab}/\pi}`$ without changing the answer.
An overall constant volume unit just rescales the integrated action.

**Order prescription.** At fixed T and B take density to infinity first,
then the endpoint cap fraction to zero. Use the [caps and sparse
subsample](thinning-clock.md#endpoint-readings-in-one-catalogue) of each
strict interior on the *same catalogue*. Use the full counts for the
volume fraction, (S1) on the two caps, and recomputed links on a sparse
uniform subsample for (B1), averaging over the subsample randomization.
Use zero for empty interiors. On finitely many modes convergence follows
conditional on any two distinct underlying sites by (S1), (A2) and the
subsample coupling. At fixed B the profiles and each fixed derivative
are uniformly bounded on the window by the scalar resolvent kernels;
two integrations by parts and the zero count control the remaining modes
uniformly, regardless of translations. Thus pointwise errors contribute
vanishing mean absolute error in the iterated limits: expand the pair
average over site pairs with bounded endpoint multiplicities, and replace
the random denominator by its count limit. The limiting pair function
has the volume expectation by constant mean occupancy; disjoint site
pairs are independent for **this limiting function** and pairs sharing a
site have vanishing fraction. No independence of finite interval readings
is needed. These arguments also apply to a supplied bounded smooth clock
in the iid model. We do not claim that the uncut finite spectrum has a
controlled small-eigenvalue limit.

**Trace calculation.** In unit flat lab coordinates write displacement
$`v=(d,rn)`$, $`s_0=d^2-r^2`$, $`N(v)=S s_0-6\mathrm{Ric}(v,v)`$, with S
scalar curvature, signature $`-+++`$. Let $`H(x)=-\partial_x h(e^x)`$ for
$`h=R+tR'-R^2`$. By [(W1)](wave-exposure.md#1-a-uniform-error-in-lab-units),
or the pointwise expansion (A1) and the [uniform bound of (T3)](propagation-tail.md#2-one-zoom-without-an-interval-cutoff),
$`P_D=P+T^2N(v)H/720+o(T^2)`$ on fixed windows, with log derivatives.
The expansion is in **outer units**. Also
$`\psi(q)-\psi(p)=T\,d\psi(v)+O(T^2)`$ and $`s\to s_0`$.

Let $`C=\langle P,H\rangle_Q`$ be the real polarization of Q, $`D_*=Q(P')`$.
At fixed B use these constants for the windowed P,H, differentiating the
whole windowed P in the second constant. The multiplier of each squared
line in (B2) is $`\cos^2(\gamma(\psi(q)-\psi(p))/2)`$. Thus the leading
pair coefficient is the quadratic form

```math
 \lim_{T\downarrow0}\frac{J_B(p,q)}{T^2}
 =\frac{C_B}{360} N(v)-\frac{D_{*,B}}4 d\psi(v)^2 .
 \qquad\text{(B4)}
```

The same derivative bounds give dominated convergence, using
$`\sin^2 y\le y^2`$. After the zoom the cutoff can be removed: the flat
profile, tangent and derivatives decay at least as $`e^{-x}`$ on the right
and $`e^{2x}`$ on the left by the flat hyperbolic formulas. Convergence
through integrable derivatives suffices for both constants. No averaging
of phases *between* different intervals is used.

For any quadratic form M the average of $`s_0^j M(v,v)`$ is
$`A_j M(U,U)+B_j\,\mathrm{tr}_g M`$, U the lab velocity. With radial
null coordinates $`l=d-r,m=d+r`$, the [symmetrized pair law](propagation-tail.md)
on the unit square has weight $`6(m-l)^2(1-l)^2(1-m)^2`$. Integrate
$`(lm)^j(d^2+r^2/3)`$ and $`(lm)^j r^2/3`$ against it. Elementary
polynomial integrals give

```math
 (A_0,B_0)=(1/140,1/1050),\qquad
 (A_1,B_1)=(1/1400,1/16800).
```

Hence (B3) cancels the velocity and takes exactly the Lorentz trace:
$`A_0-10A_1=0`$, $`B_0-10B_1=1/2800`$. This is the only normalized
affine weight in s with that property. More generally, rotation and boost
invariance force any invariant linear functional on symmetric two-tensors
to be proportional to the trace (rotate away all but time and spatial
trace, then boost). It is **not** the only implementation; in particular
we have chosen to take a local linear contraction. The sign change in the
weight is necessary: positive averages cannot trace a Lorentzian tensor.
Since $`\mathrm{tr}_g N=-10S`$, the result is

```math
 \mathcal L=-\frac{C}{36}S-\frac{D_*}{4}\,g^{-1}(d\psi,d\psi).
```

## 3. Does the source have the right sign?

The answer depends on an arithmetic cross term. Put $`z=iq`$,
$`s'=2-z`$. At each positive ordinate q,

```math
 \begin{aligned}
 p_q&=\widehat P(q)=\frac{3q\,\zeta(s')}{\pi\sinh(\pi q/2)},\\
 b_q&=\frac{\widehat H(q)}{p_q}
   =s'-1-\frac{3(s'+3)}{\pi^2}\frac{\zeta(s'+2)}{\zeta(s')},\\
 A&=\sum|p_q|^2,\quad C=\sum|p_q|^2\Re b_q,
 \quad D_*=\sum q^2|p_q|^2 .
 \end{aligned}\qquad\text{(B5)}
```

Indeed the log density of each nonzero strength is a logistic derivative
centered at $`-\ln|\lambda|`$, with transform
$`(\pi q/2)|\lambda|^{-iq}/\sinh(\pi q/2)`$. Average with the [flat integer
weights](link-spectrum.md#2-why-a-four-dimensional-wave-gives-integers).
For the second line apply [the Mellin calculation of (C4)](link-curvature.md#3-a-nonzero-answer-at-every-flat-cancellation)
to h **without** the scale difference: transforming the negative log
derivative multiplies by z. First do this for $`0\lt\Re z\lt1`$, then
continue the integrable derivatives to the imaginary axis. The zeta
values used to compute amplitudes are in absolute convergence, not at
the zeros. The zeros specify *which lines to sum*. The first four give:

| q | Real part of b | Coupling if used alone |
| ---: | ---: | ---: |
| 14.1347 | −1.330320 | 1,351.64 |
| 21.0220 | −.174501 | 22,792.56 |
| 25.0109 | −1.720555 | 3,272.13 |
| 30.4249 | +1.154388 | −7,216.86 |

**Enclosure including the tail.** The [optional ball calculation](../scripts/verify-balance.py)
uses Arb through python-flint 0.8.0. It checks the count below 31, encloses
the four distinct ordinates and evaluates (B5). To bound the rest, the
classical paired Hadamard product for completed xi gives
$`\sum_{\Im\rho>0}\Re(1/\rho)=(2+\gamma_{\rm E}-\ln(4\pi))/4`$
where the sum runs over nontrivial zeros with multiplicity. Indeed take
the log derivative at zero, pairing by reflection and conjugation. All
terms are positive. On the critical line each real part is
$`1/(2(q^2+1/4))`$, so $`\sum_{q\ge31}q^{-2}\lt .03`$ even counting
only that subset. This estimate does not need RH.

Also allow the control $`P(x)\mapsto P(c x)c`$ and likewise H, with
$`c=1`$ or $`6/5`$, translating **after** rescaling. Evaluate p,b at
$`q/c`$ but keep the translation frequency q. For $`q\ge31`$,
$`|p_{q/c}|^2\le16 q^2 e^{-\pi q/c}`$ and $`|b_{q/c}|\le2q`$ by the
Euler bounds on zeta and its inverse at real parts 2 and 4. Multiply
the summands by $`q^2`$; the resulting envelopes are decreasing there.
The absolute tails for A,C and $`D_*`$ are at most
$`.03\cdot16\cdot31^4 e^{-31\pi/c}`$ times 1, 62 and 961 respectively.
For the original scale this gives, rounding A, C and the stiffness,

```math
 \begin{aligned}
 A&=1.80396\cdot10^{-17},\quad C=-2.39984\cdot10^{-17},\quad
 D_*=3.60414\cdot10^{-15},\\
 1351.6398202194&\lt K=-9D_*/C\lt1351.6398202196.
 \end{aligned}\qquad\text{(B6)}
```

This relies on the ball arithmetic and documented zero routines, not a
formal verification. **The sign is not automatic.** At $`c=6/5`$ we get
$`-9095\lt K\lt-9094`$, the opposite sign. The unit choice in (B1) has
a reason: rescaling every strength by a factor moves the profile by the
log of that factor, in the same units as the clock. The dilation changes
that dictionary, not just the origin. Reversing the sign of *both* clock
readings does nothing. Replacing the endpoint average by two separately
measured lengths removes the entire matter term. Subtracting P **inside**
the norm would lose the linear curvature term. These are physical choices.

## 4. Stationarity and a test that fails

Divide by the positive coefficient $`-C/36`$. Postulate stationarity of
the spacetime integral of the resulting scalar with physical volume, under
compactly supported inverse-metric and clock variations. Use fresh smooth
laws for the varied data, not the same fixed finite order. With
$`X=g^{ab}\partial_a\psi\partial_b\psi`$ the functional is now
$`\int(S-KX)\,dV_g`$. Varying volume gives
$`-g_{ab}\delta g^{ab}/2`$ times volume, varying S gives Ricci up to a
divergence, and integration by parts in the field variation gives

```math
 \begin{aligned}
 G_{ab}&=K T_{ab},\qquad
 T_{ab}=\partial_a\psi\partial_b\psi-\tfrac12 g_{ab} X,\\
 \Box_g\psi&=0,\qquad
 \mathrm{Ric}_{ab}=K\partial_a\psi\partial_b\psi .
 \end{aligned}\qquad\text{(B7)}
```

The last equation is trace reversal, not a separately imposed null
condition. Even just metric stationarity implies the wave equation for
smooth fields: Bianchi gives $`0=\nabla^aT_{ab}=(\Box_g\psi)\partial_b\psi`$.
Use the open set of nonzero gradient, the interior of its complement
(where the field is locally constant), then continuity. The energy density
in an orthonormal frame is half the sum of **all four** squared gradient
components. The source is conserved and has nonnegative null contraction.
K is dimensionless in these clock units; rescaling the field changes it.
There is no cosmological term after the specified flat subtraction.

**Back to the original signal.** In the normalization of the
[twice-forward tail (T4)](propagation-tail.md#3-which-arithmetic-class-contains-the-answer)
the geometric coefficient of the slow branch would now be

```math
 L=\frac{9K^2}{56}\,\mathbb E_n\big(d\psi(1,n)\big)^4 .
```

It is positive precisely where the clock gradient is nonzero. This is a
**prediction of (B7)** for another observable, not how the source was
defined. The signed, unaveraged first variation of the common profile in
(B4) retains the sign of a curvature contraction; the old tail cannot
recover it. Neither the stress nor the tail fixes the overall sign or
additive offset of the field.

**Failed shortcut.** Requiring (B4) itself to vanish for null v instead
would give $`\mathrm{Ric}(v,v)=(-15 D_*/C)d\psi(v)^2`$, a factor **5/3**
too large. Taking the scalar trace and varying it is not requiring local
cancellation of each reading. Even an on-shell null scalar can have both
S and X zero without either tensor vanishing. A zero action density is
not the balance law.

**What would falsify it?** The Ricci tensor must have rank at most one
and be positive semidefinite as a bilinear form. Isotropic nonzero dust
in standard GR, with positive rest density and zero pressure, already
violates this: its trace-reversed stress has four positive diagonal
entries in its rest frame. A variable clock on a flat metric also violates
(B7), yet [such consistent orders exist](thinning-clock.md#3-finite-tests-and-a-failure).
Thus (B7) is neither a general matter theory nor a consequence of the
kinematics. A constant clock allows vacuum radiation and multiple smooth
vacuum continuations. Nothing here forces stationarity.

## 5. Checks and precedents

[Diagnostic](../arithmetic_balance.py) and [tests](../test_arithmetic_balance.py).
Direct high-precision real-scale integration checks the first complex line
and its tangent. An independent de Sitter [radial compression](link-curvature.md)
uses the full log-density multiplier on its nonzero modes. For curvature
parameter step .0001 compute three times the fractional change in length
divided by the step: the predicted infinitesimal value is $`C/A`$ by
(C3). At depths 16, 32, 64, 128 and 256 the four-line estimate is
−1.28432, −1.19953, −1.29252, −1.32112, −1.32888 versus −1.33032.
This is a cross-check, not justification for exchanging limits.

A separate null-square and sky quadrature uses the **linearized** input
profile with exact phase and length. For Ricci diagonal (−6,2,2,2) and
clock differential (.03,.01,.02,0), the normalized trace at spans
.5, .25, .125, .0625 and .001 is 8.98367, 11.64849, 12.31743, 12.48484,
12.54064 versus the limit 12.54066. The tests also boost the inputs.
This is not curved finite-order validation. The [failed individual zeta
dip test](link-spectrum.md#7-finite-checks) and [failed relative-mode
test](curvature-readout.md) are not repaired by these calculations.

There is substantial prior art. Compare [Sverdlov and Bombelli,
(18)–(21) and (31)](https://arxiv.org/abs/0801.0240) for separating
Lorentz scalars with interval averages and distinct scalar and gravitational
Lagrangians, [Chamseddine and Connes](https://arxiv.org/abs/hep-th/9606001)
for the spectral action idea, and [Liu, §5.1 and §3](https://doi.org/10.83249/mvtd-rz28)
for translated arithmetic seams and a separate canonical constraint route.
The proposed combination here is the unmarked thinning field, coherent
link-pressure length, signed trace and its particular spectral coefficient.
The field equations and the variation of the resulting local action are
standard. Other quadratic comparisons could also generate these two terms.
No priority claim.
