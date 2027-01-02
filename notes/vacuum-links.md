# Can two passes over the links detect a vacuum wave?

**Written research draft, not independently reviewed or Lean-verified.**
Yes in a specified plane-wave laboratory in the dense limit. A wave can
change shape while every component of its Ricci tensor is zero. The
[expanding control](curvature-readout.md) is therefore not a sufficient
test. Here a scalar made from the **vectors** in the [link spectrum](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-spectrum.md)
calculation vanishes in the flat limit but is positive for every nonzero
smooth vacuum plane-wave profile in the class below, even with rotating
axes. It does not require marked events or directions. This does **not**
assert that all pairs of waves can be distinguished, that the zeta dips
have been resolved, or that this is the continuum scalar Green function in
an arbitrary vacuum metric.

## 1. What gets measured

Write B for the real skew operator (L1), normalized on N points. Use the
all-ones vector here, dividing squared norms by N at the end. Write P and Q
for the fractions of the **other** points in each event's past and future,
respectively. Form

```math
 \begin{aligned}
 f&=B\mathbf1,\qquad g=B f,\qquad
 m_2=\langle f^2\rangle,\quad m_4=\langle g^2\rangle,\\
 Z&=\left\langle\left[g-\frac{\pi^2}{3}
   \left(2(\sqrt P-\sqrt Q)^2-\sqrt P-\sqrt Q\right)\right]^2\right\rangle.
 \end{aligned}\qquad\text{(V1)}
```

Angle brackets are event averages. The first two measurements are moments of the
constant-source spectral measure. Z uses more than that measure: it checks
**where** the two-pass response goes. It is not a fit. In a flat diamond
with null coordinates $`0\lt u\lt v\lt1`$, the square roots of the two
probabilities are $`uv`$ and $`(1-u)(1-v)`$. Expand the [pointwise
resolvent (L5)](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-spectrum.md#what-converges) to second order. The
term subtracted from g is exactly the flat answer, and
$`f=\pi(\sqrt P-\sqrt Q)`$ there. Hereafter the letters also denote their
continuum versions. No BDG gravitational weight is changed or tested.

## 2. Integrate out the transverse disks

Use the plane-wave coordinates and sign of [the Jacobi reduction](horizon-orders.md#4-an-explicit-vacuum-control-a-signal-smaller-than-every-power),
now denoting the first null coordinate by t and the second by v:

```math
 ds^2=-2\,dt\,dv+|dX|^2+X^T H(t)X\,dt^2,
 \qquad X\in\mathbb R^2,\quad H^T=H,\quad \mathrm{tr}\,H=0.
```

Take smooth H of operator norm at most 9 on [0,1] and tips on the axis at
$`t=v=0,1`$. This sufficient size restriction, below $`\pi^2`$, makes all
Dirichlet forms strictly positive by Poincaré. The metric is Ricci flat;
its tidal matrix is nonzero where H is nonzero. This is a local control,
**not** an asymptotically flat collapse simulation. Changing the upper v
span to L rescales X by $`\sqrt L`$ and v by L, preserving order, multiplying
volume by $`L^2`$ and leaving the normalized measurements unchanged.

For $`a\lt b`$ let $`U_a(b)`$ solve $`U''=HU`$, $`U_a(a)=0`$,
$`U_a'(a)=I`$. Define

```math
 D(a,b)=\sqrt{\det U_a(b)},\quad
 r(a,s,b)=\frac{D(a,s)D(s,b)}{D(a,b)},\quad
 F(a,b)=\int_a^b r(a,s,b)\,ds.
```

Use positive square roots (no conjugate points). Write S for the minimum
of half the transverse action $`\int (|X'|^2+X^THX)dt`$ at fixed endpoints.
The interval between two events with first null coordinates a,b has
positive slack $`l=\Delta v-S`$ exactly when chronological. Its volume is
$`\pi l^2 F(a,b)`$. Indeed, the cost of imposing position X at s above the
unconstrained minimum is a positive quadratic form centered at the
minimizing path with Hessian W. Its inverse has determinant $`r^2`$:
the mixed endpoint Hessian on a segment is $`-U_a(b)^{-1}`$ (differentiate
the initial slope); the mixed block after eliminating s is the negative
product of the two mixed blocks with $`W^{-1}`$ between them. Integrating
v and this transverse ellipse gives the volume formula. This is the
one-cut calculation from (H5), with determinants also for coupled axes.

For the whole diamond write $`W_t`$ for that cut Hessian and set
$`\xi=W_t^{1/2}X/\sqrt2`$. Let A and C be the past and future slacks at
the event. Then $`A+C+|\xi|^2=1`$. The t density is $`r(0,t,1)/F(0,1)`$;
conditional on t the four quantities $`(A,C,\xi_1^2,\xi_2^2)`$ have
Dirichlet parameters $`(1,1,1/2,1/2)`$, with independent fair signs on the
last two coordinates before squaring. This follows by polar integration
and uniformity of v in its allowed interval. In particular

```math
 P=A^2 F(0,t)/F(0,1),\qquad Q=C^2 F(t,1)/F(0,1).
```

### The link cone, not the usual curved propagator

Put $`k=\pi/(3\sqrt{F(0,1)})`$. Define the incoming and outgoing weights
and their integrals by

```math
 \begin{aligned}
 w_-(s,t)&=r(0,s,t)/\sqrt{F(s,t)}, & I(t)&=\int_0^t w_-(s,t)\,ds,\\
 w_+(s,t)&=r(t,s,1)/\sqrt{F(t,s)}, & J(t)&=\int_t^1 w_+(s,t)\,ds,\\
 f(t,X,v)&=k\big(A I(t)-C J(t)\big).
 \end{aligned}\qquad\text{(V2)}
```

For the incoming integral use a predecessor at s and integrate its slack
l to the receiving event, with normalized interval volume
$`l^2F(s,t)/F(0,1)`$. At zero slack the transverse disk has area
$`2\pi A r(0,s,t)`$. The conditional mean link factor is
$`(1-l^2F(s,t)/F(0,1))^{N-2}`$. Changing to
$`l\sqrt{NF(s,t)/F(0,1)}`$ gives the half-Gaussian integral. With the
normalization in (L1) this yields $`k A w_- ds`$ times the **uniform disk
average** on that cone. Reverse for the outgoing term. Use the resulting
operator also for the second pass, not an assumed curved Huygens law.

### Two passes and the missing angular information

On the incoming cone at s the mean earlier transverse position is
$`U_0(s)U_0(t)^{-1}X`$. In the normalized coordinates this is
$`M\xi`$, with

```math
 M=W_s^{1/2}U_0(s)U_0(t)^{-1}W_t^{-1/2}.
```

The disk fluctuations about that mean depend on A,s,t but not on the
direction of $`\xi`$. The earlier past slack averages to $`A/2`$ by
uniform disk area; the earlier future slack is one minus that past slack
and the squared normalized transverse radius. Thus the only angular part
of the incoming contribution to g is the angular part of

```math
 k^2 A\,\xi^T\left(\int_0^t w_-(s,t)J(s) M^T M\,ds\right)\xi.
 \qquad\text{(V3)}
```

The outgoing counterpart is proportional to C with its own matrix. Both
multipliers are positive in the interior. The flat prediction in (V1) has
no dependence on the direction of $`\xi`$ at fixed A,C,t.

**Rigidity argument.** Suppose the limiting Z vanishes. By continuity the
squared discrepancy must vanish throughout the interior. Vary A and C in
their open triangle, retaining all angular directions. Since the two
trace-free parts enter with coefficients A and C, they must vanish
separately. In particular the matrix in (V3) is scalar. Set
$`U=U_0`$, $`K(t)=U(t)^T W_t U(t)`$. Conjugating the scalar identity gives

```math
 \int_0^t w_-(s,t) J(s) K(s)\,ds=c(t)K(t),\qquad c(t)>0.
```

Divide by the trace. Each entry of $`K(t)/\mathrm{tr}\,K(t)`$ is a
strictly positively weighted average of that entry over its entire past.
The limiting matrix at zero is $`I/2`$, since $`U(t)\sim t I`$ and
$`W_t\sim I/t`$. A continuous scalar function with this averaging property
is constant: any strict gain over the initial value gives a maximum on a
closed prefix attained at positive time, contradicting the average, and
likewise for a loss. Thus K is scalar everywhere.

To finish, let $`S_L=U'U^{-1}`$ and let $`S_R`$ be the analogous logarithmic
derivative of the solution vanishing at the right tip. Both are symmetric
by the Wronskian, both solve $`S'=H-S^2`$, and $`W_t=S_L-S_R`$ by the
action gradient. Differentiation, without assuming commutation, gives

```math
 K'=U^T W_t^2 U=K(U^TU)^{-1}K.
```

Consequently $`U^T U`$ is scalar. In $`U=b O`$ with O orthogonal, symmetry
of $`U'U^{-1}`$ forces O constant. Then $`H=U''U^{-1}`$ is scalar and
trace-free, hence zero. Conversely the flat identity gives Z zero. This
proposed **if and only if** is for this class, not for arbitrary Ricci-flat
metrics. Rotating all transverse coordinates, for instance, cannot be
detected without marks. If one wants to distinguish two nonzero waves, the
argument by itself gives no such theorem.

## 3. The individual-order limit

The following gives convergence in probability, not a useful count bound.
Conditional on a tip the single-link integrals of bounded continuous
inputs converge by the slack substitution above. For domination,
$`D(a,b)/(b-a)`$ and $`F(a,b)/(b-a)^2`$ are bounded above and away from
zero by smooth dependence and the diagonal limits. The disk area is
$`2\pi(A-l)r(0,s,t)`$ on the incoming side, so the shrinking radius
cancels the possible $`1/(t-s)`$ Jacobian singularity. The same domination
works in products for two proposed incoming links: the union volume is
at least the average. For almost all limiting disk points the two null
segments ending at the tip have distinct generators, so the proposed
predecessors are unrelated and their two intervals have intersection
volume $`o(1/N)`$. Indeed their interiors concentrate along the generators
by the quadratic action deficit. The normalized cut density of each is
$`r(s,u,t)/F(s,t)`$, independent of slack, with no atom at the tip.
Discard arbitrarily short terminal pieces, after which the tubes separate.
Thus the joint empty probability tends to the product, and the same-row
variance vanishes after normalization (the repeated-point term is
$`O(N^{-1/2})`$). Reverse time and average over the receiving event. This
proves the mean-square row approximation for inputs 1 and f; (V2) is
bounded and continuous in the interior.

For the second pass one cannot assume fresh links. Let $`d_i`$ be total
incident link degree. For every fixed j, the normalized degrees
$`d_i/\sqrt N`$ have uniformly bounded jth moments: use falling factorials,
the union lower bound by the average of j interval volumes, and the same
one-link integral with N divided by a constant. The first-pass errors
$`e_i`$ therefore tend to zero also in mean fourth power by interpolation.
Cauchy–Schwarz gives, up to constants,

```math
 \langle |B_N e|^2\rangle\le \frac1N\sum_j |e_j|^2
     \left(\frac1N\sum_{i\sim j}d_i\right).
```

The average square of the parenthesis is bounded by a constant times
$`\langle d^4\rangle/N^2`$ by Cauchy–Schwarz on neighbors and
$`d_j d_i^2\le(d_j^3+2d_i^3)/3`$. Thus the expected error goes to zero.
Finally the empirical past and future fractions are binomial averages
conditional on the event; square roots are uniformly continuous. Use the
law of large numbers on the continuum values. This gives (V1) in the limit
also under Poisson sampling by conditioning on the count.

## 4. Quantitative checks

For a diagonal profile write $`b_i(a,b)`$ for the two Jacobi entries.
For $`s\lt t`$ the squared transverse transfer factors in (V3) are
$`d_i^2=b_i(0,s)b_i(t,1)/(b_i(0,t)b_i(s,1))`$. The corresponding squared
noise radii are $`A(1-d_i^2)`$ by the two-solution determinant identity.
Thus on the earlier disk

```math
 \mathbb E A_s=A/2,\qquad
 \mathbb E C_s=1-\sum_i d_i^2\xi_i^2-A(1-\textstyle\sum_i d_i^2/4).
```

Reverse indices and slacks for the later disk. This gives g as a quadratic
in the four Dirichlet variables. [Quadrature](../vacuum_link_limit.py)
integrates its square and the square of its residual by Dirichlet moments,
using Gauss integration for the remaining cuts. [Tests](../test_vacuum_links.py)
also check the following weak constant-profile predictions for
$`H=e\,\mathrm{diag}(1,-1)`$:

```math
 \frac{m_2}{\pi^2/15}=1-\frac{11}{5292}e^2+O(e^4),\qquad
 Z=\frac{\pi^4}{1749600}e^2+O(e^4).\qquad\text{(V4)}
```

Indeed on a segment of length l, D is the geometric mean of the hyperbolic
sine and sine solutions and $`D/l=1-e^2 l^4/180+O(e^4)`$. Substitution
gives $`F/(l^2/6)=1+e^2 l^4/252+O(e^4)`$ and
$`I(t)/(\sqrt6 t/2)=1+121 e^2t^4/37800+O(e^4)`$, with reversed J. Integrate
$`r(0,t,1)(I^2+J^2-IJ)`$ and multiply by $`\pi^2/(54F(0,1)^2)`$ to get
the first result. The relative linear variations of the squared transfer
factors are $`\mp(t-s)/3`$. In the pointwise residual this leaves just

```math
 -\frac{e\pi^2}{18}\,t(1-t)[tA+(1-t)C](\xi_1^2-\xi_2^2)
```

to first order. Square and integrate using the above Dirichlet law and
$`6t(1-t)dt`$. Odd terms in the integrated results vanish by axis exchange.
The sensitivity is quadratic, not linear in wave amplitude.

### Two smooth futures of one past

Use the same diagonal profile times zero through t=1/4 and
$`\exp(-1/(16(t-1/4)))`$ thereafter. The wave and flat metric agree to all
orders on the front. The constant control in (V4) is **not** switched on
this way. The code solves the Jacobi equations using DOP853, using zero
potential before the sheet. Deterministic values (order 20, checked also
at 32 and 56; rounded):

| Front amplitude | Relative volume at unit span | Second moment | Fourth moment | Z |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | .657974 | .618470 | 0 |
| 1 | 1.001797 | .657371 | .617253 | .00002428 |
| 9 | 1.212067 | .589007 | .489790 | .004740 |

For the [finite experiment](../vacuum_links.py), compare zero and 9. Set the
upper v span in each to the inverse square root of the relative volume so
both diamonds have **equal physical volume** and the same total count N.
The choice of laboratory is external, as with the flat diamond. The common
old ideal between the origin and the axial tip $`(t,v)=(1/4,3/4)`$ fits in
both diamonds and has relative volume 9/256. Draw its count once from the
binomial law and its locations once from flat physical volume. Fill the two
complements independently at the remaining count with their respective
physical volume laws. This couples two ordinary fixed-count samples with
**exactly the same old ideal**. The ideal is not the entire pre-front part
of either laboratory; future-tip cuts can change that part. There is no
claim about a global maximal development or a fixed identification of the
remaining events.

For sampling, thin a beta(2,2) Poisson proposal of mean $`N/D(0,1)`$ by
$`D(0,t)D(t,1)/(t(1-t))`$, draw slacks and disk coordinates as above, and
rescale the upper span. For fixed counts take successive independent
accepted points in the requested region. The envelope follows from
$`D(a,b)\le b-a`$: the Riccati equation gives
$`D''/D=-\mathrm{tr}((S_L-\mathrm{tr}(S_L)I/2)^2)/2\le0`$ in the second
variable with the left endpoint reset to a. For relations the diagonal code
uses optical coordinates $`z_i=X_i/b_i(0,t)`$ and
$`\theta_i=c_i(t)/b_i(0,t)`$ with complementary solution c of initial
position one and slope zero. For increasing t the required increase of A is
more than half the sum of squared z differences divided by the corresponding
**decreases** of $`\theta`$, by completing the action square and using the
Wronskian. The tests compare directly with the endpoint action.

Sixteen pairs per size, seeds `[20270122,N,trial,stream]`. Stream zero
supplies the common ideal, streams one and two the complements. The earlier
Poisson pilot (`--matched` omitted, seed prefix 20270121) used the same
coordinate span and **different** total volumes; its counts were a possible
confound. Only the matched run is tabulated here.

| N | Common old count | Mean second, flat / wave | Mean fourth, flat / wave | Mean Z, flat / wave |
| ---: | ---: | ---: | ---: | ---: |
| 2,048 | 57–86 | .49827 / .42934 | .35264 / .25942 | .06752 / .07547 |
| 8,192 | 252–310 | .57189 / .50635 | .46539 / .36130 | .02809 / .03506 |

At 8,192 the second-moment ranges were .55745–.58174 versus
.49621–.51828. Both second and fourth moments were smaller in the wave
in all 32 matched pairs. Z was larger in 13/16 and 15/16 respectively, but
has substantial background even in flat samples; the raw ranges overlap.
This is a descriptive comparison of a **strong** wave and flat space, not a
calibrated classifier for weak waves. It uses the full orders after the
crossing. It does not predict which continuation occurs from the past.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python vacuum_link_limit.py
.venv/bin/python vacuum_links.py --matched --size 2048 --trials 16
.venv/bin/python vacuum_links.py --matched --size 8192 --trials 16
.venv/bin/python -m unittest -v test_vacuum_links
```
