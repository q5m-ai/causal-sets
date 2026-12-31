# When does a rough joint have a finite BDG limit?

**Written argument for [#24](https://github.com/q5m-ai/causal-sets/issues/24)
and [#156](https://github.com/q5m-ai/causal-sets/issues/156).** Not a Lean
asymptotic theorem or independent review. One face must be smooth and
uniformly spacelike. The opposite face can be **any** achronal graph, with
no finite-sheet, regular-contact, or even existence-of-area-density premise.
The metric can be any smooth positive conformal rescaling of Minkowski space,
in any integer spacetime dimension at least two. The answer is an **if and
only if** in terms of geometry, not a presupposed expansion of the pair integral.
Section 7 removes the global strict graph requirement, in particular for the
smooth spacelike core in this ambient spacetime.

The two ideas are to measure a joint by the first variation of a strip on
one face, and to average over scales to undo a signed cancellation. The
average is used to prove *necessity*, not to change the observable. Compare
[the regular and finite-sheet arguments on the research branch](https://github.com/q5m-ai/causal-sets/blob/113f83d099449221fdacf20a404d57f5939e896d/notes/null-floor-level-matching.md).
Below the smooth-field calculation is included so the only analytic inputs
needed from the repository are the [dimension kernel identities](dimension-kernels.md#4-a-dimension-dependent-reduced-kernel-and-its-normalization).

## 1. A geometric test before doing any pair integrals

Use signature $`(+,-,\ldots,-)`$, $`g=\Omega^2\eta`$ on Minkowski space,
$`A=\Omega^d`$, $`d\mu=A\,dq`$, and the [curvature convention and actual
minimal-layer observable](general-contract.md#2-independent-action-order-and-geometric-target).
Fix smooth positive $`\Omega`$, a smooth globally $`\lambda`$-Lipschitz
function $`f`$ with $`\lambda\lt1`$, and a 1-Lipschitz $`b`$. Require only
that the following open region be nonempty and bounded:

```math
 F=\{t>f(x)\},\qquad P=\{t\lt b(x)\},\qquad M=F\cap P.
```

The first set is future closed under causal propagation, the second past
closed. In particular every ambient interval with endpoints in M lies in M.
For a fixed later endpoint in M the **only** restriction on earlier causal
partners is F. This is not additivity of an action over patches.

Let $`S=\partial F`$, $`n`$ its future g-unit normal and $`dS`$ its induced
positive area. From $`y\in S\cap P`$ follow the straight ray $`y+hn(y)`$
in these coordinates, until it first leaves P. Call this height $`H(y)`$,
truncated at any sufficiently small fixed $`h_0>0`$. The height parameter
has unit proper speed at zero, not necessarily elsewhere. Define **(N1)**:

```math
 V(r)=\int_{S\cap P}\mathbf1_{\{0\lt H\le r\}}\,dS,
 \qquad B=\frac12\int_M R_g\,d\mu.
```

The ray starts inside P and is future timelike; the defining height of P
strictly decreases along it. The exit is measurable, and the domain has
compact closure. Use a compact floor patch with a buffer around this closure.
The normal map is injective there for small height by the inverse function
theorem and compactness (any colliding sequence with heights tending to zero
has coincident base limits). The volume Jacobian relative to $`dS\,dh`$ is
smooth with $`J(y,0)=1`$. A sufficiently small collar covers all points of M
near S. Rays from outside P do not enter P. Replacing these rays by g-normal
geodesics changes small exit heights by $`O(H^2)`$: the displacement changes
by that amount and the timelike margin is uniform on the patch. Thus the
existence and value of the linear density do not depend on this choice.

**Normal-tube theorem (N2).** With $`\varepsilon=\rho^{-1/d}`$ and the original
signed reduced plane kernel $`G_d`$ at density one,

```math
\begin{aligned}
 \mathcal A_{\rho,d}(M,g)
 &=B+\int_{(0,h_0]}\varepsilon^{-1}G_d(h/\varepsilon)\,dV(h)+o(1),\\
 \lim_{\rho\to\infty}\mathcal A_{\rho,d}=B+L\quad &\Longleftrightarrow\quad
 \lim_{r\downarrow0}V(r)/r=L\qquad (L\text{ finite}).
\end{aligned}
```

The error in the first line is **absolute**, without first assuming a bound
on the tube density. The same statements hold for the original Poisson
expectation by §6. Time reversal exchanges floor and roof. No smoothing of
an individual sprinkling, changing angles with density, or assumption of a
finite atlas on the rough face is involved.

For a smooth transverse contact let $`U=b(x)-t`$. The tangential differential
of H at the joint from the positive side is $`d_SU/(-dU(n))`$. Coarea on S
therefore gives the joint weight

```math
 \frac{-dU(n)}{|d_SU|}
 =\frac{-dU(n)}{\sqrt{dU(n)^2-g^{-1}(dU,dU)}}
 =\begin{cases}\coth\theta & \text{spacelike roof},\\1&\text{null roof} .\end{cases}
```

Here the norm on S uses minus the induced metric. This proves the variable
angle and screen interpretations with the **intrinsic** joint measure,
including counting measure in 2D. For instance the smooth floor zero and
roof $`a(1-\sum_i x_i^2/b_i^2)`$ on the ellipsoid, continued by zero outside,
work for $`2a\lt\min b_i`$. Unequal axes give different weights; taking
$`\Omega=1+t^2`$ gives strictly positive bulk for sufficiently small a.
Only the inner germ is needed for one-sided coarea. With arbitrary contacts
(N1) counts *all positive sides*; ordinary area of a set of contact points
need not describe it.

## 2. Smooth fields, including the normalization of the adjoint

Write $`a,\beta,c,K,m`$ for the [dimension-d constants and kernel](dimension-kernels.md#2-actual-action-coefficients-and-finite-density-expectation).
Define the past operator on compactly supported fields by

```math
 T_\varepsilon u(q)=\varepsilon^{-2}\left[a u(q)-\beta\varepsilon^{-d}
 \int_{p\preceq q}u(p)K(\varepsilon^{-d}\mu(I[p,q]))\,d\mu(p)\right].
```

For smooth u, locally uniformly in q, both this operator and its future
adjoint tend to $`\Box_g u+R_g u/2`$. Here are details of this input,
including why a small proper time is not treated as a small coordinate lag.
Put $`p=q-\ell v`$, $`v=(1,\sqrt{1-\xi}\,\omega)`$, $`0\le\xi\le1`$,
$`\omega\in S^{d-2}`$. The Jacobian is
$`\ell^{d-1}(1-\xi)^{(d-3)/2}/2`$. The **whole** interval volume is
$`c\ell^d\xi^{d/2}D`$, D the mean of A on the boosted unit rest diamond.
Indeed from its midpoint the time/longitudinal map has diagonal entries
$`\ell`$ and both off-diagonal entries $`\ell\sqrt{1-\xi}`$; the transverse
coordinates are multiplied by $`\ell\sqrt\xi`$.
Transverse reflection makes the average smooth at $`\xi=0`$ (Taylor to
arbitrary even order, or smooth even factorization). All needed mixed
bounds hold on compact lag ranges. At 1 only lag derivatives are needed.
With $`D_v=v^\alpha\partial_\alpha`$ and flat contractions, the rest-diamond
moments give

```math
 D=A-\tfrac12\ell D_v A+\ell^2\left[
 \frac{d+2}{8(d+1)}D_v^2 A-\frac{d\xi}{8(d+1)(d+2)}\Box_\eta A\right]+O(\ell^3).
```

In fact the centered time and individual spatial variances are respectively
$`1/[2(d+1)(d+2)]`$ and $`d/[4(d+1)(d+2)]`$ by integrating balls of
radius $`1/2-|t|`$. In particular D stays strictly positive.

For clarity, Mellin invert K on $`0\lt\Re s\lt2/d`$. The integrand apart
from $`(c\rho)^{-s}\widehat K(s)/2`$ is the integral of

```math
 \ell^{d-1-ds}\xi^{-ds/2}(1-\xi)^{(d-3)/2}
 (Au)(q-\ell v)D^{-s}\,d\ell\,d\xi\,d\omega,
 \quad \widehat K(s)=\Gamma(s)\prod_{j=1}^m(1-ds/(2j)).
```

Initial Fubini is absolute. Split at a fixed small lag with a smooth cutoff
one near zero. Subtract the lag Taylor terms through degree two with this
cutoff, and at the null end subtract the first m powers (degrees zero to
m−1) in each coefficient and the lag remainder. On the short null corner
the double remainder is bounded by a polynomial in $`|s|`$ times
$`\ell^{d+2-d\Re s}\xi^{m-d\Re s/2}`$. The long part needs only the null
subtraction. The opposite angular endpoint is integrable even for d=2.
Thus up to $`\Re s\lt\min(1+3/d,2(m+1)/d)`$ the only possible poles are
simple null factors, killed by the kernel zeros, and simple diagonal factors
$`1/(d+j-ds)`$, $`j=0,1,2`$, including products before cancellation.
All estimates are uniform on compact endpoint sets; Gamma decay permits
shifting strictly past $`s_*=1+2/d`$. The shifted remainder is little-o
**after** multiplication by $`\rho^{1+2/d}`$.

In the spherical average the constant angular factor gives

```math
 E(s)=\widehat K(s)\mathrm B(1-ds/2,(d-1)/2)
 =\frac{\Gamma(s)\Gamma((d-1)/2)\Gamma(m+1-ds/2)}{m!\,\Gamma((d+1-ds)/2)}.
```

An extra factor $`\xi`$ multiplies this by $`(2-ds)/(d+1-ds)`$, equal
to d at $`s_*`$. Thus at that pole averaged second directional derivatives
contract with $`\eta`$ since the spatial multiplier is $`(1-d)/(d-1)`$.
Writing $`S_{d-2}`$ for the sphere area, the constants
$`\beta S_{d-2}c^{-s}E(s)/(2d)`$ at the three diagonal poles are
$`a,0,-2`$, respectively, by the Gamma recurrence and the two parity
normalizations. The first cancels the point once. The last, with the minus
from the pair term, gives, for $`W=Au`$,

```math
 A^{-s_*}\left[\Box_\eta W-s_*\frac{\partial W\cdot\partial A}{A}
 -\frac{W\Box_\eta A}{dA}+\frac{s_*(s_*+1)W(\partial A)^2}{4A^2}\right].
```

Expanding gives the claimed operator: the scalar term is
$`(d-1)\Omega^{-2}[\Box_\eta\log\Omega+(d-2)(\partial\log\Omega)^2/2]`$,
which is half the conformal scalar in our convention. Reversing time only
changes the vanished linear term. This smooth calculation agrees with
[NF-d](https://github.com/q5m-ai/causal-sets/blob/113f83d099449221fdacf20a404d57f5939e896d/notes/regular-null-front-limit.md#7-continue-through-the-dimensional-producer-and-complete-assembly);
it does not differentiate a discontinuous roof.

## 3. A signed estimate at the smooth face

Choose smooth compact $`\chi=1`$ on a neighborhood of the closure of M and
of the buffered collar. By containment, on M the actual action density is
$`T_\varepsilon(\chi\mathbf1_F)`$. Separate the smooth part exactly:

```math
 D_\varepsilon=T_\varepsilon(\chi\mathbf1_F)-\mathbf1_F T_\varepsilon\chi.
```

It vanishes outside F up to null sets. Inside, it is the **positive-prefactor**
pair integral over earlier points outside F with weight $`\chi`$; K is still
signed. By §2 the smooth part integrated on M tends to B. On any compact
subset inside F away from S the missing-partner term is $`O(\varepsilon^{2m-d})`$.
Indeed lags are bounded away from zero. Near the null direction change
$`\xi`$ to $`w=\ell^2\xi D^{2/d}`$ and lag to the signed floor gap of p.
At zero phase the latter lag derivative has magnitude at least
$`1-\lambda`$ in the original coordinates. Smooth cutoffs and compactness
give a uniformly smooth phase density after integrating the fixed half-line
in the gap (use finitely many inverse charts). Taylor through degree m−1;
all those moments of $`K(c w^{d/2}/\varepsilon^d)`$ vanish on the half-line.
The remainder costs $`O(\varepsilon^{2m+2})`$ before the pair prefactor.
The positive-phase complement and subtracted tails are exponentially small.
This also proves the far estimate uniformly *in* the collar with a smooth
cutoff away from small lags.

For the near part use affine Lorentz coordinates at y scaled to make
$`g(y)=\eta`$, with time axis n. Now $`q=(h,0)`$, the local density is one
at zero and the floor is $`t=l_y(x)`$ with vanishing constant and linear
terms. In these coordinates compare with the entire flat missing half-space
$`\ell\ge h`$, taking the spatial integral first. Its contribution is

```math
 \beta\varepsilon^{-2}\int_{h/\varepsilon}^\infty F_d(t)\,dt
 =\varepsilon^{-2}G_d'(h/\varepsilon),
```

by the signed slice mass. The [slice tail](dimension-kernels.md#4-a-dimension-dependent-reduced-kernel-and-its-normalization)
gives $`G_d'(u)=O((1+u)^{-4})`$; this is an iterated integral, not an
absolute integral over the whole infinite cone.

Here is the bound that allows arbitrary truncation by P. Define **(N3)**:

```math
 E_\varepsilon(y,u)=\varepsilon\left[J(y,\varepsilon u)
 D_\varepsilon(y+\varepsilon u n)-\varepsilon^{-2}G_d'(u)\right],
 \qquad 0\lt u\lt h_0/\varepsilon.
```

Extend it by zero above this range. It has a pointwise limit for fixed y,u
and is bounded by $`C(1+u)^{d-1-2m}`$, integrable in either parity.
To see both claims, use a smooth dyadic partition in lag, with scales
$`r=2^j\varepsilon`$, and a common fixed smooth small-lag cutoff. On each
shell $`\ell=r t`$, $`1/2\lt t\lt2`$. Only $`h\le C r`$ contributes in
either domain. With $`b_0=h/r`$ held fixed in this bounded range, the
missing side is

```math
 t+r^{-1}l_y(-rt\sqrt{1-\xi}\,\omega)\ge b_0.
```

The perturbation of t is smooth in r down to zero, of size $`O(r)`$ with
all required t and near-zero $`\xi`$ derivatives. Near that end change
angular variable to $`z=t^2\xi D^{2/d}`$ and t to the left side of the
inequality. At r=0 the second coordinate is t and the angular derivative
of the first is $`t^2`$. Thus on a common small angular collar these are
uniformly invertible coordinates: invert the angular variable first and
then the strictly increasing second coordinate. Use smooth shell and
angular cutoffs, extending by zero at their outer edges. The threshold is
now fixed. The integrated density difference from r=0 is $`O(r)`$ in
$`C^m`$ in z, by bounded mixed derivatives on fixed compact sets. Here the
same shell cutoff is used on both sides, including the outer lag cutoff.
This comparison includes the endpoint volume density, J and the actual
interval mean D. Away from $`\xi=0`$ one can instead
change t alone: differentiating the kernel costs at most a polynomial in
$`(r/\varepsilon)^d`$ times an exponential for large ratios; the possible
angular singularity at 1 is integrable.

For $`r\ge\varepsilon`$ subtract the degree m−1 Taylor polynomial in z on
the entire half-line against the m exact zeros. For smaller shells just use
boundedness and the fixed-domain comparison. The **N3** shell error is at most

```math
 C(r/\varepsilon)^{d+1}\min\{1,(\varepsilon/r)^{2m+2}\}.
```

These are summable and, starting at $`r\ge h/C`$, give the asserted envelope.
The physical far part costs $`O(\varepsilon^{2m-d+1})`$ in N3 by the earlier
estimate. The flat far part, with $`h_0`$ below the transition, costs
$`O(\varepsilon^3)`$ by the slice tail. Both fit the same envelope for
$`u\le h_0/\varepsilon`$. For fixed j and u the scaled difference has a
limit by ordinary first differentiation in r on the fixed domains just
constructed, since $`b_0=2^{-j}u`$ and the kernel scale are fixed. Dominated
summation proves existence of the N3 limit E. The dyadic shells are only
an estimate; there is no density-dependent deletion of partners.

## 4. Why the apparent extra face term is zero

A bound alone in (N3) would allow a finite face term. Test the exact
difference against any smooth $`\psi`$ supported inside the buffered collar
across S. By finite Fubini, the adjoint calculation in §2, and Green's
formula with the **past** outward normal,

```math
 \lim_{\varepsilon\downarrow0}\int\psi D_\varepsilon\,d\mu
 =\int_F(\chi\Box_g\psi-\psi\Box_g\chi)\,d\mu
 =-\int_S\partial_n\psi\,dS .
```

The leading term of N3 alone has exactly this distributional limit:
$`G_d(0)=G_d(\infty)=0`$ and $`\int_0^\infty uG_d'(u)\,du=-1`$ by unit
mass and the tails. Taylor in h is justified by the finite absolute second
moment of the derivative. Therefore $`\int_0^\infty E(y,u)\,du=0`$ for
almost every y, since the smooth trace of the test is arbitrary. We needed
the volume Jacobian **inside** N3 for this conclusion.

Now truncate by the real roof. For fixed u the mask
$`\mathbf1_{\{\varepsilon u\lt H(y)\}}`$ tends to one on $`S\cap P`$;
outside it the whole fibre is absent. Dominated convergence in N3 shows
that the integrated error still vanishes. The leading derivative integrates
exactly to $`\varepsilon^{-1}G_d(H/\varepsilon)`$. Heights capped at
$`h_0`$ contribute $`O(\varepsilon^2)`$ by the kernel tail. Together with
the far and smooth terms this proves the first line of N2, including all
cutoff complements. Any ordered endpoint partition sums back to the same
integral before the limit; the physical point occurs once.

## 5. Removing the sign problem without assuming linear growth

Put $`C=d c^{2/d}/\Gamma(2/d)`$ and $`P_d^+(t)=Ct e^{-ct^d}`$, of unit
mass. In odd dimensions $`G_d=P_d^+`$. In even dimensions we have **(N4)**:

```math
 \int_0^1\sqrt v\,G_d(\sqrt v\,t)\frac{dv}{\pi\sqrt{v(1-v)}}=P_d^+(t).
```

Indeed for $`0\lt\Re s\lt2`$ the Mellin transform of G is
$`-\beta\widehat F_d(s+2)/[s(s+1)]`$ by the absolutely integrable slice
tails. Substitution of the [slice Mellin formula](dimension-kernels.md#evaluation-with-the-correct-mellin-strip)
and normalization at 1 gives

```math
 \frac{\widehat G_d(s)}{\widehat P_d^+(s)}=
 \begin{cases}1&d\text{ odd},\\
 \sqrt\pi\,\Gamma((3-s)/2)/\Gamma(1-s/2)&d\text{ even}.
 \end{cases}
```

The beta integral in N4 multiplies by the reciprocal in the even case.
Absolute Fubini holds in this strip; Mellin uniqueness and continuity give
the assertion. For numerical evaluation the inverse identity in even d is
$`G_d(t)=\int_0^{\pi/2}(1+t\partial_t)P_d^+(t\sin\theta)\,d\theta`$:
its multiplier on the smaller strip $`0\lt\Re s\lt1`$ is
$`(1-s)\int_0^{\pi/2}(\sin\theta)^{-s}d\theta`$, the same ratio.

Suppose the signed strip integral in N2 has finite limit L. It is bounded
over all positive scales, by continuity and boundedness for large epsilon
as well. Averaging it at $`\varepsilon/\sqrt v`$ against the probability
weight in N4 shows the **positive** strip integral has limit L too. This
uses bounded convergence, not positivity of the original action. For the
rescaled positive measures $`d\nu_\varepsilon(x)=\varepsilon^{-2}h\,dV(h)`$
pushed to $`x=h/\varepsilon`$, evaluating at all constant multiples of the
scale gives

```math
 \int e^{-s x^d}\,d\nu_\varepsilon(x)\longrightarrow
 \frac L C(c/s)^{2/d}=\int_0^\infty e^{-s x^d}Lx\,dx\quad(s>0).
```

This implies convergence on compact intervals including zero: weight by
$`e^{-x^d}`$, push to $`e^{-x^d}\in[0,1]`$, and use polynomial approximation
and the converging integer moments including mass. The limit has no atoms.
Thus $`W(r)=\int_{(0,r]}h\,dV(h)=Lr^2/2+o(r^2)`$. Tonelli gives
$`V(r)=W(r)/r+\int_0^r W(t)t^{-2}\,dt=Lr+o(r)`$. This also covers L zero.
Conversely linear density implies local weak convergence of
$`dV(\varepsilon x)/\varepsilon`$ to $`L\,dx`$ and a global linear mass
bound. Summing dyadic tails against $`|G_d(x)|\le C'(1+x)^{-3}`$ proves
sufficiency by the original signed unit mass. This proves the equivalence.

## 6. A null roof with no finite limit, and the probability statement

Take flat space, floor zero, $`s=1-|x|`$, roof zero outside the unit ball.
On $`[1,4]`$ define a tent starting at $`1/2`$, rising with slope one to
$`11/4`$ at $`13/4`$, then falling with slope minus one to 2. Extend by
$`b(4s)=4b(s)`$ to positive s and put $`b(0)=0`$ (here b denotes the radial
profile). It is globally 1-Lipschitz on the relevant interval. The roof is
null on every smooth piece, with countably many same-side creases accumulating
at the rim. It is **not** a smooth transverse joint or a G-SS counterexample.

In the extended profile, the length below height $`1/2`$ is $`5/8`$;
below $`11/16`$ it is $`19/16`$, by the two linear branches. Scaling both
heights down by powers of four puts these whole sublevel sets in the collar.
The radial area factor tends uniformly there to $`S_{d-2}`$. Hence the two
subsequential ratios $`V(r)/(rS_{d-2})`$ are **5/4 and 19/11**. The complete
action has no finite limit despite the finite rim area. In fact it stays
bounded by the linear mass bound and signed tail. This is why simply counting
the rim once cannot cover unrestricted accumulation. See
[`normal_tube.py`](../normal_tube.py) and [the finite checks](../test_normal_tube.py).

Finally M is bounded Borel with finite atomless metric volume. Construct the
original Poisson cardinality of mean $`\rho\mu(M)`$ and iid positions with
normalized restricted volume. The closed order and exclusive interval relation
are Borel, all ordered layer counts are bounded by the square of cardinality,
and the two-point Mecke identity gives the pair intensity $`\rho^2`$ times
$`e^{-\rho V_M}(\rho V_M)^k/k!`$ for layer k, where $`V_M`$ is the actual
exclusive interval volume. Containment and atomlessness identify it with the
whole weighted diamond. The one-point mean and finite layer sum give exactly
the deterministic action at each positive density, so (N2) and the failure
example transfer to expectations. No individual-sprinkling limit follows.

## 7. Only a smooth germ on the actual lower face is needed

**Extension of N2.** In the same conformally Minkowski ambient space, start
instead with any nonempty bounded open **ambient-causally-convex** M. Let O
be its spatial projection. Require that its lower endpoint function on O
admit smooth spacelike germs near every point of the closed projection,
including the boundary. No global strictly Lipschitz extension is required.
In (N1) use the graph over O with its intrinsic area, stopping each normal
at the first exit from M or at the fixed cap. Then (N2) still holds.

**Derive the graphs.** Vertical sections over O are open intervals by
containment. Both endpoint functions f and b are 1-Lipschitz on O, even
across components. For example, if two upper values differed by more than
the spatial distance, take interior points just below each. The smaller
upper endpoint itself lies in their closed causal interval, a contradiction.
Reverse time for f. The extensions to the closure agree on its boundary:
a positive gap there would put a point on that boundary vertical line in
the timelike interval of two interior points on a nearby line. Extend b
1-Lipschitz to all space by the infimum of its cones, and set f equal to
that extension off O. The latter function is also 1-Lipschitz by splitting
a segment at the first exit from O. Consequently M is exactly the same
future/past intersection as before. The extended f need **not** be smooth.
In contrast, a finite partition of unity on the given germs gives a smooth
function on a neighborhood of the compact closure, agreeing with f there
on the closure and with a uniform strict slope bound on a smaller neighborhood.
Do not use that smooth extension as a new causal envelope.

**The far estimate survives.** For q in M and every past causal direction
of §2, the ray stays in P. It therefore stays in M until it hits the floor;
it must leave since M is bounded. At exit it is still in the open P, so the
exit projects into O, not a joint or an exterior zero. The gap along the
ray decreases strictly at the exit and is nonincreasing everywhere by the
1-Lipschitz bound. There is a unique root. In the far estimate of §3 one
can first invert the phase at fixed lag, then integrate the smooth amplitude
on the far side of this root. For precision, restrict lags to a fixed
compact positive interval with the far cutoff supported in its interior.
For each small phase the rays now have direction depending on lag. Their
spatial lag derivative differs from the unit direction by uniformly
$`O(w)`$, by smooth phase inversion away from zero lag. Any root is still
at an earlier causal point of q and hence projects into O. Every root has
strictly negative gap derivative bounded away from zero by the germ slope
margin, so there is at most one. All phase derivatives of the moving endpoint
needed in §3 are uniformly bounded by implicit differentiation, even as its
projection approaches the rim. When the root leaves the lag interval the
cutoff vanishes on a buffer. This gives the same integrated Taylor bound
without differentiating a nonsmooth extension or presuming a uniform distance
of the exits from the rim.

**The collar survives.** Use normal coordinates of the smooth germ. A short
future timelike normal segment ending in M cannot have its base outside O:
it would pass over a boundary point of O strictly above the germ, hence
above b there, although the whole segment is in P. Here and below choose
the fixed collar and small-lag support so these segments stay in the germ
neighborhood. The same argument along any short past causal segment from q
in M shows that an earlier point above the germ projects into O; even a
nonconstant null segment increases the germ gap strictly in the future
direction. Thus in the near calculation the actual indicator can be replaced
by the smooth-germ indicator for these q. Along each normal from O the
positive part in M is the initial interval up to the exit from P or the cap.

Use (N3) only below this exit and set the error to zero above it. The shell
bound is unchanged. For every fixed base point over O and fixed u, the
scaled point eventually lies strictly below the exit, so the pointwise limit
exists as before. The adjoint test of §4 needs only smooth functions supported
in small patches across the **interior** floor, whose positive side lies in M.
Green's formula there uses only the germ. Such patches exhaust the floor
over O, giving the zero integral of E for almost every base point. The same
integrable envelope permits dominated convergence on the whole domain; no
uniform positive exit height is used. This proves the extension, including
the converse and the original-law transfer.

In particular this covers the [smooth G-SS core](general-contract.md#3-a-precise-non-vacuous-general-core-candidate)
in an ambient space globally conformal to Minkowski space. Indeed each compact
achronal spacelike face projects injectively (a vertical separation is timelike)
and with invertible differential. Its relative interior gives the corresponding
vertical endpoints by the past/future side designation. No joint point can
lie over O: it would be timelike separated from another endpoint on one of
its two achronal faces. Thus the closures of the endpoint graphs are the two
faces. Smooth local extensions through the boundary follow from the graph
charts for embedded manifolds with boundary. Transversality gives a regular
zero of their gap, and §1 coarea gives the full intrinsic joint integral.

This argument does not supply a smooth floor for two null faces, a conformal
chart for general metrics, or control of multiple physical routes on quotients.
Those are not removable by the scale average. The two general coverage issues
and independent mathematical scrutiny remain open.
