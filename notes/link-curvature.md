# Curvature fills the missing frequencies

**Research draft.** In an ordinary flat 3+1D diamond the [constant-source
link response](link-spectrum.md) has a transform proportional to the Riemann
zeta function. Is that just the method of analyzing the data? Change the
spacetime, keeping the finite-order prescription, physical-volume sampling,
source, scale differences and transform exactly the same. In the de Sitter
family below, the calculation predicts a **nonzero first variation at every
fixed critical-line zero**. No assumption about the other zeros or their
multiplicities is needed.

This is a specific curvature prediction, not a claim of universality, a test
of the BDG action, or a vacuum-collapse result. De Sitter has nonzero Ricci
curvature. The examples are simulated; the analytic arguments have not been
independently reviewed or checked in Lean. Even the largest flat simulation
here does **not** resolve the three missing frequencies (§5).

## 1. Change the geometry, not the observable

Use a flat-slicing conformal diamond from time 0 to 1 with
$`\Omega(t)=1/(1-Ht)`$, $`0\le H\lt1`$. Compare the order laws at the same
N, allowing an overall rescaling to equal physical volume. Use the same
$`B_N,A_N,\nu_N`$ as in (L1). The intrinsic expansion parameter for this
family is

```math
 h=H/2,\qquad \kappa=\left(\frac h{1-h}\right)^2
 =\tanh^2(H\tau/2),\qquad
 \tau=-\ln(1-H)/H.
```

Here $`\tau`$ is the proper duration before any rescaling, with the continuous
value at zero. Thus first order in $`\kappa`$ is quadratic in small H,
not linear in H. The relation itself in these coordinates is unchanged;
the physical sampling law and hence the statistics of empty intervals change.

The [physical interval formula](ordinary-diamonds.md#5-a-direct-31d-expanding-control)
gives an interval fraction $`s^2c(x,y)`$ for squared conformal separation s,
with smooth positive c and light-cone value
$`\pi\Omega(x)^2\Omega(y)^2/(24V)`$. In the [row estimate](link-spectrum.md#3-from-one-order-to-the-limit)
use $`p=\Omega^4/V`$. This gives the conformally coupled massless propagator:
relative to the flat physical kernel insert $`1/(\Omega(x)\Omega(y))`$ and
use physical integration volume. See also [Nomaan X, Dowker and Surya,
§3.2.2](https://arxiv.org/abs/1701.07212). The sampling estimate, not just
the continuum mean kernel, matters here.

Keep the unitary radial square representation of (L2), multiplying f by
$`\sqrt{\pi/(24V)}\,\Omega^2`$ in addition to the flat factor. In that
space B becomes the flat B multiplied by $`\Omega`$ on both sides and
$`\sqrt{\pi/(24V)}`$ overall. Now change each old null coordinate to a new
one by $`u=x/(1-h+hx),\ v=y/(1-h+hy)`$. The sign of rectangle comparisons
is unchanged, and the square root of the Jacobian times $`\Omega`$ becomes
$`1/((1-h)(1-\kappa xy))`$. Also $`v-u`$ becomes $`y-x`$ times the square
root of the Jacobian. Thus, using $`g=\sqrt6(y-x)`$ and flat B from (L2),

```math
 \begin{aligned}
 w&=(1-\kappa xy)^{-1},\qquad C=\left(\int_{[0,1]^2}w^4g^2\right)^{-1/2},\\
 B_\kappa&=C w B w,\qquad g_\kappa=C w^2 g,\\
 R_\kappa(t)&=\langle g_\kappa,(I+t B_\kappa)^{-1}g_\kappa\rangle.
 \end{aligned}\qquad\text{(C1)}
```

In particular it would be incorrect to vary only the operator. The source
is constant in spacetime but changes in this common Hilbert space. Use
$`R=R_0`$; the integer filter index p in (L7) is suppressed until §3.

## 2. A rank-one variation inside the wave space

Put $`m=xy-1/6`$. Since $`\int xy g^2=1/6`$, at zero the variations of B
and g are $`mB+Bm`$ and $`2mg`$. On the difference space given by U in
(L2) write $`q(x)=x-1/2`$ and $`a=\sqrt{12}q`$, so $`Ua=g`$. Direct
integration on mean-zero functions gives

```math
 U^*mU=P(x/2-1/6)P-qq^*
 =\frac{I-aa^*}{12}+\frac12 PqP.\qquad\text{(C2)}
```

Here $`PqP`$ uses multiplication by q; $`qq^*`$ is an outer product.
Reflection about the midpoint changes the sign of the last term, takes a
to its negative and reverses B. The scalar resolvent is unchanged by
reversing a real skew operator, by transposition. Thus in its first
variation only the even part of (C2) contributes. Components outside the
difference space do not contribute at first order, since the flat source
and both flat resolvents of that source lie inside. The even part kills a,
so the two source variations now drop out.

With $`Q=(I+tB)^{-1}`$ the remaining terms insert m between Q and $`Q-I`$
in both orders. Using $`Q^2=Q+tQ'`$ gives

```math
 \dot R(t)=\left.\partial_\kappa R_\kappa(t)\right|_0
 =\frac{R(t)+t R'(t)-R(t)^2}{6}.\qquad\text{(C3)}
```

Two related checks distinguish shape from normalization:

- In the radial sector the positive eigenvalue continuing $`1/n`$ of
  $`iB`$ is simple at zero. Its relative derivative is twice the diagonal
  matrix element of m, namely $`1/6-1/(2\pi^2 n^2)`$. Even the ratios
  change: twice the second divided by the first has derivative
  $`3/(8\pi^2)`$. This is not a claim about ranked full-matrix eigenvalues.
- The closed range space becomes $`w\,\mathrm{ran}(U)`$ since w is
  invertible and the flat primitive has dense range on mean-zero functions.
  More precisely this is the **closure** of the range of the new skew
  operator. The mass of the constant source in its kernel is the squared
  distance of $`g_\kappa`$ to this space. It is positive for every
  $`\kappa>0`$: $`w(y-x)`$ is not a difference of one-variable functions
  (use the additive identity on triples with one endpoint zero, by
  continuity). To leading order this mass is $`\kappa^2/180`$. Indeed
  remove a factor w in the distance, changing its norm by $`1+O(\kappa)`$.
  The component to remove from $`xyg`$ is its projection onto the difference
  space. Its squared norm is $`2/45`$ since
  $`U^*(xyg)=\sqrt{12}(y^2/2-y/3)`$, versus $`1/20`$ before projection.
  This also explains why (L7) removes a constant as well as an inverse scale.

## 3. A nonzero answer at every flat cancellation

Keep p and $`C_p(z)`$ from (L7), with $`z=2-s`$. Define $`W_{p,\kappa}`$
by the identical scale filter and integral applied to (C1). For
$`0\lt\Re z\lt2`$ the proposed variation is

```math
 \left.\partial_\kappa W_{p,\kappa}(s)\right|_0
 =\frac{C_p(z)}6\left((s-1)\zeta(s)
       -\frac{3(s+3)}{\pi^2}\zeta(s+2)\right).
 \qquad\text{(C4)}
```

At $`s_0=1/2+i\gamma`$ a zeta zero, only the **shifted** zeta term remains.
It is nonzero by the absolutely convergent Euler product at real part 5/2.
Thus for each such frequency, all sufficiently small positive curvatures
in this family give a nonzero reading there. This is a fixed-frequency
claim, not a simultaneous bound uniform in height or a proof of simplicity.
A change of units multiplying B by a positive scalar would just multiply
W by a nonvanishing factor and could not do this. For a simple zero, the
local complex root of **the response**, not of zeta, has derivative
$`(s_0+3)\zeta(s_0+2)/(2\pi^2\zeta'(s_0))`$. It need not stay on the
analysis line.

**Calculation.** Write $`\mathcal M f(z)=\int_0^\infty t^{z-1} f(t)\,dt`$.
First use $`0\lt\Re z\lt1`$. By (L3) and (L5),

```math
 \mathcal M R(z)=\frac{3\zeta(2-z)}{\pi\sin(\pi z/2)},\qquad
 R^2=-\frac{3}{\pi^2 t^2}(t\partial_t+3)(R-1).
```

The second identity follows by differentiating coth. In
$`-2\lt\Re w\lt0`$, $`\mathcal M(R-1)(w)`$ is the continuation of
$`\mathcal M R(w)`$: subtract 1 up to t=1 and add $`1/w`$. Integrating by
parts therefore gives $`\mathcal M(R^2)(z)=-3(5-z)\mathcal M R(z-2)/\pi^2`$.
Substitute in (C3). The rotations in (L7) are valid for the tangent too:
rotate contours inside the right half-plane, multiplying the Mellin integral
by the mean of $`a^{-z}`$ over the p rotations. Its product with
$`\pi/(2\sin(\pi z/2))`$ is $`\pi/(2p\sin(\pi z/(2p)))`$ by the finite
geometric series. The two scale differences then give (C4), with the
extension and differentiation justified next.

## 4. Control of both limits

Here we justify the full transform and the sampled approximation uniformly
for **sufficiently small** nonnegative $`\kappa`$ for each fixed p. The
fixed-scale formula (C1) itself does not require small $`\kappa`$.
It is not enough just to differentiate the operator at fixed t: the spectral
points accumulate at zero.

Let $`b=U^* w g_\kappa`$ and $`K=U^*w^2 U`$. For $`\lambda=2\pi C t`$ write
the resolvent of the source as $`g_\kappa+wU f`$. By (L2), f has mean zero,
is periodic and solves

```math
 f'+\lambda K f=-\lambda b,\qquad
 (K f)(x)=\int_0^1 w(x,y)^2(f(x)-f(y))\,dy,\qquad
 R_\kappa=1+\int_0^1 b f.
 \qquad\text{(C5)}
```

Conversely integrate the equation and subtract the mean to recover the
resolvent. Add the projection onto constants to K so it acts on all
functions; integrating still forces mean zero. The modified K is $`d-L`$,
where $`d(x)=\int w(x,y)^2dy`$ and L has kernel $`w^2-1`$. In this section
L is a smooth integral operator, not the finite link matrix. Continue in a
small complex disk about $`\kappa=0`$, using bilinear pairings and the
branch $`C(0)=1`$. On closed subsectors containing the finitely many
rotations we have $`\Re(\lambda d)\ge c|t|`$, and L is small from
$`L^1`$ to twice continuously differentiable functions.

Put $`T=\lambda(\partial_x+\lambda d)^{-1}`$ with periodic endpoints.
Integrate along the preceding unit period with kernel
$`\lambda\exp(-\lambda\int_y^x d)`$ divided by
$`1-\exp(-\lambda\int_0^1 d)`$, extending d periodically. This bounds T
on both $`L^1`$ and the sup norm uniformly, including the limit at small t.
Thus $`f=T(L f-b)`$ has a uniformly bounded analytic solution by Neumann
series. From (C5), $`\lVert f'\rVert_\infty=O(1+|t|)`$ and
$`\lVert f''\rVert_\infty=O((1+|t|)^2)`$ on the interval. In physical
coordinates the difference quotient in Uf costs one derivative, its
Lipschitz bound two. All other coordinate and weight factors are smooth
with uniform bounds, including the divided difference of the fractional
linear coordinate map. Hence (L6) holds with the same powers.

For clarity, the required large-scale expansion has **no** logarithmic
term of order $`1/t`$. For smooth a put $`j=a/d`$ and
$`E(x)=\exp(-\lambda\int_0^x d)`$. Solving for the endpoint correction gives

```math
 Ta-j=(j(1)-j(0))\frac{E}{1-E(1)}-\lambda^{-1}T j'.
```

The right side is $`O(1/|t|)`$ in $`L^1`$ for large t. Paired with a smooth
function l it equals

```math
 \lambda^{-1}\left[(j(1)-j(0))\frac{l(0)}{d(0)}
             -\int_0^1\frac{l j'}{d}\right]+O(|t|^{-2}).
```

Integrate the first term by parts using $`E'=-\lambda d E`$; for the second
use the same $`L^1`$ bound on $`Tj'-j'/d`$. These bounds are uniform on
bounded smooth sets. Set $`f_\infty=d^{-1}(L f_\infty-b)`$. Then
$`v=f-f_\infty`$ has $`L^1`$ norm $`O(1/|t|)`$ by inverting $`I-TL`$.
In

```math
 (I-d^{-1}L)v=(T-d^{-1})(L f_\infty-b+Lv)
```

pair with the transpose inverse applied to b, a uniformly smooth test
function. The $`Lv`$ term is now $`O(|t|^{-2})`$ since it is already
$`O(1/|t|)`$ in smooth norm. Thus (C5) has the form
$`r_0(\kappa)+r_1(\kappa)/t+O(|t|^{-2})`$ uniformly in the disk.
The scale differences kill both leading terms, also after rotation.
This proves absolute convergence in the stated strip, analyticity near
zero curvature and differentiation under the integral. The sampled
cutoff argument in (L7) applies uniformly there for **real** physical
parameters near zero.

**One-order consequence.** Fix a critical-line zero and denote the nonzero
complex response in (C4) by D. For the full finite-order measure, let
$`\widehat W`$ be the cut-off integral from (L7). Then

```math
 \Re(\widehat W/D)=\kappa+O(\kappa^2)+O_{\mathbb P}(N^{-1/44}).
 \qquad\text{(C6)}
```

For $`\kappa_N\to0`$ with $`N^{1/44}\kappa_N\to\infty`$, thresholding at
$`\kappa_N/2`$ therefore separates flat from that specified alternative
with both errors tending to zero. This is not an efficient sample-size
claim. Indeed (C3) at a single well-chosen fixed scale already gives an
$`O_{\mathbb P}(N^{-1/4})`$ error for a centered reading by (L6). The point
of the frequency experiment is the exact cancellation and the prediction
for its loss, not an advantage over ordinary curvature diagnostics.

## 5. Checks and a failed finite-frequency test

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python wave_response.py --sample
OPENBLAS_NUM_THREADS=1 .venv/bin/python link_spectrum.py --trials 12 --large
OPENBLAS_NUM_THREADS=1 .venv/bin/python -W error -m unittest -v test_wave_response test_link_spectrum
```

[Continuum code](../wave_response.py), [tests](../test_wave_response.py),
[order experiment](../link_spectrum.py). The first check does not call a
zeta function. It integrates (L5) and (C3) with p=4 in log scale, from
−5 to 25 with 48 Gauss nodes per unit. Beyond t=16 replace coth by 1 in
the rotated formulas: the inverse-t term cancels by differencing and the
inverse-square and inverse-fourth powers by rotation, leaving just a cubic
tail for the tangent up to exponential errors. Scan imaginary-part sign
changes every .125 through 26, accepting complex residual below
$`10^{-10}`$. These are candidate roots of the **limit formula**, not a
certified or exhaustive search. Only the comparison tests use known zeros.

| Frequency | Absolute flat residual | Magnitude of first variation |
| ---: | ---: | ---: |
| 14.134725142 | below 2e-15 | .002421277 |
| 21.022039639 | below 2e-15 | .000202274 |
| 25.010857580 | below 2e-15 | .000038401 |

A second calculation projects the primitive onto the first 64 nonconstant
shifted Legendre polynomials. Use the **full** weighted Gram matrix K and
source b in (C5), including the remaining zero weight. Approximate their
integrals by an 88 by 88 Gauss grid. For the de Sitter control $`H=.8`$,
$`\kappa=4/9`$, the two largest positive radial modes are 1.062089 and
.544387, with sign-pair shares .56975 and .16254. The kernel share is
.00178527. These use the full geometry, not a first-order extrapolation.
Tests vary the depth, check the flat masses, compare the first variations
of the roots of the operator eigenproblem and of three-scale responses
with (C2)–(C3), and compare the scan integral at non-root frequencies with
(L7) and (C4) evaluated using independent special-function software.

**Finite orders.** Same seeds as [the flat checks](link-spectrum.md#7-finite-checks),
replacing 0 by 8 for the expanding samples. Weight the proposal positions
by $`\Omega^4`$ via rejection. Here are the means over twelve trials of the
heaviest positive peak of the depth-80 constant-source compression and
its share including the negative partner:

| N | Flat peak | Expanding peak | Flat share | Expanding share |
| ---: | ---: | ---: | ---: | ---: |
| 512 | .76196 | .82892 | .62652 | .60801 |
| 2,048 | .85849 | .92956 | .63343 | .59845 |
| 8,192 | .92750 | .99156 | .62047 | .58833 |
| 32,768 | .95991 | 1.02677 | .61597 | .57839 |
| Continuum calculation | 1 | 1.06209 | .60793 | .56975 |

The peak ranges at 32,768 were .95472–.96649 versus 1.02367–1.02987.
This descriptive separation is **not** (C6). The full spectrum includes
other angular sectors. There is substantial finite-count bias; the means
are not high-precision estimates of the limits.

**Do we see the zeros in one such sample? No.** Compare on the same short
log window from −5 to $`\ln 4`$ (seven panels of 80 Gauss nodes), using
one flat 32,768-event sample, trial zero, depth 160. These are absolute
transforms one frequency unit below, at and one above each candidate:

| Center | Limit on short window: left / center / right | One order: left / center / right |
| ---: | --- | --- |
| 14.135 | .004406 / .000006 / .001868 | .001032 / .004180 / .002232 |
| 21.022 | .000216 / .000007 / .000182 | .001497 / .001269 / .001148 |
| 25.011 | .000088 / .000007 / .000021 | .001220 / .001118 / .001109 |

The test is exploratory, with the window fixed for the comparison, not
preregistered. Doubling the compression depth from 80 changed the nine
complex readings by less than .000002; the visible problem is not cured
by that refinement. The first center is even **higher** than its neighbors.
A few visible low modes do not resolve the cancellations of the whole
response. These measurements should not be reported as detecting zeta
zeros in a finite causal set.
