# A measurement budget that still allows vacuum waves

[At a fixed laboratory size](arithmetic-gluing.md), imposing full arithmetic
regularity can exclude perfectly smooth gravitational waves. Taking a
local tangent first avoids that problem, but *why take the limits in that
order?* The [interval-first exposure experiment](exposure-price.md) has
a simultaneous regime. In this regime the local distinction survives
without waiting for the lab to shrink all the way before doing more tests.

**Proposed results.** In a smooth 3+1D lab of duration T take physical
sampling dense first. Use M calibration exposures as T decreases. For
example, let M grow as **any fixed positive power** of inverse lab size
in common units. After the normalization of (T3), minimax RMS times
$`\sqrt M`$ then:

- grows as $`(L/2)\ln M`$ off Einstein;
- tends to $`\lambda^2/3`$ at $`\mathrm{Ric}=\lambda g`$, so tends to zero
  even at a Ricci-flat point with nonzero tidal curvature.

In a constant vacuum plane wave we obtain a much sharper crossover. The
leading scaled error is proportional to **the fourth power of lab size
times log exposure count**. Thus even this accessible wave model need not
satisfy a fixed-lab bound, yet survives every polynomial budget. This
concerns the price of estimating an unknown interval-dependent **test**,
not the signal-to-noise ratio of a wave detector.

The geometric estimates below are written arguments for review, extending
[the local response calculation](local-link-response.md) under the same
smoothness, buffer, containment and no-cut assumptions. They have not been
independently reviewed or Lean-checked. The results depend on the choice of
calibration, not a consequence of the arithmetic theory alone.

## 1. A uniform error in lab units

Let the lab shrink from o in a fixed unit timelike direction. At each
lower endpoint p choose a smooth lab frame and write the inter-tip vector
in normal coordinates as $`T v`$, $`v=(d,rn)`$, $`s_0=d^2-r^2`$. Form
$`N(v)=S s_0-6\mathrm{Ric}(v,v)`$ using the curvature at o in the limiting
frame. For **all** these timelike pairs in the shrinking lab, the proposed
estimate on the window, with any fixed number of log derivatives, is

```math
 \frac{720}{T^2} f_D=N(v)\phi+O(T),\qquad
 s=\sqrt{V_D/V_K}=s_0(1+O(T^2)).\qquad\text{(W1)}
```

This is an **absolute** error in outer lab units, not a uniform expansion
after dividing by the proper duration squared of the inner diamond. That
division could cost an unbounded factor. Here is the extra argument beyond
the bound in [(T3)](propagation-tail.md#2-one-zoom-without-an-interval-cutoff).

In lab units the normal metric at p is its flat value plus $`T^2`$ times
the usual quadratic curvature polynomial plus $`O(T^3)`$ in every fixed
smooth norm on buffered boxes. The replacement of curvature at p by that
at o costs $`O(T^3)`$ in the metric. Apply the [normal lift](ordinary-diamonds.md#3-local-extension-beyond-conformal-flatness)
with factors $`d+r,d-r,\sqrt{s_0}`$ and divide the pulled metric by
$`s_0`$. The Gauss cancellations hold **separately** for the polynomial
and the remainder. Taylor division uses at most two extra derivatives;
it preserves both orders uniformly including the limiting null face.
The unit lab volume estimate follows immediately. Use the coverage check
in that lift, not a bound on an inverse boost.

We need an error bound for the scalar variation on the resulting fixed
diamond. Put $`\epsilon=T^2`$. In the [two-residual identity](local-link-response.md#3-why-the-scalar-variation-exists)
the residual product is already $`O(\epsilon^2)`$. For the smooth-test
terms, metric, Jacobian, normalized inner-volume factors and geodesic maps
have the uniform linear expansion with error $`O(T^3)`$ by the smooth
lift and the geodesic ODE. For clarity, the following gives a rate for the
**domain** step in that argument:

1. Use incoming cones and antisymmetrize. For fixed cone parameter
   $`\ell`$ and direction n the two indicators on the receiving point
   $`(t,Y)`$ at flat metric are $`\ell+|Y-\ell n|<t<1-|Y|`$, up to the sign
   convention for n.
   At a perturbed metric they are still between time graphs. Indeed in
   tip exponential coordinates each condition is a time component larger
   than a spatial norm, with a map differing from a translation by
   $`O(\epsilon)`$ in smooth norms (reverse time for the upper one).
   The time derivative of the time component is near one; that of the
   spatial vector is small. Thus each root moves by $`O(\epsilon)`$
   uniformly, using buffered extensions past the integration box.
2. At a flat spatial distance R from the corresponding vertex the graph
   expansion has remainder bounded by
   $`C(T^3+\epsilon^2/R)`$ away from the vertex itself. For
   $`R> C_0\epsilon`$ expand the spatial norm with Hessian bounded by
   $`C/R`$, evaluating the order-$`\epsilon`$ perturbations at the flat
   root (their derivatives are of the same order). Closer in, bound both
   the actual movement and the linear term by $`C\epsilon`$. These error
   bounds integrate uniformly in three spatial dimensions.
3. Taking positive thickness can lose differentiability only in the
   strip $`\big||Y|+|Y-\ell n|-(1-\ell)\big|\le C\epsilon`$. It has
   spatial volume $`O(\epsilon)`$ **uniformly**: the sublevel volume of
   the sum of distances at height H is $`\pi H(H^2-\ell^2)/6`$ for
   $`H\ge\ell`$, zero below, by the ellipsoid axes. This is uniformly
   Lipschitz on bounded ranges. The strip error is therefore
   $`O(\epsilon^2)`$. For the single integral use $`\ell=0`$. Integrate the smooth test between the graphs, then
   integrate the bounded range of cone parameters.

The smooth-test linear functional on the lifted quadratic polynomial is
now the one calibrated in (A1). For any timelike v it is the unit-frame
curvature coefficient after scaling the interval, namely $`N(v)/720`$
times the common shape. This is pointwise identification of a coefficient
in a **uniformly bounded family**, not application of the old remainder
at diverging unit velocities. The bounds hold on a complex neighborhood
of the window, giving the derivative version. This proves (W1) subject
to the preceding chart and link-limit arguments.

## 2. Simultaneous calibration and zoom

Use the Hilbert-valued target [(E1)](exposure-price.md#1-what-is-being-measured)
with the actual twice-forward entries of the continuum lab replacing the
tangent entries. Multiply by $`(720/T^2)^2/\lVert\Psi\rVert_2`$ and denote
its interval-first minimax RMS by $`R_{T,M}`$. Use $`y=-4\ln s`$ with the
**actual** volume fraction. By (W1), integration by parts and the zero
count, the normalized per-pair vector is

```math
 N(v)^2 V_y+O(T|N(v)|+T^2)
```

in Hilbert norm. In (E2) use its norm for $`a_D`$. The estimator of (E3)
uses its actual unit direction. On the lower side use the same size-bin
submodel as (E4); the total loss in summed derivative norms from the
error term is at most its integral divided by s on the retained part.

At $`C=\lambda g`$, $`N(v)=10\lambda s_0`$. The error in the design
integral above c is $`O(T+T^2\ln(1/c))`$ by the bounded density in
$`s_0`$. The omitted amplitude is $`O(c^3+T^2 c)`$. For the leading
term use domination and the flat limit of the pair measure. The upper
bound at $`c=M^{-1/2}`$ and the lower bound first on fixed retained
ranges give

```math
 \sqrt M R_{T,M}\to\lambda^2/3\quad
 \text{if } T\to0,\quad M\to\infty,\quad T^2\ln M\to0.
 \qquad\text{(W2)}
```

Off Einstein, the relative asymptotic
$`\sqrt M R_{T,M}\sim (L/2)\ln M`$ holds for any joint approach. Indeed
in the scaled lower-endpoint chart the density in $`s_0`$ weighted by
$`N(v)^2`$ tends to L as $`(T,s_0)\to(0,0)`$. Use the bounded radial
Jacobian in (A2) and dominated convergence in the lower endpoint, d and n;
the limiting endpoints lie on the lab boundary only on a null set of
these parameters. Thus its integral against $`1/s_0`$ above c is
asymptotic to $`L\ln(1/c)`$. Replacing $`s_0`$ by s changes the weight
by a relative $`O(T^2)`$ and moves the cutoff by the same relative amount.
The vector remainder costs $`O(T\ln(1/c))`$. Use the two floors in (E3)
and (E4), with omitted amplitude $`O(c)`$. This proves the claim. For
event-first or a shared field, [(H2)](same-history.md#2-why-reusing-an-event-is-safe)
instead bounds the scaled error for **every** geometry and schedule.

## 3. How late can a real vacuum wave enter?

Use the [constant plane wave](vacuum-links.md#2-integrate-out-the-transverse-disks)
with transverse matrix $`a\,\mathrm{diag}(1,-1)`$, $`a\ne0`$. Take axial
tips at $`(t,v)=(0,0),(l,l)`$,
so $`T=\sqrt2 l`$. Rescale to unit spans. Write $`e=a l^2`$ for the
resulting parameter. For any interior pair whose normalized t separation
is d, the normalized link response is the unit-lab answer with parameter
$`e d^2`$, independently of the slack. Indeed the Jacobi translations put
the transverse endpoints on the axis; the remaining constant v translation,
interval rescaling and transverse homothety fix the tips up to overall
metric scale. There are no conjugate points for these small parameters.

### The second variation is not zero

Write $`R_e(z)`$ for the scalar resolvent of the unit-span wave. On the
positive scale window there is an analytic function h of the scale such
that, with fixed scale derivatives,

```math
 R_e(z)=R(z)+e^2 h(z)+o(e^2),\qquad
 h(z)=\frac{\pi^2}{15}\frac{11}{5292}z^2+O(z^4)\quad(z\to0).
 \qquad\text{(W3)}
```

Here h is specific to the wave, not the earlier Ricci shape. We justify
the second variation rather than inferring it on the window from one
Taylor coefficient. In the fixed cut coordinates $`(t,A,\xi)`$ of (V2)
with $`C=1-A-|\xi|^2`$, the measures differ only by the t densities,
whose ratios to the flat one are smooth in e with uniformly bounded
derivatives and bounded away from zero. For each transverse axis the
Jacobi function is $`b_\pm(u)=u\sum_{j\ge0}(\pm e u^2)^j/(2j+1)!`$.
All ratios to u extend analytically in e, uniformly through zero length.

On the incoming disk at $`0<s<t`$ the earlier slack is
$`A(1-|\eta|^2)`$ and the normalized transverse coordinates are
$`M\xi+\sqrt A P\eta`$ with a uniform unit-disk variable $`\eta`$.
The squared diagonal entries of M and P on each axis, writing b for
its Jacobi function, are respectively

```math
 \frac{b(s)b(1-t)}{b(t)b(1-s)},\qquad
 \frac{b(1)b(t-s)}{b(t)b(1-s)} .
```

These follow from the center in (V3) and the ratio of whole-cut to
incoming-cut Hessians. Their flat factors lie in the unit interval; the
remaining square roots have uniformly bounded parameter derivatives.
The disk weights of (V2) have the same property after canceling the
length in the volume square root. Reverse for the outgoing disk.
Thus acting on either smooth flat solution $`f_\pm`$ in the two-residual
identity admits a uniform second-order expansion in e. To check smoothness
in cut variables, the symmetric divided difference (L5) is smooth in the
sum and product of its two null arguments. Their product is $`tA`$, and
the product of their complements is $`(1-t)C`$ in the flat lab.

For the product of residuals, divide each by e and use convergence of
these first derivatives in the fixed flat square-integrable space. The
operators converge **strongly** there: dominated convergence on continuous
inputs in the disk formula and the uniform row and transpose bounds give
this by density. The inverses converge strongly by the resolvent identity
and uniform norm bounds in equivalent norms. These arguments hold locally
uniformly near positive z and near zero by the complex resolvent bounds.
Thus the second-order scalar coefficient exists and is analytic in z;
axis interchange kills the first order. The second moment in [(V4)](vacuum-links.md#4-quantitative-checks)
gives the coefficient shown in (W3). No operator-norm Taylor expansion of
the moving cone was used.

Put $`\chi(x)=w(x)h(e^x)`$ where the exponential is the scale, and
$`\Psi_W=(\widehat\chi(\gamma)^2)_\gamma`$. It has finite **nonzero**
norm by analyticity, (W3) and compact packet injectivity. Thus before the
normalization in §2 the per-pair vector is
$`e^4 d^8 U_y(\Psi_W+o(1))`$ uniformly, where $`U_y`$ supplies the
individual phases. The error is uniform relative to the factor $`e^4 d^8`$
because all subinterval parameters are at most $`|e|`$.

### The factor 1/990

Use D and F now for the [Jacobi width and volume functions](vacuum-links.md#2-integrate-out-the-transverse-disks)
at fixed e; by stationarity they depend on length only. Write
$`p(d)=\sqrt{F(d)/F(1)}`$. With inter-tip slack b, $`s=b p(d)`$.
The forward pair density in d,b, both between zero and one, is

```math
 \frac{2 D(d)D(1-d)F(1-d)}{3 F(1)^2 D(1)}(1-b)^3 .
```

Indeed for the first cut at t the two transverse positions give a
four-dimensional quadratic cost with inverse square-root Hessian
determinant $`D(t)D(d)D(1-t-d)/D(1)`$ by two successive cut eliminations.
The first slack ranges up to one minus b minus that cost. Its positive
part integrated over the two positions supplies $`(2\pi)^2(1-b)^3/6`$
times the determinant factor. Divide by $`\pi^2F(1)^2`$ and integrate t.
This also checks the unconditioned forward pair mass 1/20 at e=0.

Change from b to s and weight by $`d^8`$. At zero wave the density at
$`s=0`$ is $`4\int_0^1 d^8(1-d)^3\,dd=1/495`$. The same limit holds
jointly as e and s tend to zero: the ratio $`p(d)/d`$ is uniformly
positive and cancels the possible singularity of the change of variable.
As in §2 the optimal design samples down to s of order inverse square
root of M on the logarithmic scale. Its leading factor is therefore
$`\ln(M)/990`$. In particular, for **any** simultaneous $`l\to0`$,
$`M\to\infty`$, the full packet with §2 normalization satisfies

```math
 \sqrt M R_{T,M}\sim
 \frac{720^2}{4\cdot990}\frac{\lVert\Psi_W\rVert_2}{\lVert\Psi\rVert_2}
             a^4 l^4\ln M .\qquad\text{(W4)}
```

For example the lower bound uses size bins as before with unit direction
$`U_y\Psi_W/\lVert\Psi_W\rVert`$; the relative error tends to zero
on the **whole** retained range. The omitted contribution to scaled error
in the upper bound costs only $`O(a^4 l^4)`$. So the crossover in this
model is exponential in inverse fourth power of span. This is not a
universal cutoff or a physical detector forecast. The sign of a is lost.

## 4. Numerical control

[Code](../wave_exposure.py) checks the geometric factor independently of
the full resolvent using the **second moment**. At each span d integrate
(V2) with the constant-wave Jacobi functions, use
$`(m_2/(\pi^2/15)-1)/(-11e^2/5292)`$ in place of $`d^4`$, then square and
integrate with the null pair density. This checks a scalar control, **not**
the magnitude of $`\Psi_W`$ or a direct simulation of (W4).

| e | Null coefficient | Forward pair mass |
| ---: | ---: | ---: |
| 4 | .002074961 | .04731857 |
| 1 | .002023865 | .04984701 |
| .25 | .002020432 | .04999049 |
| .0625 | .002020216 | .04999941 |
| Limit | .002020202 | .05000000 |

[Tests](../test_exposure_price.py) also integrate the pair mass from
one-event past volumes and compare the moment with the numerical Jacobi
solver. This is a controlled vacuum wave, not general collapse. Neither
this calculation nor (W2) picks a continuation.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -W error wave_exposure.py
.venv/bin/python -W error -m unittest -v test_exposure_price
```
