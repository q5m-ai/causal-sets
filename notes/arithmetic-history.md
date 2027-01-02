# A finite arithmetic cost for a history: Einstein or no waves?

**Research draft for review.** Suppose ordinary four-dimensional geometry
already exists. Can one put a condition on the arithmetic of its unmarked
link measurements and recover a field equation? Here is one candidate.
Compare a small interval's wave response with the flat integer law, compute
an arithmetic length of the discrepancy and divide by the interval volume.
Average over **all** pairs of endpoints in a laboratory, assigning zero to
unrelated or reversed pairs. No observer directions to fit or label.

The proposed answer depends crucially on how the limit is taken:

| Test in every small laboratory | Metrics passing, under the local hypotheses below |
| --- | --- |
| Zoom in at fixed relative interval cutoff, then remove cutoff; finite mean | Vacuum Einstein with a possible cosmological constant |
| Same limits, zero mean | Ricci flat, including vacuum radiation |
| Remove cutoff in the laboratory before zooming; finite mean | Constant sectional curvature: **no vacuum radiation** |
| Same reversed limits, zero mean | Flat |

This is a proposed **equivalence given an extra postulate**, not evidence
that nature imposes the postulate. In particular both smooth futures in
[the wave experiment](vacuum-links.md#two-smooth-futures-of-one-past) pass
the second test. The third test rejects the wave but also rejects genuine
Einstein solutions. It is not a successful proposal for selecting the
physical future. We do not derive the BDG action, the dimension, matter,
transition probabilities or uniqueness of continuation.

The geometric core uses classical analysis. The new arithmetic inputs give
an alternative evaluation by primes, a cohomological **meaning** for the
cost, and a sharp difference between bounded and unrestricted additional
reports (§5). It would be incorrect to claim only arithmetic can give the
field equation. The arguments here, the [general response calculation](local-link-response.md)
and the [vacuum control](vacuum-links.md) are written drafts, not
Lean-certified or independently reviewed. No claim of priority.

## 1. From the flat cancellations to one length

Use the [constant-source link resolvent](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-spectrum.md#what-converges)
$`R_D(t)`$ on an open interval D, with all weights computed using D alone.
The reference is the flat $`R(t)=3(\pi t\coth(\pi t)-1)/(\pi t)^2`$.
The frequencies below are those annihilating the flat [whole-scale
transform (L7)](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-spectrum.md#4-a-convergent-frequency-test-not-a-divergent-negative-moment).
We now measure discrepancies on **bounded** log scales. This is a new test,
not a claim that windowing preserves the flat zeros. Subtract the flat
response *before* windowing. Fix any real nonzero smooth w supported in
$`[-1,1]`$. Set

```math
 \begin{aligned}
 f_D(x)&=w(x)\big(R_D(e^x)-R(e^x)\big),\\
 \widehat f(u)&=\int f(x)e^{iux}\,dx,\qquad
 Q(f)=\frac12\sum_\gamma |\widehat f(\gamma)|^2,\\
 E(D)&=Q(f_D),\qquad
 Q_* = Q\big(w(x)h(e^x)\big),\qquad h=R+tR'-R^2.
 \end{aligned}\qquad\text{(A3)}
```

Use both signs with multiplicity of the critical-line zeta ordinates.
The sign convention for the Fourier transform is immaterial here. The
series converges by integration by parts and the zero count in unit
intervals. It defines a continuous squared seminorm for smooth tests on
fixed compact support, even with just first-derivative control. It is
positive on nonzero compact tests: under the arithmetic inputs below use
the compact-support lower bound. In particular $`Q_*>0`$ since h is
analytic and nonzero near zero. One can alternatively use the classical
fact that there are more than linearly many distinct critical-line zeros
and the linear zero-count bound for entire functions of exponential type.
Only positivity and continuity are needed for the basic geometric tests.

### What the arithmetic papers supply

The following identifications and stronger results are **conditional**
on the cited manuscripts, including their critical-line and structural
hypotheses. We inspected these versions, not an independent rebuild.

- On the rational, trivial-character degree-one space in [The arithmetic
  tensor curve II, harmonic realization and Hecke zeros](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L178-L266),
  take the self-adjoint normalized time generator A, with an admissible
  tensor price and marked system as there. Then
  $`Q(f)=\tfrac12\|\widehat f(A)\|_{\mathrm{HS}}^2`$. This is not the
  assertion that the link matrix has the zeros as eigenvalues.
- Use the trivial type in [Synthetic arithmetic cohomology I (SAC),
  packets and seams](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1893-L1944).
  The real signed thickness $`p(x)=e^{-x/2}f_D(x)`$ has balanced function
  $`f_D`$. It is smooth with compact support. Use two axes and choose poles
  so that one **adjusted** width is zero. By [synthetic Riemann–Roch,
  two-axis case (ii)](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L809-L852),
  $`E(D)=\ell H^1_{\mathrm{arith}}`$ for this divisor, the other degrees
  vanishing. This is a real additive length, not physical energy, an event
  count, a count of possible universes or the entropy of a horizon.
- The trivial-type [explicit formula](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1980-L2019)
  evaluates Q **without a zero table**. With $`\psi`$ the logarithmic
  derivative of the gamma function, $`m_\pm=\int e^{\pm x/2} f(x)\,dx`$,
  and $`\Lambda(p^j)=\ln p`$ on prime powers, it reads here

```math
 \begin{aligned}
 Q(f)={}&m_-m_+ + \int |\widehat f(u)|^2
 \frac{\Re\psi(1/4+iu/2)-\ln\pi}{2}\,\frac{du}{2\pi}\\
 &-\sum_{n\in\{2,3,4,5,7\}}\frac{\Lambda(n)}{\sqrt n}
 \int f(x) f(x+\ln n)\,dx .
 \end{aligned}\qquad\text{(A4)}
```

Only five shifts fit because $`\ln n\lt2`$. There is no special physics
assigned to these five numbers. Changing the window changes the shifts and
the normalization but not the criterion. This arithmetic analysis is a
choice, not a claim that prime numbers are additional events in the order.

## 2. Which mean? Which order of limits?

Take a small outer diamond K in a smooth 3+1D spacetime as in
[(A1)–(A2)](local-link-response.md), with a buffered convex normal chart,
causal convexity, unique connecting geodesics and no exterior shortcuts.
For a uniformly volume-sampled **ordered** pair p,q in K, put
$`D=I^+(p)\cap I^-(q)`$ when chronological. Write $`V_D,V_K`$ for physical
volumes and $`u=V_D/V_K`$. For $`0\lt\delta\lt1`$ define

```math
 I(K,\delta)=\mathbb E\left[
  1_{p\prec q,\ u>\delta}\,\frac{E(D)}{V_D}\right].
 \qquad\text{(A5)}
```

No conditioning on comparability. Equivalently $`V_K I`$ uses only volume
**fractions**. One common reference volume suffices to set units across
labs; changing it by a fixed factor does not affect finiteness or zero.
The division by volume is deliberate: a response linear in curvature times
squared duration has a squared size of order four-volume. Other powers
would be different postulates.

**Order prescription.** On a finite sample of N events use every ordered
pair of distinct endpoints. Keep strict interiors of size greater than
$`\delta N`$, omitting the endpoints. Use the induced order and its
own event count in (L1), the scalar resolvent and (A3), dividing by
interior count over N. Sum and divide by $`N(N-1)`$. This estimates
$`V_K I`$. The operator, fractions and average require no positions, frame,
midpoint, external marks or angular labels. Comparing nested scales still
requires a choice of laboratories and a limit; no intrinsic density or
Planck scale is being inferred.

At fixed K and cutoff this converges in probability under iid volume
sampling. Indeed condition on one ordered pair and the number of interior
points. Those points are iid in D, and the fraction converges to u. The
cut equality has probability zero (vary the upper endpoint on timelike
fibers; the volume increases strictly). Use §2 of the local calculation on
D; even a highly boosted short interval has a near-flat normalized chart
by the uniform lift there. Uniform first derivative bounds on the fixed
window bound Q independently of the finite spectrum. With the cutoff we
therefore have convergence in mean absolute error per pair by domination.
Averaging errors needs no independence. For the limiting pair function,
disjoint pairs are independent, so the average concentrates. This is for
the **exact** functional, not fixed quadrature or fixed Krylov depth. No
finite-N rate for taking all limits simultaneously is supplied.

Now take $`K_T`$ of proper duration T at a fixed point in any **fixed**
timelike direction. Take the dense limit above before either geometric
limit. Compare

```math
 I_{\mathrm{local}}=\lim_{\delta\downarrow0}\lim_{T\downarrow0} I(K_T,\delta),
 \qquad
 I_{\mathrm{thin}}=\lim_{T\downarrow0}\lim_{\delta\downarrow0} I(K_T,\delta).
 \qquad\text{(A6)}
```

The criteria concern finiteness or zero **everywhere** on a connected
open region. For a negative result it suffices to exhibit a point with
infinite inner answer for every sufficiently small T. There is no claim
about arbitrary individual points on the boundary of a flat patch.

## 3. Zoom first: a conditional Einstein equation

Fix $`\delta>0`$. In normalized coordinates all contributing interval
velocities are in a compact set and their durations are comparable to T.
By (A1) the inner limit in the local test is exactly the flat unit-diamond
pair integral with the same cutoff and integrand

```math
 c_*\big(S-6\,\mathrm{Ric}(U,U)\big)^2,
 \qquad c_*=\frac{24 Q_*}{\pi\,720^2}.
 \qquad\text{(A7)}
```

Here U is the unit velocity of the pair displacement, but S and Ric are
at the common limiting point. The derivative control in (A1) allows the
passage through Q; the fourth power of pair duration cancels against its
volume. This step does **not** take a uniform small-diamond expansion over
all boosts.

For the flat displacement $`(d,r n)`$ write $`s=d^2-r^2`$ and average n
uniformly on the sphere. Then $`U=(d,rn)/\sqrt{s}`$, $`u=s^2`$, and the
pair measure in s,d is

```math
 48\sqrt{d^2-s}\,(1-2d+s)^2\,ds\,dd,
 \qquad 0\lt s\lt1,\quad \sqrt s\lt d\lt(1+s)/2.
```

Indeed the admissible starting points form the interval from the lower
outer tip to the upper outer tip minus the displacement. Its fractional
volume is $`(1-2d+s)^2`$. The radial Jacobian supplies the other factor.
The total mass is 1/20, not 1/10. At the lower end $`s=\sqrt\delta`$,
the square in (A7) can grow as $`s^{-2}`$. More precisely, for
$`k=(1,n)`$,

```math
 \lim_{\delta\downarrow0}\sqrt\delta\lim_{T\downarrow0} I(K_T,\delta)
 =c_*\,\frac9{56}\,\mathbb E_n\big[\mathrm{Ric}(k,k)^2\big].
 \qquad\text{(A8)}
```

Multiply the d integral by $`s^2`$ and use bounded convergence as s goes
to zero. The coefficient is $`48\cdot36\int_0^{1/2}d^5(1-2d)^2\,dd=9/56`$;
integrating $`s^{-2}`$ gives the stated divergence. If the sky average
vanishes, continuity gives zero on every null vector. Testing n and −n
first kills the time-space entries, then the spatial block must be scalar
with opposite time entry. Thus $`\mathrm{Ric}=\lambda g`$. Conversely
for that tensor the square is the constant $`100\lambda^2`$, giving
$`I_{\mathrm{local}}=5c_*\lambda^2`$. Finiteness at every point forces
$`\lambda`$ constant by the contracted Bianchi identity. This is exactly
Einstein vacuum with cosmological constant $`\lambda`$ in four dimensions;
zero cost requires $`\lambda=0`$. Squaring loses its sign.

**Why this is not a derivation of gravity from arithmetic alone.** We
chose a finite-cost criterion, a reference and an order of limits. Classical
geometry does the null-direction test. Squaring the fractional shift of
the second moment alone would give the same result up to normalization;
even the ordinary small-volume coefficient gives the same Ricci combination
if an independent duration is supplied. Compare the quite different
physical hypothesis in [Jacobson's entanglement equilibrium](https://doi.org/10.1103/PhysRevLett.116.201101).
No entropy extremum or source stress tensor was used here.

## 4. Remove the cutoff first: the price of allowing very thin intervals

A tiny volume need not mean all endpoints are close in a fixed lab. Hold
one sufficiently short null segment fixed; let timelike pairs approach it.
In a normalized frame their metrics approach a plane wave, not necessarily
flat space. This is the [Penrose limit in null Fermi coordinates, (5.6)–(5.10)](https://arxiv.org/abs/1202.0540).
For affine length l, parallel null tangent k and orthonormal parallel screen
vectors $`e_i`$, the limiting profile on the unit t interval is

```math
 H_{ij}(t)=-l^2\,\mathrm{Riem}(k,e_i,k,e_j)_{lt}.
 \qquad\text{(A9)}
```

For precision, take null Fermi coordinates along the central geodesic,
with the second null vector normalized to pair to −1 with k. Write the
original coordinates as $`(lt,lb^2 v,lb X)`$ and divide the metric by
$`l^2 b^2`$. Use axial tips at $`t=v=0,1`$. Taylor expansion gives (A9)
smoothly on bounded boxes as b tends to zero: the metric is Minkowski and
its first derivatives vanish on the axis, and the transverse quadratic
term of the time-time entry is the null tidal form with minus sign.
The metrics are uniformly close to flat for small l. The computed small
interval is the physical one: in a buffered box the normalized tips are
uniformly timelike; the exponential charts and radial cuts include the
whole diamond by the [initial tangent argument](ordinary-diamonds.md#3-local-extension-beyond-conformal-flatness).
Indeed any timelike initial direction pulls back, and the corresponding
ray meets the upper past cone within the box; beyond that cut it cannot
still precede the upper tip. This only requires the short segment here,
not a global plane-wave limit. The scalar resolvents and Q converge by
the continuity argument of [§3](local-link-response.md#3-why-the-scalar-variation-exists).

We need a *positive* cost at the null limit, not merely a different metric.
A nonzero second-moment difference suffices: equality of the two analytic
resolvents on any open scale interval would force equality of that moment
at zero. Compact-support positivity in (A3) then gives the claim. There
are two ways to get a difference:

1. **Non-Einstein Ricci tensor.** Choose k with nonzero null Ricci. For a
   small constant symmetric profile H, the fractional second-moment change
   is $`\mathrm{tr}(H)/120+O(\|H\|^2)`$. To check this directly use the
   [disk integrals](vacuum-links.md#the-link-cone-not-the-usual-curved-propagator),
   which do not require trace zero. For segment length a the relative
   linear changes of D, F and incoming I are respectively
   $`a^2\mathrm{tr}(H)`$ times $`1/12,-1/30,-1/40`$. Insert these in
   $`m_2=\pi^2\int r(0,t,1)(I^2+J^2-IJ)\,dt/(54 F(0,1)^2)`$.
   In (A9) the correction is thus
   $`-l^2\mathrm{Ric}(k,k)/120+O(l^3)`$.
2. **Einstein but nonzero Weyl.** Now H is trace-free along the entire
   segment. Choose k whose trace-free screen form at the start has
   eigenvalues $`\pm a`$ with $`a\ne0`$. From (V4) the fractional change
   is $`-11l^4 a^2/5292+O(l^5)`$. Indeed D, F and the first moment integrals
   in (V2) are smooth functionals near zero profile: iterate the Jacobi
   integral equation, dividing each segment solution by its length before
   taking determinants and square roots. The jth iterated term after
   division is bounded by $`\|H\|_\infty^j/(2j+1)!`$ on unit segments.
   The linear determinant variation is a weighted integral of the trace
   and vanishes on **every** trace-free profile. Thus replacing the leading
   constant matrix of size $`O(l^2)`$ by the profile differing by $`O(l^3)`$
   costs only $`O(l^5)`$.

For the screen assertion in case 2, if all null screen forms vanish, add
and subtract the forms for $`k=e_0\pm e_i`$ in an orthonormal tetrad.
For distinct spatial i,j the even part gives
$`C_{0j0j}+C_{ijij}=0`$ for Weyl C. Exchanging i,j makes all electric
diagonals equal, hence zero by tracelessness. Apply in every spatial frame,
so the electric tensor is zero. The odd part gives $`C_{0jij}=0`$, i.e.
off-diagonal magnetic entries vanish, also in every spatial frame. The
magnetic tensor is symmetric trace-free, hence zero. The two tensors
determine C by the Weyl symmetries and traces. This proves the assertion.

In either case choose a sufficiently short such segment inside K, with
endpoints strictly interior. The nonzero limit persists on an open patch
of starting positions, lengths and directions by smooth dependence. This
is a **positive measure divergence**, not a conclusion from a single ray.
Indeed put $`z=b^2`$. For a fixed starting point, the map from length,
direction and z to the upper endpoint has nonsingular Jacobian at z zero:
length and angles parametrize the regular null cone and the remaining
direction is transverse. In the Fermi frame its pairing with k is $`-l`$.
The physical pair density is bounded below on a smaller patch, whereas
$`V_D\asymp z^2`$ by the metric scaling. Consequently the inner integral
with cutoff removed dominates a positive constant times
$`\int_0^\epsilon z^{-2}\,dz`$. If either tensor obstruction occurs at a
point, it persists nearby and such patches exist in every sufficiently
small lab there.

Conversely, an Einstein metric with vanishing Weyl has constant sectional
curvature. In a small space-form chart the normalized response depends
only on duration, by local isometries. Even the thin intervals are
isometric to short rest intervals (use normal charts along their axes and
the same radial-cut coverage). Thus (A7) applies uniformly and gives the
same limit $`5c_*\lambda^2`$ in both orders. This proves the proposed
second pair of criteria. It also explains how a Ricci-flat wave can have
zero local cost yet infinite thin-interval cost. No singularity in the
metric or infinite number of events in a finite diamond is required.

## 5. What if the arithmetic report is incomplete?

Here the new mathematics does more than rename a classical curvature
invariant. Ask whether an **additional nonnegative report**, supported at
different log scales, can repair a violating arithmetic packet. Use the
entire packet at all ordinates, not a finite selection of dips. This is an
adversarial question about the measurement rule, not the assumption that
spacetime can add arbitrary signals. For each D allow smooth $`P\ge0`$
outside $`[-1,1]`$ and replace $`Q(f_D)`$ by $`Q(f_D+P)`$.

- If the combined support must fit in a fixed interval of length L,
  [the SAC compact packet bound](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2023-L2107)
  gives $`Q(f_D+P)\ge c_L\|f_D\|_2^2`$ by disjointness. Even signed
  additions cannot help. The bound is independent of any finite Galois
  level used for the extra labels, with the original function lifted
  constantly across labels. Taking the infimum cannot rescue an excluded
  history: the lower bound repeats the divergences with an ordinary
  squared integral in place of Q; zero addition retains the upper bounds.
  More precisely the optimized **liminf** and **limsup** pass the same
  finiteness and zero tests, without needing convergence of optimizers.
- With unrestricted support **on just the far positive side**, the
  [SAC positive interpolation theorem](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2266-L2396)
  gives the opposite answer. Use trivial type, input $`-f_D`$, support
  $`[A,\infty)`$ with $`A>1`$, room constant one, decay rates 1/4 and 1.
  There is a smooth nonnegative P there whose **whole** packet cancels the
  one observed, with $`\int e^{-x/2}P(x)dx=O(e^{-A/4})`$ uniformly in D.
  The required finite list of input derivative bounds is uniform by the
  spectral probability formula on our compact window. This is exact
  simultaneous interpolation at infinitely many frequencies with a sign
  restriction, not a least-squares fit. The other mass is not controlled:
  for any nonzero observed coefficient it is at least
  $`e^{A/2}|\widehat f_D(\gamma)|`$ by positivity. Similarly a bound on
  either mass alone can be evaded by moving to the appropriate side.
  An exact disjoint correction of a nonzero signal must have unbounded
  support. Truncating it smoothly gives arbitrarily small residual energy
  but no fixed bound on the combined span.

Thus in the **pointwise** minimization over unconstrained extra reports the
cost is zero on *every* interval of *every* history. No simultaneous smooth
choice over histories is required or asserted. Such a correction need not
be any causal-set response: an actual scalar resolvent is analytic at
positive scales and cannot be changed only on a remote interval. This is
a constraint on what can be inferred from arithmetic compatibility, not a
new freedom to alter the geometry. Neither interpolation nor the arithmetic
tensor growth model chooses a physical cutoff or law.

## 6. Reproducible diagnostics

[Implementation](../arithmetic_history.py) and [tests](../test_arithmetic_history.py).
For $`w=\exp(4-4/(1-x^2))`$ inside its support, (A4) on the common tangent
shape gives, at 512 samples per unit x:

| Pole term | Gamma term | Prime term | Sum |
| ---: | ---: | ---: | ---: |
| .0112008493855365 | −.0100551136655278 | −.0011456650510961 | .000000070668912679 |

The sum at resolutions 128 through 1024 differs from a separate sum over
the first 80 positive ordinates (about $`7.06689126818\times10^{-8}`$) by
less than $`10^{-17}`$. This is floating-point agreement, not a rigorous
tail bound or a finite-order detection of the zeros. The calculation uses
FFT padding to length 128 for the archimedean integral. The tests also
compare a direct four-variable cone variation with (A1), a traceful
isotropic plane wave with §4 and a finite chain with dense linear solves.

The zoom-first pair integral divided by $`c_*`$ gives the following
continuum check. Compare $`\mathrm{Ric}=g`$ with a null-dust tensor
$`\mathrm{Ric}=b b^T`$, $`b=(1,1,0,0)`$ in an orthonormal frame. This is
a comparison of local tensors, not a simulation of matter or collapse.

| Relative cutoff | Einstein | Null dust | Null dust times square root of cutoff |
| ---: | ---: | ---: | ---: |
| .01 | 1.125390 | 1.240102 | .124010 |
| .0001 | 4.172258 | 41.033223 | .410332 |
| 1e−8 | 4.990044 | 5,118.32 | .511832 |
| 1e−12 | 4.999900 | 514,246.97 | .514247 |
| Limit | 5 | Infinite | 18/35 |

Angular integration uses $`\mathbb E n_i n_j=\delta_{ij}/3`$ and the sum
of the three delta pairings divided by 15 for the fourth moment. The code
integrates in log s and substitutes a square at the lower d edge. The
small-order `interval_cost` routine returns the fractional-volume version,
using the supplied exponent 1 for (A5). Its dense Krylov steps and repeated
quadrature are meant for small checks only. None of these continuum numbers
is evidence of finite-sprinkling convergence rates or a successful
empirical Einstein test.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python arithmetic_history.py --zeros 80
.venv/bin/python -W error -m unittest -v test_arithmetic_history
```
