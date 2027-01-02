# The integers heard by a constant source in a 4D diamond

**Research draft.** Can we throw away the [tensor selector](selection-price.md)
and still get its arithmetic from an ordinary **3+1D** causal set? There
is a route using just links. It predicts the same zeta zeros, by a different
transform, and even recovers the selector's common noise law with an extra
random-probe experiment. Neither the calculations nor the interpretation
have been independently reviewed or Lean-checked. No priority claim.

- Use an existing massless wave prescription. Subtract propagation backwards
  from propagation forwards. Give every event equal weight. No marked clock,
  directions, arithmetic patterns, continuum coordinates or fitted cutoffs
  are needed to define the resulting spectral measure.
- In the flat round diamond limit it sees absolute strengths **1, 1/2, 1/3,
  ...**, with shares **60.79%, 15.20%, 6.75%, ...**. The scale is conventional;
  the ratios and shares are not. This is a statement about what the constant
  source sees, **not** a list of all the modes of a 4D field.
- The same limiting law arises on individual random orders in probability.
  The proof must control correlations between empty intervals. Convergence
  of the mean propagator alone would not establish this.
- A particular weighted Fourier transform in log **scale** has exact
  missing frequencies. They are not the eigenvalues above, frequencies of
  a clock, or zeros measured in finite data. In fact the finite data below
  still have sizeable errors. The [curvature test](link-curvature.md)
  predicts that turning on de Sitter curvature fills each fixed cancellation.
  Even the limiting signature does **not** certify a spacetime or select a
  future (§6).

## 1. Which spectrum?

Let $`L_{ij}=1`$ if j precedes i with nothing between them, zero otherwise.
For an N-event order form the real skew matrix B and the Hermitian A:

```math
 B_N=\frac{\sqrt\pi}{3\sqrt N}(L-L^T),\quad A_N=i B_N,\qquad
 \nu_N(E)=\langle e,1_E(A_N)e\rangle,\quad e=N^{-1/2}\mathbf 1.
 \qquad\text{(L1)}
```

This probability measure weights eigenspaces by **squared projection of e**,
not dimension. It is symmetric by complex conjugation and unchanged by
renaming or reversing all relations. For instance its second moment is
$`\pi/(9N^2)`$ times the sum of squared incoming-minus-outgoing link counts.
The [four-event fork and matching](growth-selection.md) already differ, by
6 versus 4 in this sum, despite identical interval totals.

This is the Pauli–Jordan prescription (up to overall sign and units), not
the BDG gravitational action or the [1+1D retarded gain](signal-twins.md).
See [Johnston](https://arxiv.org/abs/0806.3083), [Nomaan X, Dowker and
Surya, (23)–(30)](https://arxiv.org/abs/1701.07212) and the [4D numerical
spectrum in the review, Fig. 5](https://arxiv.org/abs/2306.04800). The
latter concerns the full spectrum. We do not construct a quantum state or
assume an ultraviolet truncation of that spectrum.

For physical volume V put $`T_*^2=\sqrt{24V/\pi}`$. In the standard
retarded kernel $`\sqrt{\rho/6}\,L/(2\pi)`$ take $`\rho=N/V`$, multiply
by the integration weight $`1/\rho`$, subtract the transpose and multiply
by $`8\pi/T_*^2`$. This gives exactly B in (L1). We use iid physical-volume
points, equivalently a Poisson sprinkling conditional on N. In a Minkowski
diamond $`T_*`$ is the duration. By scaling take tips at 0 and 1, no added
tip events. The continuum B uses the same normalization on retarded minus
advanced **integral operators** with physical integration measure, acting
on $`L^2(dV/V)`$. Denote the constant source by 1.

## 2. Why a four-dimensional wave gives integers

Only in the **proof**, exploit rotations: the source and both propagation
operators preserve the radial sector. Write $`u=t-r, v=t+r`$. The physical
probability density there is $`12(v-u)^2`$ on $`0\lt u\lt v\lt1`$. Send
f to $`g(u,v)=\sqrt6(v-u) f(t,r)`$ and extend antisymmetrically to the
unit square. This is unitary onto its antisymmetric subspace.

The flat retarded kernel is $`\delta(t-t'-|X-X'|)/(4\pi|X-X'|)`$.
Integrating the source angle gives the measure $`r' dr' dt'/(2r)`$ on
$`|r-r'|\lt t-t'\lt r+r'`$, equivalently $`a=u'\lt u\lt b=v'\lt v`$.
Since $`dt' dr'=da\,db/2`$, the transformed retarded operator is

```math
 g\longmapsto \frac14\int_0^u\int_u^v g(a,b)\,db\,da
 =\frac14 (D\otimes D)g,\qquad (Dh)(v)=\int_0^v h(a)\,da.
```

The omitted square integrates to zero. Let P subtract the mean in one
variable, $`J=I-P`$, and $`Uh=(h(v)-h(u))/\sqrt2`$, an isometry on
mean-zero functions. Since $`D^*=J-D`$, subtracting the adjoint leaves
$`D\otimes J+J\otimes D-J\otimes J`$ before the factor 1/4. On the
antisymmetric space this gives

```math
 B=2\pi U P D U^*,\qquad g_0=\sqrt6(v-u)=U\big(\sqrt{12}(x-1/2)\big).
 \qquad\text{(L2)}
```

Here and below we use the same symbol for a unitarily transformed operator.
In particular the range closure is the difference space. The periodic
primitive $`PD`$ acts on $`e^{2\pi i n x}`$ by $`1/(2\pi i n)`$ for every
nonzero integer n. The squared Fourier coefficients of the source give

```math
 \nu=\sum_{n=1}^\infty \frac3{\pi^2 n^2}
   (\delta_{1/n}+\delta_{-1/n}),\qquad
 \int |a|^{s-2}\,d\nu(a)=\frac6{\pi^2}\zeta(s)
 \quad (\Re s>1).\qquad\text{(L3)}
```

There is no kernel mass. The constant source is cyclic for the nonzero
radial sector: all these coefficients are nonzero and polynomials are dense
in the continuous functions on the compact spectrum. Nothing asserts that
nonradial modes have these eigenvalues. Nor is this an arithmetic intrinsic
to *every* poset. It uses the light-cone kernel, spherical symmetry and the
endpoints of the interval. Any other system reducing to this periodic
primitive with this source has the same answer.

## 3. From one order to the limit

Write $`f_N=(f(x_j)/\sqrt N)_j`$. We claim, for bounded Lipschitz f on the
closed diamond, with M its sup norm plus Lipschitz constant,

```math
 \mathbb E\lVert B_N f_N-(Bf)_N\rVert^2\le C M^2 N^{-1/2}.
 \qquad\text{(L4)}
```

Here f is deterministic; one cannot iterate this estimate by declaring a
random input independent. The proof below also works with smooth positive
bounded conformal factors with bounded inverse on this diamond **provided**
the interval fractions are $`a=s^2 c(x,y)`$, with c positive, bounded away
from zero and Lipschitz up to the null cone. In that case define B by the
limiting cone integral below. In particular this applies to the de Sitter
control. Constants may depend on the fixed metric.

### Bias of one row

Condition on the receiving point y. For a past point x write d for the
time lag, r for the spatial displacement and $`s=d^2-r^2`$. Use d, s and
direction as variables, with Euclidean measure $`r\,dd\,ds\,d\omega/2`$.
In flat space c is 1. The mean retarded sum on f (before the common
$`1/\sqrt N`$ in the vector) integrates
$`\sqrt{\pi/N}(N-1)(1-a)^{N-2} f(x)/3`$ against the sampling probability.
Putting $`z=\sqrt N s`$ gives the boundary prescription: set $`r=d`$ in
the smooth factors and domain test, use $`e^{-c(x_0,y)z^2}`$ on the
positive half-line, where $`x_0`$ is the null position. The net coefficient
against $`dd\,d\omega`$ is
$`\pi d\,p(x_0)/(12\sqrt{c(x_0,y)})`$ with p the coordinate probability
density. In flat space this is $`2d`$, as required by (L2).

Here are bounds including the edge of the diamond. Extend Lipschitz factors
outside the cone integration domain with the same uniform upper and positive
lower bounds where needed. The binomial-to-exponential replacement costs
$`O((1+z^4)e^{-c_0 z^2}/N)`$ for some positive $`c_0`$, by splitting at
$`a=1/2`$ and expanding the log below that value. All remaining errors can
absorb polynomial factors in z into a slightly slower Gaussian.
For $`s\le1`$ the missing $`d\lt\sqrt s`$ and the change in the radial
Jacobian cost at most $`C s(1+|\ln s|)`$ after integrating d, since
$`d-r\le s/d`$. The larger s tail is exponentially small. Changes in f,
p and c cost $`O(Ms)`$ with the d weight. To handle the domain indicator,
average the **absolute** error over y: for fixed d and direction the two
x positions are translations of y differing by at most $`s/d`$. The volume
of the translated symmetric difference is $`O(s/d)`$ by finite perimeter.
Thus this term costs $`O(M/\sqrt N)`$ in mean absolute error and is uniformly
$`O(M)`$. Squaring (the other bounds are uniform) gives the bias part of (L4).

### Fluctuations of one row

A single incoming link has probability $`O(N^{-1/2})`$ conditional on y by
the same Gaussian bound. This controls the diagonal part of the variance.
For two proposed predecessors let their interval fractions be a,b and
the intersection fraction l. Their conditional joint link probability is
$`1_{\mathrm{unrelated}}(1-a-b+l)^{N-3}`$, versus the product of the single-tip
probabilities $`(1-a)^{N-2}(1-b)^{N-2}`$. The absolute difference is at most

```math
 C e^{-c_0 N(s_1^2+s_2^2)}
 \big(1_{\mathrm{related}}+a+b+Nab+Nl\big).
```

Indeed compare bases $`1-a-b+l`$ and $`(1-a)(1-b)`$ at the same power,
using $`a+b-l\ge(a+b)/2`$, then change the exponent. The two-tip term has
prefactor $`O(N M^2)`$. Integration in the two s variables already supplies
$`O(1/N)`$. For the remaining geometric terms:

- At lag h, every intermediate point with spatial displacement W lies in
  $`|W|\le h`$ and $`h-n\cdot W\le\delta=d-r\le s/d`$, with n the unit
  direction of the proposed predecessor. This cap has volume at most
  $`C h\delta^2`$. For fixed W the fraction of possible n is bounded by
  $`C\min(1,\delta/h)`$ (if the ratio is small then $`|W|\ge h/2`$).
- If $`d_1\le d_2`$, related tips require the first point in the second cap
  at $`h=d_1`$. Multiplying the angular bound by the two Jacobian factors
  $`d_1d_2`$ costs at most $`C s_2`$. Reverse for the other case.
- For the intersection integrate the first cap volume times the second
  angular fraction over $`0\lt h\lt d_1`$. With both Jacobians, the bound
  is $`C d_1^2 d_2\delta_1^2\delta_2\le C s_1^2 s_2`$. Bounded coordinate
  densities suffice; the caps need not have independent occupancies.

Thus both geometric terms, including the factor N on l, cost
$`O(M^2/\sqrt N)`$; the other terms are smaller. Reverse time for outgoing
links, add the two estimates by the squared triangle bound and average over
y. This proves (L4) without assuming independence of the two directions.

### What converges

Use a real positive scale t, or a complex t in a fixed closed subsector
of the right half-plane. Define $`R_N(t)=\langle e,(I+tB_N)^{-1}e\rangle`$,
and likewise R for the continuum source. Equivalently integrate
$`1/(1+t^2 a^2)`$ against the symmetric spectral measure. In flat space
(L2) gives, in untransformed spacetime coordinates,

```math
 \begin{aligned}
 f_t&=(I+tB)^{-1}1
 =\frac{e^{-2\pi tu}-e^{-2\pi tv}}{(1-e^{-2\pi t})(v-u)},\\
 R(t)&=\frac{3(\pi t\coth(\pi t)-1)}{(\pi t)^2}.
 \end{aligned}\qquad\text{(L5)}
```

For the first identity solve the differentiated primitive equation
$`h'+2\pi t h=\sqrt{12}`$ with zero mean and take its difference quotient.
For the second, sum (L3) by the classical partial fractions of coth.
Writing the quotient as an integral of the derivative gives
$`M(f_t)\le C(1+|t|)^2`$. The inverse norm for a real skew matrix is at most
$`|t|/\Re t`$. Apply it to the residual of the sampled **continuum**
solution, then use (L4) and the ordinary sample mean bound:

```math
 \mathbb E|R_N(t)-R(t)|\le C N^{-1/4}(1+|t|)^3.\qquad\text{(L6)}
```

In particular $`\nu_N\to\nu`$ weakly in probability. The second moments
are tight by (L4), and the positive real resolvents determine the law of
the squared strength by Stieltjes uniqueness. Equivalently take a countable
dense set of scales and use subsequences; along a further almost-sure
subsequence the second moments converge by (L4) and the law of large numbers.
This does **not** prove convergence in norm of the random operators or
identify the second largest eigenvalue of the full matrix.

## 4. A convergent frequency test, not a divergent negative moment

At $`s=1/2+i\gamma`$ the integral in (L3) diverges absolutely. Instead let
$`R_p(t)`$ integrate $`1/(1+(ta)^{2p})`$, for any positive integer p.
Use a difference on scales t, 2t and 4t killing a constant and an inverse-t
term. With $`z=2-s`$ the proposed test and result are

```math
 \begin{aligned}
 F_p(t)&=R_p(t)-3R_p(2t)+2R_p(4t),\\
 W_p(s)&=\int_0^\infty t^{z-1} F_p(t)\,dt=C_p(z)\zeta(s),\\
 C_p(z)&=\frac6{\pi^2}(1-2^{-z})(1-2^{1-z})
           \frac{\pi}{2p\sin(\pi z/(2p))}.
 \end{aligned}\qquad\text{(L7)}
```

Indeed $`R_p(t)`$ is the average of (L5) at $`at`$ for the p rotations
$`a=\exp(i\pi(2k+1-p)/(2p)),\ 0\le k\lt p`$ by partial fractions. Thus
$`F_p=O(t^{-2})`$ at infinity and bounded at zero. Integrate (L3) termwise
first at $`0\lt\Re z\lt1`$, using the Euler beta integral. Both sides of
(L7) then extend through $`0\lt\Re z\lt2`$, the apparent pole at z=1
removable. None of the other factors vanishes on $`\Re z=3/2`$. The zeros
are therefore **exactly** the critical-line zero ordinates. No Riemann
hypothesis is required. This works for every p, not just the numerically
convenient p=4. Replacing 2 by any $`b>1`$ and the coefficients by
$`1,-(1+b),b`$ gives the corresponding b factors and the same zeros.

**Finite orders.** Use the full (L1) measure and cut the integral off at
$`T=N^{1/22}`$. By (L6) and the rotations, the expected absolute error on
the critical line is at most
$`C(N^{-1/4} T^{9/2}+T^{-1/2})=O(N^{-1/44})`$, with a constant
depending on p. The same
bound holds for the expectation of the supremum over frequencies by taking
absolute values inside. This is a sufficient slow schedule, **not** a claim
of useful finite resolution. It avoids interchanging the infinite-scale and
large-order limits. In log scale this is an ordinary Fourier transform of
$`e^{3x/2}F_p(e^x)`$. The choice of critical-line weight is an analysis
choice; the integer modes and masses were obtained before making it.

## 5. Why the same law as the tensor selector?

There is a stricter check than comparing zero locations. Ask for the
**joint** law of the noise in [scored exterior powers (G2)](growth-selection.md#3-from-a-tensor-extremum-to-a-probability-law).
The following bridge uses the *real* cyclic space of B generated from the
source, not all angular modes. No stochastic input was needed for (L1)–(L7).

In the orthonormal shifted Legendre basis of degrees $`j\ge1`$ under U,
the first vector is precisely the source. The primitive of a Legendre
polynomial is the difference of its two neighbors divided by $`2j+1`$
before the interval change and normalization. After removing constants,
B has entries $`b_j`$ immediately below the diagonal, $`-b_j`$ above:

```math
 b_j=\frac{\pi}{\sqrt{(2j+1)(2j+3)}},\qquad
 \lVert B-B_m\rVert_{\mathrm{HS}}^2=2\sum_{j\ge m}b_j^2=\frac{\pi^2}{2m+1}.
 \qquad\text{(L8)}
```

Here $`B_m`$ compresses to the first m vectors and is extended by zero.
These vectors can also be generated by applying B successively to the
source and orthonormalizing (Lanczos). On the finite order do just that
with $`B_N`$; **do not** input the Legendre functions or the integers.

Now introduce **additional** independent standard real Gaussian probes X
and $`Y_1,\ldots,Y_d`$ in that space (white coordinates in the infinite
limit). Use the *same* X in all contractions. In mean square, by (L8),

```math
 (Y_j^T B_m X)_{j=1}^d\longrightarrow S G,\qquad
 S^2\ \overset{\mathrm{law}}{=}\ 2\sum_{n\ge1}\frac{\xi_n}{n^2}.
 \qquad\text{(L9)}
```

Indeed conditionally on X these are independent centered normals of
variance $`\lVert B_m X\rVert^2`$. In the limit each real sine/cosine pair
contributes a chi-square with two degrees of freedom times $`1/n^2`$, by
(L2). Thus G is a standard normal vector independent of the common scale S,
and the $`\xi_n`$ are independent mean-one exponentials. Equivalently the
characteristic function at a vector of length r is
$`\prod_{n\ge1}(1+r^2/n^2)^{-1}=\pi r/\sinh(\pi r)`$. The determinant
$`\det(I+r B_m)^{-1}`$ has this limit without drawing the probes. Compare
[classical hyperbolic laws](https://doi.org/10.4153/cjm-2003-014-x) and
[the Kolmogorov and zeta relation](https://doi.org/10.1090/S0273-0979-01-00912-0).
It is not enough to know that each marginal is logistic if one substitutes
independent logistic coordinates.

**Recovering the compression from a single order.** For fixed m, or even
$`m=\lfloor\ln N/(16\ln\ln N)\rfloor`$ for sufficiently large N, the
random tridiagonal matrix of the first m Lanczos steps converges in
Hilbert–Schmidt distance to $`B_m`$ in probability. Here are details of a
conservative estimate in exact arithmetic.

1. With high probability $`\lVert B_N\rVert\le C\sqrt{\ln N}`$. For the
   incoming degree conditional on a tip, its kth falling factorial moment
   is at most $`(C\sqrt{kN})^k`$ for $`k=\lceil\ln N\rceil`$: the union of k
   intervals has at least their **average** volume, so the empty probability
   is bounded by the product of $`e^{-Na_i/(2k)}`$, and each integral is
   $`O(\sqrt{k/N})`$. Use Markov at a sufficiently large multiple of
   $`\sqrt{N\ln N}`$, reverse for outgoing degrees, union over tips and use
   the row and column norm bound.
2. Let $`v_j`$ be the jth continuum vector sampled like $`f_N`$. In the
   original coordinates it is a normalized polynomial difference quotient.
   Its sup and Lipschitz bounds grow at most polynomially in j by the
   polynomial derivative inequality on the unit interval, twice, and the
   fact that r is Lipschitz in spatial position. By (L4), the sample mean
   variance bound and a union bound, with high probability all these vectors
   through $`m+1`$ have norm within $`\epsilon=N^{-1/6}`$ of one, and
   $`B_N v_j=b_j v_{j+1}-b_{j-1}v_{j-1}`$ within $`\epsilon`$ through m
   (take the first backward term zero).
3. Start at $`v_1=e`$. At step j add the previous backward term to the
   skew product, take the norm as the next coefficient and normalize. Skew
   symmetry and induction give exact orthogonality. If all vector and
   coefficient errors so far are at most E, the new unnormalized error is
   at most $`C(\epsilon+\sqrt{\ln N}E)`$, first assuming $`E\le1`$. The
   norm error adds at most $`b_j\epsilon`$; normalizing costs at most a
   further factor $`Cj`$ since $`b_j\ge c/j`$. Hence all errors are bounded
   by $`\epsilon(Cm\sqrt{\ln N})^m=N^{-1/6+3/32+o(1)}`$ or less. This
   closes the induction, prevents breakdown, and beats the square root of
   the number of coefficients.

**What needs new tensor mathematics?** For any fixed finite set of scored
positions, maximize score plus inner product with these contractions. If
$`D=\max_g\lVert x_g\rVert`$, the conditional expected maximum differs
from the limiting one by at most $`D\sqrt d`$ times the Hilbert–Schmidt
error (including the tail), by coupling the same white coordinates. Winner
probabilities converge for an almost surely unique maximizer. By the
[external scored exterior powers theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7399-L7497),
with its [rank-one law](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7692-L7810),
this gives the limiting signed-sector optimum per copy for rank-one columns
1 in the setting of (G2); to compare with r copies add the external error
$`s\Delta_x\ln(r+1)/r`$ for s positions. This **algebraic identification**
is the ATG input, not the Fourier series, probability calculation or (L7).
We have not independently checked the external theorem. No uniform estimate
for a growing list of histories is implied.

The projection matters: unprojected white probes on the entire finite
matrix have conditional second moment $`2\pi\,\#\text{links}/(9N)`$, which
[typically diverges](selection-price.md) like the square root of N. Neither
white probes, the choice of a growth encoding, nor a rule to choose futures
has been derived from causal consistency. This recovers a mathematical
ingredient of the selector; it does not cure its [selection failure](growth-switches.md).

## 6. What the signature cannot certify

Even *all* of (L7) can survive on orders which do not embed anywhere in
flat 4D. This next statement is conditional on the [protected-square
packing argument (S2)](growth-switches.md). In that construction a typical
order admits at least $`cN^{3/2}`$ cell-disjoint switches with each of the
four gaps at most $`2/\sqrt N`$ in magnitude in the stated units. A tip has
at most $`C\sqrt N`$ such partners with high probability, by the single-band
bound, binomial tails and a union bound. Keep each square independently with
probability $`(\ln N)^2/\sqrt N`$. By the same tails some subpacking has
at least $`c' N(\ln N)^2`$ squares and at most $`C'(\ln N)^2`$ per vertex.

All subsets of these full swaps preserve the short-layer records at every
vertex. They alter at most twice that per-vertex bound of incident links,
so the operator change is $`O((\ln N)^2/\sqrt N)`$ **uniformly** over the
whole cube. The resolvent identity bounds the extra error at t by that
quantity times $`C_p t`$, also for the rotated scales. Its contribution to
the cut-off integral is at most $`C_p(\ln N)^2 T^{5/2}/\sqrt N=o(1)`$.
Yet there are only $`\exp(O(N\ln N))`$ flat labelled orders by the
[sign count](selection-price.md). Even after quotienting by at most N!
names per type there are $`\exp(\Omega(N(\ln N)^2))`$ nonflat types here.
This excludes certification by the limiting response, not detection by
arbitrarily precise finite data or failure of a coarse continuum limit.

## 7. Finite checks

[Implementation](../link_spectrum.py) and [tests](../test_link_spectrum.py).
The streamed implementation orders the points by time **only** to generate
and reduce relations. The same L is obtained up to renaming from the
Boolean order alone. Twelve trials each, seeds `[20270119,N,0,i]`, i from
0. Means of the first Lanczos couplings and two resolvent values:

| N | First | Second | Third | R(1) | R(4) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | .62089 | .41095 | .25906 | .75051 | .30475 |
| 2,048 | .70414 | .45415 | .30877 | .70581 | .26093 |
| 8,192 | .75607 | .49260 | .35114 | .68054 | .23931 |
| 32,768 | .78147 | .50874 | .37165 | .66815 | .22906 |
| Limit | .81116 | .53103 | .39580 | .65454 | .21973 |

The three limiting entries use (L8). The finite resolvents and peaks use a
fixed depth **80** approximation, not the slow asymptotic schedule. A
residual check is available: for tridiagonal skew compression H solve
$`(I+tH)u=e_1`$. For real t the scalar error is bounded by the residual
norm $`|t b_{80}u_{80}|`$ using the next coefficient, in exact arithmetic.
At 32,768 events the two heaviest positive peaks averaged .95991 and
.46798 with combined sign-pair shares .61597 and .15117, not exact
integers or exact continuum masses. Individual eigenvalues can split;
weak convergence concerns **total weight in neighborhoods**, not ranked
peaks. At 512 the second heaviest peak can even be close to zero.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python link_spectrum.py --trials 12 --large
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_link_spectrum
```
