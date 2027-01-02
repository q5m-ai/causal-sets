# One catalogue, many overlapping intervals

**Can a non-Einstein example really come from consistent measurements of
one history?** Yes. The [synchronized phases](shared-clocks.md) and the
[common probe field](exposure-price.md#force-one-probe-value-on-every-overlap)
can be run on the **same** finite order, with the same weight assigned to
an event in every interval containing it. The event-wise coefficients
of the resulting experiment have a mean-square limit, even with every
nonempty strict interior included. This is different from convergence
of the upper arithmetic mass, which [fails already in flat space](uncut-cost.md).

Here are proposed catalogue and sampling results, conditional on the local
geometric arguments in [A1–A2](local-link-response.md). Written draft,
not independently reviewed or Lean-checked. No physical selection claim.

## 1. What a single event reports

Use normalized physical volume $`\mu`$ on a sufficiently small buffered
convex normal lab K and product endpoint measure P as in the [price
calculation](exposure-price.md#1-what-is-being-measured). Write $`A_D`$
for the per-pair vector reading. Examples are the whole twice-forward
packet, any finite list of its synchronized entries, or the zero beat
alone. Before zooming, for a frequency or a difference q the entry is

```math
 A_D(q)=u^{-2iq}\widehat f_D(q)^2,\qquad
 u=\mu(D),\quad f_D(x)=w(x)(R_D(e^x)-R(e^x)).
```

Use the original [link prescription](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-spectrum.md#1-which-spectrum).
Use bounded kernel values, zero for pairs not forward chronological and
for empty interiors. Here boundedness in Hilbert norm follows even for the
whole single packet from uniform log-derivative bounds on the window,
integration by parts and the zero count. In (E5) take $`a_D=\lVert A_D\rVert`$,
$`a_D V_y=A_D`$ (the direction need not depend on y alone here).

On n iid volume events form each entry from the induced strict interior,
with $`u_{ij}=|D_{ij}|/n`$. Give event k the vector

```math
 B_n(k)=\frac1{n(n-1)}\sum_{i,j:\ k\in D_{ij}}
                       \frac{A_{ij}}{u_{ij}} .\qquad\text{(H1)}
```

Define $`W_n`$ by using the norms inside the sum. With a common bounded
probe b the two ways of processing the experiment agree **identically**:

```math
 \frac1n\sum_k b_k B_n(k)=\frac1{n(n-1)}\sum_{i,j:\ |D_{ij}|>0}
                   A_{ij}\frac{\sum_{k\in D_{ij}}b_k}{|D_{ij}|} .
```

No coordinates are needed. One event can be used in many intervals;
independence between those intervals would be a mistake. For a larger
common interval of size m, taking its conditional event measure and then
restricting to D gives the same answer as restricting directly to D.
The arithmetic shift also adds exactly, by factoring $`n/|D|`$ through m.
When changing *outer* labs this statement concerns each shared inner
reading, not equality of the lab averages. A single infinite iid sequence,
or one Poisson rain with increasing density marks, couples resolutions.
Recompute the links on restriction. The numbers need not agree under
thinning; it is the sampled order and conditioning that are consistent.

## 2. Why reusing an event is safe

Let $`B(r)=\int_{D\ni r} A_D/u\,dP`$ and similarly W. The key estimate is

```math
 \sup_{r\in K}\int_{D\ni r}\frac{dP}{u}\le C .\qquad\text{(H2)}
```

The translation proof of (E5) works in the tangent. Here is a comparison
for the actual curved lab, uniform as the lab shrinks. Work in normal
coordinates centered at r in units of lab duration T. Write the endpoints
as $`-X,Y`$, with X and Y future causal for the Minkowski tangent metric
$`\eta`$, and put $`h=X+Y,\ s_0=-\eta(h,h)`$. They range in a fixed
box. On the straight segment from $`-X`$ to Y, the Gauss identity and
the quadratic normal-coordinate bound imply

```math
 |(g_z-\eta)(h,h)|\le C T^2 |z\wedge h|^2
 = C T^2 |X\wedge Y|^2\le C' T^2 s_0 .
```

Here use Euclidean norms in the chosen chart: $`g_z-\eta`$ annihilates z
and its size is bounded by $`CT^2|z|^2`$. For the last inequality write
$`X=a(1,n), Y=b(1,m)`$ with unit-ball spatial vectors; use
$`|n-m|^2\le 2(1-n\cdot m)`$, $`s_0\ge2ab(1-n\cdot m)`$ and bounded a,b.
For small T the straight segment is timelike for $`s_0>0`$ and gives a
lower bound on the geodesic proper time. Thus $`u\ge c s_0^2`$ by the
[volume lift](local-link-response.md#2-the-continuum-operator-and-the-individual-order-limit).
The densities in this chart are bounded. At fixed h the permitted X lie
in the flat diamond from zero to h, of volume proportional to $`s_0^2`$.
Integration over h proves (H2); null boundaries are negligible.

For event positions $`X_k`$ the proposed convergence is

```math
 \mathbb E\frac1n\sum_k\lVert B_n(k)-B(X_k)\rVert^2\to0,
 \qquad\text{also for }W_n,W. \qquad\text{(H3)}
```

**First bound the small interiors.** Temporarily split by *true* u at
$`0<\delta<1`$. By exchangeability fix the witness index. Bound its
small-u part in norm by the scalar sum of a constant times
$`1_{r\in D}/u_{ij}`$ over those pairs, with the (H1) normalization.
Square and distinguish disjoint endpoint indices from repeats. On
conditioning on the witness and up to four other points, each containing
interior has at least the witness and a binomial count with at least n−5
trials of probability u. The two counts need not be independent. For
large n,

```math
 \mathbb E\left[\left(\frac n{1+\mathrm{Bin}(n-5,u)}\right)^2\right]
        \le \frac C{(u+1/n)^2} .
```

For $`nu\le1`$ use the trivial bound. Otherwise compare the reciprocal
square at count j to $`2/((j+1)(j+2))`$ and shift the binomial sum by
two. Cauchy–Schwarz for the two counts and conditioning on r bound the
four-distinct contribution by a constant times

```math
 \int \left(\int_{D\ni r,\ u\lt\delta}\frac{dP}{u}\right)^2 d\mu(r).
```

This vanishes with the split by (H2) and domination. Repeated endpoints
are an $`O(1/n)`$ fraction. Even dropping the restriction on u, a single
squared summand averaged over the witness is at most
$`C\int u/(u+1/n)^2\,dP=O(\sqrt n)`$. Indeed the radial chart in (A2)
has bounded density in squared proper time, and the positive lower bound
on the volume factor there gives the cumulative bound
$`P(0<u\le z)\le C\sqrt z`$, which suffices by dyadic summation.
For products use Cauchy–Schwarz again. Thus all repeat terms vanish.
The continuum tail also vanishes in squared mean by (H2).

**Then identify the rest.** On $`u\ge\delta`$, replace the coefficient
$`A_{ij}/u_{ij}`$ by $`A_D/u`$. Jensen over endpoint pairs bounds the
expected squared error averaged over witnesses by the expected one-pair
squared coefficient error times $`u_{ij}`$, taken as zero if empty. This
tends to zero: condition only on the tips and count. The induced sample
is uniform inside D, so (A2) gives convergence of the windowed response,
and of its packet by uniform derivative bounds. Counts below half their
mean have exponentially small probability for fixed split; even a factor
n on this exceptional event is harmless. The remaining empirical average
at a fixed witness is a bounded pair statistic of the other points. Its
conditional variance vanishes by counting repeated indices and its mean
has only the omitted-witness normalization error. This proves (H3) without
applying a fresh-sample link limit to an interior with several tips fixed.

Consequently the empirical RMS loads converge in probability. For a common
field, the error from replacing the coefficients in (H1) goes to zero
**uniformly** over unit bounded arrays on the sample by Cauchy–Schwarz.
For a fixed bounded measurable continuum field the remaining average
converges by the law of large numbers. This is not uniform integration
over arbitrary continuum fields. In lab units (H2) also controls the
continuum zoom: the normalized coefficients of (T3) are uniformly bounded,
so their loads stay bounded. Thus even a requirement of ordinary RMS
accuracy on a shared field does not imply the smooth-seam condition.

## 3. Two different limits in flat space

For the **zero beat** $`a_D=|\int f_D|^2`$. Take the interval-first price
of the actual finite catalogue, with M exposures tending to infinity
*at this fixed n*. By (E3) and the scalar lower bound with a floor no
higher than $`1/\sqrt n`$, the scaled minimax error tends to

```math
 J_n=\frac1{n(n-1)}\sum_{i,j:\ |D_{ij}|>0}\frac{a_{ij}}{\sqrt{u_{ij}}} .
```

In a flat lab, B and W in the continuum vanish, so the event-first and
common-field constants converge to zero by (H3). **But** if $`a_m`$ is
the mean zero-beat amplitude in a fresh m-event flat order,

```math
 J_n\longrightarrow J_*=
 \sum_{m\ge1}\frac{\Gamma(m+1/2)}{2m!\sqrt m}\,a_m>0
 \quad\text{in mean absolute error}. \qquad\text{(H4)}
```

Indeed the [weighted-layer argument](uncut-cost.md#weighted-layers)
applies unchanged at each fixed m, now with the new bounded weight.
The expected remainder past a fixed layer is bounded by a constant times
$`\sum m^{-1}a_m`$ over that tail, by the same beta integral. The uniform
resolvent bound and [(L6)](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-spectrum.md#what-converges) on the fixed
window give $`a_m=O(m^{-1/4})`$: bound one absolute signal integral by a
constant, then take expectation of the other. Thus the series converges.
The singleton alone gives about 0.0317864 for the specified window.

More sharply, let $`R_{n,M}`$ be the interval-first minimax RMS error given
the catalogue, still with interval-dependent responses. As n increases:

- If $`M/n\to\infty`$, then $`\sqrt M R_{n,M}\to J_*`$ in mean absolute
  error, by the same lower bound at $`1/\sqrt n`$ and the full upper bound.
- If $`M/n\to0`$, then $`\sqrt M R_{n,M}\to0`$ in mean absolute error.
  Ignore sizes through a fixed m. Their scaled bias costs at most
  $`\sqrt{Mm/n}\,J_n`$. The remaining scaled error is bounded by the
  remaining part of (H4), uniformly small in expectation for large m.

This separates catalogue density from the number of calibration draws. It
is neither an assertion about the intermediate ratio nor convergence of
the earlier uncut positive cost. For general geometry one can first take
n to infinity with the calibration design parameters fixed. There is no
claim here of a quantitative finite-catalogue rate for the shrinking-lab
experiment.

## 4. Finite check

[Code](../exposure_price.py), [tests](../test_exposure_price.py). Eight
flat orders per size, seeds `[20270124,n,i]` with i from 0 through 7.
Include all nonempty strict interiors at zero beat. The first two columns
after n are the large-exposure RMS constants **at fixed catalogue**;
the third is the raw per-draw RMS for uniform pairs followed by a uniform
witness, using the sign divided by u on hits. We compute these design
quantities, not estimates from noisy experiments.

| n | Interval first | Event first | Uniform pair then event |
| ---: | ---: | ---: | ---: |
| 128 | .010301 | .002718 | .081746 |
| 256 | .015272 | .002851 | .116807 |
| 512 | .024560 | .003242 | .171435 |
| 1,024 | .032308 | .003114 | .227756 |

The event-first values are small, **not yet showing reliable decay**.
The singleton lower bound is a limit contribution, not a bound on each
row. One 69-event interior triggered a tridiagonal eigensolver failure;
the [link solver](../order_response.py) now retries by QR, not by changing
the order or dropping modes. The regression also compares to dense solves.
An additional check used squared separations, Boolean matrix products for
the links, dense Hermitian eigenvectors and 144-point Gauss integration
instead of the source Krylov reduction and uniform scale grid. Across
348,526 nonempty interiors on those 32 orders, all four per-order outputs
(including the mean event load) agreed within 4e−15 absolute. This is a
numerical cross-check, not independent review of the asymptotics.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python -W error exposure_price.py --trials 8
.venv/bin/python -W error -m unittest -v test_exposure_price test_order_response
```
