# Does discreteness supply the missing finiteness condition?

**No.** In the [arithmetic history test](arithmetic-history.md) there are
three limits: dense sampling, shrinking the outer lab and allowing relatively
smaller subintervals. It is tempting to dispense with the last cutoff since
an order already has a smallest nonempty interval size. For precisely the
proposed positive cost this fails **even in Minkowski space**. The smallest
nonempty interiors alone suffice. This note gives a written asymptotic
argument and finite diagnostics. Not independently reviewed or Lean-checked.

## 1. The uncut mean

Sample N independent uniform volume events in a flat four-dimensional
diamond, with no added tips. Write $`D_{ij}`$ for the strict interior of
an ordered chronological pair, $`n_{ij}`$ for its event count. Give an
empty interior cost zero; do not divide by zero. Let $`E(C)`$ be exactly
[(A3)](arithmetic-history.md#1-from-the-flat-cancellations-to-one-length)
on the induced order C, using the constant-source skew link response,
a fixed nonzero smooth window and both signs of the critical-line ordinates.
Use fractional volumes, i.e. the dimensionless version of (A5):

```math
 U_N=\frac1{N(N-1)}\sum_{i\prec j,\ n_{ij}>0}
       \frac{N}{n_{ij}} E(D_{ij}).
```

For a fresh m-event flat sample write $`e_m=\mathbb E E(C_m)`$. Then the
proposed limit in mean absolute error is

```math
 \frac{U_N}{\sqrt N}\longrightarrow
   \sum_{m\ge1}\frac{\Gamma(m+1/2)}{2m!\,m}\,e_m
   \quad\text{in }(0,\infty).\qquad\text{(U1)}
```

All $`E(C)`$ are uniformly bounded: the spectral probability formula
bounds the response and its first log derivative independently of size.
Use compact support and one integration by parts in (A3). Moreover every
finite nonempty C has strictly positive cost. Its resolvent is rational
with finitely many poles. It cannot equal the flat resolvent on an open
interval because the latter has infinitely many poles by (L5). Use the
compact packet lower bound in (A3). For a singleton the response is just
one. The [first nonempty layer count (P2)](selection-price.md#2-the-scale-of-a-typical-record)
already gives a positive lower bound on the limiting ratio, namely
$`\sqrt\pi\,e_1/4`$. The same divergence persists if **any fixed number**
of smallest layers are omitted. It does not say that each individual
interval has infinite cost.

### Weighted layers

Given fixed tips and exactly m interior points, their conditional law is
uniform in the interior. All flat timelike diamonds are related by an
order- and relative-volume-preserving map, so the conditional expected
weight is exactly $`e_m`$, not an evaluation on the mean operator. The
weighted count divided by $`N^{3/2}`$ tends in mean square to
$`e_m\Gamma(m+1/2)/(2m!)`$ for each fixed m. To see the extra step over
(P2), use the same near-null scaling for two pairs of proposed tips. For
almost every limiting configuration of four tips the null segments are
disjoint. The intervals eventually separate and contain no other proposed
tips. Conditional on counts in the two disjoint regions, their interior
samples are independent, so the new factor in the second moment is
$`e_m^2`$. The uniform energy bound controls the shared-tip terms and
preserves the Gaussian majorant in (P2). This argument does **not** assume
independence of overlapping intervals at finite N.

For the tail, the flat density of the square root s of the interval
fraction on ordered pairs is bounded by (P2). For $`b=N-2`$ and $`m\le b`$,

```math
 \int_0^1\binom bm s^{2m}(1-s^2)^{b-m}\,ds
   =\frac{\Gamma(b+1)\Gamma(m+1/2)}{2\Gamma(b+3/2)m!}.
```

The expected contribution of sizes above M to the left side of (U1) is
thus bounded by a constant times $`\sum_{m>M}m^{-3/2}`$, uniformly in N.
Truncation proves (U1). This is a flat fixed-count statement, not the
original BDG action or a bound on its fluctuations.

## 2. Direct check of the first three layers

[Code](../microscopic_cost.py), [tests](../test_microscopic_cost.py).
Use the window in [the arithmetic calibration](arithmetic-history.md#6-reproducible-diagnostics).
There are only seven possible readings through size three, counting types
up to order reversal (some values coincide). The columns below correspond
to the **number of comparisons inside** the interval, not the number of
links to its tips. Units for energy and the last column are one millionth.

| Interior size | Zero | One | Two | Three | Contribution to (U1) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 3.305517 | — | — | — | 1.464719 |
| 2 | 3.305517 | .285069 | — | — | .499080 |
| 3 | 3.305517 | 1.340029 | .095713 | 1.718756 | .255277 |

The probabilities are 9/10 and 1/10 at size two and proportional to
265, 66, 18, 1 at size three. Indeed a specified event has both others in
its future with probability 1/105 by the second moment of the future
fraction. Conditional on this, the remaining pair is comparable with
probability 1/10. Count the three possible minima and reverse the forks;
the expected comparison count 3/10 then fixes the one-comparison probability.

Twelve independent flat samples per size, seeds `[20270123,N,trial]`, trials
starting at zero. These are **only** the positive first three contributions,
not the full mean; figures again in millionths.

| N | Mean singleton count | Mean partial cost | Divided by square root of N |
| ---: | ---: | ---: | ---: |
| 256 | 459 | 7.842 | .4901 |
| 512 | 1,797 | 15.853 | .7006 |
| 1,024 | 6,475 | 29.281 | .9150 |
| 2,048 | 21,529 | 49.315 | 1.0897 |
| 4,096 | 70,212 | 81.531 | 1.2739 |
| Partial limit | — | Infinite | 2.2191 |

The observed ratios are still far from that partial limit. The actual
order-only arithmetic response has a sampling background which grows in
this uncut average. Nothing in local finiteness, positivity or finite
arithmetic realizability removes it. Subtraction of a sampling background
would be a new prescription.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python microscopic_cost.py --trials 12
.venv/bin/python -W error -m unittest -v test_microscopic_cost
```
