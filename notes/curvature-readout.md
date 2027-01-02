# Can an order measure curvature? Two readings, one failed prediction test

**Research draft.** The [link spectrum](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-spectrum.md) predicts a very
specific [de Sitter response](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-curvature.md). Here we test it on new
samples. No coordinates, preferred direction, marked points, zero tables or
true expansion value enter the readings. The known sampling family, size
and an independent flat calibration **are** used for inference. We estimate
a dimensionless combination of size and curvature, not an absolute length.
No observational data, Lean proof, independent proof review or priority claim.

## 1. A prediction without a free slope

Use the same skew link operator B, Hermitian $`iB`$ and normalized constant
source as in (L1). In the flat limit the positive modes seen by the source
are $`1/n`$ and the two signs together carry weight $`6/(\pi n)^2`$.
For conformal duration one and $`\Omega(t)=(1-Ht)^{-1}`$, set
$`\kappa=(H/(2-H))^2`$. Let $`\lambda_n`$ continue the nth positive
**radial** mode, and let $`m_2`$ be the second moment of the source measure.
In a finite order the latter is exactly the squared norm of B on the source.
The eigenvalue derivative in (C2) and the scalar resolvent derivative (C3)
give two predictions:

```math
 \begin{aligned}
 D_n&=n\lambda_n/\lambda_1-1
 =\frac{1-n^{-2}}{2\pi^2}\kappa+O_n(\kappa^2),\\
 D_3&=\frac{32}{27}D_2+O(\kappa^2),\\
 m_2&=\frac{\pi^2}{15}\left(1+\frac{\kappa}{6}+O(\kappa^2)\right).
 \end{aligned}\qquad\text{(M1)}
```

For the last line expand $`R(t)=1-m_2t^2+O(t^4)`$ in (C3). The first
prediction removes any common change of units. The second uses the absolute
normalization in (L1). Neither is the original gravitational action. In the
continuum, [projecting the full weighted operator](../order_response.py) at
depth 64 gives the following control, **not** the finite experiment:

| H | Actual parameter | Second shift | Third shift | Ratio | Six times relative moment shift |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .2 | .01235 | .000473 | .000561 | 1.185186 | .01236 |
| .4 | .06250 | .002487 | .002947 | 1.185211 | .06292 |
| .6 | .18367 | .008049 | .009541 | 1.185439 | .18660 |
| .8 | .44444 | .025126 | .029831 | 1.187248 | .44490 |

The weak-field ratio is 1.185185... . It is not an exact identity at
finite curvature. Comparing fractions of the top strength matters; these
are not shifts of the zeta zeros.

## 2. Held-out orders

[Readout](../curvature_readout.py), [tests](../test_curvature_readout.py).
For each N generate 24 independent calibrators in flat space (group −1),
then 24 cases each in groups 0, 4, 6 and 8 with H equal to the group divided
by ten. Seeds `[20270120,N,group+1,trial]`, trials starting at zero. The
finite reading functions and groups were fixed before the run, not an
externally registered trial. The generator uses physical volume as in
[the earlier control](https://github.com/q5m-ai/causal-sets/blob/ceefa9b54e09863715c75159d4633cbfa89df95a/notes/link-curvature.md#5-checks-and-a-failed-finite-frequency-test).
Every reading is from **one** order; no training on the test examples.

**Moment.** Estimate $`\kappa`$ by six times the fractional change of
$`m_2`$ from the flat calibration mean, without clipping. For each specified
alternative classify as curved above half its actual parameter, flat below.
This is a two-hypothesis test, not recovery of an unknown metric. Use the
same held-out flat set in each comparison. The counts across columns or
alternatives are not independent replications.

| N | H | Mean estimate | Sample SD | Right flat / 24 | Right curved / 24 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2,048 | 0 | .056 | .110 | — | — |
| 2,048 | .4 | .184 | .182 | 9 | 20 |
| 2,048 | .6 | .342 | .174 | 13 | 22 |
| 2,048 | .8 | .874 | .157 | 23 | 24 |
| 8,192 | 0 | −.002 | .079 | — | — |
| 8,192 | .4 | .072 | .069 | 14 | 16 |
| 8,192 | .6 | .240 | .074 | 22 | 24 |
| 8,192 | .8 | .614 | .047 | 24 | 24 |

The flat references were .490822 and .569681 versus the limit .657974.
Finite-size bias is serious even after calibration. In particular, success
at telling two cases apart does **not** imply accurate estimation of the
curvature. For shrinking positive alternatives with
$`N^{1/4}\kappa_N\to\infty`$, (L4) applied to 1 and the sample mean bound
instead give consistency of this threshold test: the relative moment error
is $`O_{\mathbb P}(N^{-1/4})`$ uniformly near zero, including for a fixed
positive number of independent flat calibrators. This is a sufficient rate.

**Mode ratios.** Do not sort all positive eigenvalues as if they were
radial. Take the source-weighted mean absolute strength in each of three
bands separated by flat midpoints: above 3/4, from 5/12 to 3/4, and from
7/24 to 5/12 (lower end included). If a mass is negligible the reading is
undefined; none were dropped here. Use these centers in place of the three
strengths and subtract the flat calibration mean of each D. This is a
depth-80 Lanczos diagnostic. In the full limiting source measure at small
curvature the continued simple radial eigenvalues are isolated in these
bands by operator-norm continuity, with nonzero source masses. The fixed
depth is **not** an asymptotic guarantee for resolving them.

| N | H | Mean calibrated second shift | Mean calibrated third shift |
| ---: | ---: | ---: | ---: |
| 2,048 | .4 | −.01566 | −.01976 |
| 2,048 | .6 | −.05584 | −.11909 |
| 2,048 | .8 | −.10472 | −.29314 |
| 8,192 | .4 | .00574 | −.02015 |
| 8,192 | .6 | .01181 | −.01975 |
| 8,192 | .8 | .02805 | −.00968 |

**Failure:** we cannot confirm the 32/27 prediction from these orders.
The third shift even has the wrong sign in all six means. For example the
held-out flat shifts at 8,192 were .00306 and −.01377 after calibration,
larger in magnitude than the weak-field predictions. Finite broadening,
leakage across fixed band edges and movement of the flat baseline all
matter. We did not move the bands or refit a slope to make them agree.

```sh
export OPENBLAS_NUM_THREADS=1
.venv/bin/python curvature_readout.py --size 2048 --trials 24
.venv/bin/python curvature_readout.py --size 8192 --trials 24
.venv/bin/python -m unittest -v test_curvature_readout
```
