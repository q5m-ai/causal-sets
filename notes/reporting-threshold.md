# Can one consistent set of reports hide the slow tail?

**Proposed sharp threshold.** Matching all the arithmetic frequencies
separately for each experiment is one thing. Can one match them *at
once*, using nonnegative reports which add up correctly when we subdivide
the data? Yes, even for a non-Einstein metric, if we let one additional
reading change enough. That reading is the action on constants in the
arithmetic tensor curve. Keeping it even within a bounded factor in each
size range rules out the substitution.

This is about [the twice-forward tangent (T3)](propagation-tail.md#2-one-zoom-without-an-interval-cutoff),
not an extra choice of causal relations or a bound on a detector's noise.
It uses a quantitative interpolation theorem, not just the locations of
the zeros. The statement is conditional on the cited arithmetic manuscripts
and the preceding local calculation. Written draft, not independently
reviewed or Lean-verified.

## 1. A closure question without a prescribed cost

Let u be the volume fraction of a subinterval in the unit tangent lab.
Set $`y=-2\ln u=-4\ln s`$, let $`H=\phi*\phi`$ and write $`k(y)`$ for
the weighted displacement density in [(T4)](propagation-tail.md#3-which-arithmetic-class-contains-the-answer).
Thus H is smooth, compact, nonnegative and nonzero. For every Borel set I
of nonnegative y, the observed balanced profile is

```math
 F_I(x)=\int_I k(y) H(x-y)\,dy,\qquad
 k(y)=\tfrac14 e^{-y/4}g_N(e^{-y/4}).
```

In other words we group the same order readings by size, not by angle or
position. Use the critical-line packet including multiplicities. On the
trivial type of the arithmetic square, the **three** pieces of a profile
are its action on constants, its middle operator and its action on the
top degree. In balanced notation they are

```math
 m_-(G)=\int e^{-x/2}G(x)\,dx,\qquad
 (\widehat G(\gamma))_\gamma,\qquad
 m_+(G)=\int e^{x/2}G(x)\,dx .
```

See [Part IV, action and symbol](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2947-L3027)
and [SAC I, the two masses](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1893-L1944).
For noncompact reports we use the integrals and packet; we do **not**
assert compact graph propagation. Both masses of a smooth SAC seam are
finite. The action on constants here is arithmetic, not another source
applied to the spacetime link matrix.

Ask for one family of nonnegative balanced smooth-seam reports $`G_I`$,
including a report for the whole half-line, with:

1. The same middle entries as $`F_I`$ for every I.
2. Additivity under disjoint unions. Finite additivity suffices for the
   obstruction; our construction gives countable additivity.
3. For the bands $`I_j=[j,j+1)`$, $`j=0,1,\ldots`$, a bound on how
   much the action on constants can increase, with some fixed finite C:

```math
 m_-(G_{I_j})\le C e^{\alpha j}m_-(F_{I_j}),\qquad \alpha\ge0.
 \qquad\text{(R1)}
```

There is **no** requirement to match the top entry or the profile. The
comparison in (R1) only uses the finite-band readings. The result is:

| Geometry in (T3) | When such reports exist |
| --- | --- |
| Einstein, including Ricci flat | Every allowance, even exact preservation |
| Not Einstein | **Exactly when** $`\alpha>1/4`$ |

Thus if the allowance is a fixed multiple of an inverse power of the
volume fraction u, the exponent must **exceed 1/2** to hide the violation.
Equality does not suffice. Smaller intervals have larger y; the exponent
is a reporting distortion, not a matter density or a physical entropy.

In particular if one requires the arithmetic data already measured on
bounded size bands, and a single effective smooth seam compatible with
all those bands and their remainders, the preceding Einstein test follows.
The proof does not assume that the global report has the actual causal
profile. In fact for the obstruction only additivity and positivity of
the **top masses** across the bands and remainders are needed in addition
to the band estimates below.

## 2. Why the endpoint fails

For Einstein C the original $`F_I`$ work: the displacement density is
bounded by a constant times $`e^{-3y/4}`$ (or zero), and H has compact
support, also for every derivative. Integrating over arbitrary subsets
preserves this bound and gives countable additivity in integrable norm,
also with any fixed exponential weight of rate less than 3/4.

Otherwise $`k(y)\sim (L/4)e^{-y/4}`$ with $`L>0`$. Thus
$`m_-(F_{I_j})`$ is of order $`e^{-3j/4}`$. Choose a single ordinate
$`\gamma`$ with $`\widehat H(\gamma)\ne0`$, possible by compact
packet positivity. For this **same** line in every band,

```math
 e^{j/4-i\gamma j}\widehat F_{I_j}(\gamma)
 \longrightarrow \frac L4\widehat H(\gamma)
             \int_0^1 e^{(-1/4+i\gamma)t}\,dt\ne0 .
```

The integral cannot vanish because the two endpoint exponentials have
different moduli. For every nonnegative report,

```math
 |\widehat G(\gamma)|^2\le\left(\int G\right)^2\le m_-(G)m_+(G).
```

Hence the top mass in each sufficiently late band is at least a positive
constant times $`e^{(1/4-\alpha)j}`$. For $`\alpha\le1/4`$ their finite
partial sums exceed any possible whole top mass. This argument also
works with a fixed fractional error strictly below one on that one line.
No lower bound uniform over all geometries is claimed.

**Stronger decay.** More generally require the whole report to have
finite $`m_b(G)=\int e^{bx}G(x)\,dx`$, for a specified $`b\ge1/2`$.
In the non-Einstein case the sharp condition becomes

```math
 \alpha>\frac12-\frac1{8b} .\qquad\text{(R2)}
```

Indeed Hölder gives $`(\int G)^{2b+1}\le m_-(G)^{2b}m_b(G)`$. Each
late band requires $`m_b`$ at least a constant times
$`\exp((b-1/4-2b\alpha)j)`$. For this version use additivity of the
profiles so that the partial sums of the b masses are bounded by the
total. At $`b=1/2`$ this is exactly the original test.

## 3. Why every strictly larger allowance works

Here the recent mathematics matters. Even a small loss in the exponent
of the interpolation estimate could leave a gap between necessity and
sufficiency. Use [positive Hermite interpolation, especially (6.4)](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L1778-L1897)
or its [SAC packet version](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2275-L2337).
Work at the trivial level. The ordinates have the required logarithmic
count in unit intervals, no zero at the origin and a positive distance
from zero. No lower bound on gaps between ordinates is needed.

Choose $`0<c<1/(4b)`$ near its upper endpoint, then $`a>b`$ near b,
then $`0<\eta<1/2`$ small enough that

```math
 ac+\eta(1-c)\lt1/4,\qquad (1/2+\eta)(1-c)\lt\alpha .
```

Such choices exist exactly on the strict side of (R2). One concrete
example at $`b=1/2,\ \alpha=.26`$ is $`c=.49,\ a=.505,\ \eta=.001`$.
For each integer j interpolate the real compact function
$`H(x-(1-c)j)`$ on the half-line $`[0,\infty)`$, room constant one at
zero. Take input decay $`\eta`$ and output decay $`B>a`$. The theorem
gives a smooth nonnegative $`P_j`$ there with the same **entire packet**
and, for every derivative order r,

```math
 \sup_x e^{B|x|}|P_j^{(r)}(x)|\le C_r e^{\eta(1-c)j}.
```

Indeed the translated input has this bound with weight $`\eta`$ through
any fixed number of extra derivatives. Only countably many choices are
needed. For $`y\in I_j`$ put

```math
 R_y(x)=P_j(x-cj-(y-j)),\qquad
 G_I(x)=\int_I k(y)R_y(x)\,dy .
```

Translation multiplies the packet by a phase, so $`R_y`$ matches
$`H(x-y)`$ exactly for **every y**. This construction is measurable and
works for all Borel sets at once, not a new choice after each query.
The stronger Hermite theorem even preserves the indicated derivatives at
multiple zeros by the product rule. In the rate-a supremum norm of each
derivative, band j contributes at most a constant times

```math
 \exp\big((-1/4+ac+\eta(1-c))j\big).
```

This is summable. It justifies the integrals and countable additivity
in these norms by domination, as well as exchange with the Fourier
integrals. In particular the whole report is a smooth seam, supported on
the nonnegative half-line, and has finite b mass. Finally

```math
 \frac{m_-(R_y)}{m_-(H(\cdot-y))}
 =e^{(1-c)j/2}\frac{m_-(P_j)}{m_-(H)}
 \le C e^{(1/2+\eta)(1-c)j}.
```

This proves (R1) even pointwise before integration. It proves sufficiency
at every strict allowance, not just at one large distortion.

The price is loss of compact support **even for bounded bins**. If every
bounded-bin report must itself be compact, the compact packet bound
forces equality with the observed profile on each bin. Then not even
an arbitrarily large allowance in (R1) helps. If the support restriction
is dropped, the construction above preserves the mixed data and all
subdivisions, but not the measured pure entries. Nothing here constructs
a different spacetime with these substitute reports.

## 4. What is still a physical assumption?

Compact finite bands, their products and their two pure entries are
well-defined without any global closure principle. No arithmetic theorem
says the whole weak limit must be a single effective smooth seam with
those additive entries. In particular even an **actual sequence of finite
orders** need not have bounded top mass. In the finite twice-forward
average the top entry is the mean of $`m_+(f_D)^2/u`$. Every singleton
interior has the same nonzero mass for the window in (T1), since its
response is one and the flat reference is strictly smaller. By the
[singleton count](uncut-cost.md#1-the-uncut-mean) the top entry diverges
in probability at least as a positive constant times the square root of
sample size **in flat space**, although the flat continuum middle answer
is zero. Thus requiring automatic passage of the entire finite arithmetic
class through the sampling limit would already reject the reference
spacetime. The theorem concerns a new compatibility question **after**
forming the tangent, not a way around that failure or a law of nature.
