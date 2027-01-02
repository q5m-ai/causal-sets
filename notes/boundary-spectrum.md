# Missing frequencies in the embedded mean action

**Research draft for [#26](https://github.com/q5m-ai/causal-sets/issues/26).**
Two connected regions in flat 2+1 dimensions have equal volume, equal
timelike area, even equal spacelike area and **finite perimeter**. Their
leading wall terms agree. The next difference usually oscillates in log
density. For a shelf present for one third of each cycle, the coefficient of
that oscillation vanishes exactly at the nontrivial zeta zeros in the scan
strip. No prime labels, zeta zeros or density-dependent cutoffs enter the
construction. Two opposing shelves instead select a quadratic L-function.

This concerns a family of deliberately patterned boundaries, not a universal
spectrum of spacetime. A missing frequency means the **specified order** of
the mean difference disappears, not equality at finite density. The argument
is written, not Lean-checked or independently reviewed. Sections 1–5 do not
need any critical-line theorem. Sections 6–7 spell out what the new arithmetic
results add, taking their statements as inputs, not claiming to recheck them.

## 1. The two regions

Use the [unchanged minimal-layer embedded action](timelike-boundary.md#1-observable-and-statements),
including full ambient interval volumes. Put $`h=\rho^{-1/3}`$, $`c=\pi/12`$,
$`\beta=2c^{2/3}/\Gamma(5/3)`$. Fix the following **before** taking the limit:

```math
1/4\lt\sigma\lt1,\quad \gamma\ge0,\quad s=\sigma+i\gamma,
 \quad \lambda=2-s,\quad b=5-4\sigma,\quad \eta=1/2.
```

Take a spine $`0\lt t\lt1,\ -1\lt x\lt0`$. Thicken it on one or both sides,
then take the product with $`0\lt y\lt1`$. Each side has a duty fraction a
and sign e:

- **Thirds:** right $`(a,e)=(1/3,1)`$, no left addition.
- **Fifths:** right $`(2/5,1)`$, left $`(1/5,-1)`$.

For member $`\epsilon=\pm1`$, extend the x interval on that side by width
$`w_n`$ during the open time interval $`J_{n,a}`$, for every integer $`n\ge2`$:

```math
 J_{n,a}=((n+a)^{-3},n^{-3}),\qquad
 w_n=n^{-b}(1+\epsilon e\eta\cos(4\gamma\log n)).
```

In other words the clock is $`t^{-1/3}`$. Take the whole open spatial
interval at each time, not an interval with a slit at the spine. The widths
tend to zero and are summable since $`b>1`$. The signs here label opposite
modulations, not the character classes of the earlier examples. The regions are open and connected.

**Matching the areas.** Write S for the sum of all shelf widths of this
member, V for their added volume and m for the number of sides carrying
shelves. Set $`H=8m\sum_{n\ge2} n^{-b}`$ for both. Extend the right side on
two more time intervals, $`(1/4,3/8)`$ and $`(1/2,3/4)`$, by widths

```math
 U=H/2-2S+8V,\qquad W=H/2+S-8V.
```

Both are positive since $`S\le3H/16`$ and $`8V\le S`$. Thus
$`S+U+W=H`$ and $`V+U/8+W/4=3H/16`$. The volume is $`1+3H/16`$,
the two x walls have total area 2 and the two y walls twice the volume.
The spacelike caps total $`2(1+H)`$. These are also the perimeter contributions:
the distributional derivatives sum those of the spine and boxes (summable
variations), cancelling the internal faces. Accumulation adds no measure.

## 2. Prediction for the complete mean

For $`v\ge0`$ write $`P_a(v)=2\min(a,\mathrm{dist}(v,\mathbb Z))`$, the
fraction changed by translating a gate of length a on the unit circle. Define

```math
\begin{aligned}
 I_a(s)&=\int_0^\infty [P_a(v)-2v]v^{-1-\lambda}\,dv,\\
 J(\lambda)&=\int_0^\infty u^\lambda F_3(u)\,du
 =\frac{\pi}{12}(1-\lambda)c^{-1-\lambda/3}\Gamma(1+\lambda/3),\\
 T(s)&=\frac{\eta\beta}4\,3^{s-1}J(\lambda)\sum_{(a,e)} e I_a(s).
\end{aligned}
```

The first integrand is zero near zero and integrable at infinity. The second
uses the signed spatial slice $`F_3(u)=\pi u^2(1-3cu^3/4)e^{-cu^3}`$;
see the [Mellin strip](dimension-kernels.md#evaluation-with-the-correct-mellin-strip).
The proposed asymptotic **(S1)** is

```math
 h^\sigma [\mathcal A^{\mathrm{emb}}_\rho(M_+)-\mathcal A^{\mathrm{emb}}_\rho(M_-)]
 =\Re\{T(s)\exp(i\gamma\log(1/h))\}+o(1).
```

At positive frequency and nonzero T the limsup and liminf are $`\pm|T|`$.
The first term for either individual mean is still the common timelike area
law of order $`1/h`$. The scan varies **fixed geometries**, not the parameters
of the action. At each density the original two-point Poisson expectation
identification applies [separately to each bounded region](timelike-boundary.md#7-infinite-transverse-slab-and-original-law-expectation).
No individual sprinkling limit is inferred.

## 3. Why a temporal calculation suffices to this order

The leading-order perimeter theorem alone would not justify S1. Use the
[bounded multiplier identity](timelike-boundary.md#2-the-embedded-multiplier-really-is-bounded)
with $`d\mu(k)=(2\pi)^{-3}|\widehat{\mathbf1_M}(k)|^2\,dk`$. Then
$`h^2\mathcal A^{\mathrm{emb}}_\rho=\int B(hk)\,d\mu`$. We claim **(S2)**:

```math
 \int B(hk)\,d\mu=\sum_{j=t,x,y}\int B(hk_j e_j)\,d\mu+O(h^{7/4}).
```

Here $`e_j`$ denotes a coordinate vector. B is a bounded Lipschitz function
of $`k_x^2+k_y^2-k_t^2`$ vanishing at zero. Indeed the real part of the
square-root boundary value is independent of the imaginary sign, and the
slice Laplace function Q has $`Q'(0)=0`$ and bounded second derivative on
the closed right half-plane. Keep the coordinate of largest magnitude and
bound the effect of each other coordinate by its squared size, or by a
constant. The pointwise difference is thus bounded by a constant times the
sum over pairs of $`\min(1,h^2k_i^2,h^2k_j^2)`$.

For the translation difference $`D_j(v)f=f(\cdot+v e_j)-f`$ we have, for
$`|v|,|w|\le r\le1`$ and distinct coordinates, **(S3)**:

```math
 \|D_i(v)D_j(w)\mathbf1_M\|_2^2\le C r^{7/4}.
```

Pairs involving y cost $`O(r^2)`$ by the product and finite directional
variation. For t and x the spine and two tabs cost $`O(r^2)`$. On a single
side, at each time at most two terms from the translated and original
shelf lists are active. Hence the squared norm is bounded by twice the sum
of squared box differences. A box costs at most
$`4\min(r,|J_{n,a}|)\min(r,w_n)`$. Sum using
$`|J_{n,a}|\le 3a n^{-4}`$ and $`\min(r,w_n)\le r`$, splitting at
$`r^{-1/4}`$. There are at most two sides, proving S3.

Apply Plancherel and average both shifts independently on $`[-r,r]`$.
The resulting multipliers $`2(1-\sin(rk_j)/(rk_j))`$ are bounded below
away from zero on $`|rk_j|\ge1`$. Thus the mass where both frequencies
exceed $`1/r`$ in magnitude is $`O(r^{7/4})`$. Integrate the joint tail:

```math
 \int\min(1,h^2k_i^2,h^2k_j^2)\,d\mu
 \le C h^2+C\int_h^1 2v(h/v)^{7/4}dv=O(h^{7/4}).
```

This proves S2. For a spatial axis, use transverse Plancherel. Each nonempty
slice is an interval of length $`l\ge1`$. Its axis contribution is

```math
 \frac{h}{\pi}\int_{\mathbb R}(1-\cos(rl/h))\frac{Q(|r|)}{r^2}\,dr.
```

The constant part is independent of length; the cosine part is uniformly
$`O(h^2)`$ by one integration by parts. The quotient has integrable derivative
on each half-line by the third absolute slice moment at zero and bounded
Q and first derivative at infinity. The transverse measures match (one for
x, the common volume for y). Thus both spatial terms cancel to this accuracy.
Since $`2-\sigma\lt7/4`$, only the time axis can enter S1. Its exact term
is $`(\beta/2)\int_0^\infty F_3(u)\Delta(hu)\,du`$ by cosine increments,
where $`\Delta(r)=|M\triangle(M+r e_t)|`$. No spacetime absolute Fubini,
independence of nearby shelves or additivity of actions was used.

## 4. The loss beyond the linear term

At $`0\lt r\lt1/8`$ the spine, tabs and shelf lists contribute separately
to the time loss: they have disjoint spatial interiors or separated time
supports. Within each list all cross-shelf overlaps must be kept. Subtract
$`2r`$ times the sum of widths from each list's loss. The spine and tabs
have zero remainder, and the total subtracted term is identical in the two
members. For one side the plus-minus loss **after its linear subtraction**
is **(S4)**:

```math
 2e\eta\Re\left\{r^\lambda\frac{3^{s-1}}4 I_a(s)\right\}
 +o(r^{2-\sigma}).
```

Put $`L=r^{-1/4}`$ and first retain $`\delta L\le n\le R L`$. All lower
indices cost zero remainder for sufficiently small fixed $`\delta`$:
lengths and neighboring gaps are bounded below by positive constants times
$`n^{-4}`$, hence exceed r. Deleting higher indices changes the remainder
by at most $`4r\sum_{n>RL} w_n=O(L^{-3-b} R^{1-b})`$ by the triangle
inequality for translation differences and the slope subtraction. Also
$`L^{-3-b}=r^{2-\sigma}`$.

Set $`t=(Ly)^{-3}`$ on the middle range. The phases for t and $`t+r`$ are
$`Ly`$ and $`Ly-y^4/3+O(1/L)`$ there. With $`v=y^4/3`$, the mean absolute
indicator difference over a phase cell is therefore $`P_a(v)+O(1/L)`$.
Indeed freeze y on the cell of size $`1/L`$; only a fraction $`O(1/L)`$
near translated jumps can change. Both widths can be replaced on that cell by

```math
 L^{-b}y^{-b}\{1+\epsilon e\eta\cos(4\gamma\log L+4\gamma\log y)\}
```

with error $`O(L^{-b-1})`$ because the two indices differ by a bounded
amount. This also bounds the absolute-loss error when both gates are open.
Constants can depend on the fixed compact range and frequency. The finitely
many cells at the truncations contribute vanishing scaled error. The Jacobian
is $`3L^{-3}y^{-4}`$ in magnitude. In the same Riemann sum the linear term
replaces $`P_a(v)`$ by $`2v`$, since $`3y^{-4}(2v)=2`$. Subtract members,
then let the cutoffs tend to zero and infinity. The complex integral is

```math
 L^{4i\gamma}\int_0^\infty 3y^{-4-b+4i\gamma}[P_a(v)-2v]dy
 =r^{-i\gamma}\frac{3^{s-1}}4 I_a(s).
```

This proves S4 and an absolute $`O(r^{2-\sigma})`$ bound on the difference
of remainders. The bound extends to the total loss difference for all r by
bounded volume. Integrate S4 at $`r=hu`$ against the signed time slice:
the absolute moment at $`2-\sigma`$ dominates the error after scaling.
Together with S2 this proves S1.

## 5. Where the missing frequencies come from

Two integrations by parts on the linear pieces, keeping the slope jumps
at $`k+a,k+1-a,k+1`$, give the geometry-only formula **(S5)**, with $`r=s-1`$
now an exponent:

```math
 I_a(s)=\frac{2}{(1-r)r}\sum_{k=0}^\infty
 [(k+a)^r+(k+1-a)^r-2(k+1)^r].
```

Boundary terms vanish at infinity since $`\Re\lambda>1`$ and the difference
is zero near zero. The grouped terms are $`O((1+k)^{\sigma-2})`$.
There is another evaluation. For $`0\lt\Re\lambda\lt1`$ omit the linear
subtraction and apply the [period Parseval formula](timelike-reciprocity.md#4-where-reciprocity-enters-the-leading-difference).
To continue, subtract $`2v`$ below one and add $`2/(1-\lambda)`$; above
real part one this is exactly the integral with the linear subtraction
everywhere. Thus for the two patterns **(S6)**:

```math
\begin{aligned}
 \sum e I_a(s)&=\frac{(2\pi)^\lambda}{2\pi\Gamma(1+\lambda)\sin(\pi\lambda/2)}
 \begin{cases}
  3(1-3^{-s})\zeta(s)&\text{thirds},\\
  \sqrt5 L(s,\chi_5)&\text{fifths}.
 \end{cases}
\end{aligned}
```

Indeed $`4\sin^2(\pi n/3)`$ is three except on multiples of three, where
it is zero. Four times the difference of the squared sines for 2/5 and 1/5
is $`\sqrt5\chi_5(n)`$, with $`\chi_5`$ taking values $`1,-1,-1,1,0`$ in
order starting at one. This is the same real quadratic character as in
[R3](timelike-reciprocity.md#4-where-reciprocity-enters-the-leading-difference).
The originally convergent Dirichlet series are **not** summed naively on
the critical line. All prefactors including J are nonzero in our open strip.
In particular the zeros arise from the shelf overlap, **not** from a zero
of the BDG slice or a power of h. The analytic coefficients have the same
zero multiplicities as the arithmetic functions.

## 6. What the recent critical-line results predict

The [OpenAI Dedekind ERH manuscript](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L97-L118)
applied to the rationals and the real quadratic field of discriminant five
suffices by $`\zeta_K=\zeta L(\cdot,\chi_5)`$. Alternatively the ordinary and
Dirichlet statements in [Sutherland's report on Alpöge's Lean proof](https://math.mit.edu/~drew/grh/)
suffice. These are alternatives, not two independent inputs required here.
Arithmetic tensor geometry is upstream of the first manuscript's proof;
no tensor-cost bound or higher-rank Langlands result is assumed for the BDG
operator.

**Critical-line consequence.** In either family every missing mode in the
strip must have $`\sigma=1/2`$, i.e. the widths decay exactly as the third
power of the inverse shelf index, up to modulation. Moving the **taper**
off this value prevents any exact cancellation of this order at any positive
frequency. Conversely such an exclusion throughout the scan strip implies
the corresponding critical-line statement: a zero on the left reflects to
the right by the functional equation and conjugation. There is no real zero
in $`(0,1)`$: use the alternating eta series for zeta and group the four
nonzero terms per period of the character by strict convexity of $`x^{-s}`$.
Finite scans neither establish this exclusion nor certify a complete zero list.

## 7. A second geometry predicted by the missing modes

Use the [synthetic arithmetic cohomology I spectral energy and two-axis theorem](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L752-L858)
as a further input. At the totally imaginary level $`\mathbb Q(i,\sqrt5)`$
take the trivial character for thirds or inflate the quadratic character for
fifths. Use zero adjusted widths (choose the poles accordingly) and signed
seam $`p_u`$ on two axes with

```math
 e^{t/2}p_u(t,g)=\chi(g)\frac{e^{-t^2/(2u)}}{\sqrt{2\pi u}},\qquad u>0.
```

This is admissible by Gaussian decay. Character orthogonality for probability
Haar measure picks only that representation; the Fourier transform is
$`e^{-u\gamma^2/2}`$. By the theorem's part (ii) the only possible cohomology
is in degree one. Pairing opposite zeros, the result **(S7)** is

```math
 \ell H^1_{\mathrm{arith}}(D_u)=\sum_{\gamma>0:\ T(1/2+i\gamma)=0} m_\gamma e^{-u\gamma^2}.
```

Here $`m_\gamma`$ is the order of vanishing. The arithmetic complex is a
probe of the spectrum, **not** a cohomology constructed on a sprinkling.

For fifths there is a second way to read this length, integrated against a
positive weight. Take the **different, infinite-perimeter** family R3 at
$`q=5,d=3`$. Divide its limiting scaled gap by the explicit prefactor in
R3 before the zeta quotient, then multiply by $`(5/\pi)^{s/2}\Gamma(s/2)`$.
Here $`s=2-\alpha=1/2+\sqrt x`$ is real, $`1/4\lt x\lt9/4`$ and the old
roughness parameter is $`p=\alpha/(1-\alpha)`$. Call this completed gap
$`\Phi(x)`$. By R3 it is the completed quadratic L-function at s. Its
logarithmic slope and a three-point measure of its bend obey **(S8)**:

```math
\begin{aligned}
 (\log\Phi)'(x)&=\sum_{\gamma>0}\frac{m_\gamma}{x+\gamma^2}
 =\int_0^\infty e^{-xu}\ell H^1_{\mathrm{arith}}(D_u)\,du,\\
 B_*&=2\log\Phi(1)-\log\Phi(1/2)-\log\Phi(3/2)\\
 &=-\sum_{\gamma>0}m_\gamma\log\left(1-\frac1{4(1+\gamma^2)^2}\right)\\
 &=\int_0^\infty \frac{4e^{-u}\sinh^2(u/4)}u\ell H^1_{\mathrm{arith}}(D_u)\,du.
\end{aligned}
```

Indeed the usual order-one entire completion is even about one half with
root number +1. As an entire function of x it has order at most one half,
so Hadamard factorization has only a constant prefactor and genus-zero
factors $`1+x/\gamma^2`$ under the critical-line input. There is no central
zero. Log differentiation, or taking the centered difference directly, gives
the sums. Integrating the first line on the two adjacent half-intervals gives
the last line by positivity. Without the synthetic theorem the sums still
follow from the critical-line result, but the cohomological identification
does not. No analytic continuation of noisy measurements is involved.

## 8. Reproduction and limits of the scan

```sh
.venv/bin/python boundary_spectrum.py
.venv/bin/python -m unittest -v test_boundary_spectrum
```

The [scan](../boundary_spectrum.py) searches local minima of the **complex
loss magnitude** along the critical line in [4, 26]. It takes no zero table
or L-function as input. For S5 telescope the second endpoint into k and
$`k+1`$ starting at $`k=1`$ (the first group then ends in minus one).
Euler–Maclaurin on the remaining groups starting at N gives, for fixed s
and $`z=a(1-a)`$, the tail

```math
 zrN^{r-1}\left(1-\frac{z(r-1)(r-2)}{12N^2}\right)+O(N^{\Re r-5}).
```

These are the second and fourth Bernoulli polynomial differences at a and
zero; odd terms cancel between a and $`1-a`$. The [tests](../test_boundary_spectrum.py)
compare complex values with S6 and integrate the signed slice separately.
The first three thirds candidates are 14.134725, 21.022040 and 25.010858.
At 14.134725 the fifths response is not missing. Eight fifths candidates,
counted once, give about 0.000170401 against 0.000173078 from the three
old real-space calculations, or **98.45%**. This is a finite comparison,
not a certified quadrature or multiplicity count.

A separate check takes $`h=5000^{-4}`$ and translates actual pulses 2 through
40,000. Each earlier pulse can meet at most one later pulse since the next
gap exceeds its length. Intersections use the **smaller** width, not a
linearized modulation. A 64-node signed time projection through lag $`7h`$
for thirds gives about 0.00036514 at 13.5 and 0.00000068 near 14.134725.
These are phase-dependent projected values, not amplitudes, enclosures of
the full finite action, or evidence for a universal physical law. The proof
needs the infinite geometry fixed first. A finite shelf model taken to
arbitrarily high density does not reproduce this limit.
