# Equal wall areas, different mean actions: a rank-one reciprocity test

**Written extension of the [embedded calculation](timelike-boundary.md) for
[#26](https://github.com/q5m-ai/causal-sets/issues/26).** Consider a bounded
open region in Minkowski space. Can the total area of its smooth timelike
walls determine the leading BDG mean if the region has infinitely many
spacelike caps? Not in general. Below, two connected regions have **equal
volume and equal smooth timelike area**, but even their difference grows
faster than the usual wall term. The coefficient can be computed from how
primes split in a real quadratic field.

The arithmetic input is **global Langlands reciprocity for GL(1)**, i.e.
Artin reciprocity, applied to a quadratic character. We use it to select
pulse widths, determine the sign of a Fourier transform and evaluate the
difference. The arithmetic is in the chosen geometry, not in the BDG kernel.
No higher-rank correspondence is assumed. These regions have **infinite**
perimeter, so this is neither a counterexample to the finite-perimeter
theorem nor a claim about regular isolated walls. No new Lean verification,
sample-wise limit or independent acceptance is claimed.

## 1. What replaces perimeter for a power law of translation loss?

Use the [same point and pair normalization, embedded interval volumes and
Poisson mean](timelike-boundary.md#1-observable-and-statements), in integer
dimension $`d\ge2`$. Write $`h=\rho^{-1/d}`$. For bounded Borel M let
$`\Delta(z)=|M\triangle(M+z)|`$. Suppose that for one fixed
$`0\lt\alpha\le1`$ the following limit is finite for every vector z:

```math
 D(z)=\lim_{h\downarrow0}h^{-\alpha}\Delta(hz).
```

Then there is a unique finite even measure $`\Lambda`$ on the Euclidean unit
sphere with $`D(z)=\int|n\cdot z|^\alpha\,d\Lambda(n)`$. With
$`u(n)=|n_x|^2-n_0^2`$, and $`c,\beta,m`$ as in the
[dimension ledger](dimension-kernels.md#1-sources-conventions-and-normalization-table),
the complete embedded mean obeys **(R1)**:

```math
\begin{aligned}
 \lim_{h\downarrow0}h^{2-\alpha}\mathcal A^{\mathrm{emb}}_\rho(M)
 &=b_{d,\alpha}\int\left[u_+^{\alpha/2}
  +\cos(\pi\alpha/2)(-u)_+^{\alpha/2}\right]d\Lambda,\\
 b_{d,\alpha}&=\frac{\beta\pi^{(d-3)/2}\Gamma((1+\alpha)/2)
 \Gamma(1+\alpha/d)\Gamma(m+1-(d+\alpha)/2)}
 {2d\,m!\,c^{1+\alpha/d}} .
\end{aligned}
```

For ordinary finite perimeter take $`\alpha=1`$: the directional variation
formula gives the symmetrized normal measure, and the time-normal response
vanishes. For smaller exponents that response is **positive**. This is a law
for the leading power only, not a claim that every rough set has such a power.

**Proof.** In the [bounded Fourier multiplier identity](timelike-boundary.md#2-the-embedded-multiplier-really-is-bounded)
replace the spectral prefactor $`1/h`$ by $`1/h^\alpha`$, writing the new
measure as $`\nu_h`$. Its integral against the same multiplier B is precisely
the left side of R1 before taking the limit. By Plancherel,

```math
 \int(1-\cos(k\cdot z))\,d\nu_h(k)=\tfrac12 h^{-\alpha}\Delta(hz)
 \longrightarrow D(z)/2 .
```

Subadditivity of the translation norm, the finitely many coordinate-axis
limits and the bound by twice the volume give $`\Delta(z)\le C|z|^\alpha`$
globally. Averaging the last identity over Gaussian z of covariance
$`R^{-2}I`$ therefore gives

```math
 \int \min(1,|k|^2/R^2)\,d\nu_h(k)\le C'R^{-\alpha}.
```

This bounds masses on compact sets away from zero. For any even smooth test
supported on such a compact set, Fourier inversion writes the test as an
integral of cosine increments since its value at zero vanishes. The Fourier
weight times $`|z|^\alpha`$ is integrable. Thus the test integrals converge;
odd tests vanish. This gives a unique positive vague limit off zero. Both B
and each fixed cosine increment cost $`O(r^{2-\alpha})`$ below radius r
and $`O(R^{-\alpha})`$ above R, uniformly and also for the limit by exhaustion.

Scaling the spectral definition gives $`\int f(sk)\,d\nu=s^\alpha\int f\,d\nu`$
for the limit, for every positive s. Hence in polar coordinates
$`d\nu=r^{-1-\alpha}dr\,d\sigma(n)`$: on any angular set take its mass above
radius one times $`\alpha`$ for $`\sigma`$, then scale the tail. Testing the
limit against the increments gives $`\Lambda=2C_\alpha\sigma`$ where

```math
 C_\alpha=\int_0^\infty\frac{1-\cos r}{r^{1+\alpha}}\,dr
 =\frac{\pi}{2\Gamma(1+\alpha)\sin(\pi\alpha/2)}.
```

The last integral follows by inserting the Laplace integral of the power,
then integrating $`t^{\alpha-1}/(1+t^2)`$. Conversely such an even angular
measure would reproduce the increments, so the same inversion proves uniqueness.

For $`\alpha\lt1`$, put $`M_\alpha=\int_0^\infty t^\alpha F_d(t)\,dt`$ for the
**spatially integrated** slice. On unit time and space rays respectively,
$`B(rn)`$ integrates against $`r^{-1-\alpha}dr`$ to

```math
 \beta C_\alpha M_\alpha,\qquad
 \beta\frac{\Gamma(1-\alpha)}{\alpha} M_\alpha .
```

Indeed the two increments inside the slice integral are $`1-\cos(rt)`$ and
$`1-e^{-rt}`$. Fubini is absolute by the fractional absolute slice moment,
not by absolute integrability on the spacetime cone. General rays rescale r
by $`\sqrt{|u|}`$; null rays give zero. The ratio is $`\cos(\pi\alpha/2)`$.
Divide by $`2C_\alpha`$ and substitute the [slice Mellin formula](dimension-kernels.md#evaluation-with-the-correct-mellin-strip)
at $`1+\alpha`$. Gamma reflection gives R1. The radial integrals extend to
$`\alpha=1`$ by the quadratic bound at zero and boundedness at infinity;
this avoids separating a divergent Laplace moment at the endpoint. This
proof uses the original full pair integral, with no additivity assumption.

## 2. From a quadratic field to two connected regions

Choose a **positive fundamental discriminant** $`q>1`$. Let
$`K=\mathbb Q(\sqrt q)`$. Global reciprocity matches the nontrivial character
of its two-element Galois group with the primitive even Dirichlet character
$`\chi(a)=(q/a)`$ (Kronecker symbol) of conductor q. This is the rank-one
case of [Frenkel §§1.1–1.2](https://arxiv.org/pdf/math/0303074#page=2);
see also [Milne, *Class Field Theory*, Ch. VIII §10](https://www.jmilne.org/math/CourseNotes/CFT.pdf).
For a prime, the values at split, inert and ramified primes are respectively
$`1,-1,0`$. The last means no local factor for the nontrivial representation,
not a Frobenius value at a ramified prime. Thus for $`s>1`$,

```math
 L(s,\chi)=\prod_{\ell\ \mathrm{prime}}(1-\chi(\ell)\ell^{-s})^{-1}
 =\frac{\zeta_K(s)}{\zeta(s)}>0 .
```

Indeed divide the two split factors, the single degree-two inert factor, or
the single ramified degree-one factor by the rational prime factor. This
also includes the prime two. Use the character to choose two lists of widths

```math
 A_\pm=\{1\le a\lt q/2:\chi(a)=\pm1\}.
```

They have the same size $`N=\varphi(q)/4`$ by evenness and nontriviality.
For example $`q=5`$ gives $`A_+=(1)`$ and $`A_-=(2)`$.

Fix $`p>0`$ and put $`\alpha=p/(p+1)`$. For each width let
$`f_a(v)=\mathbf1_{(0,a)}(v\bmod q)`$, and define open time sets

```math
 E_a^0=\{0\lt t\lt1/8:f_a(t^{-1/p})=1\},\qquad
 E_a=E_a^0\cup(1/4,1/2-|E_a^0|).
```

The last interval makes every total time $`1/4`$; it changes translation loss
by at most order h. For either list $`(a_1,\ldots,a_N)`$ use disjoint lanes
$`I_j=(2j-2,2j-1)`$ with left halves $`J_j=(2j-2,2j-3/2)`$. In the time and
first spatial coordinates take

```math
 U=((1/2,1)\times(0,2N))\cup
 \bigcup_{j=1}^N\left[((0,1)\times J_j)\cup(E_{a_j}\times I_j)\right].
```

Multiply by the unit open cube in the other $`d-2`$ coordinates to get
$`M_\pm`$. The top strip joins the vertical spines and every pulse meets a
spine. Each region has volume $`11N/8`$. At almost every time below the top
there are N spatial intervals, above it just one. The smooth timelike area
is therefore $`N+1+2(d-2)11N/8`$ for **both** regions. Infinitely many
spacelike caps have the same nonzero area in each lane, so total perimeter
is infinite. The accumulation at time zero adds no smooth timelike piece.

## 3. Translation loss of a single lane

The fraction of a period on which a translation by v changes the pulse is

```math
 P_a(v)=\frac1q\int_0^q |f_a(y+v)-f_a(y)|\,dy
 =\frac2q\min\{a,\mathrm{dist}(v,q\mathbb Z)\}.
```

For a small positive time translation h one has **(R2)**:

```math
 h^{-\alpha}|E_a\triangle(E_a+h)|\longrightarrow
 H_a=\alpha p^{-\alpha}\int_0^\infty P_a(v)v^{-1-\alpha}\,dv .
```

To prove it, replace the set by the first part, incurring $`O(h)`$ before
scaling. Put $`t=h^\alpha u`$, $`L=h^{\alpha-1}`$ and $`g(u)=u^{-1/p}`$.
On compact subintervals of the positive u-axis the two phases are $`Lg(u)`$
and $`Lg(u+1/L)`$, with difference tending uniformly to
$`-g'(u)=p^{-1}u^{-1/\alpha}`$ in earlier-minus-later order. The rapid phase
averages uniformly over a period in the integral: change variables to
$`g(u)`$ and partition into cells of length $`q/L`$. Freezing the Jacobian
and phase difference in a cell costs a vanishing uniform error in the cell
average. Indeed only a vanishing fraction near the two translated jump
points can change the indicator. The two partial cells vanish as well.

Below a small positive u the integrand is bounded by one. Above a large R
only $`O(1+L R^{-1/p})`$ pulse endpoints remain, each costing at most $`1/L`$
in u; the cutoff and the negative-time crossing also cost $`O(1/L)`$.
Thus the compact limit integrates over the full positive axis. Changing
variables to $`v=-g'(u)`$ yields R2. The integral converges by the linear
bound at zero and boundedness at infinity.

For a purely temporal shift only the right half of each lane has this
leading loss. All other endpoints give $`O(h)`$. At each time the spatial
section is a union of at most N boxes of uniformly bounded perimeter, so
adding a fixed spatial direction to the shift changes the loss by $`O(h)`$.
Consequently $`D_\pm(z)=|z_0|^\alpha\sum_{a\in A_\pm}H_a/2`$ for the
whole region. R1 now applies with the even measure concentrated on the two
time normals. In particular each mean grows like $`\rho^{(2-\alpha)/d}`$,
not $`\rho^{1/d}`$.

## 4. Where reciprocity enters the leading difference

Parseval on the period, using that the difference of two indicators has
absolute value equal to its square, gives

```math
 H_a=\frac{4\alpha C_\alpha}{\pi^2}
 \left(\frac{2\pi}{qp}\right)^\alpha
 \sum_{n\ge1}\frac{\sin^2(\pi n a/q)}{n^{2-\alpha}} .
```

Indeed the squared modulus of the nth coefficient is
$`\sin^2(\pi na/q)/(\pi n)^2`$. The two frequency signs and the squared
translation increment give the four. The exchange in R2 uses nonnegative
terms. The width difference selects exactly one character:

```math
\begin{aligned}
 &\sum_{a\in A_-}\sin^2(\pi na/q)-\sum_{a\in A_+}\sin^2(\pi na/q)\\
 &\qquad=\tfrac14\sum_{a=1}^q\chi(a)\cos(2\pi na/q)
 =\tfrac{\sqrt q}{4}\chi(n).
\end{aligned}
```

For units n the last sum follows by permutation from the Gauss sum at one.
For nonunits, primitivity supplies a unit congruent to one modulo
$`q/\gcd(n,q)`$ with nontrivial character; multiplying by it forces zero.
To fix the **sign**, not just the absolute value, compare functional equations.
The [primitive Dirichlet functional equation](https://dlmf.nist.gov/25.15#E5)
for this real even character has root number $`\tau(\chi)/\sqrt q`$ with
$`\tau(\chi)=\sum_{a=1}^q\chi(a)e^{2\pi ia/q}`$. By reciprocity the
completed function is

```math
 q^{s/2}\Gamma_{\mathbb R}(s)L(s,\chi)
 =\frac{q^{s/2}\Gamma_{\mathbb R}(s)^2\zeta_K(s)}
 {\Gamma_{\mathbb R}(s)\zeta(s)},\qquad
 \Gamma_{\mathbb R}(s)=\pi^{-s/2}\Gamma(s/2).
```

Hecke's Dedekind zeta functional equation makes both numerator and denominator
invariant under $`s\mapsto1-s`$ (K is real quadratic). Their meromorphic
quotient is not identically zero, so the root number is +1. This determines
which of the two means is larger. The final evaluation uses only an absolutely
convergent Euler product at $`s=2-\alpha>1`$.

Combining the half-lane width, the time-normal response and the character
sum gives **(R3)**:

```math
\begin{aligned}
 &\lim_{h\downarrow0}h^{2-\alpha}
 \left[\mathcal A^{\mathrm{emb}}_\rho(M_-)-\mathcal A^{\mathrm{emb}}_\rho(M_+)\right]\\
 &\quad=\frac{b_{d,\alpha}\cos(\pi\alpha/2)}2
 \frac{\alpha\sqrt q\,C_\alpha}{\pi^2}
 \left(\frac{2\pi}{qp}\right)^\alpha
 \frac{\zeta_K(2-\alpha)}{\zeta(2-\alpha)}>0 .
\end{aligned}
```

For $`q=5,p=1,d=3`$ the predicted difference after division by
$`\sqrt\rho`$ is about **0.02458975**. The finite-density expectation transfer
is exactly [the embedded Mecke calculation](timelike-boundary.md#7-infinite-transverse-slab-and-original-law-expectation)
on each bounded Borel region. Cross-lane partners were never discarded:
only translation losses, not actions, were added over time fibres.

## 5. A check using the actual translated intervals

For these regions one can also check R3 without computing any character sums
on the geometry side. For either region at finite h, **(R4)** is

```math
 h^{2-\alpha}\mathcal A^{\mathrm{emb}}_\rho(M)
 =\frac{\beta}{2h^\alpha}\int_0^\infty F_d(t)\Delta(ht e_0)\,dt
 +O(h^{1-\alpha}).
```

In the Fourier identity replace $`B(k)`$ by $`B(k_0,0)`$. The difference is
bounded by $`C\min(1,|k_x|^2)`$: the multiplier as a function of signed
squared frequency is Lipschitz through zero, since the [Laplace function Q](timelike-boundary.md#2-the-embedded-multiplier-really-is-bounded)
has $`Q'(0)=0`$ and bounded second derivative on the closed right half-plane.
On either side the square-root derivative is canceled by the linear bound
on the first derivative; the real part is insensitive to the imaginary sign.
Gaussian averaging on spatial directions alone and the spatial translation
bound of §3 now give the stated error. For the remaining multiplier use the
time-ray cosine increments, the finite slice mass and Plancherel as in §1.
At fixed h this exchange is absolute. This is a projection **with an error**,
not equality with a purely temporal action.

[Diagnostics](../timelike_reciprocity.py) compare the real-space triangular
loss integral with the Dirichlet value. [Tests](../test_timelike_reciprocity.py)
also check prime splitting, signed slice moments and the R4 projection. For
example the last test translates the actual intervals of the first 20,000
periods for each width at $`q=5,p=1`$, retaining overlap across periods. At
$`h=10^{-5}`$ a 32-node signed integral through lag seven in scaled units
gives about 0.02449 for the projected 3D difference. This is not an enclosure
of the complete finite mean or a proof of the limit.

```sh
.venv/bin/python timelike_reciprocity.py
.venv/bin/python -m unittest -v test_timelike_reciprocity
```

Neither the finite-perimeter
result nor the [normal-tube criterion](normal-tube-limit.md) needs arithmetic;
the special pulse family is what makes reciprocity applicable here.
