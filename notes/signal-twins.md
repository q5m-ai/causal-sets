# Signal twins: arithmetic from the order of an ordinary diamond

**Written research draft.** One space and one time dimension. No patterned
boundary, point labels with arithmetic meaning, or modified sprinkling law.
The observable here is the **massless retarded response**, not the BDG
action, the field commutator or a quantum amplitude. There is no conflict
with the [ordinary mean-action control](ordinary-diamonds.md). The proofs
below have not been independently reviewed or checked in Lean. Novelty has
not been established.

- Two different inputs can give exactly the same output strength. In a
  flat diamond, count the modes at each strength. The groups with exactly
  two members pick out the odd primes. This step is classical separation
  of variables, not a consequence of new number theory.
- A small amount of curvature splits the ties. The **relative** gaps of the
  second and third twin groups open at the same initial rate, **81 times
  more slowly** than the first. A single sufficiently dense order can
  resolve the first gap. The ideal ties themselves are continuum limits.
- What is lost if we approximate the composition of all transformations
  within tied spaces? The [Arithmetic tensor geometry two-error theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L303)
  gives a sharp distinction between the exact and vanishing-error tensor
  rates in §3, even allowing a simultaneous divisible error.
- Is there a persistent bias in the rates of splitting? The [arithmetic
  tensor curve, paper II, harmonic realization and Hecke zeros](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L178-L266)
  gives a trace prediction for this bias. In fact the eventual **sign** for
  the smooth window in §4 is equivalent to the critical-line assertion for
  one Dirichlet function. The frequency variable is log inverse **gain**,
  not clock time. There is no claim that primes are fundamental particles.

We take those two external statements as inputs where indicated. See also
[the authors' formalization scope](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/389.md);
we have not built or audited their proofs. Only the arithmetic operator
identification needs the full harmonic realization; the sign prediction
would also follow from the corresponding Dirichlet critical-line theorem.

## 1. From the order to the gain spectrum

For an order of N events, put $`C_{ij}=1`$ when j strictly precedes i,
zero otherwise. Measure the singular values of $`C/N`$. An input of unit
Euclidean norm in a right singular direction gives output norm equal to
its singular value, called its gain. Jointly permuting rows and columns
changes none. Eigenvalues of C itself would all be zero. This operator is
the past sum, in units that remove half the region volume: in 1+1D the
minimally coupled massless retarded Green function is half the causal
indicator, including in a topologically trivial conformal patch with the
full intervals. See [Nomaan X, Dowker and Surya, §§2.1 and 3.1](https://arxiv.org/abs/1701.07212).
Use the physical probability measure $`\mu=dV/A`$, A the diamond volume.
On $`L^2(\mu)`$ the continuum operator is

```math
 (Tf)(y)=\int_{x\prec y} f(x)\,d\mu(x).
```

**Sampling.** Conditional on N, Poisson events are independent with law
$`\mu`$. Each fixed positive singular value is recovered with error
$`O_{\mathbb P}(N^{-1/2})`$. Indeed put $`k_x(y)=1_{x\prec y}`$. Compare
$`C^*C/N^2`$ to the matrix with entries $`\langle k_{x_i},k_{x_j}\rangle/N`$.
Conditioning on the corresponding one or two points leaves independent
bounded terms except for those points themselves, so the expected squared
Frobenius difference is $`O(1/N)`$. The second matrix has the nonzero
spectrum of $`N^{-1}\sum_i k_{x_i}\otimes k_{x_i}`$. Its mean as an
operator in that representation is $`TT^*`$ and its mean square
Hilbert–Schmidt error is at most $`1/N`$ by independence. Apply the
self-adjoint eigenvalue bound in operator norm and take square roots at
positive limits. This argument is uniform for a fixed number of modes
bounded away from zero, **not** for arbitrarily deep groups at fixed N.

**Flat diamond.** Rescale its two null coordinates to the unit square.
Then $`x\prec y`$ means both coordinates increase, up to null sets, and
$`T=V\otimes V`$ with $`Vf(u)=\int_0^u f(t)\,dt`$. The right and left
orthonormal bases of V are $`c_a=\sqrt2\cos(a\pi u/2)`$ and
$`s_a=\sqrt2\sin(a\pi u/2)`$ for positive odd a (mixed endpoint Fourier
bases). Integrating either way gives gain $`2/(a\pi)`$. Consequently

```math
 g_{ab}=\frac4{\pi^2 ab},\qquad n=\frac{g_{11}}{g_{ab}}=ab,\qquad
 m_n=\#\{(a,b):ab=n\}=d(n)\quad(n\text{ odd}).
\qquad\text{(T1)}
```

Here $`d(n)`$ counts positive divisors. For instance 9 has three modes
and 15 has four. A **doublet** means exactly two, hence n an odd prime.
This is not a primality filter on the sprinkled coordinates. It is the
multiplicity of a singular value of a specific integral operator. An
unrelated product of two Volterra integrators has the same arithmetic.

## 2. What curvature does to a tie

First take an ordinary de Sitter diamond of conformal height T with metric
$`(dt^2-dx^2)/(1-Ht)^2`$ and tips at times 0 and T on the same comoving
line, $`0\le HT\lt1`$. Set $`h=HT/2`$. On each of $`z=(t\pm x)/T`$ make
the increasing change $`z\mapsto (1-h)z/(1-hz)`$, giving u and v. This
keeps the causal order. Substitution and integration give

```math
 \kappa=\left(\frac{h}{1-h}\right)^2,\quad
 w_\kappa=\frac{d\mu}{du\,dv}
 =\frac{\kappa}{-\log(1-\kappa)}\frac1{(1-\kappa uv)^2},\quad
 R A=-4\log(1-\kappa).
\qquad\text{(T2)}
```

Use the continuous value at zero and the [positive de Sitter curvature
convention](general-contract.md#curvature-sign-not-just-metric-signature),
$`R=2H^2`$. Passing unitarily to unweighted square measure gives
$`T_\kappa=\sqrt{w_\kappa}\,T_0\sqrt{w_\kappa}`$ (multiplication on both
sides), **not** just an endpoint weight on the source. Thus in operator norm

```math
 T_\kappa=T_0+\kappa(BT_0+T_0B)+O(\kappa^2),\qquad B=uv-1/4.
```

The same first variation is local. Take small diamonds shrinking to a
regular point in a single smooth double-null chart, with no external
shortcuts. Write $`dV=a\,du\,dv`$ on the rescaled square. By separate
increasing changes integrating the densities along the two outgoing edges
we can make $`a(u,0)=a(0,v)=a(0,0)`$. The metric is $`2a\,du\,dv`$,
so $`\partial_u\partial_v\log a=Ra/2`$ in this convention. Integrate on
lower rectangles. Since $`\int a=A`$ and R stays bounded, first
$`a/A=1+O(A)`$, then, denoting the limiting curvature by $`R_0`$,

```math
 a/A=1+(R_0 A/2)(uv-1/4)+o(A)
```

uniformly. This proves the substitution $`\kappa=R_0 A/4`$ to first order
only; gaps take the absolute value when the sign changes.

**Degenerate perturbation.** At an isolated positive gain g of multiplicity
m the relative first derivatives are the eigenvalues of the sum of the
compressions of B in the corresponding right and left bases. Indeed
compress the derivative of $`T_\kappa^*T_\kappa`$ and divide by $`2g^2`$;
the separated complement contributes only at second order by the Schur
complement. Work at each fixed n before taking small curvature. Put

```math
 J_j=\int_0^1 u\cos(j\pi u)\,du
 =\frac{(-1)^j-1}{\pi^2j^2}\quad(j\ne0),\qquad J_0=1/2.
```

The entries for multiplication by u in the cosine and sine bases are
$`J_{(a-c)/2}\pm J_{(a+c)/2}`$, respectively. Hence the diagonal of the
sum on each group is constant $`8/(\pi^4n^2)`$. On a doublet
$`(1,p),(p,1)`$ the off-diagonal is twice the square of the cosine entry:
one of the two consecutive J indices is even, with zero integral. Taking
the eigenvalue difference yields, with $`g_+\ge g_-`$ and flat value g,

```math
 b_p=\lim_{\kappa\downarrow0}\frac{g_+-g_-}{\kappa g}
 =4(J_{(p-1)/2}+J_{(p+1)/2})^2
 =\frac{256}{\pi^4(p+\chi_4(p))^4}.
\qquad\text{(T3)}
```

Here $`\chi_4(p)=(-1)^{(p-1)/2}`$ is the odd character modulo four.
It **comes from the cosine integral**. Thus $`b_3=16/\pi^4`$ and
$`b_5=b_7=b_3/81`$. This equality concerns slopes, not gaps at finite
curvature. In any of the small smooth diamonds the leading gain and first
pair therefore give two order-based probes:

```math
 \frac{g_1}{4/\pi^2}-1=\frac{2 R_0 A}{\pi^4}+o(A),\qquad
 1-\frac{g_3}{g_2}=\frac{4|R_0|A}{\pi^4}+o(A).
\qquad\text{(T4)}
```

Here the subscripts are **ranked positions**, not inverse gains. Absolute
curvature needs a volume scale. The sampling error in §1 must be small
relative to the signal, for instance $`\sqrt N A\to\infty`$ at nonzero
limiting curvature. A fixed-density shrinkage experiment does not do this.

## 3. Arithmetic tensor geometry: a cost of keeping all tied channels

Here is a separate operational question about (T1). Keep the modes through
a fixed inverse-gain cutoff L. The algebra commuting with the positive gain
operator $`|T|`$ on this subspace is $`\bigoplus_{n\le L}\mathrm{Mat}_{m_n}`$
(odd indices throughout). Its elements can mix inputs inside the same gain
space; they need not preserve norms. Unitaries inside it do, and span the
algebra. Pair multiplication with the nondegenerate trace pairing. The
resulting three-leg tensor in matrix units is

```math
 Y=\bigoplus_{n\le L}\sum_{i,j,k=1}^{m_n}
       e_{ij}\otimes e_{jk}\otimes e_{ki}.
```

This is the composition law, not a new interaction in the field equation.
Place its three legs at **any** nondegenerate auxiliary Euclidean triangle,
not at three spacetime events. Let $`\Delta`$ be half its perimeter and
$`\mathcal P`$ the supremum of the compatible complex planar spectral
functionals in the [two-error theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L276).
This section uses **binary** logs. A shared label of size r costs its
half-perimeter times $`\log_2 r`$ (a wire uses segment length). For each
functional H, $`2^{H/\Delta}`$ adds on full direct sums and multiplies on
products. Each block is three wires, so
$`2^{\mathcal P(Y)/\Delta}=Z_2`$, where $`Z_j=\sum_{n\le L}m_n^j`$.

**Two-error result.** For k copies, allow
$`Y^{\otimes k}=D_k+G_k+E_k`$ in the displayed basis. The approximant
has entries in $`2^{-a_k}\mathbb Z`$, the unbounded divisible error in
$`2^{q_k}\mathbb Z`$, with integer $`a_k\ge0,q_k\ge1`$ and
$`a_k/q_k\to0`$. Minimize the liminf of $`\mathcal P(D_k)/(k\Delta)`$.
With no norm error the rate is $`R_0^*=\log_2 Z_2`$. With vanishing relative
Frobenius error $`\|E_k\|_F/\|Y\|_F^k\to0`$, it is instead

```math
 \begin{aligned}
 P_j(n)&=m_n^j/Z_j,\\
 R_{\mathrm{av}}&=\log_2 Z_3-\sum_n P_3(n)\log_2 m_n,\\
 R_0^*-R_{\mathrm{av}}&=\sum_n P_3(n)\log_2\frac{P_3(n)}{P_2(n)}.
 \end{aligned}
\qquad\text{(T5)}
```

Thus even a **vanishing** allowance changes the rate when the multiplicities
vary. This is a normalized spectral cost, not a claim of optimal circuit
size, channel capacity or physical entropy. For sums of subexponentially
many local restrictions of wire products it lower bounds the largest
weighted wire length per copy in the same units, by direct-sum additivity
and monotonicity. The upper construction below is for the spectral price.

**Proof.** Group the summand words of length k by empirical distribution t
on the finite block set. Restrict each leg to all words of one type, without
changing any retained entries. The target becomes a product of one common
label of size $`N_t=k!/\prod_n(kt_n)!`$ and three wires each of size
$`M_t=\prod_n m_n^{kt_n}`$: reorder the matrix-unit bases separately within
each word. Its normalized price is $`\log_2 N_t+2\log_2 M_t`$, its squared
norm $`N_t M_t^3`$. Restricted errors still have the same denominator and
divisibility bounds. When their relative norm error tends to zero, the
**finite** planar two-error inequality gives a price loss of at most
$`o(k)`$: its two error coefficients are $`\log_2(1+3\epsilon)`$ and
$`a_k/(a_k+q_k)`$ with $`\epsilon`$ the restricted relative error, and the
log of the number of entries is $`O(k)`$ uniformly. The fixed-product
asymptotic corollary alone would not justify these changing types.

With zero norm error take types tending to $`P_2`$. Stirling gives the
first lower bound, attained by Y itself in tensor powers. Otherwise the
squared target norm distributes the words as independent $`P_3`$ draws.
The types within $`k^{-1/4}`$ in each coordinate of $`P_3`$ carry mass
tending to one. The corresponding restrictions are disjoint coordinate
blocks. Their squared errors sum to at most the full squared error, so at
least one such type has relative error tending to zero. Its limiting price
per copy is $`H_2(P_3)+2\sum P_3(n)\log_2 m_n`$, with $`H_2`$ Shannon
entropy in bits. Conversely keep just those typical types, dropping a
vanishing fraction of the squared norm. There are polynomially many types,
so their full sum has the same limiting price by the largest-term bound.
This proves (T5). It does not assert robustness to arbitrary perturbations
of the **operator** before identifying its equal-gain spaces.

**The flat price has a zeta spectrum.** Take the jumps of the exponential
of the exact normalized rate (base two) as the cutoff increases. For
$`\Re s>1`$ their Dirichlet transform is

```math
 \sum_{n\;\mathrm{odd}}m_n^2 n^{-s}
 =\frac{\zeta_o(s)^4}{\zeta_o(2s)},\qquad
 \zeta_o(s)=(1-2^{-s})\zeta(s).
\qquad\text{(T6)}
```

Indeed the local series is $`\sum_{j\ge0}(j+1)^2t^j=(1+t)/(1-t)^3`$.
By paper II for the trivial character over the rationals the poles in
$`0\lt\Re s\lt1/2`$ are exactly $`1/4+i\gamma/2`$ with multiplicity the
dimension of the corresponding harmonic eigenspace. The numerator is
nonzero there by the same input. These are poles of a continued **price
transform**, not singular values or oscillations of the BDG action.

## 4. A spectral prediction for the curvature response

Can one see a consequence without continuing noisy data to complex s?
At the groups of size two (equivalently jumps of four in §3), call the
relative split **slow** if $`b_p\lt256/(\pi p)^4`$, fast if greater.
Assign sign +1 for slow, −1 for fast. By (T3) the sign is $`\chi_4(p)`$.
Use a smooth band, not a hard prime race. With natural logs put

```math
 \begin{aligned}
 w(y)&=\frac{4y^4}{(1+y^4)^2},\qquad
 M(s)=\int_0^\infty y^{s-1}w(y)\,dy=\frac{\pi s/4}{\sin(\pi s/4)},\\
 B(X)&=X^{-1/2}\sum_{m_p=2}\chi_4(p)\log p\ w(p/X),\\
 B_*(X)&=X^{-1/2}\sum_{m_p=2}\sum_{j\ge1}\chi_4(p)^j\log p\ w(p^j/X).
 \end{aligned}
\qquad\text{(T7)}
```

M follows by a beta integral for $`|\Re s|\lt4`$. The window is the log
slope of a soft cutoff. B uses each doublet once. The **additional**
repeats in the second statistic implement an Euler logarithmic derivative;
they are processing, not additional signal modes. Neither the sign test
nor the band sums need an input table of zeros. These are statements about
the sequence of continuum derivatives at zero curvature, **not** a
uniform perturbative expansion as p grows at fixed curvature.

Let D be the self-adjoint harmonic time operator of [paper II](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L205-L266)
with the marked curve and admissible price of its harmonic realization,
field the rationals and finite-order Hecke character induced by the primitive
odd quadratic character of conductor four. This character is real, with no
norm twist. Write $`s_D=1/2+iD`$. Using that theorem, as X grows,

```math
 \begin{aligned}
 B_*(X)&=-\mathrm{Tr}\big(M(s_D)e^{iD\log X}\big)
          -\frac{\pi}{2\sqrt2}X^{-3/2}+O(X^{-5/2}),\\
 B(X)&=-\tfrac12M(1/2)-\mathrm{Tr}\big(M(s_D)e^{iD\log X}\big)+o(1).
 \end{aligned}
\qquad\text{(T8)}
```

The trace is absolutely convergent. Every arithmetic frequency survives this filter:
the long-interval average of $`B_*(e^t)e^{-i\gamma t}`$ for t from 0 to L
as L tends to infinity is $`-M(1/2+i\gamma)`$ times the multiplicity of
$`\gamma`$ in D, zero off its spectrum. This follows by dominated summation.
D is an **arithmetic** operator, not the past-sum matrix or a clock in
spacetime. The identification is through this particular statistic.

**Derivation.** Write $`\beta(s)=L(s,\chi_4)`$ (Dirichlet beta). For
$`1\lt\Re s\lt4`$, Mellin inversion for $`\sqrt X B_*(X)`$ has integrand
$`-M(s)X^s\beta'(s)/\beta(s)`$. Shift to $`\Re s=-2`$. The trivial zero
at −1 contributes the explicit correction. All other crossed zeros are
those of the completed function, counted with multiplicity by paper II.
For clarity, standard Dirichlet explicit-formula contour bounds suffice:
there are $`O(\log(2+|t|))`$ zeros per unit height; choose horizontal sides
at distance at least a small constant divided by $`\log|t|`$ from their
ordinates. The partial fractions of the completed logarithmic derivative,
subtracting its value at $`2+it`$, bound it there by $`O(\log^2 |t|)`$:
near zeros use the chosen distance, farther differences sum by inverse
squared distance. On the left line the functional equation and Stirling
give logarithmic growth. Exponential decay of M closes the contour. The
remaining absolute bound after normalization is $`O(X^{-5/2})`$.

To remove repeats, the prime number theorem gives the square contribution
$`\int_0^\infty w(t^2)dt=M(1/2)/2`$ in the limit, by scaling the log-weighted
prime measure by $`\sqrt X`$. The missing prime 2 is negligible. For higher
powers the log-weighted mass up to Y is $`O(Y^{1/3}\log Y)`$ by summing
the Chebyshev bound through $`\log_2 Y`$ exponents. Dyadic tails converge
by the fourth-power window decay. This proves the second line.

### Why fast wins eventually, without assuming a list of low zeros

The constant is about −0.51309. To bound the oscillation write
$`\Lambda(s)=(4/\pi)^{(s+1)/2}\Gamma((s+1)/2)\beta(s)`$ and
$`\ell=\log\Lambda`$ near one. The even completed function about 1/2 has
no central zero (alternating series). Pairing opposite ordinates in its
order-one Hadamard product gives, counting both signs,

```math
 W=\sum_\gamma(1/4+\gamma^2)^{-2}
 =4\ell'(1)-2\ell''(1)\lt 0.002.
```

Here are reproducible bounds for the last inequality. Use $`\beta(1)=\pi/4`$,
$`0\lt\beta'(1)\lt0.192902`$ and $`\beta''(1)>-0.154142`$. Positivity of
the first derivative follows by alternating from 3. For the others integrate
$`(-\log t)^{s-1}/(\Gamma(s)(1+t^2))`$ over the unit interval. Expand
$`1/(1+t^2)`$ in 30 geometric terms with ratio $`(1-t^2)/2`$ and initial
term 1/2. The remainder is bounded by $`2^{-30}`$ before the Mellin weight;
its first two derivatives after integration at one are bounded by
$`12\cdot2^{-30}`$, using $`\int_0^1|\log(-\log t)|^jdt\le2j!`$ for j one
and two (split the exponential integral at one), and the gamma derivatives.
The [rational regression](../test_signal_twins.py) bounds each log by its
range-reduced atanh series. With $`u=\beta'(1)/\beta(1)`$ and
$`v=\beta''(1)/\beta(1)`$, evaluate
$`2(\log(4/\pi)-\gamma_E+2u-\pi^2/24-v+u^2)`$.

In particular every positive ordinate is greater than 5 by pairing. For
$`t\ge5`$ use the hyperbolic sine bound on the denominator of M to get

```math
 (1/4+t^2)^2 |M(1/2+it)|
 \le \frac{(\pi/2)1.01^{5/2}}{1-e^{-5\pi/2}}
       t^5 e^{-\pi t/4}\lt120,
```

maximizing the last variable factor at $`20/\pi`$. The trace is therefore
smaller than 0.24 in modulus. **Eventually $`-0.76\lt B(X)\lt-0.27`$**.
This does not say that every sharp interval has more fast doublets or that
the fractional excess stays large.

Conversely, eventual nonpositivity of B alone would imply the critical-line
assertion for beta. Indeed the Mellin integral of $`\sqrt X B(X)`$ against
$`X^{-s}dX/X`$ is $`M(s)`$ times the signed prime series in the initial
strip. Remove $`0\lt X\lt1`$, holomorphic for $`\Re s\lt4`$ by fourth-power
decay. In $`1/2\lt\Re s\lt4`$ the prime series continues as
$`-\beta'/\beta`$ minus the absolutely convergent repeats. It has no real
singularity there since beta is positive on the positive real axis. A
zero strictly right of the critical line would give a nonreal pole, forcing
the tail's convergence abscissa above 1/2. This contradicts Landau's
singularity argument for an eventually one-sign Laplace transform: Taylor
expand at a real point just to the right of the abscissa and use monotone
convergence of the exponential series into any continuation disk crossing
it (discard a bounded initial interval). Reflection gives the other half.

## 5. What was actually tested

Run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python signal_twins.py --trials
.venv/bin/python -m unittest -v test_signal_twins
```

- [Finite orders](../signal_twins.py): draw independent uniforms a,b and set
  $`u=(1-(1-\kappa)^a)/\kappa`$, $`v=b/(1-\kappa u(1-b))`$, taking the
  flat limit. These are the marginal and conditional inverses of (T2).
  Sort by u and keep only the relative v order to implement C and its
  transpose. The two orderings accelerate sums; the answer is the SVD of
  C alone, checked against a densely formed, relabelled matrix. The rule
  uses no coordinates and the two classes have identical N.
- After a 32-per-class pilot, freeze the rule: call the order expanding
  if $`1-g_3/g_2>0.06`$. Fresh streams seeded with `[20270101, N]` compare
  flat with $`\kappa=1/2`$, **not** arbitrary backgrounds. At 256 events,
  94/256 flat and 224/256 expanding orders were classified correctly
  (318/512). At 4,096 events it was 256/256 and 254/256 (510/512), median
  gaps 1.90% and 10.81%. No claim of an optimal classifier or a measured
  cosmological effect. The first gap alone does not identify the sign.
- Continuum check: integrate the Lagrange basis at Gauss–Legendre nodes
  for V, conjugate by square roots of quadrature weights, form the product
  and apply both physical weights. Direct SVD, not divisor arithmetic,
  checks the low groups, initial splitting and the finite-curvature gap.
- Arithmetic check: enumerate pairs in (T1) through $`2^{20}`$ and use
  the J integrals in (T3). For 256 log-spaced scales 20 through 10,000,
  the sampled fast excess ranges from 0.146 to 0.707. A Hann-window scan
  of the repeat statistic finds angular frequency **6.02117**. Separately
  solving for the nearby beta zero gives **6.0209489**; three computed
  conjugate pairs plus the trivial correction reproduce these truncated
  readings within 0.00025 absolute error. This is not a certified root
  list or a proof of (T8). An omitted absolute tail for cutoff L above X
  is $`O(X^{7/2}(1+\log L)/L^3)`$ by bounding the weight at each integer
  by its log. No million-mode inference from 4,096 events is intended.
