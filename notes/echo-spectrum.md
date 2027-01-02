# A tidal reading from the arithmetic spectrum of radar echoes

**Conditional research draft, 3+1 dimensions.** A falling observer sends a
signal, a random event reflects it, and the observer records the return.
Compare the order of the departures and returns. In a small vacuum diamond
the way two families of echoes separate measures a **signed tidal force**.
Under the [reported smooth branching construction](horizon-orders.md#1-the-physical-inputs-and-two-different-horizons),
that is precisely a reading that can tell two futures of one past apart.

**Two times versus three.** Fix the observer and two different futures.
At **any two** post-crossing times in the specified interval, some common
viewing axis misses the difference on *every* arithmetic line. At **three**
independent times drawn with a density, almost surely **no** fixed axis
misses all three, even on just *one* line. The axis is parallel transported.
These are exact limiting amplitudes, not three individual echoes. See
[the blind-direction argument](#two-times-versus-three).

There is also a quantitative prediction. Make two measurements of the cost of
mixing echo patterns, using different error allowances. For any fixed pair
of the reported futures, at a common time just after the crossing when
their tides differ, the ratio of the two **between-future contrasts**
tends to

```math
                   3-4\log 2=0.2274112777\ldots .
                   \qquad\text{(E1)}
```

The same arithmetic frequencies occur in both measurements. Each nonzero
spectral line carries the entire time record of the selected tidal component,
up to a universal multiplier. The frequency is in **log inverse echo gain**,
not proper time. The number in (E1) is a property of this processing task,
not a universal fraction of gravity, information or energy that survives a
horizon.

**What is assumed?** This is a marked experiment. It requires a freely
falling clock, a parallel axis and angular selection (or a second calibrated
probe). It does not find an observer inside an arbitrary finite unlabelled
order. No prime labels, patterned boundary or change to the physical
sprinkling are needed. The detector and analysis are deliberately chosen.
They are not the 4D scalar Green function or the BDG action. The arithmetic
does not create multiple futures or choose which occurs.

- The optical calculation and first-order gains below use ordinary local
  geometry. A single low pair already suffices in a small-window limit.
- The [arithmetic tensor geometry two-error inequality](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L276)
  bounds the *optimal* collective costs under simultaneous errors, including
  for growing banks. Counting exact matrix entries would not justify that.
- The [arithmetic tensor curve, paper II, Hecke zeros](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L205-L266)
  gives a harmonic trace and, via the [sign estimate](signal-twins.md#why-fast-wins-eventually-without-assuming-a-list-of-low-zeros),
  prevents cancellation of the leading contrast. The ratio would also
  follow from the corresponding critical-line assertion for Dirichlet beta.
- [Vacuum gravitational collapse I, *Smooth futures*](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L3375-L3426)
  supplies the family and the separation property of one axis. Without that
  input this is a local vacuum measurement, not a result about branching.

We have not independently verified the external proofs. Neither this draft
nor its novelty has been independently established. No local Lean claim.

## 1. From light paths to a square

Use signature $`-+++`$, with transverse geodesic deviation $`-R_{0i0j}`$.
At proper time t on a geodesic with unit tangent V fix a parallel unit rest
axis e. Write $`F_e=R(V,e,V,e)`$, the electric Weyl reading in vacuum. A
simultaneous reversal of curvature convention reverses its sign in the
calibration. Take an observer interval of length T centered at t inside a
smooth, causally convex normal neighborhood. Draw events in its diamond by
physical volume. Each gives its last possible send and first possible return
on the clock. Rescale these proper times to $`0\lt a\lt b\lt1`$. Retain the
two emission caps $`|\omega\cdot e|\ge 1/2`$ on the observer's sky. Weight
each echo by $`(b-a)^{-2}`$ and normalize. This removes flat radial area;
it does not remove the effect of curvature. Section 5 implements the weight
by thinning. Neither a direction nor an echo time is a frequency label.

**Optics.** Let u be unscaled send time, $`d=T(b-a)`$ the elapsed time,
and $`\lambda`$ the outgoing affine radius with initial vector
$`k=V+\omega`$. In these retarded coordinates the physical measure is
$`\lambda^2(1+O(\lambda^3))\,du\,d\lambda\,d\omega`$ in vacuum: the
quadratic correction is proportional to $`\mathrm{Ric}(k,k)=0`$; see
[Poisson, equation (2.63)](https://arxiv.org/abs/gr-qc/0311026). The return
condition is null separation of the points with normal coordinates
$`\lambda k`$ and $`dV`$ at emission. Their signed squared separation is

```math
 0=-d^2+2\lambda d-\tfrac13 F_\omega(u)\lambda^2 d^2+O(d^5).
```

Indeed the quadratic metric correction in normal coordinates integrates
along the straight chord to minus one third of its curvature contraction:
the wedge of the position and the chord velocity is constant. The geodesic
correction to the chord is cubic and its flat first variation vanishes.
After putting $`\lambda=d z`$ and dividing by $`d^2`$ this is a smooth
implicit equation near $`z=1/2`$ with derivative 2 there at zero. Taylor
remainders can thus be differentiated in d at fixed emission. Uniformly in
angle,

```math
 \begin{aligned}
 \lambda&=d/2+F_\omega(u)d^3/24+O(d^4),\\
 \lambda^2\partial_d\lambda&=\frac{d^2}{8}
       \left(1+\frac{5}{12}F_\omega(u)d^2+O(d^3)\right).
 \end{aligned}
 \qquad\text{(E2)}
```

This is the important distinction between **affine radius and clock
delay**. Ignoring their difference would lose the vacuum signal.

Average over the caps. The electric tensor is trace free. The mean of
$`(3z^2-1)/2`$ on $`1/2\le z\le1`$ is $`3/8`$, so the mean of
$`F_\omega`$ is $`3F_e/8`$. On the full sky it is **zero**. Replace u by t
in the tidal coefficient at cost $`O(T^3)`$ in the relative density. Reflect
the normalized triangle law into both halves of the unit square, giving
each half weight one half. This is a representation of one echo, not two
independent samples. The square probability density is

```math
 w(a,b)=1-K T^2\big((a-b)^2-1/6\big)+O(T^3),
 \qquad K=-\frac5{32}F_e(t).
 \qquad\text{(E3)}
```

**Which order is used?** For an input interval $`a\lt b`$ and output
$`s\lt t'`$ let the two kernels on the probability triangle be

```math
 \tfrac12\left(1_{a\lt s,\ b\lt t'}\ \pm\ 1_{b\lt s}\right).
 \qquad\text{(E4)}
```

The first test asks if both ends move forward. The second asks if the first
echo finishes before the next starts. The minus channel keeps interlacing
intervals; the plus channel also counts disjoint ones twice before division
by two. These are comparisons of clock incidences, **not** the assertion
that one reflection event causes another. Extend input functions evenly
or oddly under exchange of the two times. Integrating over the lower-left
rectangle on the square with density w gives exactly (E4) in the two
sectors. The extension preserves the norm. This is why two Volterra
integrators appear in four dimensions without postulating a 2D spacetime.

## 2. Two readings of one tide

At zero size the gains are $`4/(\pi^2 ij)`$ for positive odd i,j. Interchange
of the indices splits the flat space into even and odd sectors. For odd
inverse gain p relative to the strongest mode, the multiplicity is the
number of ordered factorizations of p. Keep just the groups of size two:
one mode of each parity. Thus p runs over odd primes, as a **consequence**
of the echo order. For each fixed such p follow the two gains in their own
sectors, not sorted by which is stronger. Put $`g=4/(\pi^2 p)`$ and define

```math
 \begin{aligned}
 A_p&=\frac{\pi^4 p^2}{8T^2}\left(\frac{g_++g_-}{2g}-1\right),\\
 B_p&=\frac{\pi^4 p^4}{256T^2}\frac{g_+-g_-}{g},\qquad
 Q_p=\frac p4(A_p-B_p).
 \end{aligned}
 \qquad\text{(E5)}
```

A uses the center of the pair; B uses its signed split. At fixed p as T
shrinks, with $`\chi(p)=(-1)^{(p-1)/2}`$,

```math
 A_p\to K,\qquad B_p\to K\left(\frac p{p+\chi(p)}\right)^4,
 \qquad Q_p\to K\big(\chi(p)+O(1/p)\big).
 \qquad\text{(E6)}
```

Indeed apply the same increasing coordinate change on each axis with
derivative $`1-KT^2(a^2-1/3)`$ in the first coordinate and likewise in the
second. This preserves both comparison and parity and leaves density
$`1+2KT^2(ab-1/4)+O(T^3)`$. Thus (E3) gives the operator variation in
[Signal twins, §2](signal-twins.md#2-what-curvature-does-to-a-tie) with
$`\kappa=KT^2`$. Its equal diagonal entries are $`8/(\pi^4p^2)`$ and the
off-diagonal is positive: twice the square of the cosine moment there.
So the *even minus odd* response is signed, with coefficient
$`256/(\pi^4(p+\chi(p))^4)`$. Expanding the last quotient in (E6) proves
the estimate. The normalization in (E5) compares two independently
observable shifts at their leading large-p scales. Neither the character
nor a zero table enters the readout. The first pairs at 5 and 7 still
split at the same relative rate, 81 times more slowly than the pair at 3.

## 3. One bank, two error rules, one arithmetic spectrum

For a band center X tending to infinity take **all** flat doublets through
$`L=\lfloor X^2\rfloor`$. Denote their count by M. First take the ideal
small-window limits in (E6). For the actual finite-window option see §5.
Score the disagreement of the two readings by

```math
 S_p=\log p\ w_0(p/X) Q_p,\qquad w_0(y)=\frac{4y^4}{(1+y^4)^2}.
```

This smooth band and the cutoff are analysis choices. They do not modify
the causal geometry. At threshold $`z\ge0`$ make two banks. In the positive
bank permit mixing within each pair with $`S_p>z`$; in the negative bank
use $`-S_p>z`$. For all remaining pairs keep the two channels separate.
No mixing between different p is permitted. Measure the optimal cost of
**composing** such linear transformations, not the number of selected
slots. One selected pair contributes a full two-by-two matrix block, one
unselected pair two scalar blocks.

Use the three-leg trace tensor in matrix units, auxiliary Euclidean
triangle and normalized spectral price of [Signal twins, §3](signal-twins.md#3-arithmetic-tensor-geometry-a-cost-of-keeping-all-tied-channels).
For k copies allow approximant entries in $`2^{-a_k}\mathbb Z`$ and an
unbounded error in $`2^{q_k}\mathbb Z`$ with nonnegative integer denominator
bits, positive integer congruence bits and $`a_k/q_k\to0`$. Rule 0 allows
nothing else. Rule av also allows a vanishing relative Frobenius error.
These are errors on **composition tensors**, not noise in clocks or gains.
For selected fraction f let R be the infimum of limiting lower prices per
copy, in bits after division by the triangle's half-perimeter.
By (T5), using $`Z_2=2M(1+f)`$ and $`Z_3=2M(1+3f)`$,

```math
 \begin{aligned}
 R_j(f)&=\log_2(2M)+\psi_j(f),\\
 \psi_0(f)&=\log_2(1+f),\\
 \psi_{\mathrm{av}}(f)&=\log_2(1+3f)-\frac{4f}{1+3f}.
 \end{aligned}
 \qquad\text{(E7)}
```

Let $`f_\pm(z)`$ be the selected fractions. Use the signed **area between
price curves**, with no inversion to counts or division by a measured tide:

```math
 P_j(t,X)=\frac M{\sqrt X}\int_0^\infty
    \left[R_j(f_+(z))-R_j(f_-(z))\right]dz .
 \qquad\text{(E8)}
```

The contrast may be negative, not the prices. Define $`c_0=1/\log 2`$ and
$`c_{\mathrm{av}}=3/\log 2-4`$, the two derivatives at zero, with natural
logs unless indicated. Let D be the harmonic time operator of the cited
paper II for the rationals and the primitive odd quadratic character of
conductor four, no norm twist, with the same marking and admissible price
as in (T8). Write $`s_D=1/2+iD`$, $`W(s)=(\pi s/4)/\sin(\pi s/4)`$. Then

```math
 \begin{aligned}
 P_j(t,X)&=c_j K(t)\,H(\log X)+o(1),\\
 H(x)&=-\tfrac12 W(1/2)-\mathrm{Tr}\big(W(s_D)e^{ixD}\big).
 \end{aligned}
 \qquad\text{(E9)}
```

**Why the whole bank matters.** Taylor expand each price with bounded
quadratic remainder on the unit interval. By integrating indicators the
linear term is $`c_j X^{-1/2}\sum S_p`$. For either sign,

```math
 M^2\int_0^\infty f_\pm(z)^2 dz
 \le\sum_{p,q}\min(|S_p|,|S_q|)
 \le\left(\sum_p\sqrt{|S_p|}\right)^2=O(X^2\log L).
```

Indeed the Q are bounded and the square root window decays quadratically;
summing over all integers suffices. The scaled price error is therefore
$`O(X^{3/2}\log L/M)=o(1)`$ by the prime number theorem. Pricing each pair
separately would miss this effect: the two rules agree for an individual
pair. The cutoff leaves the active band sparse in the bank. A different
bandwidth regime need not give (E1).

Replacing $`Q_p`$ by $`K\chi(p)`$ costs $`O(\log L/\sqrt X)`$ by (E6) and
a dyadic sum of the window divided by p. Extending beyond L costs
$`O(X^{7/2}(1+\log L)/L^3)`$. This leaves precisely the **no-repeat**
statistic B in [Signal twins, §4](signal-twins.md#4-a-spectral-prediction-for-the-curvature-response).
Equation (T8) gives (E9), including the constant from removing prime squares.
The trace is absolutely convergent and has magnitude below 0.24 by the
bound there. Thus $`-0.76\lt H(x)\lt-0.27`$. This last step is crucial:
a small absolute error alone would not justify dividing two oscillatory
contrasts. For nonzero tide, or for the difference between two tides at a
fixed time when they differ, the price ratio tends to
$`c_{\mathrm{av}}/c_0`$, giving (E1). At zero tide both contrasts vanish
to leading order and we make **no** ratio claim.

## 4. What one arithmetic line measures across the horizon

For any nonzero eigenfrequency $`\gamma`$ of D with multiplicity
$`m_\gamma`$, absolute summability and averaging (E9) give

```math
 \lim_{Y\to\infty}\frac1Y\int_0^Y P_j(t,e^x)e^{-i\gamma x}\,dx
   =-c_j K(t) m_\gamma W(1/2+i\gamma).
 \qquad\text{(E10)}
```

Set the readout to zero for an empty bank. The factor W never vanishes
here. This statement uses the continuum scan, not independent experimental
noise at every real scale. The zero-frequency term also recovers K. **All
these amplitudes measure the same scalar**, not extra independent data.
The frequencies are properties of the detector; the tide is a property of
the geometry relative to the observer. The common factor in (E9) also
predicts cancellation of the leading signal on three orthogonal axes since
the electric Weyl tensor is trace free.

Now take a common crossing observer and one parallel rest axis in the
strongly causal passages of the cited *Smooth futures* theorem. Use the
same launch, axis and proper-time origin throughout. The manuscript asserts
that for each pair of distinct extensions the tides agree to all orders at
zero but coincide only at locally finitely many positive times in a common
short interval. With this input, the same holds for **any one** line (E10).
Thus values of this one amplitude at distinct times accumulating *inside*
that interval identify the branch in the reported family. For a given
pair, a continuously sampled random time there avoids the
exceptional coincidences almost surely. This is pairwise, not simultaneous
separation of an uncountable family at one instant.

In particular the **list of frequencies alone cannot label the future**:
wherever the tide is nonzero that list is exactly the same. One must keep
the signed amplitudes. The gain at a low pair is a simpler local meter;
the new prediction concerns what happens after collective processing, not
an improvement in the sensitivity of the clock.

There is no advance prediction from the shared past. Take the detector
limit at each fixed positive time **before** comparing the records near
zero. We obtain no uniform time or sample size for distinguishing all
extensions. The finite-cap and zoom results for [unmarked orders](horizon-orders.md#2-order-resolution-at-a-smooth-crossing)
concern a different experiment. Neither construction decides visibility
at infinity from local data.

### Two times versus three

Fix two labels c and d, a common observer and a parallel rest frame from
their past. At time t write A(t) for the difference of the two electric
Weyl matrices in that frame. It is real, symmetric and trace free. After
dividing out the known nonzero complex multiplier, the difference on
**any one** arithmetic line in (E10), for either cost rule, is just
$`q_t(e)=e^{\mathsf T}A(t)e`$ on the unit sphere. The multiplier is
$`5c_j m_\gamma W(1/2+i\gamma)/32`$. Keep the phase: equal absolute
amplitudes are not the test. For times in the open common interval put

```math
 D(t_1,\ldots,t_s)=\min_{|e|=1}\sum_{i=1}^s q_{t_i}(e)^2.
```

The claim, with Lebesgue measure on tuples, is

```math
 D(t_1,t_2)=0\quad\text{always},\qquad
 D(t_1,t_2,t_3)>0\quad\text{almost everywhere}.
 \qquad\text{(E11)}
```

**Two.** Diagonalize the first matrix. All eight vectors with coordinates
$`\pm1/\sqrt3`$ in this basis are zeros of its quadratic form. The mean of
the second form on these vectors is its trace divided by three, hence zero.
The first zero set is connected after identifying antipodes. Indeed for a
nonsingular matrix, reverse its sign if necessary to have one positive
eigenvalue. Divide the other two coordinates by the positive eigenvector
coordinate, which cannot vanish on the cone. This gives an ellipse. For a
nonzero singular matrix the set is two intersecting projective lines; for
the zero matrix it is the entire projective plane. The second form is even
and continuous there, so it must vanish somewhere on that set. This is
linear algebra in three rest dimensions; it requires no branching theorem.

**Three.** The first matrix is nonzero except at locally finitely many
times, by applying *Smooth futures* to just one fixed axis. For such a first
time pick one point on the ellipse, or one on **each** projective line.
The second form is nonzero at all the chosen points except for a locally
finite set of second times, now using the theorem for these particular
parallel axes. So its zeros on the first zero set are finite: on the
ellipse multiply out the positive normalization and use a trigonometric
polynomial of degree at most two; on each line use a nonzero binary
quadratic. For each of these finitely many remaining axes, equality at the
third time again requires a locally finite exception. Apply Fubini (the
minimum D is continuous), then compactness of the sphere for the positive
margin. This avoids taking an uncountable union of probability-zero sets.

The result is uniform in **axis** for a good fixed triple, not uniform in
futures, triples, time to the horizon or noise level. With a predetermined
axis and a specified pair, **one** absolutely continuous time already works
almost surely. Allowing a different axis at every time would always permit
a miss. The three-time result also holds for the ideal small-window prices
(E8) at every sufficiently high common band: they are exactly homogeneous
in the signed K since changing its sign swaps the banks. By (E9) at K = 1
their common factor is bounded away from zero. The simultaneous finite
experiment in §5 is pointwise in direction, not a uniform sky survey.

**Constraint on the futures.** On every nonempty open subinterval the
matrices A(t) must span at least **three** independent angular patterns.
Otherwise the two-form argument gives a single blind axis throughout.
Thus no two fixed trace-free templates, with arbitrary time profiles, can
model this entire *difference* in the parallel frame. This does **not**
mean that gravity has a third propagating polarization. The constraint on
tides uses the external any-axis result and vacuum geometry. The spectral
calculation identifies the same constraint in each arithmetic line; it is
not the reason the physical fields obey it.

**A whole spectrum is still just a snapshot.** Five real readings suffice
for all directions at one observer time: two coordinate axes (trace gives
the third diagonal entry), then the three pairwise bisectors for the
off-diagonals. Hence even a deterministic adaptive protocol requesting the
entire leading sky and all its lines at each of finitely many observer-times
can be simulated by finitely many scalar tidal questions. On the selection
in the [finite-measurement corollary of paper I](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L3418-L3438),
some record therefore occurs for continuum many inequivalent futures. Use
the local readings on the original passages; do not infer absence of causal
shortcuts in arbitrary maximal enlargements. This is consistent with (E11):
the pair was fixed **before** the triple was drawn.

Even locally there is missing information. The magnetic Weyl matrix does
not enter (E3). On the **full local control space** of the manuscript's
[Weyl rank lemma](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L3861-L3919),
the joint electric and magnetic values fill a neighborhood at fixed positive
time. Holding the electric part fixed and varying the magnetic norm can
therefore change the scalar curvature contraction of Weyl with itself
without changing any leading echo line of that observer at that time. This
last freedom is **not** asserted for the selected Hilbert cube.

## 5. Can the limits be taken together?

Here is one sufficient, deliberately conservative schedule in fixed units.
It is not a feasible observing plan. Use $`T=L^{-7}`$, at least
$`n=L^{88}`$ independent physical events conditional on count and at least
$`k=L^4`$ tensor copies. Integrate (E8) only to $`(\log(2L))^2`$. Both
contrasts still satisfy (E9) in probability under the following rules.

**Marked finite clocks.** Put $`h=n^{-1/4}`$. Use send and return tick
labels with mesh at most $`h^4`$ in window units. A nearby probe has
worldline $`\exp_{\gamma(s)}(T h^2 e(s))`$ with synchronized s labels and
short buffers at both ends. The difference between its last send label
and the central one, divided by $`h^2`$ in window units, estimates
$`\omega\cdot e`$. In fact the first variation of the null endpoint
condition contracts the outgoing ray with the displacement and the clock
tangent; the normalization $`g(k,V)=-1`$ gives that derivative. At normalized
delay $`D_0=b-a\ge h/2`$ the error is $`O(h^2/D_0+h^2)=O(h)`$: rescale
normal coordinates by the ray length, where the normalized implicit time
derivative stays away from zero and second derivatives stay bounded.
Scaling back costs one inverse length. Tick rounding contributes the final
$`O(h^2)`$. Only clock incidences and calibrated labels are needed.

Apply the cap test, discard measured delays below h, then independently keep
with probability h squared over measured delay squared. Success has
probability comparable to $`h^2`$. In true times the conditional accepted
law differs from the ideal compensated law by $`O(h)`$ in total variation:
the removed diagonal strip and angular boundary strips have that mass,
and away from the strip the relative weight error is $`O(h^3)`$. Densities
remain bounded. Rounding comparisons changes the squared Hilbert–Schmidt
kernel error by $`O(h^4)`$ since a tick tie requires two endpoints within
that distance. A total variation error $`O(h)`$ changes squared gains by
$`O(h)`$: restrict input and then output to the common submeasure, treating
residual mass as separate copies. Each deletion changes the corresponding
Gram operator by a positive term of trace $`O(h)`$ since kernels are bounded.
Splitting a point into copies adds only zero modes.

Conditional on accepted count the retained records are independent. With
probability tending to one there are at least a constant times $`nh^2`$.
Apply the [bounded-kernel Gram argument](signal-twins.md#1-from-the-order-to-the-gain-spectrum)
to the matrices (E4) divided by this count. It bounds the **whole**
ordered squared-gain error in each sector by $`O_{\mathbb P}(h)`$ in sup
norm. Thus through L the absolute gain errors are $`O_{\mathbb P}(Lh)`$.
This does not treat the samples of two parity sectors as independent.

**Growing modes.** Within either sector a flat doublet slot is simple,
separated from all other singular values by at least a constant times
$`p^{-2}`$. Use the self-adjoint dilation with the operator and its adjoint
off diagonal. The operator perturbation is $`O(T^2)`$ with uniform
$`O(T^3)`$ remainder by §2. The complement resolvent is $`O(p^2)`$ for
$`T^2 L^2`$ small, giving absolute gain remainder $`O(T^3+p^2T^4)`$ by the
Schur complement. The largest multiplier in (E5) is $`O(L^6/T^2)`$.
Uniformly the Q errors are therefore

```math
 O_{\mathbb P}(L^6 T+L^8 T^2+L^7 h/T^2)=O_{\mathbb P}(L^{-1}).
```

Both price functions are Lipschitz. Integrating the change of the selection
indicators bounds the contrast error by a constant times the sum of absolute
score errors divided by $`\sqrt X`$, hence $`O_{\mathbb P}(\sqrt X\log L/L)`$.
All scores are below the integration cap in magnitude with probability
tending to one.

**Growing composition problem.** For finite k use infimal normalized price
per copy, $`a_k/q_k\le1/k`$, and relative norm error zero or at most $`1/k`$.
Uniformly over all selections, (E7) has error
$`O(k^{-1/3}+\log(2kM)/k)`$. To see this, group the k-fold direct sums by
the number l of two-by-two factors. For m selected slots the l-block has

```math
 N_l=\binom{k}{l}m^l[2(M-m)]^{k-l}
```

common labels and three wires each of dimension $`2^l`$; omit empty types.
Its price in units of triangle half-perimeter is $`\log_2 N_l+2l`$ and its
squared norm $`N_l 8^l`$. Restrict to one such type by coordinate maps.
With no norm error use a largest-price type, losing at most
$`\log_2(k+1)`$ before division by k. For rule av the squared-mass fractions
$`b_l=N_l8^l/Z_3^k`$ form a binomial law of parameter $`8m/Z_3`$. Keep types
within $`k^{-1/3}`$ of this parameter in l/k. The omitted norm fraction is
at most $`\sqrt{2}\exp(-k^{1/3})`$, eventually below $`1/k`$, giving a
feasible upper bound. For the lower bound, also ignore types with
$`b_l\lt(k+1)^{-2}`$. The remaining mass exceeds one half, so a retained
type has relative error at most $`2/k`$. On these types use
$`\log_2 N_l+2l=k\log_2 Z_3-l+\log_2 b_l`$; for the upper bound just use
$`b_l\le1`$ and at most k+1 types.

The restricted target is a product of shared indices, so the **finite**
two-error theorem applies even though M changes. Both error coefficients
are $`O(1/k)`$, and log entry count is $`O(k\log(2M))`$. The price loss per
copy is at most $`O(\log(2M)/k)`$. This proves the uniform estimate including
empty or full selections. Multiplication by $`M(\log(2L))^2/\sqrt X`$ still
gives a vanishing error. This reasoning does not grant a quantum channel,
a bit budget for the observer, or an efficient price optimizer.

## 6. Checks without a supplied zero table

Run `OPENBLAS_NUM_THREADS=1 .venv/bin/python echo_spectrum.py --scan` and
`.venv/bin/python -m unittest -v test_echo_spectrum`. See the
[diagnostic](../echo_spectrum.py) and [tests](../test_echo_spectrum.py).

**4D null paths, then small SVDs.** Take the vacuum plane wave of
[the previous control](horizon-orders.md#4-an-explicit-vacuum-control-a-signal-smaller-than-every-power)
with profile replaced by the constant +1 on the observing patch. This is
not the collapse spacetime. The central observer has signed tides
$`(-1/2,1/2,0)`$. For delay d let $`l=d/\sqrt2`$, c the longitudinal
emission cosine in the increasing-wave-coordinate direction and
$`r_i=\omega_i^2/(1+c)^2`$ for the two transverse axes. Write
$`b_1=\sinh, b_2=\sin`$. Solve for the outgoing wave-coordinate span z:

```math
 l=\sum_i r_i\frac{b_i(z)b_i(l)}{b_i(l-z)},\qquad
 \frac{dz}{dl}=\frac{1+\sum_i r_i[b_i(z)/b_i(l-z)]^2}
                        {\sum_i r_i[b_i(l)/b_i(l-z)]^2}.
```

Indeed the transverse endpoint coordinates are
$`\sqrt{2}\omega_i b_i(z)/(1+c)`$. Substitute them into the quadratic
out-and-back null action (the Schur pivot in (H5)), then differentiate.
The area Jacobian of the ray at fixed wave coordinate is
$`2b_1(z)b_2(z)/(1+c)^2`$ per unit solid angle, by differentiating the
transverse coordinates (stereographic projection). Multiply by
$`d\lambda/dd=(dz/dl)/(1+c)`$ and divide by $`d^2/8`$. Average this exact
ratio over directions. The exceptional polar rays have zero solid angle.
No small-delay coefficient is used in the solver.

Integrate the Volterra basis on a Gauss grid, apply the square root of
this normalized weight on both sides, fold by parity and take separate
singular value decompositions. At T = 0.1 the first centers give inferred
tides −0.49968, +0.50032
and +0.000065. Full-sky averaging gives a residual of about 0.00049 that
decays toward zero. Extrapolating the even corrections from 0.2, 0.1 and
0.05 recovers both readings of the first five pairs and their small-bank
prices to within 0.00000005 at two grid orders. We also check the folded
matrix against direct comparisons and test thinning on flat 4D events.

**Testing the angular geometry of (E11).** Rotate three copies of this
same wave against flat space. These are **not** three times from paper I.
For a unit direction $`(x,y,z)`$ take transverse axis components $`(x,y)`$,
$`(y,z)`$ and $`((x-y)/\sqrt2,(x+y)/\sqrt2)`$ respectively. The readings
are

```math
 a=(y^2-x^2)/2,\quad b=(z^2-y^2)/2,\quad c=xy,\qquad
 a^2+b^2+c^2=\tfrac14\big((x^2+y^2)^2+(z^2-y^2)^2\big)\ge 1/20.
```

Indeed for $`s=x^2+y^2`$ the bracket is at least
$`s^2+\max(1-2s,0)^2`$, minimized at $`s=2/5`$. Equality holds with x zero
and $`y^2=2/5`$. The equal-coordinate axis misses a and b but gives c = 1/3.
At T = 0.1 the direct ray and gain calculation there gives 0.000606,
0.000606 and 0.333689. Extrapolation recovers the limiting readings to
within two billionths there and at the minimizing axis. This tests signs and
zeros, not the post-crossing separation hypothesis. To avoid polar divisions
in the code, Newton iteration solves for $`z/(l-z)`$ divided by its flat
value $`(1+c)/(1-c)`$ in the ray notation, with the two Jacobi functions
divided by their arguments and extended by continuity.

**Large banks, then a spectral check.** These use the limiting cosine
moments, not a million-mode wave solve. Group odd products, compute the
scores, sort positive and negative thresholds and integrate both price
curves exactly for those floating-point scores. For the x axis:

| Band center | Pairs in bank | Rule 0 contrast | Rule av contrast | Ratio |
|---:|---:|---:|---:|---:|
| 16 | 53 | −0.075723 | −0.039834 | 0.52605 |
| 64 | 563 | −0.101559 | −0.032516 | 0.32017 |
| 256 | 6,541 | −0.042590 | −0.011782 | 0.27664 |
| 1,024 | 82,024 | −0.050237 | −0.012077 | 0.24039 |
| 2,048 | 295,946 | −0.054122 | −0.012664 | 0.23399 |
| 4,096 | 1,077,870 | −0.083866 | −0.019254 | 0.22958 |

A separate **fixed** cutoff of $`2^{21}`$ and 257 log-spaced centers from
1,000 to 100,000 give strongest mean-subtracted Hann peaks 6.024 and 6.012
in a scan from 1 to 20, compared with the independently computed beta
ordinate 6.02095. No artificial prime-power repeats are used. A shorter
low-band control (129 centers from 20 to 10,000) gives about 5.891 in both
channels. These finite peaks are window dependent, not precision estimates
or a proof of the growing-bank theorem. The tests check the formulas, not
the existence of a naked singularity, an empirical branch detection or an
independent solution of the tensor optimization.
