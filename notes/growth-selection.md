# Can a tensor rule choose the next event?

**Research draft.** Yes, in the sense of assigning consistent classical
probabilities. No, in the sense of deriving the physical dynamics. Here is a
candidate with no spacetime coordinates, a prediction where even the entire
interval histogram is silent, and two reasons not to adopt it as it stands.

- From a result on **scored exterior powers** in *Arithmetic tensor geometry*
  (ATG) we get a joint random choice, not just a lower bound on the cost of
  representing an answer. We specify what the tensor alternatives mean. That
  is an extra hypothesis, not a consequence of causal consistency.
- A new event can prefer one of two equal-action pasts. Demanding in addition
  the Rideout–Sorkin version of spectator independence leaves just fair
  transitive percolation in the full-support family here.
- There is a conflict between forgetting birth order and reproducing ordinary
  samples at **every** size, already at three events. That alone would not
  exclude a large-size limit. The [large-order test](growth-switches.md) does
  more: even very strong weighting by the original gravitational action fails
  to recover the **full distribution** of ordinary flat 4D orders in these
  models. This is not a test of all possible coarse continuum limits.
- [The selection price](selection-price.md) gives a sharp limiting
  distributional test for a terminal link encoding at fixed action-layer
  totals. The common noise scale in (G2) survives in that limit.

No claim of priority, Lean proof, independent proof audit, or test against
physical observations. We use the stated external tensor theorem, not an
independent verification of it. All growth probabilities below concern finite
orders, not the choice of a smooth continuation of a spacetime metric.

## 1. A choice invisible to the action

Suppose the only relation among three old events is $`a\prec b`$; call the
third event c. Compare two possible pasts of a new event y:

| Past of y | Final order | Fair pair rule | Endpoint-only rule |
| --- | --- | ---: | ---: |
| a alone | a fork and an isolated point | 1/8 | 1/8 |
| c alone | two separate pairs | 1/8 | 0 |

These are probabilities for the **specified** pasts, not normalized over
just the two choices. Both final orders have two links and no other related
pairs. At common density the original 4D BDG integer bracket is 2 in both.
Both are possible even at fixed old positions: in coordinates (time, first
spatial coordinate), the others zero, take a, b, c at $`(-.35,-.30)`$,
$`(-.15,-.30)`$, $`(-.15,.30)`$. Place y at $`(.05,-.55)`$ or $`(.05,.30)`$
inside the unit diamond. All causal comparisons have strict margins.

There are rules between these extremes with **both probabilities positive
and the fork strictly preferred**. The zero in the last column is not
a prediction that nature forbids two separate pairs. They expose what is
wrong with one particularly simple selection rule.

## 2. What is being required of growth?

Work first with naturally labelled orders: birth labels increase along the
order. Each new maximal event chooses a past ideal I of the existing order
P, i.e. a subset containing every predecessor of each of its members. Each
specified ideal is a separate transition. Ask for:

1. Nonnegative probabilities summing to one, consistently across stages.
2. The same path probability for every natural labelling of the same order
   (discrete general covariance). The **unlabelled** probability sums over
   distinct naturally labelled orders, not over names of identical twins.

These do not generally imply a third condition, **Bell causality**: relative
odds of two pasts should be unchanged by removing spectators outside their
union. This is not unconditional statistical independence. See
[Rideout–Sorkin, §§3–4](https://arxiv.org/abs/gr-qc/9904062), including their
transitive percolation construction and general family with free couplings;
[Varadarajan–Rideout](https://arxiv.org/abs/gr-qc/0504066) for vanishing
transitions; and [Brightwell–Łuczak](https://doi.org/10.1214/10-AAP736) on
order invariance. Our Bell test concerns strictly positive transitions only.

### Why not just normalize the action at each birth?

Let $`B=|P|-N_0+9N_1-16N_2+8N_3`$ with $`N_j`$ the count of intervals
with j strictly intermediate events; $`A_\rho=4B/\sqrt{6\rho}`$ as in
[the birth formula](causal-forks.md#1-separation-versus-a-common-successor).
Take a common nonzero weight z per unit of B, $`b(I)`$ its birth increment,
and try $`z^{b(I)}/Z(P)`$, summing over all ideals to get Z. There is no
such z, even complex, giving everywhere-defined covariant path products.

In fact add two unrelated new events in either order. Their numerators
agree in product by telescoping. The two intermediate normalizers must
agree. From one old event compare a child above it with an unrelated child.
From a two-chain compare a child above both with a child above just the
bottom. In each test the two proposed children can coexist unrelated. Direct
enumeration gives the necessary equations

```math
\begin{aligned}
 z+1+z^9 &= z+2+z^{-1},\\
 z+1+z^9+z^{-7} &= z+1+2z^9+z^{-17}.
\end{aligned}\qquad\text{(G1)}
```

Thus $`z^{10}=z+1`$ and $`z^{26}+1=z^{10}`$, so $`z^{25}=1`$. But
$`|z|=|1+z|=1`$ requires a primitive cube root. Even uniform choice of an
ideal ($`z=1`$) fails. This argument uses ordinary scalar multiplication
and a scalar sum rule; it is **not** a no-go for a quantum measure or for
[operator-valued growth](https://arxiv.org/abs/2603.25503).

At a **fixed final size** N there is a standard repair. Give each labelled
path an unnormalized positive terminal mass $`w(C)`$ invariant under natural
relabelling, e.g. a covariant reference mass times $`z^{B(C)}`$ for positive
z. Put $`h_N(C)=w(C)`$ and recursively sum $`h_{n+1}`$ over all children to
get $`h_n`$. The unique conditional transitions on positive prefixes are
$`h_{n+1}(P+y)/h_n(P)`$. Their product telescopes, but they depend on the
possible completions and in general on N. This does not derive w.

## 3. From a tensor extremum to a probability law

**Input.** Use [ATG, Scored exterior powers, definition and theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7399-L7497)
and its [logistic vector construction](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7692-L7810).
Use natural-log units and an ordinary spectral system on a whole Euclidean
flat. This is **not** the simultaneous-error theorem used for
[report compatibility](future-records.md), nor a spectrum of physical
frequencies. The Euclidean points here encode alternatives, not events in
spacetime.

Give each of s alternatives g the same rank-one column 1, a position
$`x_g`$ and a score $`t_g`$. For r copies, allocate each copy to exactly one
alternative. In the sector of counts $`k_g`$, the tensor on lists of subsets
of the copies is zero unless the subsets form that partition. Otherwise
its entry is the sign of the permutation grouping the copies by alternative.
This is the determinant construction, **not** a classical count of assignments.
Write $`P_x`$ for the natural-log spectral value of this tensor and $`M_r`$
for the maximum of $`P_x+\sum_g t_g k_g`$ over nonzero sectors. ATG gives

```math
\begin{aligned}
 F(t)&=\mathbb E\max_g(t_g+x_g\cdot Z),\\
 0&\le F(t)-M_r/r\le s\Delta_x\ln(r+1)/r,\\
 Z&=S G,\qquad S^2=2\sum_{j\ge1}\xi_j/j^2.
\end{aligned}\qquad\text{(G2)}
```

Here $`\Delta_x`$ is the theorem's normalized mean width, G a standard
normal vector, and the $`\xi_j`$ independent mean-one exponential variables
independent of G. Every unit projection has logistic tail $`1/(1+e^u)`$
above u. In particular **one common S** is used for all coordinates. The
infinite sum is part of the theorem's realization of the noise, not a
spectrum inserted into a causal order. Independent logistic variables
would give a different model.

**Selection postulate.** Read the limiting optimizing frequencies as choice
probabilities. When the maximizing alternative in (G2) is almost surely
unique, for *every* sequence of maximizing sectors,

```math
 \lim_{r\to\infty} k_g/r=\partial_{t_g}F(t)
 =\Pr\{g\text{ wins}\}. \qquad\text{(G3)}
```

Indeed each optimizing frequency is between backward and forward difference
quotients of $`M_r/r`$ in that one score. First let r increase at fixed
step, then shrink the step. Differentiation of the expected maximum follows
by bounded differences and uniqueness. The same proof works on any finite
list of allowed alternatives. The copy limit is taken **separately at each
fixed order size**; s can be enormous. No efficient finite-copy simulation
is implied.

ATG supplies the **equivalence to an exterior-tensor extremum**, including
the joint noise law for many alternatives. One could instead postulate the
random maximum directly; none of the following probability calculations
would then need the tensor theorem. Neither the encoding nor the frequency
postulate follows from consistency, and the determinant signs are not
quantum amplitudes.

## 4. A consistent family with no embedding

**Encoding.** At size n the alternatives are all undirected graphs on the
birth labels. A pair selected in the graph is a *seed* for precedence, not
necessarily a link. Direct every selected pair forward in birth order, then
take transitive closure. Use $`t_g=\lambda |g|`$ for the number of selected
pairs and $`x_g=\sum_{ij\in g}v_{ij}`$. Take unit vectors for unordered
pairs, with inner products a for pairs sharing one endpoint and b for
disjoint pairs, unchanged as n grows. The most general such Gram matrix
at **all** sizes is realized on orthonormal axes by

```math
 v_{ij}=\sqrt b\,e_0+\sqrt{a-b}\,(e_i+e_j)
             +\sqrt{1-2a+b}\,e_{ij}.
```

All three radicands must be nonnegative. Average many disjoint pairs and
take the limiting squared norm to get $`b\ge0`$. Subtract the averages of
two long stars with disjoint vertices to get $`2(a-b)\ge0`$ in the limit.
The alternating vector sum around a four-cycle has squared norm
$`4(1-2a+b)`$. These restrictions apply to this additive permutation-symmetric
encoding, not to all uses of (G2).

By (G3) select precisely the pairs with $`\lambda+v_{ij}\cdot Z>0`$.
Each individual test has a continuous distribution, so the winning graph
is unique almost surely, even for singular Gram matrices. The same random
scale, global normal, vertex normals and pair normals work for every prefix.
Later births cannot change an old relation. Marginal seed probability is
$`1/(1+e^{-\lambda})`$; after closure this need not be the chance of a
relation. Conditional on S, the global normal $`G_0`$ and vertex normals
$`U_i`$, the seeds are independent with probabilities

```math
 p_{ij}=\Phi\left(
 \frac{\lambda/S+\sqrt b\,G_0+\sqrt{a-b}\,(U_i+U_j)}{\sqrt{1-2a+b}}
 \right),
```

where $`\Phi`$ is the standard normal distribution function. For zero
denominator take the sign test on the numerator instead. The variables
are latent randomness to integrate out, not observed event marks.

For a specified naturally labelled order C let $`L(C)`$ be its links and
$`U(C)`$ its incomparable unordered pairs. Its probability and the probability
of a specified next ideal I given a positive parent P are

```math
 Q(C)=\mathbb E\left[\prod_{ij\in L(C)}p_{ij}
                 \prod_{ij\in U(C)}(1-p_{ij})\right],\qquad
 q(I\mid P)=\frac{Q(P+y_I)}{Q(P)}.
```

Links are forced seeds, incomparable pairs forbidden, other pairs free.
This also proves covariance since the latent law is permutation symmetric.
Consistency proves normalization. One must update the latent distribution
given the old order, **not redraw it from its prior at each step**. The
unknown past of y is never supplied as an input to the generator.

### A prediction and the cost in spectator dependence

Take $`1-2a+b>0`$. For the four events of §1 let $`D=\prod_{i<j}(1-p_{ij})`$
and $`w_{ij}=p_{ij}/(1-p_{ij})`$. Subscripts here use the event names a, b,
c, y. The fork mass minus the two-pair mass equals

```math
 \mathbb E[D w_{ab}(w_{ay}-w_{cy})]
 =\tfrac12\mathbb E[D(w_{ab}-w_{cb})(w_{ay}-w_{cy})].
```

Swap a and c under the expectation. The differences have the same strict
sign whenever the two vertex normals differ and $`a>b`$ (parameters).
Hence strict preference at every finite score in that case. For zero score
and only endpoint axes ($`a=1/2, b=0`$), the largest absolute vertex normal
sets every incident seed to its sign. Two separate pairs are impossible.
For the fork the isolated vertex must be largest and negative, then the
center largest remaining and positive, then the remaining pair absent:
$`(1/8)(1/6)(1/2)=1/96`$. The parent mass is $`(1/6)(1/2)=1/12`$. This gives
§1. For orthogonal pair axes at zero score all signs are independent fair
bits, giving the other column.

For positive private variance, test Bell causality with two unrelated old
events 1, 2 and the choice of 1 alone versus neither for event 3. The odds
are those of seed 13 conditional on missing 12 and 23. Removing the spectator
gives the unconditional odds. At fixed $`T=\lambda/S+\sqrt b\,G_0`$, the
probability of seed 13 increases with the normals of 1 and 3; the probability
of both absences decreases with them after averaging over 2. Their covariance
is nonpositive, strictly negative for $`a>b`$, by conditioning on one normal
at a time (use two independent copies for the one-variable covariance).
Given those normals and T the two tests are independent. Averaging over T
adds another nonpositive covariance, strictly negative if T varies. Thus
only $`a=b=\lambda=0`$ passes; fair percolation indeed passes by the link
and absence formula. This is **not** uniqueness under the general
Rideout–Sorkin axioms. The extra restriction came from our tensor encoding.

### Back to the two real placements of one event

At $`b=\lambda=0`$ and small positive a, write $`l_i,u_i`$ for incident
link and incomparable-pair counts. Define

```math
 W(C)=\tfrac12\sum_i((l_i-u_i)^2-l_i-u_i),\qquad
 Q(C)=2^{-|L|-|U|}\left(1+\tfrac{2a}{\pi} W(C)+O_C(a^2)\right).
 \qquad\text{(G4)}
```

Only forced signs matter. Differentiate their Gaussian density at zero
correlation: each adjacent pair contributes the product of the two normals.
Their independent signed half-normal means give $`\pm 2/\pi`$. The sum of
sign products over adjacent pairs is W. A Gaussian times a polynomial
dominates two derivatives near zero at fixed size.

For the [128-event past](future-records.md#6-finite-checks), both extensions
have 186 links, 8,041 incomparable pairs and identical interval histograms.
But W is **952,915 versus 952,798**. Thus the odds for the specified first
past over the second are $`1+(234/\pi)a+O(a^2)`$. This is a derivative at
zero, **not** a moderate-correlation probability estimate. It concerns
ideal choices, not a density for the two coordinate locations.

## 5. A consistency conflict independent of the tensor model

Let p be the chance that the **first two births** are related. In the
unlabelled three-event law write X for the probability of just one relation,
V for the fork (one below two), D for its reverse and C for the chain.
Covariance and prefix consistency alone force

```math
 p=X/3+V+C,\qquad
 p_3=X/3+2(V+D)/3+C,\qquad
 p_3-p=(2D-V)/3. \qquad\text{(G5)}
```

Here $`p_3`$ uses a **uniform pair** among the three. With one relation its
three possible positions are equally likely; a fork forces the first two
related, its reverse forces them unrelated. No Bell or Markov assumption is
used. Therefore time symmetry $`D=V`$ and identical pair laws require **no
forks at all**. If every size has the same laws under uniform subsampling,
then almost surely there is no induced fork or reverse anywhere, by a finite
union at each size. Comparability including equality is then transitive:
every component is a chain. Conversely one can grow disjoint chains by
assigning independent colors with fixed probabilities and ordering each
color by birth. This is not a 4D sprinkling.

For uniform points in a 4D flat diamond, p is 1/10 at size two and $`V=D=9/350`$
at size three. For example the fraction of volume to the future of a point
is $`(uv)^2`$ in upper-tip radial null coordinates with $`0<v<u<1`$ and
joint density $`12(u-v)^2`$. Its first two moments are $`1/20,1/105`$.
Both other points are above a specified bottom with probability $`1/105`$;
in that subdiamond they are unrelated with probability 9/10. Multiply by
three choices of bottom. See also [Kaneko, §3.2, (4) and Table 2](https://doi.org/10.5281/zenodo.23146498)
for these probabilities and distinct three-event obstructions assuming
past-type or Bell-causal growth **without** covariance.

A covariant rule exactly reproducing the three-event law would need
$`p=16/175`$, not 1/10. More generally the sum of the two total variation
errors at sizes two and three is at least **3/350**, by applying the bounded
statistic in the first equality of (G5). This concerns a single growth law
used at both sizes, not observations made in nested physical regions or a
separate terminal law per size. The [many-switch test](growth-switches.md)
addresses a different question even with a freely chosen final size.

## 6. Checks and limits

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python growth_selection.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_growth_selection
```

[Code](../growth_selection.py) and [tests](../test_growth_selection.py).
For the two zero-score models in §1 the tests compare the recursive
or product formulas to enumeration of **all** signed magnitude permutations
or all forward graphs through five events, including prefix sums and zero
masses. For the intermediate models, at zero score and b zero, take
1,048,576 independent normal vectors per row, seeds `[20270114, row]` from
zero. Pool the 12 adjacent and 3 disjoint two-edge masks on four vertices,
then divide the count ratio by four to estimate the odds of the two
specified masks. No closure multiplicity enters for these two final orders.

| a | Adjacent | Disjoint | Estimated specified odds |
| ---: | ---: | ---: | ---: |
| 0 | 196,820 | 48,745 | 1.009 |
| 1/4 | 189,453 | 18,089 | 2.618 |
| 1/3 | 182,494 | 9,383 | 4.862 |
| 1/2 | 131,057 | 0 | disjoint impossible by proof |

The sign rule uses zero score so S cancels in these simulations. The
experiment checks the resulting probability calculation, not the ATG
limit, a preferred parameter choice or an observed physical frequency.
