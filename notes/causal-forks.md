# What can a new event depend on?

**Research draft, 3+1 dimensions.** Keep one causal set fixed. Propose one
more event. Can a rule built from pairs of decisions about its past reproduce
the original gravitational action?

- **Generally no for a product of pair factors.** There is a genuine
  three-way interaction. Its four possible single-root coefficients are
  **84, −81, 40 and −8**. No nontrivial phase erases all four.
- **Hidden pair variables can do it, but not arbitrarily cheaply.** With m
  independent triples of a specified kind, the sharp leading budget for the
  action sign below is **1.5 m** binary log-dimensions. Below that rate by
  a fixed fraction even a small prediction advantage disappears. We use a
  recent arithmetic tensor theorem; [tied births](tied-births.md#4-which-pair-based-rules-can-encode-the-minimizing-histories)
  gives an elementary alternative and the stronger simultaneous-error test.
- **The triples occur without engineering the sprinkling.** The proposed
  maximum number grows as the three-quarter power of the event count in an
  ordinary flat diamond. We give an order-only definition, a packing argument
  and sample checks. No primes, preferred directions or clock readings are
  inputs to the definition.

These are constraints on **rules for possible updates**, not a new law of
motion. In particular the sign is an arithmetic question about an integer,
not a postulate about the gravitational coupling. No Lean, independent
proof audit, or priority claim. For genuinely separated continuations the
answer is quite different (§1).

## 1. Separation versus a common successor

Use a finite strict order C. Let $`N_j`$ count ordered related pairs with
exactly j *other* elements strictly between them. With the same density
parameter throughout, use the unsmeared 4D BDG action in the repository's
[normalization](diamond-gluing.md#an-exact-finite-order-test):

```math
 B(C)=|C|+\sum_{j=0}^3 w(j) N_j,\qquad
 w=(-1,9,-16,8),\qquad A_\rho(C)=\frac4{\sqrt{6\rho}} B(C).
```

Put $`w(j)=0`$ for $`j\ge4`$. This is the discrete integer bracket, **not**
a Poisson mean. Suppose C consists of a past ideal P and r future pieces
$`F_i`$ with no relations between different pieces. Then

```math
 B(C)-B(P)=\sum_i [B(P\cup F_i)-B(P)]. \qquad\text{(F1)}
```

Every new interval has its upper endpoint in just one piece, and no event
in any other piece can be inside it. This includes *all* intervals starting
in P, even with common lower endpoints. It does not discard the defect
across a past/future cut. At fixed P any weight $`z^{B(C)}`$, $`z\ne0`$,
therefore factors up to a past constant. With independent allowed choices
and product reference weights, conditioning on P leaves a product (for
probabilities, take positive weights and finite normalizers). A sum over P,
a constraint on the total count, a correlated measure or a later common
successor need not preserve this factorization.

Now let a new maximal event y have exactly the ideal I as its strict past.
This is a legal birth for **every** ideal: downward closure is exactly the
transitivity requirement. The new intervals all end at y, so

```math
 b(I)=B(C+ y)-B(C)=1+\sum_{x\in I}w(|I\cap\mathrm{Fut}(x)|).
 \qquad\text{(F2)}
```

Fix an ideal J and take some elements minimal outside J as options. They
are pairwise unrelated. Independently switch each on or off in I, taking
$`I=J\cup U`$ for the subset U switched on. In C **nothing** is deleted.
Each switch adds a link into y. Write $`h_x=|J\cap\mathrm{Fut}(x)|`$ and
call $`x\in J`$ active if $`h_x\lt4`$. Say x sees an option when x precedes
it. Then

```math
 b(J\cup U)=1-|U|+\sum_{x\ \mathrm{active}}
     w(h_x+|U\cap\mathrm{Fut}(x)|).
```

This is intrinsic arithmetic of interval cardinalities. Other events of C
remain spectators because their intervals do not change. As an alternative
realization the *same increment* results from first restricting C to I and
adding a point above it all. In a finite sprinkling inside an open diamond
there is room for such a point near the upper tip. This realizes all those
**subhistories**, not necessarily all choices for y in one fixed embedding
of the *whole* C. A legal order extension need not be a realizable placement
in a prescribed geometry.

There is also a common **embedded** past interpretation at the waist cut
used below. Keep all the earlier sampled events J fixed. After the cut,
let just the chosen options occur, followed by y near the upper tip. All
comparisons have strict margins almost surely. Small disjoint neighborhoods
realizing any one choice, one event in each and no other arrivals in the
remaining half, have positive conditional Poisson probability. The number
of births now varies. We compare the *last* birth increments, not the
likelihoods of these potentially very rare histories.

## 2. An irreducible interaction and two coprime tests

Take the alternating sum over the eight settings of three options, positive
on odd subset sizes, all other options off. Only common active ancestors
contribute, each with coefficient

```math
 w(h+3)-3w(h+2)+3w(h+1)-w(h)
   =(84,-81,40,-8)_h,\quad h=0,1,2,3. \qquad\text{(F3)}
```

A **clean packing** is a collection of disjoint triples of options with
distinct active roots. Each root sees its own three options and no other
selected option. Every other active element sees at most one selected
option. The layer of a triple is its root's h. All settings of the selected
options are allowed. Define $`M(C)`$ as the maximum, over J and packings,
of the minimum of the four layer counts. This finite invariant requires no
designated cut or ordering of the vertices. We work with individual events
in a fixed past, not one representative per automorphism orbit.

For a clean triple (F3) gives the entire mixed difference. Equivalently,
for the weight $`z^{b}`$, the product of the four odd-setting weights divided
by the product of the four even-setting weights is z to that power. Every
nonzero factor involving at most two of the three choices cancels. Thus
no product of unary and pair factors works simultaneously at layers 1 and 3
unless $`z^{81}=z^8=1`$, i.e. $`z=1`$. This applies to an action-only Gibbs
proposal or a formal phase, with z defined **per unit of B**. It does not
forbid even one setting or fix its physical probability. It says, for
example, which conditional odds a proposed growth law would have to match.

## 3. Allow hidden pair indices

Arrange m clean triples as three columns, one option per column per triple.
Each column receives its own m switches. Allow a sum of L terms; in each
term place one index on each column pair and sum over the hidden indices:

```math
 X(a,b,c)=\sum_{\ell=1}^L\sum_{i,j,k}
   U^\ell_{ik}(a)V^\ell_{ij}(b)W^\ell_{jk}(c).
```

The three local arrays are arbitrary complex functions, even across all
rows at once. If the index dimensions in a term are $`d_i,d_j,d_k`$, its
budget is $`\log_2(d_i d_j d_k)`$; call the maximum R. This is a precise
class of candidate joint weights, allowing cancellation, not a bound on
all algorithms, memory in spacetime, or hidden-variable dynamics. In
particular computing an integer and then taking its sign by an unrestricted
global nonlinear operation is **not** such a representation of the sign.

For m layer-0 triples take the target $`T=(-1)^{b(J\cup U)}`$. If the table
X is nonzero, let $`\gamma`$ be its absolute Frobenius cosine with T. Then

```math
 \gamma^2\le L\,2^{2R/3-m}. \qquad\text{(F4)}
```

For binary sign predictions, under the uniform average over all legal
settings of these switches, $`\gamma=|2\Pr(\mathrm{correct})-1|`$. For
example, 30 triples, one term and 30 bits give accuracy at most **51.5625%**.
For subexponentially many terms, a fixed positive advantage requires
$`R\ge 3m/2-o(m)`$. This is not a law for how often nature uses a setting.

**Reduction from the actual action.** Other active elements, single links
and constant terms in (F2) give only separate signs on the columns. After
removing those and an overall sign, the one-row table for bits a,b,c,
with $`s=a+b+c`$, is

```math
 (-1)^{ab+bc+ca}=\frac{1-i}{2}i^s+\frac{1+i}{2}(-i)^s.
```

Indeed $`w(0),w(1)`$ are odd, $`w(2),w(3)`$ even. The vectors
$`(1,i)/\sqrt2,(1,-i)/\sqrt2`$ are orthonormal over the complex numbers.
The two product coefficients have equal modulus. Hence separate unitaries
and an overall scalar turn the table into a common binary index, and the
whole target into $`D_d=\sum_{r=1}^d e_r\otimes e_r\otimes e_r`$ with
$`d=2^m`$. The unitaries preserve the cosine and can be absorbed into
the local arrays of X.

**Tensor proof.** Use *Arithmetic tensor geometry*,
[Euclidean flats](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1281),
[Correlation with shared labels](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2376-L2391)
and [planar functional and sum rules](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L307)
as manuscript inputs. Use the complex field and a **unit equilateral
auxiliary triangle**, not a triangle of events in spacetime. Half its
perimeter is $`3/2`$. For the supremum of the logarithmic functionals,
with X now in the rotated basis, these give

```math
 \frac32\log_2(d\gamma^2)\le\mathcal P_2(X)
     \le R+\frac32\log_2 L.
```

The first inequality is the correlation theorem for one shared label
(the zero-cosine case of (F4) is immediate). For the second, each term is
a local linear image of three unit-length wires; the sum is a local image
of a direct sum. This proves (F4). A single bipartition need not detect
this obstruction: the most expensive term for one cut can be cheap for
another. We use the **correlation** result, not an assumption of modular
noise on spacetime observations.

**Not just a special sign.** For any $`z\ne0,1`$, exact reproduction of
$`z^b`$ has the same lower bound using m triples of a suitable layer. If
$`z^8\ne1`$, use layer 3. If $`z^8=1`$, use layer 1. Removing nonzero local
factors leaves the all-ones table with its 000 entry changed to $`z^8`$ or
$`z^9=z`$, respectively. This is the sum of two nonzero multiples of the
tensor cubes of $`(1,1)`$ and $`(1,0)`$. Separate *invertible* maps give
$`D_2`$, hence the bound at cosine one. These maps need not be unitary:
we make **no** uniform approximation claim for arbitrary phases, in
particular when the phase per unit bracket tends to zero with density.

**Sharp leading rate.** For the three specified kinds of tables, invert the
local maps after extracting $`D_d`$ from three pair indices. Recall the
[progression-free triangle construction](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L889-L903).
Take a three-term-progression-free set of steps in 1 through n of size
$`n^{1-o(1)}`$ (Behrend). Keep triples of wire values
$`(r,r+s,r+2s)`$ with such s and $`1\le r\le n`$. Each column sees a pair
of values and keeps exactly the pairs occurring in those triples. A triangle
surviving all tests has successive differences in the set and their average
in it, so both differences coincide. Each retained pair identifies its
unique triple. Map those pairs to the triple's common label and unwanted
pairs to zero, trimming to d labels. Taking $`n=2^{m/2+o(m)}`$ sufficiently
large, three dimensions at most $`3n`$ suffice. This is an algebraic
construction, not a distributed sampling algorithm with independent coins.

## 4. Why ordinary four-dimensional orders contain many such choices

For N independent uniform volume samples in a fixed flat diamond, with
probability tending to one, there are constants $`0<c<C_0`$ independent
of N such that

```math
 cN^{3/4}\le M(C)\le C_0 N^{3/4}. \qquad\text{(F5)}
```

The proof uses coordinates only to exhibit witnesses and bound all
antichains. The maximum itself uses just the order. Work first with a
Poisson process of mean N and use units of $`\rho^{-1/4}`$ so intensity is
one. The diamond now has linear size proportional to $`N^{1/4}`$.

**Upper bound.** All options form an antichain. Its time values are
1-Lipschitz in spatial location. Extend them to the spatial bounding cube
by the minimum of the cones $`t_i+|x-x_i|`$ (the empty case is trivial).
Use a connected cubical grid of unit mesh with $`K=O(N^{3/4})`$ cells.
Round down the heights at cell centers. Across neighboring centers they
differ by at most one. Following a spanning tree gives at most
$`O(N^{1/4})3^K`$ height lists. Each list covers its antichain by slabs of
bounded thickness, total volume at most a constant times K. A Poisson upper
tail at a sufficiently large multiple of K beats this union bound with
exponentially small failure probability in K.

**Lower bound.** Take J below time zero. Pack disjoint fixed boxes along a
central part of that slice, in number proportional to $`N^{3/4}`$. Here is
one sufficient event inside a box; its probability can be tiny but is a
positive constant. Use local spatial origin at the box center, box times
−5 to 1, spatial radius 6, and spacing greater than 12. Prescribe small
open balls for the following points and no other points in the box:

- A root near time −1 at the origin. Three unrelated options near time
  0.05, at distinct spatial positions within radius 0.05.
- For layer h place h other events near time −0.2 at radius 0.5. They
  follow the root but precede none of the options. They may be mutually
  unrelated.
- At time −1, radius 2, place four guards near each direction of a fixed
  finite net such that every direction has dot product at least 0.95 with
  a net direction. These events do not see the options or follow the root.

Every predecessor of an option at nonnegative time would be in the box,
so the options are minimal outside J. Every predecessor at time at least
−5 is also inside. All successors of the root below time zero are inside.
For an earlier predecessor at time $`-u`$, $`u\ge5`$, its spatial radius r
is at most $`u+0.2`$. Its squared distance to a nearest-direction guard at
the nominal position is at most $`r^2+4-3.8r`$. Checking the endpoints
0 and $`u+0.2`$ of the convex quadratic gives at most $`(u-1.1)^2`$.
Thus **all four** nearby guards follow it with room to spare, so it is
inactive. These strict margins permit the small balls and exclude any
active cross-box interference. Each success is a clean triple.

Assign a quarter of the boxes to each layer. Independence and a binomial
lower tail give the claimed simultaneous packing with exponentially small
failure probability in $`N^{3/4}`$. Conditioning on exactly N events costs
only a factor of order $`\sqrt N`$ in the failure bounds. This proves (F5)
for the fixed-count model as well. It does **not** say a random new point
chooses its predecessors uniformly from the resulting Boolean cube.

## 5. Search without planting any motifs

[Code](../causal_forks.py) and [tests](../test_causal_forks.py):

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python causal_forks.py --trials 12
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest -v test_causal_forks
```

Sample whole diamonds, not the boxes of the proof. Suggest the waist cut
and use exact order comparisons and a greedy packing, **not** an optimizer.
For memory efficiency sweep away from the cut. Discard a past point with
at least four successors already retained: any earlier predecessor also
has those four by transitivity. On the other side retain just the minimal
elements. The small-order tests compare with the full incidence matrix
and check joint changes by recounting the entire action.

| Events | Layer totals 0, 1, 2, 3 over 12 orders | All layers per order: min / mean / max |
| ---: | --- | --- |
| 512 | 27, 16, 17, 10 | 4 / 5.83 / 7 |
| 2,048 | 58, 54, 36, 24 | 12 / 14.33 / 17 |
| 8,192 | 163, 135, 91, 70 | 33 / 38.25 / 45 |
| 32,768 | 362, 319, 294, 207 | 90 / 98.50 / 109 |

These are lower witnesses for individual layer counts, not a fit to the
asymptotic exponent or observations of nature. The original action assigns
a number to each continuation. Turning that number into probabilities or
quantum amplitudes, and restricting to physically realizable updates, are
additional problems.
