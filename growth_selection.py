"""Order-growth checks for notes/growth-selection.md. No continuum dynamics assumed."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product

import numpy as np

from causal_forks import _before, _ideal, birth_bracket
from diamond_gluing import _strict_order
from future_records import two_places


def _required(order):
    """An undirected seed must contain links, avoid incomparable pairs."""
    order = _strict_order(order)
    links = order & ~(order @ order)
    return links | links.T, ~(order | order.T | np.eye(len(order), dtype=bool))


def fair_mass(order):
    """Mass per natural labelling with independent fair pair seeds."""
    links, absent = _required(order)
    return Fraction(1, 1 << (int(links.sum() + absent.sum()) // 2))


def endpoint_mass(order):
    """Exact zero-score endpoint-only mass per natural labelling, small orders.

    The remaining vertex of largest absolute normal sets every remaining
    incident seed to its own sign. Average over the vertex and sign. Remove
    constraints, NOT the vertex from the order followed by recomputing links.
    """
    links, absent = _required(order)

    @lru_cache(maxsize=None)
    def mass(vertices):
        if len(vertices) < 2:
            return Fraction(1)
        total = Fraction(0)
        for v in vertices:
            rest = tuple(i for i in vertices if i != v)
            allowed = int(not links[v, rest].any()) + int(not absent[v, rest].any())
            if allowed:
                total += allowed * mass(rest)
        return total / (2*len(vertices))

    return mass(tuple(range(len(links))))


def next_event(order, past, mass=endpoint_mass):
    """Conditional probability of a specified ideal, not its orbit sum."""
    order = _strict_order(order)
    past = _ideal(order, past)
    before = mass(order)
    if not before:
        raise ValueError('cannot condition on a null order')
    extended = np.pad(order, ((0, 1), (0, 1)))
    extended[:-1, -1] = past
    return mass(extended) / before


def sign_response(order):
    """Forced links, forced absences, signed adjacent-pair count (G4)."""
    links, absent = _required(order)
    a, b = links.sum(axis=0), absent.sum(axis=0)
    return int(a.sum())//2, int(b.sum())//2, int(((a-b)**2-a-b).sum())//2


def birth_normalizer(order):
    """Laurent coefficients for the naive BDG update; enumerate small ideals."""
    order = _strict_order(order)
    coeff = {}
    for mask in product((False, True), repeat=len(order)):
        keep = np.array(mask, dtype=bool)
        if order[np.ix_(~keep, keep)].any():
            continue
        b = birth_bracket(order, keep)
        coeff[b] = coeff.get(b, 0) + 1
    return coeff


def fork_counts(a, trials, seed, batch=65536):
    """Zero-score four-event Monte Carlo: two adjacent vs two disjoint seeds.

    Pool isomorphic seed masks for precision. There are 12 adjacent masks
    and 3 disjoint ones, so divide the count ratio by four for specified odds.
    """
    if (not 0 <= a <= .5 or type(trials) is not int or trials <= 0
            or type(batch) is not int or batch <= 0):
        raise ValueError('require correlation in [0, 1/2] and positive counts')
    rng = np.random.default_rng(seed)
    i, j = np.array(list(combinations(range(4), 2))).T
    adjacent = disjoint = 0
    for start in range(0, trials, batch):
        z = rng.normal(size=(min(batch, trials-start), 10))
        edges = np.sqrt(a)*(z[:, i]+z[:, j]) + np.sqrt(1-2*a)*z[:, 4:] > 0
        two = edges[edges.sum(axis=1) == 2]
        # In lexicographic order the three pairs of opposite edges are
        # at complementary indices (0,5), (1,4), (2,3).
        matched = int((two[:, :3] & two[:, :2:-1]).sum())
        disjoint += matched
        adjacent += len(two) - matched
    return adjacent, disjoint


if __name__ == '__main__':
    parent = np.zeros((3, 3), dtype=bool)
    parent[0, 1] = True
    for law in (fair_mass, endpoint_mass):
        print(law.__name__, 'specified fork, matching:',
              *(str(next_event(parent, np.arange(3) == i, law)) for i in (0, 2)))
    print('adjacent correlation, adjacent, disjoint, specified odds')
    for j, correlation in enumerate((0., 1/4, 1/3, 1/2)):
        u, v = fork_counts(correlation, 2**20, [20270114, j])
        print(correlation, u, v, u/(4*v) if v else 'no matches')
    old, _, choices = two_places()
    for y in choices:
        points = np.vstack((old, y))
        print('128 + 1:', sign_response(_before(points, points)))
