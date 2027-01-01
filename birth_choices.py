"""Tied 4D BDG birth minima, certified distinct without labels.

See notes/tied-births.md. The minima are on explicit subsets of legal
updates, NOT all updates. No minimization law is presumed.
"""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations

import numpy as np

from causal_forks import WEIGHTS, _before, _dense_front, _diamond, _sparse_front, interaction


@dataclass(frozen=True)
class Tie:
    options: tuple[int, int, int]
    # Bit 0 switches the first option, bit 1 the second, bit 2 the third.
    changes: tuple[int, ...]

    @property
    def minima(self):
        k = self.changes.index(min(self.changes))
        return k, 7-k


def _ties(layers, parents):
    """Greedy packing; search triples that have a common active ancestor."""
    w = WEIGHTS + (0, 0)
    first = [w[h+1]-w[h] for h in range(4)]
    second = [w[h+2]-2*w[h+1]+w[h] for h in range(4)]
    third = [interaction(h) for h in range(4)]
    one = {i: sum(first[layers[x]] for x in p)-1 for i, p in parents.items()}

    @lru_cache(maxsize=65536)
    def pair(i, j):
        return one[i]+one[j]+sum(second[layers[x]] for x in parents[i] & parents[j])

    children = defaultdict(list)
    for v, active in parents.items():
        for root in active:
            children[root].append(v)
    used = set()
    result = []
    for root in sorted(children, key=lambda x: (len(children[x]), x)):
        if root in used:
            continue
        local = sorted(v for v in children[root] if parents[v].isdisjoint(used))
        for i, j, k in combinations(local, 3):
            a, b, c = one[i], one[j], one[k]
            ab, ac, bc = pair(i, j), pair(i, k), pair(j, k)
            # A tie must already be visible or involve the empty setting.
            if min(a, b, c, ab, ac, bc) <= 0 and a != bc and b != ac and c != ab:
                continue
            common = parents[i] & parents[j] & parents[k]
            abc = ab+ac+bc-a-b-c + sum(third[layers[x]] for x in common)
            changes = (0, a, b, ab, c, ac, bc, abc)
            low = min(changes)
            if changes.count(low) == 2 and changes[7-changes.index(low)] == low:
                result.append(Tie((i, j, k), changes))
                used.update(parents[i], parents[j], parents[k])
                break
    return tuple(result)


def _independent(ties, degrees):
    """Return a subset certified distinct by the mod-two predecessor histogram."""
    pivots = {}
    chosen = []
    for tie in ties:
        column = 0
        for v in tie.options:
            column ^= 1 << int(degrees[v])
        while column:
            row = column.bit_length()-1
            if row not in pivots:
                pivots[row] = column
                chosen.append(tie)
                break
            column ^= pivots[row]
    return tuple(chosen)


def tied_births(order, past):
    """A witness, not an optimizer. The search can use row order to break ties."""
    ties = _ties(*_dense_front(order, past))
    return _independent(ties, np.asarray(order).sum(axis=0))


def _flat_witness(n, seed):
    if type(n) is not int or n < 1:
        raise ValueError('expected a positive integer event count')
    points = _diamond(n, seed)
    ties = _ties(*_sparse_front(points))
    ids = [i for tie in ties for i in tie.options]
    degrees = {}
    for start in range(0, len(ids), 128):
        block = ids[start:start+128]
        degrees.update(zip(block, _before(points, points[block]).sum(axis=0)))
    return points, len(ties), _independent(ties, degrees)


def flat_ties(n, seed):
    """Return greedy pack size and certified independent size for one diamond."""
    _, packed, ties = _flat_witness(n, seed)
    return packed, len(ties)


def _joint_mode(steps):
    """Largest coefficient of the product of (1 + x^count y^bracket) factors."""
    if len(steps) > 62:
        raise ValueError('at most 62 binary choices for signed 64-bit counts')
    table = np.ones((1, 1), dtype=np.int64)
    for dn, db in steps:
        # Translate the occupied rectangle; negative exponents need no special bins.
        n, b = table.shape
        updated = np.zeros((n+abs(dn), b+abs(db)), dtype=np.int64)
        for i, j in ((max(0, -dn), max(0, -db)), (max(0, dn), max(0, db))):
            updated[i:i+n, j:j+b] += table
        table = updated
    return int(table.max())


def _choice_step(tie, costs):
    # Going from the first minimum to its complement adds or removes each option.
    signs = [1-2*((tie.minima[0] >> j) & 1) for j in range(3)]
    return sum(signs), sum(s*costs[v] for s, v in zip(signs, tie.options))


def flat_classes(n, seed):
    """Largest equal-count, equal-action class in the sparse family of (B4).

    Retain the earlier half, a subset of the options, and a common final tip.
    The last increment is constant. Before it each option contributes its
    own birth cost, computed on its full preceding suborder. At most 62 ties.
    """
    points, _, ties = _flat_witness(n, seed)
    half = points[points[:, 0] < 0]
    costs = {}
    for tie in ties:
        for v in tie.options:
            past = half[_before(half, points[[v]])[:, 0]]
            costs[v] = 1
            for i in range(0, len(past), 128):
                sizes = _before(past[i:i+128], past).sum(axis=1)
                costs[v] += sum(WEIGHTS[k] for k in sizes if k < 4)
    return _joint_mode([_choice_step(t, costs) for t in ties])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=1, help='samples per size (paper: 12)')
    parser.add_argument('--classes', action='store_true',
                        help='also count equal whole actions after retaining only the lower half')
    args = parser.parse_args()
    if args.trials < 1:
        parser.error('use at least one trial')
    print('Restricted action minima, fixed-count flat 3+1D samples. Not a dynamics.')
    print('N      greedy total   certified total   certified ranks per trial')
    for size in (512, 2048, 8192, 32768):
        counts = np.array([flat_ties(size, [20270103, size, i]) for i in range(args.trials)])
        total, certified = counts.sum(axis=0)
        print(f'{size:5d}    {total:5d}          {certified:5d}         {counts[:, 1].tolist()}',
              flush=True)
        if args.classes:
            print('  Largest classes:',
                  [flat_classes(size, [20270103, size, i]) for i in range(args.trials)], flush=True)
