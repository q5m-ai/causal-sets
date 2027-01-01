"""One-event BDG growth tests on strict orders. See notes/causal-forks.md.

The search returns witnesses, not the maximum over order ideals. Coordinates
only generate the order and suggest a cut in the flat-diamond diagnostic.
"""

import argparse
import math
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from scipy.spatial.distance import cdist

from diamond_gluing import _strict_order


WEIGHTS = (-1, 9, -16, 8)


def _ideal(order, mask):
    mask = np.asarray(mask)
    if (mask.dtype != bool or mask.shape != (len(order),)
            or order[np.ix_(~mask, mask)].any()):
        raise ValueError('expected a Boolean mask for a past ideal')
    return mask


def birth_bracket(order, ancestors):
    """Exact change in the 4D integer bracket for one new maximal event."""
    order = _strict_order(order)
    mask = _ideal(order, ancestors)
    layers = order[np.ix_(mask, mask)].sum(axis=1)
    return 1 + sum(WEIGHTS[i] for i in layers if i < len(WEIGHTS))


def interaction(h):
    """Third mixed difference for a common ancestor with h fixed successors."""
    if type(h) is not int or h < 0:
        raise ValueError('expected a nonnegative layer')
    return sum(c * WEIGHTS[h+i] for i, c in enumerate((-1, 3, -3, 1))
               if h+i < len(WEIGHTS))


@dataclass(frozen=True)
class Fork:
    root: int
    layer: int
    options: tuple[int, int, int]


def _triple(choices, parents):
    for a, b, c in combinations(choices, 3):
        if (len(parents[a] & parents[b]) == 1
                and len((parents[a] | parents[b]) & parents[c]) == 1):
            return a, b, c
    return None


def _pack(layers, parents):
    # Use low-degree roots first. Keep at most one fork per root; even a
    # parent seeing only one option must not see another retained fork.
    children = defaultdict(list)
    for child, active in parents.items():
        for root in active:
            children[root].append(child)
    used = set()
    forks = []
    for root in sorted(children, key=lambda x: (len(children[x]), x)):
        if root in used:
            continue
        choices = sorted(v for v in children[root] if parents[v].isdisjoint(used))
        triple = _triple(choices, parents)
        if triple:
            forks.append(Fork(root, layers[root], triple))
            used.update(*(parents[v] for v in triple))
    return tuple(forks)


def _dense_front(order, past):
    order = _strict_order(order)
    past = _ideal(order, past)
    h = order[:, past].sum(axis=1)
    active = past & (h < 4)
    options = np.flatnonzero(~past & ~order[~past].any(axis=0))
    layers = {int(i): int(h[i]) for i in np.flatnonzero(active)}
    parents = {int(c): frozenset(np.flatnonzero(active & order[:, c]).tolist())
               for c in options}
    return layers, parents


def fork_witness(order, past):
    """Disjoint clean triples at one ideal, greedy (ties can use row order)."""
    return _pack(*_dense_front(order, past))


def _diamond(n, seed):
    # Uniform physical volume, tips at t = ±1. Cross sections are 3-balls.
    rng = np.random.default_rng(seed)
    u = 2*rng.random(n)-1
    t = np.sign(u)*(1-np.abs(u)**.25)
    direction = rng.normal(size=(n, 3))
    radius = (1-np.abs(t))*np.cbrt(rng.random(n))
    x = direction * (radius/np.linalg.norm(direction, axis=1))[:, None]
    return np.column_stack((t, x))


def _before(a, b):
    return cdist(a[:, 1:], b[:, 1:]) < b[:, 0]-a[:, 0, None]


def _front(points, side, limit, batch):
    # Process away from the cut. If a nearer neighbor was discarded,
    # transitivity gives at least 'limit' retained neighbors closer still.
    times = side*points[:, 0]
    ids = np.flatnonzero(times > 0) if side < 0 else np.flatnonzero(times >= 0)
    ids = ids[times[ids].argsort()]
    keep = {}
    for start in range(0, len(ids), batch):
        block = ids[start:start+batch]
        others = np.concatenate((np.fromiter(keep, dtype=int), block))
        if side < 0:
            counts = _before(points[block], points[others]).sum(axis=1)
        else:
            counts = _before(points[others], points[block]).sum(axis=0)
        keep.update((int(i), int(k)) for i, k in zip(block, counts) if k < limit)
    return keep


def _sparse_front(points, batch=256):
    layers = _front(points, -1, 4, batch)
    active = np.fromiter(layers, dtype=int)
    options = np.fromiter(_front(points, 1, 1, batch), dtype=int)
    parents = {}
    for start in range(0, len(options), batch):
        block = options[start:start+batch]
        incidence = _before(points[active], points[block])
        for i, row in zip(block, incidence.T):
            parents[int(i)] = frozenset(active[row].tolist())
    return layers, parents


def _sparse_witness(points, batch=256):
    return _pack(*_sparse_front(points, batch))


def flat_counts(n, seed):
    """Witness counts by root layer on one fixed-count 3+1D order."""
    if type(n) is not int or n < 1:
        raise ValueError('expected a positive integer event count')
    forks = _sparse_witness(_diamond(n, seed))
    return tuple(sum(f.layer == i for f in forks) for i in range(4))


def parity_bound(groups, bits, terms=1):
    """ATG upper bound for absolute correlation of a binary sign table."""
    if (type(groups) is not int or groups < 1 or type(terms) is not int or terms < 1
            or not np.isfinite(bits) or bits < 0):
        raise ValueError('positive integer sizes and finite nonnegative bits required')
    return 2**min(0., (math.log2(terms) + 2*bits/3 - groups)/2)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=1,
                        help='number of fixed-count samples per size (paper: 12)')
    args = parser.parse_args()
    if args.trials < 1:
        parser.error('use at least one trial')
    print('Third differences:', [interaction(i) for i in range(4)])
    print('Flat 3+1D; one proposed waist cut, not the intrinsic maximum.')
    print('N       total by layer over all trials     min/mean/max per trial  mean/N^.75')
    for size in (512, 2048, 8192, 32768):
        data = np.array([flat_counts(size, [20270102, size, i]) for i in range(args.trials)])
        counts = data.sum(axis=1)
        print(f'{size:5d}   {str(data.sum(axis=0).tolist()):32}'
              f'{counts.min():3d}/{counts.mean():6.2f}/{counts.max():3d}       '
              f'{counts.mean()/size**.75:.5f}', flush=True)
