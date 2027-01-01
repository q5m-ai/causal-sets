"""Find independent switches invisible to finite-layer birth scores.

See notes/growth-switches.md. The greedy packing is a lower witness, not
an invariant maximum. Its endpoint identifiers certify unlabelled changes
when BOTH columns of each selected square are exchanged.
"""

import argparse
from collections import Counter
from math import comb

import numpy as np

from causal_forks import _before, _diamond


def _identified(order, degrees):
    # Strictly more successors than predecessors, nonminimal. This group
    # is invariant under full square flips; its incoming rows never change.
    mask = (degrees[:, 0] > 0) & (degrees[:, 0] < degrees[:, 1])
    keys = np.column_stack((degrees[mask], order[:, mask].T @ degrees))
    _, inv, counts = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    mask[mask] = counts[inv] == 1
    return mask


def _safe(order, rows, cols, k):
    # Only count witnesses OUTSIDE both endpoint pools: the comparisons
    # to these witnesses survive any simultaneous collection of toggles.
    guard = ~(rows | cols)
    a, b = np.flatnonzero(rows), np.flatnonzero(cols)
    first, last = order[:, a].any(axis=1), order[b].any(axis=0)
    # Floating matrix products count small integer incidences exactly.
    safe = order[a].astype(float) @ order[:, b] == 0
    short = order[np.ix_(first, guard)].astype(float) @ order[np.ix_(guard, b)] <= k
    safe &= order[np.ix_(first, a)].T.astype(float) @ short == 0
    short = order[np.ix_(a, guard)].astype(float) @ order[np.ix_(guard, last)] <= k
    safe &= short.astype(float) @ order[np.ix_(b, last)].T == 0
    return a, b, safe


def _pack(rows, cols, on, off):
    def bits(mask):
        return [int.from_bytes(r, 'little') for r in np.packbits(mask, axis=1, bitorder='little')]

    yes, no = bits(on), bits(off)
    for i, x in enumerate(rows):
        for j in range(i):
            u, v = yes[i] & no[j], no[i] & yes[j]
            while u and v:
                y, z = u & -u, v & -v
                yield (int(x), int(rows[j]), int(cols[y.bit_length()-1]), int(cols[z.bit_length()-1]))
                yes[i] ^= y
                no[j] ^= y
                no[i] ^= z
                yes[j] ^= z
                u ^= y
                v ^= z


def switches(order, early, late, k=3):
    """Edge-disjoint (x, w, y, z) with links xy, wz and absences xz, wy.

    early and late are disjoint Boolean pools; no late event precedes an
    early one. Restrict further to intrinsically identifiable endpoints.
    No coordinates enter this test. k is the last protected interval size.
    """
    order, early, late = map(np.asarray, (order, early, late))
    if (order.dtype != bool or order.ndim != 2 or order.shape[0] != order.shape[1]
            or order.diagonal().any() or type(k) is not int or k < 0):
        raise ValueError('expected a strict Boolean order and a nonnegative integer cutoff')
    if (any(m.dtype != bool or m.shape != (len(order),) for m in (early, late))
            or (early & late).any() or order[np.ix_(late, early)].any()):
        raise ValueError('expected disjoint Boolean pools with no backward relations')
    for start in range(0, len(order), 256):
        block = order[start:start+256]
        if ((block.astype(float) @ order > 0) & ~block).any():
            raise ValueError('expected all transitive relations')
    degrees = np.column_stack((order.sum(axis=0), order.sum(axis=1)))
    rows = early & _identified(order, degrees)
    cols = late & _identified(order.T, degrees[:, ::-1])
    a, b, safe = _safe(order, rows, cols, k)
    on = safe & order[np.ix_(a, b)]
    return tuple(_pack(a, b, on, safe & ~on))


def placement_loss(squares):
    """Whole bits lost to necessary affine signs with the old positions fixed.

    Input: a packing returned by switches, with future placements later
    than all candidate rows. Every full-swap bit occurs in two columns.
    """
    counts = Counter(y for _, _, i, j in squares for y in (i, j))
    product = 1
    for k in counts.values():
        product *= sum(comb(k, i) for i in range(5))
    # At most sqrt(product) possible strings. Round up its base-2 log.
    return counts.total()//2 - ((product-1).bit_length()+1)//2


def flat_switches(n, trial):
    """Greedy search in an ordinary fixed-count 3+1D sample."""
    if type(n) is not int or n < 1 or type(trial) is not int or trial < 0:
        raise ValueError('positive integer size and nonnegative integer trial required')
    points = _diamond(n, [20270115, n, trial])
    return switches(_before(points, points), points[:, 0] < -.16, points[:, 0] > .16)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=1, help='trials per size (note: 12)')
    args = parser.parse_args()
    if args.trials < 1:
        parser.error('use at least one trial')
    print('N (squares, fixed-past placement loss in bits)')
    for size in (512, 1024, 2048, 4096):
        trials = (flat_switches(size, i) for i in range(args.trials))
        print(size, [(len(s), placement_loss(s)) for s in trials], flush=True)
