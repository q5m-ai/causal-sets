"""Can two unlabelled reports about the same future coexist?

A positive matching deficit proves impossibility by transitivity alone;
zero is inconclusive. See notes/future-records.md. Coordinates generate
examples, never enter the matching test.
"""

import argparse

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from causal_forks import _before, _diamond


def _fixed(order):
    """These vertices are fixed by every automorphism of this part alone."""
    degrees = np.column_stack((order.sum(axis=0), order.sum(axis=1)))
    keys = np.column_stack((degrees, order @ degrees, order.T @ degrees))
    _, inverse, counts = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    return counts[inverse] == 1


def _forces_missing(before, first, second):
    # first[x,u] is false, x precedes z, and second[z,v] is true:
    # columns u and v cannot describe the same new event. Floating-point
    # matrix products count small integers exactly, then test positivity.
    missing = (~first.T).astype(float) @ before > 0
    return missing.astype(float) @ second > 0


def matching_deficit(past, first, second):
    """Lower bound on how many new events cannot be paired across two reports.

    Rows of the strict past order are the first block followed by the second.
    Reports are Boolean old-by-new incidences, presented in their block's row
    order, up to independent block automorphisms and column permutations.
    Each report must already have past ideals for columns within its block.
    """
    past, first, second = map(np.asarray, (past, first, second))
    if (any(a.ndim != 2 or a.dtype != bool for a in (past, first, second))
            or first.shape[1] != second.shape[1]
            or past.shape != (len(first)+len(second),)*2):
        raise ValueError('expected a square past and two compatible Boolean report shapes')
    if past.diagonal().any() or np.any((past.astype(float) @ past > 0) & ~past):
        raise ValueError('expected a strict order, including transitive relations')
    split = len(first)
    a, b = past[:split, :split], past[split:, split:]
    if any(np.any((p.astype(float) @ r > 0) & ~r) for p, r in ((a, first), (b, second))):
        raise ValueError('report columns must be ideals of their respective parts')
    i, j = _fixed(a), _fixed(b)
    x, y = first[i], second[j]
    clash = _forces_missing(past[:split, split:][np.ix_(i, j)], x, y)
    clash |= _forces_missing(past[split:, :split][np.ix_(j, i)], y, x).T
    matching = maximum_bipartite_matching(csr_matrix(~clash), perm_type='column')
    return int(np.count_nonzero(matching < 0))


def _compare(old, parts, u, v, i, j):
    a, b = old[parts == i], old[parts == j]
    both = np.vstack((a, b))
    return matching_deficit(_before(both, both), _before(a, u), _before(b, v))


def flat_trial(n, trial):
    """Waist cut; compare two draws with identical old positions and new count."""
    if type(n) is not int or n < 1 or type(trial) is not int or trial < 0:
        raise ValueError('positive integer size and nonnegative integer trial required')
    points = _diamond(n, [20270104, n, trial])
    old, fresh = points[points[:, 0] < 0], points[points[:, 0] >= 0]
    other = _diamond(len(fresh), [20270105, n, trial])
    other[:, 0] = np.abs(other[:, 0])
    parts = np.random.default_rng([20270106, n, trial]).integers(3, size=len(old))
    return len(fresh), _compare(old, parts, fresh, other, 0, 1)


def two_places():
    """A searched example, NOT a holdout. Two placements of one new event."""
    old = _diamond(128, [20270107, 128, 1])
    old[:, 0] = -np.abs(old[:, 0])
    options = _diamond(5000, [20270108, 128, 1])[[1273, 2573]]
    options[:, 0] = np.abs(options[:, 0])
    parts = np.random.default_rng([20270109, 128, 1]).integers(3, size=len(old))
    return old, parts, options


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=1, help='trials per size (note: 12)')
    args = parser.parse_args()
    if args.trials < 1:
        parser.error('use at least one trial')
    p, groups, choices = two_places()
    print('One-event example: clashes, first placement by second placement')
    for u in range(3):
        print(['-' if u == v else _compare(p, groups, choices[:1], choices[1:], u, v)
               for v in range(3)])
    print('N     (number of new events, unmatched lower bound), independent futures')
    for size in (128, 512, 2048, 4096):
        print(size, [flat_trial(size, r) for r in range(args.trials)], flush=True)
