"""First three nonempty layers of the uncut arithmetic mean; notes/uncut-cost.md."""

import argparse
from math import pi, sqrt

import numpy as np

from arithmetic_history import order_signal, prime_terms
from causal_forks import _before, _diamond


# At most three interior events: size and number of comparisons determine
# the isomorphism class up to reversal. Index rows by size, then comparisons.
SIZES = np.array([1, 2, 2, 3, 3, 3, 3])
PROBABILITIES = np.array([1., .9, .1, 265/350, 66/350, 18/350, 1/350])


def costs(grid=256):
    """Evaluate the seven source energies once, by the prime formula."""
    out = []
    for size in range(1, 4):
        relation = np.zeros((size, size), dtype=bool)
        for step in [None, *zip(*np.triu_indices(size, 1))]:
            if step is not None:
                relation[step] = True
            out.append(prime_terms(order_signal(relation), grid).sum())
    return np.asarray(out)


def small_intervals(order):
    """Count the seven kinds; order[i,j] indicates that i precedes j."""
    order = np.asarray(order)
    if (order.dtype != bool or order.ndim != 2 or order.shape[0] != order.shape[1]
            or len(order) < 2 or order.diagonal().any()):
        raise ValueError('need a strict Boolean order of size at least two')

    def bits(rows):
        return [int.from_bytes(row, 'little') for row in np.packbits(rows, axis=1, bitorder='little')]

    future, past = bits(order), bits(order.T)
    counts = np.zeros(7, dtype=np.int64)
    for i, row in enumerate(order):
        for j in np.flatnonzero(row):
            if past[i] & ~past[j]:
                raise ValueError('expected transitive closure')
            inside = future[i] & past[j]
            size = inside.bit_count()
            if 1 <= size <= 3:
                edges = 0
                rest = inside
                while rest:
                    k = rest.bit_length()-1
                    edges += (past[k] & inside).bit_count()
                    rest ^= 1 << k
                counts[(0, 0, 1, 3)[size]+edges] += 1
    return counts


def limiting_terms(energy):
    """Flat coefficients of sqrt(N), grouped by interior count j = 1, 2, 3."""
    beta = sqrt(pi)*np.array([1/4, 3/16, 5/32])
    sums = np.bincount(SIZES, weights=PROBABILITIES*energy)[1:]
    return beta*sums/np.arange(1, 4)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=1)
    args = parser.parse_args()
    if args.trials < 1:
        parser.error('use at least one trial')
    energy = costs()
    print('energies', *energy)
    print('limiting terms', *limiting_terms(energy))
    print('N trial singleton two_0 two_1 three_0 three_1 three_2 three_3 cost scaled')
    for n in [256, 512, 1024, 2048, 4096]:
        for i in range(args.trials):
            points = _diamond(n, [20270123, n, i])
            counts = small_intervals(_before(points, points))
            value = counts @ (energy/SIZES)/(n-1)
            print(n, i, *counts, value, value/sqrt(n), flush=True)
