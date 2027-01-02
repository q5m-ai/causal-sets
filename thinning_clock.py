"""A local scale from the first three interval counts. See notes/thinning-clock.md."""

import argparse

import numpy as np

from causal_forks import _before, _diamond


def _classes(order):
    order = np.asarray(order)
    if (order.dtype != bool or order.ndim != 2 or not len(order)
            or len(order) != order.shape[1] or order.diagonal().any()):
        raise ValueError('require a nonempty strict Boolean order')

    def bits(rows):
        return [int.from_bytes(row, 'little') for row in np.packbits(rows, axis=1, bitorder='little')]

    past, future = bits(order.T), bits(order)
    classes = {}
    for i, pair in enumerate(zip(past, future)):
        classes.setdefault(pair, []).append(i)
    return order, past, future, np.array([ids[0] for ids in classes.values()]), [len(ids) for ids in classes.values()]


def census(order):
    """L, N1, N2 of a transitive strict order, and sizes of equal past/future classes."""
    order, past, future, reps, sizes = _classes(order)
    # Compress for speed only. Count *all* original endpoint choices and
    # leave interior bits at full multiplicity, even for accidental twins.
    totals = [0, 0, 0]
    for i, x in enumerate(reps):
        for j in np.flatnonzero(order[x, reps]):
            y = reps[j]
            if past[x] & ~past[y]:
                raise ValueError('expected transitive closure')
            m = (future[x] & past[y]).bit_count()
            if m < 3:
                totals[m] += sizes[i]*sizes[j]
    return tuple(totals), np.array(sizes)


def layer_law(counts):
    """Asymptotic inversion, not projected back onto the probability simplex."""
    values = np.asarray(counts, dtype=float)
    if values.shape != (3,) or not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError('require three nonnegative finite counts')
    links, one, two = values
    if not links:
        return np.full(3, np.nan)
    p = 2*one/links
    q = 2*two/links-.75*p*p
    return np.array([p, q, 1-p-q])


def ratio(sizes, weights=None):
    """Invariant from three falling factorial moments; NaN for an unresolved clock."""
    k = np.asarray(sizes, dtype=float)
    if k.ndim != 1 or np.any(~np.isfinite(k) | (k < 1) | (k != np.floor(k))):
        raise ValueError('expected positive integer class sizes')
    w = np.ones_like(k) if weights is None else np.asarray(weights, dtype=float)
    if w.shape != k.shape:
        raise ValueError('use one weight per size')
    if not np.isfinite(w).all() or np.any(w < 0):
        return np.nan
    f = k*w
    g = f*(k-1)
    h = g*(k-2)
    return f.sum()*h.sum()/g.sum()**2 if h.sum() else np.nan


def readings(order):
    """Exponentiated clock: asymptotic layer estimate and independent twin diagnostic."""
    counts, sizes = census(order)
    return ratio([1, 2, 3], layer_law(counts)), ratio(sizes)


def draw(order, a, seed):
    """Simulate clusters and a nested half sample. Return only unnamed Boolean orders."""
    rng = np.random.default_rng(seed)
    a = np.broadcast_to(np.asarray(a, dtype=float), (len(order),))
    if not np.isfinite(a).all() or np.any((a < 0) | (a > .5)):
        raise ValueError('need singleton probabilities in [0,1/2]')
    u = rng.random(len(order))
    ids = np.repeat(np.arange(len(order)), 2+(u < a).astype(int)-(u >= 1-a))
    rng.shuffle(ids)
    full = order[np.ix_(ids, ids)]
    half = rng.random(len(ids)) < .5
    return full, full[np.ix_(half, half)]


def trials(n, repeats):
    """Same sites for all three controls; no positions or cluster IDs in the readings."""
    if type(n) is not int or n < 32 or type(repeats) is not int or repeats < 1:
        raise ValueError('require at least 32 sites and a positive trial count')
    rows = []
    for trial in range(repeats):
        seed = [20270125, n, trial]
        xyz = _diamond(n, seed)
        sites = _before(xyz, xyz)
        row = [readings(sites)]
        for k, a in enumerate([.1, .4]):
            row.extend(readings(c) for c in draw(sites, a, [*seed, k]))
        rows.append(row)
    return np.array(rows)


def split_reading(order):
    """Bounded-class clock on the early/late halves of an input causal order."""
    _, past, future, reps, sizes = _classes(order)
    balance = np.array([past[i].bit_count()-future[i].bit_count() for i in reps])
    k = np.array(sizes)
    return np.array([ratio(k[(k <= 3) & side]) for side in (balance < 0, balance > 0)])


def gradient_trials(n, repeats):
    """Separate seeds after the homogeneous pilot; signs used only to score the test."""
    if type(n) is not int or n < 32 or type(repeats) is not int or repeats < 1:
        raise ValueError('require at least 32 sites and a positive trial count')
    rows = []
    for trial in range(repeats):
        seed = [20270126, n, trial]
        xyz = _diamond(n, seed)
        sign = (-1)**trial
        orders = draw(_before(xyz, xyz), .25+sign*.2*xyz[:, 0], [*seed, 1])
        rows.append([split_reading(c)[::sign] for c in orders])
    return np.array(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=8)
    parser.add_argument('--gradient', action='store_true')
    args = parser.parse_args()
    if args.gradient:
        print('truth', *[3*a/(1+a)**2 for a in [.21, .29]])
        for n in [2048, 8192]:
            results = gradient_trials(n, args.trials)
            for name, group in zip(['full', 'half'], results.transpose(1, 0, 2)):
                print(n, name, 'mean', *group.mean(axis=0), 'correct',
                      int((group[:, 1] > group[:, 0]).sum()), flush=True)
        raise SystemExit
    print('truth', *[3*a/(1+a)**2 for a in [.1, .4]])
    print('sites group layers/resolved twins/resolved')
    for n in [512, 2048]:
        results = trials(n, args.trials)
        for name, group in zip(['iid', 'low', 'low-half', 'high', 'high-half'], results.transpose(1, 2, 0)):
            print(n, name, end='')
            for values in group:
                valid = values[np.isfinite(values)]
                print(f' {np.mean(valid) if len(valid) else np.nan:.6f}/{len(valid)}', end='')
            print(flush=True)
        for key, i in [('full', 1), ('half', 2)]:
            print(n, key, 'correct direction', *(results[:, i+2] > results[:, i]).sum(axis=0))
