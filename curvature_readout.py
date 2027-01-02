"""Order-only massless wave readings; see notes/curvature-readout.md."""

import argparse

import numpy as np

from order_response import couplings, measure, sample_operator


def readings(skew, depth=80):
    """Second moment and two fractional detunings of fixed spectral bands."""
    edges = couplings(skew, depth)
    x, w = measure(edges)
    if not len(edges):
        return np.array([0., np.nan, np.nan])
    bands = np.digitize(abs(x), [7/24, 5/12, 3/4])
    total = np.bincount(bands, weights=w, minlength=4)[3:0:-1]
    first = np.bincount(bands, weights=w*abs(x), minlength=4)[3:0:-1]
    centers = np.divide(first, total, out=np.full(3, np.nan), where=total > 1e-12)
    return np.r_[edges[0]**2, np.array([2., 3.])*centers[1:]/centers[0]-1]


def sample(n, group, trial):
    """Group -1 is flat calibration; groups 0,4,6,8 are separate tests."""
    if group not in (-1, 0, 4, 6, 8) or type(trial) is not int or trial < 0:
        raise ValueError('use a specified group and a nonnegative trial index')
    return readings(sample_operator(n, [20270120, n, group+1, trial], max(0, group)/10))


def estimate_moment(moment, reference):
    """First-order kappa estimate relative to a same-count flat mean."""
    if not np.isfinite(reference) or reference <= 0:
        raise ValueError('positive finite flat second moment required')
    return 6*(np.asarray(moment)/reference-1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=1)
    parser.add_argument('--size', type=int, choices=[2048, 8192], default=2048)
    args = parser.parse_args()
    if args.trials < 1:
        parser.error('use at least one trial')
    print('size group trial m2 detuning2 detuning3')
    for g in [-1, 0, 4, 6, 8]:
        for i in range(args.trials):
            print(args.size, g, i, *sample(args.size, g, i), flush=True)
