"""Before versus after one uniform witness. See notes/exposure-price.md and notes/same-history.md."""

import argparse
from math import hypot, log, pi, sqrt
from typing import NamedTuple

import numpy as np
from scipy.special import roots_legendre

from arithmetic_history import packet
from causal_forks import _before, _diamond
from propagation_tail import displacement_density, interval_signals


def price(ricci, floor, depth=96):
    """Truncated tangent J(floor), per unit packet norm. Floor on sqrt(volume fraction)."""
    if not 1e-40 <= floor <= 1 or type(depth) is not int or not 8 <= depth <= 256:
        raise ValueError('use floor in [1e-40,1] and depth from 8 to 256')
    x, w = roots_legendre(depth)
    scale = -2*log(floor)
    y = scale*(1+x)
    return scale*(w @ (np.exp(y/4)*displacement_density(ricci, y, depth)))


def scaled_bounds(ricci, exposures, depth=96):
    """Zero-beat minimax RMS times sqrt(M), lower and upper from scalar designs."""
    if type(exposures) is not int or not 100 <= exposures <= 10**64:
        raise ValueError('use an integer exposure count between 100 and 10^64')
    root = sqrt(exposures)
    floor = log(exposures)/root
    lower = price(ricci, floor, depth)/(1+pi/(root*floor))
    # The omitted mass times root: integrate g_N(x/root) on [0,1].
    x, w = roots_legendre(depth)
    s = (1+x)/(2*root)
    bias = 2*w @ (displacement_density(ricci, -4*np.log(s), depth)/s)
    return lower, hypot(price(ricci, 1/root, depth), bias)


class Exposure(NamedTuple):
    advance: float  # J: large-exposure constant with interval selected first
    load: np.ndarray  # W at each event, using absolute entries
    field: np.ndarray  # vector response per revealed event for a common probe
    blind_square: float  # second moment without optimizing the interval sampling


def incidence(order, gap=0., grid=128):
    """One complex beat on an order, including every nonempty strict interior."""
    if not np.isfinite(gap) or abs(gap) > 26 or type(grid) is not int or not 32 <= grid <= 8192:
        raise ValueError('use absolute gap through 26 and 32 to 8192 samples per unit log scale')
    order = np.asarray(order)
    if order.ndim != 2:
        raise ValueError('need a square Boolean order')
    n = len(order)
    load = np.zeros(n)
    field = np.zeros(n, complex)
    advance = blind = 0.
    for inside, lag, f in interval_signals(order):
        u = len(inside)/n
        z = (np.exp(1j*gap*lag)*packet(f, [gap], grid)[0])**2
        advance += abs(z)/sqrt(u)
        blind += abs(z)**2/u
        load[inside] += abs(z)/u
        field[inside] += z/u
    pairs = n*(n-1)
    return Exposure(advance/pairs, load/pairs, field/pairs, blind/pairs)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=0, help='also compute full zero-gap incidence on flat orders')
    args = parser.parse_args()
    if args.trials < 0:
        parser.error('use a nonnegative number of trials')
    conformal = np.diag([-6., 2., 2., 2.])
    einstein = np.diag([-1., 1., 1., 1.])
    print('exposures J_conformal/log(exposures) scaled bounds conformal, Einstein')
    for m in [10**4, 10**8, 10**16, 10**32, 10**64]:
        j = price(conformal, 1/sqrt(m))
        print(m, j/log(m), *scaled_bounds(conformal, m), *scaled_bounds(einstein, m))
    if args.trials:
        print('size trial advance load_RMS load_mean blind_RMS')
        for n in [128, 256, 512, 1024]:
            for i in range(args.trials):
                x = _diamond(n, [20270124, n, i])
                trial = incidence(_before(x, x))
                print(n, i, trial.advance, np.linalg.norm(trial.load)/sqrt(n),
                      trial.load.mean(), sqrt(trial.blind_square), flush=True)
