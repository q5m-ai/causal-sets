"""Plane-wave continuation and common-choice checks. See notes/vacuum-continuations.md.

The ideal plane wave is not the asymptotically flat collapse solution. A
focus time is a null coordinate value in the given normalization, not an
observer's lifetime. The tensor functions concern probability laws.
"""

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigvalsh

from causal_forks import parity_bound


def _frame(amplitude, slope=0.):
    if not 0 <= amplitude <= 1 or not 0 <= slope <= 1:
        raise ValueError('use amplitude and initial slope in [0,1]')

    def evolve(u, f):
        h = math.exp(-1/u) if u > 0 else 0.
        return f[1], -amplitude*h*f[0]

    sol = solve_ivp(evolve, (0., 12.), (1., slope), events=lambda u, f: f[0],
                    method='DOP853', max_step=.1, rtol=3e-13, atol=1e-14,
                    dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol


def first_focus(amplitude, slope=0.):
    """First zero through u=12; None if not reached. Zero slope uses all the past.

    Positive slope gives a point source at u=-1/slope, not the plane front.
    """
    zeros = _frame(amplitude, slope).t_events[0]
    return float(zeros[0]) if len(zeros) else None


def critical_amplitude(order=256):
    """Independent midpoint Green-kernel estimate of the threshold on u<3."""
    if type(order) is not int or not 4 <= order <= 1024:
        raise ValueError('use 4 through 1024 quadrature nodes')
    step = 3/order
    u = step*(np.arange(order)+.5)
    root = np.exp(-.5/u)
    green = 3-np.maximum.outer(u, u)
    matrix = step * green * root[:, None]*root[None, :]
    largest = eigvalsh(matrix, subset_by_index=(order-1, order-1))[0]
    return float(1/largest)


def shared_overlap(table):
    """Overlap with uniform agreement and cosine after one local rescaling."""
    t = np.asarray(table, dtype=float)
    if (t.ndim != 3 or not len(t) or len(set(t.shape)) != 1
            or not np.all(t >= 0) or not math.isclose(t.sum(), 1., rel_tol=1e-12)):
        raise ValueError('expected a nonempty cubic probability table')
    d = len(t)
    i = np.arange(d)
    mass = t.sum(axis=(1, 2))
    denom = np.sqrt(np.where(mass > 0, mass, 1.))
    scaled = t / denom[:, None, None]
    overlap = np.minimum(t[i, i, i], 1/d).sum()
    cosine = scaled[i, i, i].sum()/(math.sqrt(d)*np.linalg.norm(scaled))
    return float(overlap), float(cosine)


def shared_bound(choices, bits, terms=1):
    """Maximum possible overlap bound for a pair-index probability law."""
    if type(choices) is not int or choices < 1:
        raise ValueError('expected a positive integer number of choices')
    if not math.isfinite(bits) or bits < 0 or type(terms) is not int or terms < 1:
        raise ValueError('expected nonnegative bits and a positive term count')
    return 2**min(0., (math.log2(terms) + 2*bits/3 - math.log2(choices))/3)


if __name__ == '__main__':
    print('Plane-wave control: front focus, point-source focus at u=-1, front at u=3')
    for a in (0., .1, .5, 1.):
        print(a, first_focus(a), first_focus(a, 1.), float(_frame(a).sol(3.)[0]))
    print('Critical amplitude for u<3 from the Green kernel:')
    for n in (64, 128, 256, 512):
        print(n, critical_amplitude(n))
    print('One term, 30 bits: parity correlation for 30 triples, agreement overlap for 2^30 choices')
    print(parity_bound(30, 30), shared_bound(2**30, 30))
