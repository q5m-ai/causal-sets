"""Radar echo, tidal field and tensor-price checks for notes/echo-spectrum.md.

Two separate routes: null geodesics in a 4D vacuum wave and SVDs for low
modes; analytic small-window responses for the large spectral sums. Neither
simulates the collapse construction or takes a table of zeros as input.
"""

import math

import numpy as np
from scipy.linalg import svdvals
from scipy.special import roots_legendre

from signal_twins import dominant_frequency, doublets, multiplicities, volterra_grid


def thin_echoes(clock, offset_send, h, rng):
    """Keep echoes by clock comparisons and independent thinning.

    Times are in window units. The side probe is displaced by h² in these
    units and carries synchronized labels; its send times may be negative.
    This idealized marked experiment is not a bare unlabelled order.
    """
    ab = np.asarray(clock, dtype=float)
    side = np.asarray(offset_send, dtype=float)
    if (not 0 < h < 1 or ab.ndim != 2 or ab.shape[1] != 2 or side.shape != (len(ab),)
            or not np.all((0 <= ab) & (ab <= 1)) or not np.all(np.isfinite(side))):
        raise ValueError('expected window times and one finite side reading per event')
    delay = ab[:, 1]-ab[:, 0]
    aligned = np.abs(side-ab[:, 0]) >= .5*h*h
    keep = (delay >= h) & aligned & (rng.random(len(ab))*delay**2 <= h*h)
    return ab[keep]


def echo_matrices(intervals):
    """Even and odd echo comparisons for an already selected clock sample.

    Each row gives last send and first return. These are not the causal
    relations between the sampled events. Equal tick readings do not pass
    a strict comparison.
    """
    events = np.asarray(intervals, dtype=float)
    if (events.ndim != 2 or events.shape[1] != 2 or len(events) == 0
            or not np.all(np.isfinite(events)) or np.any(events[:, 0] >= events[:, 1])):
        raise ValueError('expected nonempty send/return pairs in increasing order')
    a, b = events.T
    direct = (a[:, None] > a) & (b[:, None] > b)
    through = a[:, None] > b
    return tuple((direct+sign*through)/(2*len(a)) for sign in (1, -1))


def wave_density(delay, axis='x', angular=8):
    """Inverse-square compensated echo density relative to flat space.

    Constant-profile vacuum patch H = +1, transverse eigenvalues +1,-1.
    Average both 60-degree caps (or the full sky). The azimuth grid uses
    midpoints. No curvature expansion is used in solving the light paths.
    """
    d = np.asarray(delay, dtype=float)
    if (not np.all((0 < d) & (d <= 1)) or not isinstance(angular, int)
            or angular < 3 or axis not in ('x', 'y', 'z', 'sky')):
        raise ValueError('use delays in (0,1], axis x/y/z/sky and angular order >= 3')
    nodes, weights = roots_legendre(angular)
    # A reflected transverse cap gives the same reading. Along z (the wave
    # axis), average the two caps explicitly instead of assuming equality.
    polar = (3+nodes)/4
    if axis == 'z':
        polar = np.r_[polar, -polar]
        weights = np.r_[weights, weights]/2
    if axis == 'sky':
        polar = nodes
    azimuth = (np.arange(4*angular)+.5)*math.pi/(2*angular)
    radius = np.sqrt(1-polar[:, None]**2)
    along = np.broadcast_to(polar[:, None], (len(polar), len(azimuth)))
    first, second = radius*np.cos(azimuth), radius*np.sin(azimuth)
    if axis in ('z', 'sky'):
        x, y, c = first, second, along
    else:
        x, y, c = (along, first, second) if axis == 'x' else (first, along, second)
    c = c.ravel()
    ratios = (np.array([x.ravel(), y.ravel()])/(1+c))**2
    span = d[..., None]/math.sqrt(2)
    ratios = ratios.reshape((2,)+(1,)*d.ndim+(-1,))

    def jacobi(t):
        return np.stack((np.sinh(t), np.sin(t)))

    # Solve the returning null condition, starting with the flat ray.
    end = jacobi(span)
    cut = span*(1+c)/2
    for _ in range(8):
        left, right = jacobi(cut), jacobi(span-cut)
        residual = span - (ratios*left*end/right).sum(axis=0)
        slope = (ratios*(end/right)**2).sum(axis=0)
        step = residual/slope
        if np.max(np.abs(step/span), initial=0) < 4e-15:
            break
        cut += step
    else:
        raise ArithmeticError('light-path solve did not converge')
    derivative = (1+(ratios*(left/right)**2).sum(axis=0))/slope
    density = 8*left.prod(axis=0)*derivative/(span**2*(1+c)**3)
    return density @ np.repeat(weights/(2*len(azimuth)), len(azimuth))


def wave_gains(duration, axis='x', order=24, angular=8):
    """Direct even and odd gain spectra; only use converged leading values."""
    if not 0 < duration <= 1:
        raise ValueError('use a duration in (0,1]')
    u, w, v = volterra_grid(order)
    r, c = np.triu_indices(order, 1)
    density = np.eye(order)  # the compensated ratio at zero delay is one
    density[r, c] = wave_density(duration*(u[c]-u[r]), axis, angular)
    density[c, r] = density[r, c]
    density /= w @ density @ w

    def folded(sign):
        # Orthonormal parity basis on the square, including diagonal nodes
        # only in the even sector. Fold the product before taking the SVD.
        i, j = np.triu_indices(order, 0 if sign == 1 else 1)
        scale = np.sqrt(np.where(i == j, .5, 1.)*density[i, j])
        block = (v[i[:, None], i]*v[j[:, None], j]
                 + sign*v[i[:, None], j]*v[j[:, None], i])
        return svdvals(block*np.outer(scale, scale))

    return folded(1), folded(-1)


def wave_readings(duration, axis='x', order=24, angular=8):
    """Centroid and parity splitting in the first five flat doublet slots."""
    even, odd = wave_gains(duration, axis, order, angular)
    m = multiplicities(13)
    p = np.flatnonzero(m == 2)
    plus = even[np.cumsum((m+1)//2)[p]-1]
    minus = odd[np.cumsum(m//2)[p]-1]
    flat = 4/(math.pi**2*p)
    center = (math.pi**4*p**2/8)*((plus+minus)/(2*flat)-1)/duration**2
    split = (math.pi**4*p**4/256)*((plus-minus)/flat)/duration**2
    return p, center, split


def limiting_readings(limit, tide):
    """Small-window theory using only odd products and cosine moments.

    tide is the signed Weyl reading in the chosen direction. For the unit
    wave, the x, y and z readings are -1/2, +1/2 and 0 respectively.
    """
    if not math.isfinite(tide) or limit < 3:
        raise ValueError('need a finite tide and a cutoff of at least three')
    p, slopes, _ = doublets(multiplicities(limit))
    center = np.full(len(p), -5*tide/32)
    split = center*(math.pi*p)**4*slopes/256
    return p, center, split


def price_areas(scores):
    """Signed areas from sweeping the two collective prices, before scaling.

    The bank has one slot per score. A selected slot allows arbitrary
    mixing; the others require two separate scalar transformations. Use
    the limiting per-copy prices, not a finite tensor optimizer.
    """
    scores = np.asarray(scores, dtype=float)
    if scores.ndim != 1 or not len(scores) or not np.all(np.isfinite(scores)):
        raise ValueError('need a nonempty vector of finite scores')

    def sweep(active):
        widths = np.diff(np.r_[0., np.sort(active)])
        u = np.arange(len(active), 0, -1)/len(scores)
        exact = np.log1p(u)/math.log(2)
        average = np.log1p(3*u)/math.log(2) - 4*u/(1+3*u)
        return np.array([np.sum(widths*exact), np.sum(widths*average)])

    return sweep(scores[scores > 0])-sweep(-scores[scores < 0])


def band_prices(readings, scale):
    """Return both scaled price contrasts and the linearized comparison."""
    if not math.isfinite(scale) or scale <= 0:
        raise ValueError('need a finite positive band center')
    p, center, split = readings
    window = np.cosh(2*(np.log(p)-math.log(scale)))**-2
    scores = np.log(p)*window*(p/4)*(center-split)
    rates = (len(p)/math.sqrt(scale))*price_areas(scores)
    return rates[0], rates[1], scores.sum()/math.sqrt(scale)


def frequency_scan(limit=2**21, low=1000, high=100000, steps=257):
    """Fixed finite bank; remove only each price trace's sample mean."""
    readings = limiting_readings(limit, -.5)
    log_scales = np.linspace(math.log(low), math.log(high), steps)
    values = np.array([band_prices(readings, math.exp(t)) for t in log_scales])
    return tuple(dominant_frequency(log_scales, series-series.mean()) for series in values.T[:2])


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scan', action='store_true', help='also run the fixed-bank frequency scan')
    args = parser.parse_args()
    print('4D vacuum wave: finite-window readings and inferred tide from the first pair')
    for axis in ('x', 'y', 'z', 'sky'):
        for duration in (.4, .2, .1):
            p, a, b = wave_readings(duration, axis)
            print(f'{axis:3s}  T={duration}  center={a[0]: .8f}  split={b[0]: .8f}  tide={-32*a[0]/5: .8f}')
    print('Small-window theory for the x axis; not a finite sprinkling')
    print('   band    doublets    exact price   average price     ratio')
    for k in (4, 6, 8, 10, 11, 12):
        x = 2**k
        bank = limiting_readings(x*x, -.5)
        exact, average, _ = band_prices(bank, x)
        print(f'{x:7d}{len(bank[0]):12d}{exact:15.8f}{average:16.8f}{average/exact:12.8f}')
    print('Predicted limit:', 3-4*math.log(2))
    if args.scan:
        print('Fixed-bank angular peaks in log inverse gain (exact, average):', *frequency_scan())
