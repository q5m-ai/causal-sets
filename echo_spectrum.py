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


def _ray_ratio(span, x, y, c):
    """Exact compensated delay density, including the two polar limits.

    Use z/(span-z) divided by its flat value as the Newton variable r.
    With a=(1+c)/2 and den=1-a+a*r the two spans as fractions of the
    whole are a*r/den and (1-a)/den. Factor out both Jacobi arguments
    to avoid dividing by 1+c or 1-c at nearly longitudinal rays.
    """
    a = np.clip((1+c)/2, 0, 1)
    f = np.divide(x*x, x*x+y*y, out=np.full_like(x, .5), where=x*x+y*y > 0)

    def jacobi(t):
        return np.stack([np.divide(fn(t), t, out=np.ones_like(t), where=t != 0)
                         for fn in (np.sinh, np.sin)])

    def mix(pair):
        return f*pair[0]+(1-f)*pair[1]

    end = jacobi(span)
    r = 1.
    for _ in range(8):
        den = 1-a+a*r
        left, right = jacobi(span*a*r/den), jacobi(span*(1-a)/den)
        residual = 1-r*mix(left*end/right)
        slope = mix((end/right)**2)
        step = residual/slope
        if np.max(np.abs(step), initial=0) < 4e-15:
            break
        r = r+step
    else:
        raise ArithmeticError('light-path solve did not converge')
    # dz/d(span) divided by a, from implicit differentiation in §6.
    derivative = (1-a+a*r*r*mix((left/right)**2))/(den**2*slope)
    return (r/den)**2*left.prod(axis=0)*derivative


def wave_density(delay, axis='x', angular=8):
    """Inverse-square compensated echo density relative to flat space.

    Constant-profile vacuum patch H = +1, transverse eigenvalues +1,-1.
    Average both 60-degree caps about a unit direction (or the full sky).
    No curvature expansion is used in solving the light paths.
    """
    d = np.asarray(delay, dtype=float)
    if not np.all((0 < d) & (d <= 1)) or not isinstance(angular, int) or angular < 3:
        raise ValueError('use delays in (0,1] and angular order >= 3')
    sky = isinstance(axis, str) and axis == 'sky'
    if isinstance(axis, str):
        index = {'x': 0, 'y': 1, 'z': 2, 'sky': 2}.get(axis)
        if index is None:
            raise ValueError('expected x, y, z, sky or a unit vector')
        axis = np.eye(3)[index]
    e = np.asarray(axis, dtype=float)
    if e.shape != (3,) or not math.isclose(e @ e, 1, rel_tol=1e-12):
        raise ValueError('expected a unit vector')
    u = np.cross(e, np.eye(3)[np.argmin(abs(e))])
    u /= np.linalg.norm(u)
    v = np.cross(e, u)
    nodes, weights = roots_legendre(angular)
    polar = nodes if sky else (3+nodes)/4
    azimuth = (np.arange(4*angular)+.5)*math.pi/(2*angular)
    radius = np.sqrt(1-polar[:, None]**2)
    rays = (np.outer(polar, e)[:, None, :] + radius[..., None]*
            (np.outer(np.cos(azimuth), u)+np.outer(np.sin(azimuth), v)))
    x, y, c = rays.reshape(-1, 3).T
    span = d[..., None]/math.sqrt(2)
    density = _ray_ratio(span, x, y, c)
    if not sky:
        density = (density+_ray_ratio(span, -x, -y, -c))/2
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


def rotated_wave_readings(duration, direction):
    """First-pair tidal estimates for three rotations, not a branching solution."""
    x, y, z = direction
    rotated = [(x, y, z), (y, z, x), ((x-y)/math.sqrt(2), (x+y)/math.sqrt(2), z)]
    return np.array([-32*wave_readings(duration, e)[1][0]/5 for e in rotated])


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
    diagonal = np.ones(3)/math.sqrt(3)
    print('Three rotations viewed along the diagonal; not a history of collapse')
    for duration in (.4, .2, .1):
        print(f'T={duration}', rotated_wave_readings(duration, diagonal))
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
