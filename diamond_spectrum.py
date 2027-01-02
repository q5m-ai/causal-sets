"""Flat and expanding causal diamond controls for notes/ordinary-diamonds.md.

N is the expected number of events, not a fixed cardinality. All responses
are Poisson means divided by rim area. No spectrum of a single draw is used.
"""

from math import pi, sqrt

from mpmath import mp
import numpy as np
from scipy.special import hyp2f1, roots_jacobi

from dimension_kernels import factor_count


def overlap_moment(d, power):
    """E[X**power] for the product of the two beta factors in (D1)."""
    q = mp.mpf(d) / 2
    nu = factor_count(d) - q
    if not mp.isfinite(power) or mp.re(power) <= -nu:
        raise ValueError('require a finite power with real part greater than -nu')
    return mp.rf(nu, power) / mp.rf(q, power) * mp.rf(1, power) / mp.rf(d-1, power)


def log_slope_transform(d, frequency, tilt=0):
    """Integral exp(-(tilt + i frequency)x) dR, x = (log N)/d, 0 <= tilt < 2."""
    if not mp.isfinite(frequency) or not 0 <= tilt < 2:
        raise ValueError('require a finite frequency and 0 <= tilt < 2')
    s = mp.mpc(tilt, frequency)
    moment = overlap_moment(d, s/2)
    return moment * mp.gamma((2-s)/d) / mp.gamma(mp.mpf(2)/d)


def mean_ratio(d, expected_count):
    """One-dimensional reductions of (D1) for flat d = 2, 3, 4."""
    factor_count(d)
    n = mp.mpf(expected_count)
    if not mp.isfinite(n) or n <= 0 or d > 4:
        raise ValueError('require positive finite count and dimension 2, 3 or 4')
    if d == 2:
        return -mp.expm1(-n)
    if d == 3:
        # Conditional on G ~ Gamma(2/3, 1), survival is (1-(G/N)^(1/3))_+^2.
        return mp.fsum((-1)**k * mp.binomial(2, k) * mp.gammainc(mp.mpf(k+2)/3, 0, n)
                       / mp.root(n, 3)**k for k in range(3)) / mp.gamma(mp.mpf(2)/3)
    # X has density 2(t-1-log t). Resolve the transition near N^(-1/2).
    points = [0, 1] if n <= 1 else [0, 1/mp.sqrt(n), 1]
    return 2 * mp.quad(lambda t: (t-1-mp.log(t))*mp.erf(t*mp.sqrt(n)), points)


def _interval_volume(sigma, scale, h):
    # sigma = coordinate duration squared minus distance squared,
    # scale = (1-H*t1)(1-H*t2). Use the regular form at the light cone.
    z = h*h*sigma / (4*scale)
    return pi/24*(sigma/scale)**2 * hyp2f1(2, 2, 3, -z)


def expanding_ratios(counts, expansion=.5, order=96, source_order=12):
    """4D de Sitter diamond, a(t)=1/(1-Ht), conformal time 0 to 1.

    Direct finite quadrature of the signed action, not a limit estimator.
    Keep the sampled range small: cancellation worsens with density.
    """
    counts = np.asarray(counts, dtype=float)
    if counts.ndim != 1 or not np.all((0 < counts) & (counts <= 10000)):
        raise ValueError('use a vector of expected counts in (0, 10000]')
    if not 0 <= expansion <= .5:
        raise ValueError('require 0 <= H <= 1/2')
    h = expansion
    c = pi/24
    whole = _interval_volume(1, 1-h, h)
    rho = counts / whole
    rim = pi/(1-h/2)**2
    # Future displacement with null coordinates (v*t, v).
    v, wv = roots_jacobi(order, 2, 3)
    t, wt = roots_jacobi(order, 2, 0)
    v, t = (v[:, None, None]+1)/2, (t[None, :, None]+1)/2
    weights = 12*c**2/512 * wv[:, None, None]*wt[None, :, None]*(1-v*t)**2
    duration, radius, sigma = v*(1+t)/2, v*(1-t)/2, v**2*t
    # Rest coordinates in the allowed source diamond: m = distance to
    # the nearer tip, and r = axial position as a fraction of ball radius.
    m, wm = roots_jacobi(source_order, 0, 3)
    r, wr = roots_jacobi(source_order, 1, 1)
    pairs = np.zeros_like(counts)
    for width, mass in zip((m+1)/4, wm/8):
        for time in (width, 1-width):
            start = (1-duration)*time + radius*width*r
            scale = (1-h*start)*(1-h*(start+duration))
            interval = _interval_volume(sigma, scale, h)
            measure = weights*mass*(.75*wr)*scale**-4
            for i, density in enumerate(rho):
                z = density*interval
                kernel = (1+z*(-9+z*(8-z*4/3)))*np.exp(-z)
                pairs[i] += np.sum(measure*kernel)
    return 4/sqrt(6)*np.sqrt(rho)*(whole-rho*pairs)/rim


if __name__ == '__main__':
    with mp.workdps(32):
        print('Expected events       2+1D flat       3+1D flat    3+1D expanding (mean/rim)')
        grid = (1, 10, 100, 1000, 10000)
        for count, curved in zip(grid, expanding_ratios(grid)):
            flat = [float(mean_ratio(d, count)) for d in (3, 4)]
            print(f'{count:15d} {flat[0]:15.8f} {flat[1]:15.8f} {curved:17.8f}')
        print('Frequency         2+1D |transform|   3+1D |transform|  (untilted)')
        for t in (0, 6, 12, 13.5, 14, 14.5, 15, 21, 25):
            print(f'{t:9.1f}', *(f'{float(abs(log_slope_transform(d, t))):18.9g}' for d in (3, 4)))
