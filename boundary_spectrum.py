"""Geometry-only probes of the 3D embedded mean in notes/boundary-spectrum.md.

The scan uses translated pulse losses, not a zero table or an L-function.
The finite-lag diagnostic below is a projection, not the full mean.
"""

from math import cos, gamma, log, log1p, pi, sin, sqrt

import numpy as np
from scipy.special import gamma as complex_gamma

from timelike_reciprocity import directional_coefficients, geometry_gap

C = pi / 12
BETA = 2 * C**(2/3) / gamma(5/3)
ETA = 0.5
# (fraction of a period, sign of the width modulation on that side)
PATTERNS = {'thirds': ((1/3, 1),), 'fifths': ((2/5, 1), (1/5, -1))}


def pulse_integral(a, s, periods=512):
    """Integrate the piecewise-linear, slope-subtracted overlap, eq. S5."""
    if not 0 < a < .5 or not .25 < s.real < 1 or periods < 1:
        raise ValueError('need 0 < a < 1/2, 1/4 < Re s < 1 and positive period count')
    r = s - 1
    k = np.arange(1, periods)
    total = a**r + (1-a)**r - 1 + np.sum(
        (k+a)**r + (k+1-a)**r - k**r - (k+1)**r)
    # Bernoulli differences B2(a)-B2(0), B4(a)-B4(0) in the grouped tail.
    z = a*(1-a)
    total += z*r*periods**(r-1) * (1-z*(r-1)*(r-2)/(12*periods**2))
    return 2*total / ((1-r)*r)


def response(pattern, sigma, frequency):
    """Complex coefficient T; the real wave is Re(T exp(i frequency log(1/h)))."""
    s = complex(sigma, frequency)
    lam = 2-s
    loss = sum(sign*pulse_integral(a, s) for a, sign in PATTERNS[pattern])
    moment = pi/12 * (1-lam)*C**(-1-lam/3) * complex_gamma(1+lam/3)
    return ETA * BETA * 3**(s-1) / 4 * moment * loss


def blind_modes(pattern):
    """Numerical candidates only: bracket local minima on a coarse line scan."""
    def size(t):
        return abs(sum(sign*pulse_integral(a, .5+1j*t, 128)
                       for a, sign in PATTERNS[pattern]))

    grid = np.linspace(4, 26, 221)
    values = list(map(size, grid))
    for i in range(1, len(grid)-1):
        if not values[i-1] > values[i] < values[i+1]:
            continue
        lo, hi = grid[i-1], grid[i+1]
        for _ in range(64):
            x, y = (2*lo+hi)/3, (lo+2*hi)/3
            if size(x) < size(y):
                hi = y
            else:
                lo = x
        t = (lo+hi)/2
        if size(t) < 1e-9:
            yield t


def completed_gap(x):
    """Older, infinite-perimeter q=5 geometry, normalized as in S8."""
    if not .25 < x < 2.25:
        raise ValueError('need 1/4 < x < 9/4')
    s = .5+sqrt(x)
    alpha = 2-s
    p = alpha/(1-alpha)
    cap = directional_coefficients(3, alpha)[1]
    cosine = pi/(2*gamma(1+alpha)*sin(pi*alpha/2))
    factor = cap/2 * alpha*sqrt(5)*cosine/pi**2 * (2*pi/(5*p))**alpha
    return geometry_gap(3, 5, p) / factor * (5/pi)**(s/2) * gamma(s/2)


def bend():
    return 2*log(completed_gap(1))-log(completed_gap(.5))-log(completed_gap(1.5))


def mode_bend(t):
    return -log1p(-(.5/(1+t*t))**2)


def translated_remainder(a, sigma, frequency, lag, count):
    """Difference of actual time losses after linear subtraction, / lag^(2-sigma).

    Retain pulses 2..count, including intersections with OTHER pulses. Both
    masks use exactly the same finite cutoff in the loss and in its slope.
    Constant tabs and spine have zero remainder at these lags. No tail fit.
    """
    if not 0 < a < .5 or not .25 < sigma < 1 or not 0 < lag < 1/8 or count < 2:
        raise ValueError('outside the finite comb diagnostic range')
    n = np.arange(count, 1, -1, dtype=float)
    start, end = (n+a)**-3, n**-3
    # A translated pulse can meet at most one later pulse: the intervening
    # gap is wider than the earlier pulse for a < 1/2. Search in time order.
    j = np.searchsorted(end, start+lag, side='right')
    i = np.flatnonzero((j > np.arange(len(n))) & (j < len(n)))
    j = j[i]
    overlap = np.maximum(0, np.minimum(end[i]+lag, end[j]) - np.maximum(start[i]+lag, start[j]))
    excess = np.maximum(0, lag-(end-start))
    base = n**(4*sigma-5)
    ripple = ETA*np.cos(4*frequency*np.log(n))

    def deficit(w):
        return np.sum(w*excess) + np.sum(np.minimum(w[i], w[j])*overlap)

    return -2*(deficit(base*(1+ripple))-deficit(base*(1-ripple)))/lag**(2-sigma)


if __name__ == '__main__':
    for name in PATTERNS:
        print(name, 'candidate frequencies in [4, 26]')
        for t in blind_modes(name):
            print(f'  {t:.9f}  |T| = {abs(response(name, .5, t)):.3g}')
    partial = sum(map(mode_bend, blind_modes('fifths')))
    print(f'Fifths: finite sum {partial:.12g}, old geometry {bend():.12g}, {partial/bend():.3%}')
