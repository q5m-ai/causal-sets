"""Scale transport and the light-cone contact test; notes/arithmetic-gluing.md."""

import argparse
from functools import lru_cache
from math import cosh, isfinite, log, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import digamma, loggamma

from arithmetic_history import _grid, packet, tangent


@lru_cache(maxsize=4)
def _archimedean(n):
    x = _grid(n)
    y = tangent(x)
    pole = (y @ np.exp(x/2))*(y @ np.exp(-x/2))/n**2
    size = 128*n
    u = 2*pi*np.fft.rfftfreq(size, 1/n)
    spec = abs(np.fft.rfft(y, size)/n)**2
    spec[1:-1] *= 2
    gamma = spec*(digamma(.25+.5j*u).real-log(pi))/256
    return x, y, pole, u, gamma


def lag_kernel(lag, n=512):
    """Polarized explicit formula for the tangent and its log translate."""
    if not abs(lag) <= .25:
        raise ValueError('absolute log lag at most 1/4 required')
    x, y, pole, u, gamma = _archimedean(n)
    # Both signs of the shift; log(8) and log(9) now fit some windows.
    correction = 0.
    for power, prime in [(2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2), (9, 3)]:
        z = x+log(power)
        correction += log(prime)/sqrt(power)*(y @ (tangent(z-lag)+tangent(z+lag)))/(2*n)
    return pole*cosh(lag/2)+gamma @ np.cos(lag*u)-correction


def reversal(n=512):
    """One numerically bracketed sign change; not an exhaustive root count."""
    return brentq(lambda x: lag_kernel(x, n), 0., .2, xtol=1e-10)


def single_line(ordinate):
    """Continued transverse integral for the conformal example, at unit time."""
    if not isfinite(ordinate) or ordinate == 0:
        raise ValueError('finite nonzero ordinate required')
    z = -2j*ordinate
    return sum(np.exp(loggamma(a)+loggamma(1.5)-loggamma(a+1.5)) for a in (z, z+1))


def after_power(cut):
    """Matched transverse integral from cut to 1, minus 1/cut, stably."""
    if not 0 < cut <= 1:
        raise ValueError('cut in (0,1] required')
    u = sqrt(1-cut)
    return -1/(1+u)+3*(log(1+u)-log(cut)/2)-4*u+2*u**3/3


def _tensor(ricci):
    c = np.asarray(ricci, float)
    if c.shape != (4, 4) or not np.isfinite(c).all() or not np.allclose(c, c.T):
        raise ValueError('use a symmetric Ricci matrix')
    return c


def residue_coefficient(ricci, sky):
    """Highest null contact, without the minus sign, delta derivative or c_* factor."""
    v = np.asarray(sky, float)
    if v.shape != (3,) or not np.isclose(v @ v, 1., rtol=0, atol=1e-12):
        raise ValueError('use a unit spatial direction')
    k = np.r_[1., v]
    return (6*(k @ _tensor(ricci) @ k))**2


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zeros', type=int, default=0, help='independent partial sum check')
    args = parser.parse_args()
    if args.zeros < 0:
        parser.error('use a nonnegative number of zeros')
    print('grid lag_zero matched')
    for n in [128, 256, 512, 1024]:
        print(n, reversal(n), lag_kernel(0., n))
    lags = np.array([0., .05, .1, reversal(), .15, .2, .25])
    print('lags', *lags)
    print('relative', *(np.array([lag_kernel(x) for x in lags])/lag_kernel(0.)))
    if args.zeros:
        from mpmath import mp
        with mp.workdps(24):
            zeros = np.array([float(mp.zetazero(i).imag) for i in range(1, args.zeros+1)])
        weights = abs(packet(tangent, zeros))**2
        bank = np.cos(np.outer(lags, zeros)) @ weights
        print('max absolute error', max(abs(bank[i]-lag_kernel(x)) for i, x in enumerate(lags)))
        print('first line', single_line(zeros[0]))
    conformal = np.diag([-6., 2., 2., 2.])
    print('conformal: highest contact coefficient', residue_coefficient(conformal, [1., 0., 0.]))
    print('cut after_power scale_change')
    for cut in [1e-2, 1e-4, 1e-6, 1e-8]:
        print(cut, after_power(cut), after_power(cut/4)-after_power(cut))
