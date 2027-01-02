"""Arithmetic window on the unmarked order response. See notes/arithmetic-history.md."""

import argparse
from math import log, pi, sqrt

import numpy as np
from scipy.special import digamma, roots_legendre

from order_response import couplings, link_operator, measure


def window(x):
    """Compact smooth test on (-1,1) in log scale."""
    gap = 1-np.asarray(x)**2
    return np.exp(4-np.divide(4., gap, out=np.full(gap.shape, np.inf), where=gap > 0))


def flat(x):
    """Flat response and the common tangent shape R + t R' - R^2."""
    a = pi*np.exp(x)
    r = 3*(a/np.tanh(a)-1)/a**2
    return r, 3/a**2-3/np.sinh(a)**2-r*r


def tangent(x):
    return window(x)*flat(x)[1]


def order_signal(order):
    """Return a function of log scale, from all source Krylov steps."""
    edges = couplings(link_operator(order), len(order))
    nodes, w = measure(edges)

    def signal(x):
        scales = np.exp(2*np.asarray(x))[..., None]
        response = (1/(1+scales*nodes**2)) @ w
        return window(x)*(response-flat(x)[0])

    return signal


def _grid(n):
    if type(n) is not int or not 32 <= n <= 8192:
        raise ValueError('use 32 to 8192 samples per unit log scale')
    return np.arange(-n, n)/n


def prime_terms(signal, n=512):
    """Explicit-formula quadrature on [-1,1]; return pole, gamma and prime terms."""
    x = _grid(n)
    y = signal(x)
    pole = (y @ np.exp(x/2))*(y @ np.exp(-x/2))/n**2
    # Trapezoid in frequency, padding to length 128 for the gamma integral.
    size = 128*n
    u = 2*pi*np.fft.rfftfreq(size, 1/n)
    mass = abs(np.fft.rfft(y, size)/n)**2
    mass[1:-1] *= 2
    gamma = mass @ (digamma(.25+.5j*u).real-log(pi))/(2*128)
    # The only prime powers strictly below exp(2) are 2, 3, 4, 5 and 7.
    primes = -sum(log(2 if q == 4 else q)/sqrt(q)*(y @ signal(x+log(q)))/n
                  for q in (2, 3, 4, 5, 7))
    return np.array([pole, gamma, primes])


def packet(signal, frequencies, n=512):
    """Positive Fourier sign. Include repetitions when supplying zero ordinates."""
    x = _grid(n)
    return np.exp(1j*np.outer(frequencies, x)) @ signal(x)/n


def interval_cost(order, beta, cutoff, n=128):
    """Small-order diagnostic only: average over all ordered endpoint pairs."""
    order = np.asarray(order)
    link_operator(order)  # Validate the supplied strict transitive relation.
    m = len(order)
    if m < 2 or not 0 < cutoff < 1 or not np.isfinite(beta):
        raise ValueError('use at least two events, finite exponent and cutoff in (0,1)')
    total = 0.
    for i, j in zip(*np.nonzero(order)):
        ids = np.flatnonzero(order[i, :] & order[:, j])
        fraction = len(ids)/m
        if fraction > cutoff:
            signal = order_signal(order[np.ix_(ids, ids)])
            total += prime_terms(signal, n).sum()/fraction**beta
    return total/(m*(m-1))


def direction(curvature, ricci, velocity):
    """Coefficient of the universal shape for a specified unit timelike velocity."""
    u = np.asarray(velocity, float)
    tensor = np.asarray(ricci, float)
    if (u.shape != (4,) or tensor.shape != (4, 4) or not np.isfinite(tensor).all()
            or not np.isfinite(curvature) or not np.allclose(tensor, tensor.T)
            or not np.isclose(u[0]**2-u[1:] @ u[1:], 1., rtol=0., atol=1e-10)):
        raise ValueError('require a symmetric Ricci matrix and unit timelike velocity')
    return (curvature-6*u @ tensor @ u)/720


def local_average(ricci, cutoff, order=64):
    """Zoom-first cost in units of 24 Q*/(pi 720^2), and its leading divergence."""
    if not 0 < cutoff < 1 or type(order) is not int or not 8 <= order <= 256:
        raise ValueError('use a volume cutoff in (0,1) and quadrature order 8 to 256')
    c = np.asarray(ricci, float)
    if c.shape != (4, 4) or not np.isfinite(c).all() or not np.allclose(c, c.T):
        raise ValueError('use a symmetric Ricci matrix')
    a, b, h = c[0, 0], c[0, 1:], c[1:, 1:]
    scalar = np.trace(h)-a
    iso = np.trace(h)/3
    dipole = 4*(b @ b)/3
    quad = 2*np.sum((h-iso*np.eye(3))**2)/15
    sky = (a+iso)**2+dipole+quad
    # s = squared separation; use log s and remove the lower square-root edge in d.
    x, w = roots_legendre(order)
    x, w = (x+1)/2, w/2
    length = -log(cutoff)/2
    root = np.exp(-length*x[:, None]/2)
    width = (1-root)**2/2
    d = root+width*x**2
    r = x*np.sqrt(width*(d+root))
    s = root**2
    mean = scalar-6*(a+(a+iso)*r**2/s)
    square = mean**2+36*(dipole*(d*r)**2+quad*r**4)/s**2
    density = 48*r*(1-2*d+s)**2
    return w @ (length*s*2*width*x*density*square) @ w, 9*sky/56


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zeros', type=int, default=0, help='independent partial sum check')
    args = parser.parse_args()
    if args.zeros < 0:
        parser.error('use a nonnegative number of zeros')
    for n in [128, 256, 512, 1024]:
        terms = prime_terms(tangent, n)
        print('grid', n, 'pole gamma primes total', *terms, terms.sum())
    print('cutoff Einstein null-dust scaled-null-dust limit')
    null = np.array([1., 1., 0., 0.])
    for cutoff in [1e-2, 1e-4, 1e-8, 1e-12]:
        ordinary, _ = local_average(np.diag([-1., 1., 1., 1.]), cutoff)
        dust, limit = local_average(np.outer(null, null), cutoff)
        print(cutoff, ordinary, dust, dust*sqrt(cutoff), limit)
    if args.zeros:
        from mpmath import mp
        with mp.workdps(24):
            zeros = [float(mp.zetazero(i).imag) for i in range(1, args.zeros+1)]
        print('positive ordinates', args.zeros, 'partial energy',
              np.sum(abs(packet(tangent, zeros))**2))
