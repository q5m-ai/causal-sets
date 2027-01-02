"""Continuum checks for notes/link-spectrum.md and notes/link-curvature.md.

The scan integrates a scale response, not an empirical fit or a zeta table.
The separate Galerkin calculation uses shifted Legendre polynomials.
"""

import argparse
from functools import lru_cache
from math import pi, sqrt

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.linalg import eigh, solve_triangular
from scipy.optimize import brentq
from scipy.special import roots_legendre

from link_spectrum import couplings, measure, sample_operator


def radial_measure(expansion, depth=64):
    """Project the primitive onto degrees 1..depth, keeping physical weights."""
    if not 0 <= expansion <= .8 or type(depth) is not int or not 2 <= depth <= 256:
        raise ValueError('expansion in [0,.8] and integer depth in [2,256] required')
    kappa = (expansion/(2-expansion))**2
    grid, wt = roots_legendre(depth+24)
    basis = legvander(grid, depth)[:, 1:]*np.sqrt(2*np.arange(1, depth+1)+1)
    x, wt = (grid+1)/2, wt/2
    w = 1/(1-kappa*np.outer(x, x))
    g = sqrt(6)*(x[None, :]-x[:, None])*w**2
    scale = 1/sqrt(wt @ (g*g) @ wt)
    # K = U* w² U; b = U* w g_normalized. Do not discard the null sector.
    kernel = w*w*np.outer(wt, wt)
    gram = basis.T @ (np.diag(kernel.sum(axis=1))-kernel) @ basis
    chol = np.linalg.cholesky(gram)
    b = sqrt(2)*scale*basis.T @ (wt*((w*g).T @ wt))
    source = solve_triangular(chol, b, lower=True)
    j = np.arange(1, depth)
    tri = np.diag(pi/np.sqrt((2*j+1)*(2*j+3)), -1)
    nodes, modes = eigh(1j*scale*(chol.T @ (tri-tri.T) @ chol))
    return np.r_[nodes, 0.], np.r_[abs(source @ modes)**2, 1-source @ source]


def _flat_and_tangent(t):
    # R and its derivative in kappa at zero. Re(t) > 0 throughout the scan.
    x = pi*t
    r = 3*(x/np.tanh(x)-1)/x**2
    d = (3/x**2-12*np.exp(-2*x)/np.expm1(-2*x)**2-r*r)/6
    return r, d


def window(log_scale):
    """R4(t)-3 R4(2t)+2 R4(4t) and its curvature tangent, t=exp(log_scale)."""
    # Factor 1/(1+x^8) into a mean of four rotated quadratic resolvents.
    # The two other rotations are complex conjugates. Beyond t=16 the
    # constant and inverse-square terms cancel; use the remaining cubic tail.
    if not np.all((np.asarray(log_scale) >= -5) & (np.asarray(log_scale) <= 25)):
        raise ValueError('use log scales in [-5,25]')
    t = np.exp(np.asarray(log_scale))
    a = np.exp(1j*pi*np.array([1, 3])/8)
    grid = np.minimum(t, 16)[..., None, None]*np.array([1., 2., 4.])[:, None]*a
    r, d = _flat_and_tangent(grid)
    diff = np.array([1., -3., 2.])
    h, k = (v.real.mean(axis=-1) @ diff for v in (r, d))
    # Re mean(a^-3) = (cos(3 pi/8)+cos(9 pi/8))/2.
    tail = 3*np.mean(a**-3).real*(1-3/8+2/64)/(pi*t)**3
    return np.where(t > 16, 0., h), np.where(t > 16, tail, k)


@lru_cache(maxsize=1)
def _grid():
    u, w = roots_legendre(48)
    x = (np.arange(-5, 25)[:, None]+.5+u/2).ravel()
    return x, np.array(window(x))*np.tile(w/2, 30)


def transform(frequency):
    """Critical-line log integral and first variation from the responses alone."""
    if not -26 <= frequency <= 26:
        raise ValueError('quadrature checked only for absolute frequencies up to 26')
    x, pair = _grid()
    return pair @ np.exp((1.5-1j*frequency)*x)


def scan():
    """Candidate cancellations, not an exhaustive or certified zero search."""
    prev = 0.
    for right in np.arange(.125, 26.01, .125):
        value = transform(right)[0].imag
        if value*prev < 0:
            root = brentq(lambda g: transform(g)[0].imag, right-.125, right)
            residual, tangent = transform(root)
            if abs(residual) < 1e-10:
                yield root, abs(residual), abs(tangent)
        prev = value


def truncated(frequencies, edges=None):
    """Matched log window [-5,log 4] on the flat formula or a compression."""
    u, w = roots_legendre(80)
    width = (np.log(4)+5)/7
    x = -5+width*(np.arange(7)[:, None]+.5+u/2).ravel()
    weights = width*np.tile(w/2, 7)
    if edges is None:
        values = window(x)[0]
    else:
        lam, mass = measure(edges)
        arg = np.exp(x[:, None])*lam
        values = sum(c*((1/(1+(j*arg)**8)) @ mass) for j, c in [(1, 1), (2, -3), (4, 2)])
    return np.exp((1.5-1j*np.asarray(frequencies)[..., None])*x) @ (weights*values)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample', action='store_true', help='also try one 32,768-event order')
    args = parser.parse_args()
    print('H peaks pair_masses kernel R(1,2,4)')
    for h in (0., .8):
        nodes, mass = radial_measure(h)
        readings = (1/(1+(nodes*np.array([1., 2., 4.])[:, None])**2)) @ mass
        print(h, nodes[-2:-4:-1], 2*mass[-2:-4:-1], f'{mass[-1]:.9f}', readings)
    print('frequency |flat| |curvature tangent|')
    found = list(scan())
    for f, error, slope in found:
        print(f'{f:.10f} {error:.4g} {slope:.10g}')
    if args.sample:
        grid = [f+d for f, _, _ in found for d in (-1, 0, 1)]
        b = couplings(sample_operator(32768, [20270119, 32768, 0, 0]), 160)
        print('Matched window, left/center/right at each candidate:')
        for name, edges in [('flat limit', None), ('80', b[:79]), ('160', b)]:
            print(name, np.abs(truncated(grid, edges)).reshape(-1, 3))
