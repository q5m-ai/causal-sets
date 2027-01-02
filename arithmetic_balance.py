"""One arithmetic length for a link response and two clocks. See notes/arithmetic-balance.md."""

from functools import lru_cache
from math import pi, sqrt

from mpmath import mp
import numpy as np
from scipy.special import roots_legendre

from wave_response import radial_measure


@lru_cache(maxsize=8)
def lines(count=4, dilation=1.):
    """Positive ordinates, flat log density transform and its geometric tangent."""
    if type(count) is not int or not 1 <= count <= 32 or not .5 <= dilation <= 2:
        raise ValueError('use 1 to 32 lines and log dilation in [.5,2]')
    with mp.workdps(32):
        out = []
        for j in range(1, count+1):
            q = mp.zetazero(j).imag
            h = q/dilation
            s = 2-1j*h
            p = 3*h*mp.zeta(s)/(mp.pi*mp.sinh(mp.pi*h/2))
            b = s-1-3*(s+3)*mp.zeta(s+2)/(mp.pi**2*mp.zeta(s))
            out.append((float(q), complex(p), complex(p*b)))
    result = tuple(np.array(col) for col in zip(*out))
    for col in result:
        col.flags.writeable = False
    return result


def coefficients(count=4, dilation=1.):
    """Flat length A, cross term C, translation stiffness D and -9 D/C."""
    q, p, h = lines(count, dilation)
    a = np.vdot(p, p).real
    c = np.vdot(p, h).real
    d = np.vdot(q*p, q*p).real
    return np.array([a, c, d, -9*d/c if c else np.nan])


def log_packet(nodes, weights, frequencies):
    """Exact logistic multiplier on a supplied finite spectrum. Null mass emits nothing."""
    nodes, weights, q = (np.asarray(t, dtype=float) for t in (nodes, weights, frequencies))
    if (nodes.ndim != 1 or not len(nodes) or weights.shape != nodes.shape or q.ndim != 1
            or any(not np.isfinite(t).all() for t in (nodes, weights, q))
            or np.any(abs(q) > 100)):
        raise ValueError('need finite nodes, corresponding weights and frequencies in [-100,100]')
    nz = nodes != 0
    t = pi*q/2
    kernel = np.divide(t, np.sinh(t), out=np.ones_like(t), where=t != 0)
    return kernel*(np.exp(-1j*np.outer(q, np.log(abs(nodes[nz])))) @ weights[nz])


def radial_check(depth, step=1e-4):
    """Cross term divided by flat length, via independent de Sitter compression."""
    if type(depth) is not int or depth % 2 or not 0 < step <= .25:
        raise ValueError('use even depth and a positive step at most .25')
    q = lines()[0]

    def length(kappa):
        values = log_packet(*radial_measure(2*sqrt(kappa)/(1+sqrt(kappa)), depth), q)
        return np.vdot(values, values).real
    return 3*(length(step)/length(0.)-1)/step


def length_change(delta, lag):
    """Length minus flat on P + delta H; exact lag, only the *linearized* input."""
    q, p, h = lines()
    t = np.asarray(delta)[..., None]
    phase = np.asarray(lag)[..., None]*q/2
    return (2*t*(p.conj()*h).real+t**2*abs(h)**2-abs(p+t*h)**2*np.sin(phase)**2).sum(axis=-1)


def trace_integral(ricci, gradient, span, depth=8):
    """All-pairs check on tangent data, using the flat null square and a sky grid."""
    c = np.asarray(ricci, dtype=float)
    f = np.asarray(gradient, dtype=float)
    if (c.shape != (4, 4) or not np.isfinite(c).all() or not np.allclose(c, c.T)
            or f.shape != (4,) or not np.isfinite(f).all() or not 0 < span <= 1
            or type(depth) is not int or not 4 <= depth <= 32):
        raise ValueError('need symmetric Ricci, gradient, span in (0,1] and depth 4 to 32')
    x, w = roots_legendre(depth)
    a = (1+x[:, None])/2
    b = a.T
    d, r = (a+b)/2, (b-a)/2
    s = a*b
    area = 6*(b-a)**2*(1-a)**2*(1-b)**2*w[:, None]*w[None, :]/4
    scalar = np.trace(c)-2*c[0, 0]
    total = 0.
    for angle in np.arange(2*depth)*pi/depth:
        rad = np.sqrt(1-x*x)
        n = np.stack((rad*np.cos(angle), rad*np.sin(angle), x))
        v = np.concatenate((np.broadcast_to(d[..., None, None], (*d.shape, 1, depth)),
                            r[..., None, None]*n), axis=2)
        quad = np.einsum('...ik,ij,...jk->...k', v, c, v)
        delta = span**2*(scalar*s[..., None]-6*quad)/720
        lag = span*np.einsum('...ik,i->...k', v, f)
        total += np.sum(area*(1-10*s)*(length_change(delta, lag) @ w))
    return 2800*total/(4*depth*span**2)


if __name__ == '__main__':
    for scale in [1., 1.2]:
        print('dilation A C D coupling', scale, *coefficients(dilation=scale))
    for depth in [16, 32, 64, 128, 256]:
        print('Galerkin depth C/A', depth, radial_check(depth))
    ric = np.diag([-6., 2., 2., 2.])
    grad = np.array([.03, .01, .02, 0.])
    _, c, d, k = coefficients()
    for span in [.5, .25, .125, .0625, .001]:
        print('tangent input, span normalized trace', span, -36*trace_integral(ric, grad, span)/c)
    print('limit', 12+.0004*k)
