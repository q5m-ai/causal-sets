"""Order-only arithmetic compositions and tangent tails. See notes/propagation-tail.md."""

from math import log

import numpy as np
from scipy.special import roots_legendre

from arithmetic_history import order_signal, packet, tangent
from order_response import link_operator


def interval_signals(order):
    """Strict interior IDs, log inverse volume and reading for every nonempty pair."""
    order = np.asarray(order)
    link_operator(order)  # check strictness and transitivity
    if len(order) < 2:
        raise ValueError('need at least two events')
    for i, j in zip(*np.nonzero(order)):
        inside = np.flatnonzero(order[i] & order[:, j])
        if len(inside):
            yield inside, log(len(order)/len(inside)), order_signal(order[np.ix_(inside, inside)])


def compositions(order, frequencies, n=256):
    """Small-order mixed entries, twice forward and forward/back. No small-size cut."""
    z = np.asarray(frequencies, dtype=float)
    if z.ndim != 1 or not np.isfinite(z).all():
        raise ValueError('need a finite vector of real frequencies')
    forward = np.zeros(len(z), complex)
    back = np.zeros(len(z))
    for _, lag, f in interval_signals(order):
        line = np.exp(1j*lag*z)*packet(f, z, n)
        forward += line**2
        back += abs(line)**2
    size = len(order)
    return np.array([forward, back])/(size*(size-1))


def _sky(ricci):
    c = np.asarray(ricci, float)
    if c.shape != (4, 4) or not np.isfinite(c).all() or not np.allclose(c, c.T):
        raise ValueError('use a symmetric Ricci matrix in an orthonormal laboratory frame')
    a, b, h = c[0, 0], c[0, 1:], c[1:, 1:]
    scalar = np.trace(h)-a
    iso = np.trace(h)/3
    # Mean N = A*s+B*r^2. Variance = D*d^2*r^2+Q*r^4.
    return scalar-6*a, -6*(a+iso), 48*(b @ b), 24/5*np.sum((h-iso*np.eye(3))**2)


def multiplier(ricci, w):
    """Rational continuation of M(w), not the divergent defining integral past a pole."""
    a, b, dip, quad = _sky(ricci)
    c = b-a
    w = np.asarray(w)
    if not np.isfinite(w).all():
        raise ValueError('use a finite exponent')
    t = (w+5.)**2
    denom = (t-4)*(t-1)**2*t
    if b == dip == quad == 0:  # cancel the two outer pole pairs for Einstein
        numerator = 144*a*a
    else:
        denom *= (t-16)*(t-9)
        numerator = 144*(a*a*(t*t-13*t+27)+3*(2*a*c+dip)*(2*t-7)+75*(c*c+quad))
    if np.any(denom == 0):
        raise ValueError('evaluate away from the denominator roots')
    return numerator/denom


def null_residue(frequency, forward, back):
    """Recover the w=-1 residue from two tangent entries at one positive frequency.

    Returns (estimate, absolute forward error gain, absolute back error gain).
    The large gains matter: this is an inversion check, not a practical classifier.
    """
    if not 0 < frequency <= 26 or not np.isfinite([forward, back]).all() or not np.isreal(back):
        raise ValueError('need a frequency in (0,26], a finite forward and a real back entry')
    phi = packet(tangent, [frequency], 512)[0]
    if abs(phi) < 1e-12:
        raise ValueError('unresolved reference coefficient')
    t = (5-4j*frequency)**2
    # Interpolate the real quadratic numerator at 16 from t, conjugate(t) and 25.
    derivative = 8*7*12*15**2*16
    wf = -9*(16-t.conjugate())/((t-25)*(t-t.conjugate()))
    wf *= (t-16)*(t-9)*(t-4)*(t-1)**2*t/(derivative*phi**2)
    wb = abs((16-t)/(25-t))**2 * (9*16*21*24**2*25)/(derivative*abs(phi)**2)
    return 2*np.real(wf*forward)+wb*np.real(back), 2*abs(wf), wb


def displacement_density(ricci, lag, depth=64):
    """Density of -4 log(s) weighted by N(v)^2; no transform or poles used."""
    a, b, dip, quad = _sky(ricci)
    lag = np.asarray(lag, float)
    if not np.isfinite(lag).all() or type(depth) is not int or not 4 <= depth <= 256:
        raise ValueError('use finite lags and quadrature depth from 4 to 256')
    u, weights = roots_legendre(depth)
    length = np.maximum(0., lag[..., None])/4
    x = np.exp(-length*(1+u)/2)
    y = np.exp(-length*(1-u)/2)
    s, r2 = np.exp(-length), ((y-x)/2)**2
    mean_square = (a*s+b*r2)**2+dip*(s+r2)*r2+quad*r2**2
    values = ((y-x)*(1-x)*(1-y))**2*mean_square
    return .75*length[..., 0]*s[..., 0]*(values @ weights)


def glued(ricci, lag, depth=64):
    """Twice-forward tangent profile from displacement quadrature and two compact windows."""
    if type(depth) is not int or not 4 <= depth <= 256 or not np.isfinite(lag):
        raise ValueError('use a finite lag and quadrature depth from 4 to 256')
    x, weights = roots_legendre(depth)
    f = tangent(x)*weights
    return f @ displacement_density(ricci, lag-x[:, None]-x, depth) @ f


if __name__ == '__main__':
    for name, ricci, rate in [('conformal', np.diag([-6., 2., 2., 2.]), .25),
                               ('Einstein', np.diag([-1., 1., 1., 1.]), .75)]:
        print(name, 'M(0)', multiplier(ricci, 0.), 'rate', rate)
        frequency = 14.1347251417347
        phi = packet(tangent, [frequency], 512)[0]
        forward = phi**2*multiplier(ricci, -4j*frequency)
        back = abs(phi)**2*multiplier(ricci, 0.)
        print('forward, back, residue, gains', forward, back, *null_residue(frequency, forward, back))
        x, weights = roots_legendre(128)
        a, b, dip, quad = _sky(ricci)
        residue = (b*b+dip+quad)/224 if rate == .25 else a*a
        print('scaled tail prediction', residue/4*(weights @ (tangent(x)*np.exp(rate*x)))**2)
        print('depth lag scaled_profile rate_over_next_4')
        for depth in [48, 80]:
            for lag in [12., 24., 48., 96.]:
                value = glued(ricci, lag, depth)
                print(depth, lag, value*np.exp(rate*lag), log(value/glued(ricci, lag+4, depth))/4)
