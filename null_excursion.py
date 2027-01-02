"""Excursion bound and Jacobi shooting for a scalar plane wave. See notes/null-excursion.md."""

from math import exp, expm1, isfinite, log, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from arithmetic_balance import coefficients


def _parameters(a, b):
    if not 0 < a < b < 1:
        raise ValueError('use 0 < a < b < 1 in affine units')
    return .5*(log(b)-log(a)+log(1-a)-log(1-b)), coefficients()[3]


def bound(a, b):
    """Maximum total variation of log I between inner fractions a and b."""
    half, k = _parameters(a, b)
    # acosh(exp(half)), avoiding cancellation on very short segments.
    return sqrt(2/k)*(half+np.log1p(sqrt(-expm1(-2*half))))


def speed(u, a, b, taper=0.):
    """Extremal d(log I)/du, optionally smoothed from below inside the two cuts."""
    half, k = _parameters(a, b)
    if not 0 <= u <= 1 or not 0 <= taper <= .5:
        raise ValueError('use 0 <= u <= 1 and a relative taper in [0,1/2]')
    if u < a or u > b:
        return 0.
    root = sqrt(-expm1(-2*half))
    # f^2 = u(1-u)*g^2, in affine rather than logit coordinates.
    square = u*(1-u)-.5*(u*u*(1-b)/b+(1-u)**2*a/(1-a))
    value = root/(sqrt(2*k)*square)
    if taper:
        x = min(u-a, b-u)/(taper*(b-a))
        if x <= 0:
            return 0.
        if x < 1:
            left, right = exp(-1/x), exp(-1/(1-x))
            value *= left/(left+right)
    return value


def excursion(a, b, taper=0.):
    speed(a, a, b, taper)  # Validate before giving breakpoints to the integrator.
    return quad(lambda u: speed(u, a, b, taper), a, b, epsabs=1e-13, epsrel=1e-12,
                points=[a+taper*(b-a), b-taper*(b-a)])[0]


def shoot(a, b, factor=1., taper=0., shear=0.):
    """Endpoint values of two Jacobi fields from a point at 0; linear outside [a,b]."""
    _, k = _parameters(a, b)
    if not (isfinite(factor) and factor >= 0 and 0 <= taper <= .5 and isfinite(shear)):
        raise ValueError('nonnegative amplitude, taper in [0,1/2] and finite shear required')

    def rhs(u, y):
        h = -.5*k*(factor*speed(u, a, b, taper))**2
        return [y[1], (h+shear)*y[0], y[3], (h-shear)*y[2]]

    # Include the ramp widths explicitly, even when the interior is long.
    splits = sorted({a, a+taper*(b-a), b-taper*(b-a), b})
    y = np.array([a, 1., a, 1.])
    for lo, hi in zip(splits, splits[1:]):
        out = solve_ivp(rhs, (lo, hi), y, method='DOP853', rtol=2e-13, atol=1e-14,
                        max_step=(hi-lo)/16)
        if not out.success:
            raise ArithmeticError(out.message)
        y = out.y[:, -1]
    return y[::2]+(1-b)*y[1::2]


if __name__ == '__main__':
    a, b = 1/3, 2/3
    print('variation ratio integrated', bound(a, b), exp(bound(a, b)), excursion(a, b))
    for taper in [0., .1, .02, .005, .001]:
        factor = brentq(lambda x: shoot(a, b, x, taper)[0], .8, 1.3)
        print('taper endpoint crossing factor total', taper, shoot(a, b, taper=taper)[0],
              factor, factor*excursion(a, b, taper))
    print('two transverse endpoints with shear', *shoot(a, b, shear=1.))
