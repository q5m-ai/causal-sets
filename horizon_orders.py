"""Order resolution across a smooth null front; see notes/horizon-orders.md.

The explicit plane wave is a local vacuum control, NOT a simulation of
asymptotically flat collapse. All readings are continuum probabilities.
"""

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_laguerre, roots_legendre


def _check(r, order):
    if not 0 < r <= 1 or not isinstance(order, int) or not 4 <= order <= 128:
        raise ValueError('require 0 < r <= 1 and quadrature order 4 through 128')


def binary_prices(p):
    """Centered limits of the two signal_twins.tensor_prices archive rates."""
    if not 0 <= p <= 1:
        raise ValueError('a predicate probability lies in [0,1]')
    parts = [t for t in (p, 1-p) if t > 0]
    z3 = sum(t**3 for t in parts)
    return (math.log2(sum(t*t for t in parts)),
            math.log2(z3) - sum(t**3*math.log2(t) for t in parts)/z3)


def wave_diamond(r, amplitude=1., order=40):
    """Volume and probability two independent events are comparable.

    Direct finite-amplitude Jacobi solve. Tips at u=v=±r. The ODE is flat
    to the left of the front. Use moderate r: double precision cannot
    resolve exponentially small changes in a probability near 1/10.
    """
    _check(r, order)
    if not abs(amplitude) <= 1:
        raise ValueError('require |amplitude| <= 1')

    def evolve(u, y):
        h = amplitude*math.exp(-1/u) if u > 0 else 0.
        return [y[1], h*y[0], y[3], h*y[2], y[5], -h*y[4], y[7], -h*y[6]]

    sol = solve_ivp(evolve, (0., r), [1., 0., 0., 1.]*2, method='DOP853',
                    rtol=5e-14, atol=1e-15, dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)

    def frame(u):
        u = np.asarray(u)
        f = sol.sol(np.maximum(u.ravel(), 0.))[::2].reshape((4,)+u.shape)
        f[1::2] += np.minimum(u, 0.)
        return f

    def width(a, b):
        plus = a[0]*b[1] - a[1]*b[0]
        minus = a[2]*b[3] - a[3]*b[2]
        return np.sqrt(plus*minus)

    # First integrate over s in (-r,r), then over the second ordered
    # u-coordinate in (s,r). All other coordinates are already integrated.
    x, w = roots_legendre(order)
    left, right = frame(-r), frame(r)
    s = r*x[:, None]
    mid = frame(s)
    upper = frame(s+(r-s)*(1+x)/2)
    end = width(left, right)
    i1 = np.sum(r*w[:, None]*width(left, mid)*width(mid, right))/end
    i2 = np.sum((r*w[:, None]) * ((r-s)*w/2) * width(left, mid)
                * width(mid, upper)*width(upper, right))/end
    volume = math.pi*(2*r)**2*i1
    return float(volume), float(i2/(3*i1*i1))


def scaled_pair_loss(r, order=48):
    """Coefficient of amplitude² in (1 - 10 P_comparable)/(r¹⁰ exp(-2/r)).

    Integrate the Dirichlet Green kernels before any small-r expansion.
    Use 1e-5 <= r <= 1: below that, subtraction of the two chain corrections
    is ill-conditioned. No predicted log slope is used here.
    """
    _check(r, order)
    if r < 1e-5:
        raise ValueError('use r >= 1e-5 for the scaled difference')
    lag, weights = roots_laguerre(order)
    # Ordered independent exponentials: first arrival, then waiting time.
    # Distances a <= b from the final tip in units of the full u span.
    t = lag[:, None]/2
    v = t + lag
    a = r*t/(2*(1+r*t))
    b = r*v/(2*(1+r*v))
    jac = ((1+r*t)*(1+r*v))**-2
    nodes, w = roots_legendre(order)
    x, w = (nodes+1)/2, w/2

    def ends(d):
        # Intervals touching an endpoint, length z >= d. Integrate in
        # log z to resolve the shortest segments as the diamond shrinks.
        log_d = np.log(d)[..., None]
        z = np.exp(x*log_d)
        integrand = (z-d[..., None])**2 * (1-z) * (-log_d)
        single = 6*np.sum(w*integrand, axis=-1)
        double = 20*np.sum(w*integrand*(1-z)**2, axis=-1)
        return double - 2*single

    # A middle segment can cover both field times only for two cuts.
    # Integrate the farther cut analytically, the nearer (s) numerically.
    s = a[..., None]*x
    d = b[..., None]-s
    length = (1-b)[..., None]
    inner = length**3/6 - d*length**2/2 + d**2*((length+d)*np.log1p(length/d)-length)
    middle = 120*a**4*np.sum(w*x*(1-x)**2*inner, axis=-1)
    kernel = a**2*((1-b)**2 + ends(b)) + (1-b)**2*ends(1-a) + middle
    return float(2*np.sum(np.outer(weights, weights)*jac*kernel)/r**4)


if __name__ == '__main__':
    print('Local vacuum wave only. Two-event continuum probabilities, not samples.')
    for r in (1., .75, .5):
        volume, prob = wave_diamond(r)
        print(f'r={r:.2f}: volume={volume:.12g}  comparable={prob:.14f}')
    print('Quadratic response, slope against log(1/r) over a factor of two:')
    for j in (4, 6, 8, 10, 12, 14, 16):
        r = 2.**-j
        coefficient = scaled_pair_loss(r)
        slope = (coefficient-scaled_pair_loss(2*r))/math.log(2)
        print(f'r=2^-{j:2d}:  scaled loss={coefficient:.6f}  slope={slope:.6f}')
