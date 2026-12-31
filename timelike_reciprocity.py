"""Numerical checks of R1–R3 in notes/timelike-reciprocity.md.

Embedded mean, not isolated walls. The geometry and the rank-one L-value
are two routes to the same leading difference, not finite-density samples.
"""

from math import factorial, fsum, gamma, isfinite, pi, sin, sqrt

import mpmath as mp
from scipy.integrate import quad
from scipy.special import zeta
from sympy import kronecker_symbol, mobius

from dimension_kernels import action_constants, factor_count, interval_coefficient


def directional_coefficients(d, alpha):
    """R1 on a unit spatial normal (wall) and a unit time normal (cap)."""
    if not 0 < alpha <= 1:
        raise ValueError("translation exponent must be in (0, 1]")
    m = factor_count(d)
    c = float(interval_coefficient(d))
    beta = float(action_constants(d)[1])
    wall = (beta * pi**((d-3)/2) * gamma((1+alpha)/2) * gamma(1+alpha/d)
            * gamma(m+1-(d+alpha)/2) / (2*d*factorial(m)*c**(1+alpha/d)))
    return wall, wall * sin(pi*(1-alpha)/2)


def _exponent(p):
    if not (isfinite(p) and p > 0 and p/(p+1) < 1):
        raise ValueError("p must give a representable exponent in (0, 1)")
    return p/(p+1)


def _character(q):
    """Primitive even quadratic character, including zeros at nonunits."""
    if not (isinstance(q, int) and q > 1 and
            ((q % 4 == 1 and mobius(q) != 0) or
             (q % 16 in (8, 12) and mobius(q//4) != 0))):
        raise ValueError("expected a positive fundamental discriminant > 1")
    return [int(kronecker_symbol(q, n)) for n in range(q)]


def lane_widths(q):
    """Widths for M_minus and M_plus, taking one of each pair {a, q-a}."""
    chi = _character(q)
    return tuple(tuple(a for a in range(1, (q+1)//2) if chi[a] == sign)
                 for sign in (-1, 1))


def pulse_loss(q, a, p):
    """R2 from translated pulse lengths, without a character or Fourier sum."""
    if not 0 < 2*a < q:
        raise ValueError("require 0 < width < period/2")
    alpha = _exponent(p)

    def folded(v):
        # Fold the periods k >= 1 onto [0,q]. For k=0 the entire part
        # below a is integrated analytically to remove the singularity.
        tail = q**(-1-alpha)*zeta(1+alpha, 1+v/q)
        if v >= a:
            tail += v**(-1-alpha)
        return min(v, a, q-v)*tail

    total = a**(1-alpha)/(1-alpha)
    total += quad(folded, 0, q, points=[a, q-a], epsabs=1e-12, epsrel=1e-12)[0]
    return 2*alpha*p**(-alpha)*total/q


def geometry_gap(d, q, p):
    """R1 from each lane's real-space loss, including the half-lane width."""
    minus, plus = lane_widths(q)
    _, cap = directional_coefficients(d, _exponent(p))
    diff = fsum(pulse_loss(q, a, p) for a in minus) - fsum(
        pulse_loss(q, a, p) for a in plus)
    return cap * diff / 2


def reciprocity_gap(d, q, p):
    """R3 via the Dirichlet L-value of the quadratic field's character."""
    alpha = _exponent(p)
    _, cap = directional_coefficients(d, alpha)
    with mp.workdps(30):
        ratio = float(mp.dirichlet(2-mp.mpf(alpha), _character(q)))
    cosine_integral = pi/(2*gamma(1+alpha)*sin(pi*alpha/2))
    return (cap/2 * alpha*sqrt(q)*cosine_integral/pi**2
            * (2*pi/(q*p))**alpha * ratio)


if __name__ == '__main__':
    print('d=3, p=1: leading embedded gap (minus class - plus class)')
    print(' q   translated pulses   quadratic L-value')
    for disc in (5, 8, 12, 13, 17, 24, 40):
        print(f'{disc:2d}   {geometry_gap(3, disc, 1):17.12f}'
              f'   {reciprocity_gap(3, disc, 1):17.12f}')
