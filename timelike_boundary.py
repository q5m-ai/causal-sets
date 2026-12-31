"""Timelike BDG coefficients; see notes/timelike-boundary.md.

The isolated correction is for rectangular boxes with every spatial side
at least the duration. Quadrature is diagnostic, not a certified enclosure.
"""

from math import factorial, gamma, pi

import numpy as np
from scipy.special import beta, roots_jacobi, roots_legendre

from dimension_kernels import action_constants, factor_count, interval_coefficient


def embedded_coefficient(d):
    """Per unit timelike area, from the log moment of the signed slice."""
    m = factor_count(d)
    c = float(interval_coefficient(d))
    pair = float(action_constants(d)[1])
    return (pair * pi**((d-3)/2) * gamma(1+1/d) * gamma(m+1-(d+1)/2)
            / (2*d*factorial(m)*c**(1+1/d)))


def missing_fraction(d, a, h, *, order=40):
    """Fraction of a full diamond outside one wall; array inputs broadcast.

    In the tangential rest frame, lag=1, a is the absolute normal displacement
    and h is twice the nearer distance to the wall divided by (1-a). h=1
    means just touching; a=1 uses the limiting fraction. Integrate the two
    parts of the cut in rest-diamond null coordinates, not a flat time slice.
    """
    factor_count(d)
    a, h = np.broadcast_arrays(np.asarray(a, dtype=float), np.asarray(h, dtype=float))
    if not np.all((0 <= a) & (a <= 1) & (0 <= h) & (h <= 1)):
        raise ValueError("a and h must lie in [0,1]")
    q = d/2
    # Low and high limits in the short-coordinate integral meet at v=b.
    b = (1-a)*(1-h)/2
    top = 2*b/(1+a)
    nodes, weights = roots_jacobi(order, 0, q-1)
    total = np.zeros_like(b)
    for w, weight in zip((1+nodes)/2, weights/2**q):
        # On [0,b] put v=b*w, on [b,top] put v=top-(top-b)*w.
        below = (1-b*w)**(q-1) - (h+(1+a)*(1-h)*w/2)**q
        above = (top-b)*w*(1-top+(top-b)*w)**(q-1)
        total += weight*(below+above)
    return b**q * total / beta(q, q)


def isolated_box_coefficient(d, *, order=40):
    """Approximate the isolated coefficient by the positive clipping integral."""
    embedded = embedded_coefficient(d)
    nodes, weights = roots_legendre(order)
    u = (1+nodes[:, None])/2
    h = (1+nodes[None, :])/2
    # a=1-u^2 resolves the square root at a nearly null normal displacement.
    a = 1-u*u
    fraction = missing_fraction(d, a, h, order=order)
    increase = np.expm1(-(1+1/d)*np.log1p(-fraction))
    values = 2*u**3 * increase / (u*u*(1+a))**((d+1)/2)
    integral = weights @ values @ weights / 4
    return float(embedded * (1+(d-1)*integral))


if __name__ == "__main__":
    print("d     embedded    isolated box (quadrature)")
    for dim in range(2, 7):
        print(f"{dim}  {embedded_coefficient(dim):11.8f}  {isolated_box_coefficient(dim):11.8f}")
