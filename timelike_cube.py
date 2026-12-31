"""Finite 3D isolated unit cube at the four effective densities of DLL Fig. 9.

Deterministic quadrature, not simulation data or an asymptotic error bound.
See notes/timelike-boundary.md for the wall decomposition and finite fit.
"""

from math import gamma, pi

import numpy as np
from scipy.special import roots_legendre

from timelike_boundary import isolated_box_coefficient, missing_fraction

C = pi/12
BETA = 2*C**(2/3) / gamma(5/3)  # also the point coefficient
DENSITIES = np.array([100., 200., 400., 800.])


def _rule(order):
    x, w = roots_legendre(order)
    return (1+x)/2, w/2


def _kernel(z):
    return (1-27*z/8+9*z*z/8)*np.exp(-z)


def _embedded_and_faces(rho, order):
    x, w = _rule(order)
    t = x[:, None]
    angle = pi*x[None, :]/2
    r = t*np.sin(angle)
    jac = t*np.cos(angle)*pi/2
    # Angular integral of the translated unit square is 2*pi - 8*r + 2*r^2.
    pair = (1-t)*r*(2*pi-8*r+2*r*r)*jac*_kernel(rho*C*(t*np.cos(angle))**3)
    embedded = BETA*rho**(2/3)*(1-rho*(w @ pair @ w))

    a, h = x[:, None], x[None, :]
    loss = missing_fraction(3, a, h)
    faces = 0.
    for s, weight in zip(x, w):
        # Exact finite lag and tangential translation factors. The last term
        # is the edge loss in 1-|z|, absent in the infinite slab.
        cap = np.arccosh(1/s) - np.sqrt(1-s*s) - (1-s)**2/2
        z = rho*C*s**3*(1-a*a)**1.5
        diff = (1-a)*(_kernel(z*(1-loss))-_kernel(z))
        faces += weight*2*s**3*cap*(w @ diff @ w)
    return embedded, -4*BETA*rho**(5/3)*faces


def _radial_distance(projection, norm_sq, r):
    """Integral of u*|point+u*direction| from 0 to r."""
    p = projection
    start = np.sqrt(norm_sq)
    end = np.sqrt(r*r+2*r*p+norm_sq)
    log_ratio = np.log((r+p+end)/(p+start))
    return ((end**3-start**3)/3
            - p/2*((r+p)*end-p*start+(norm_sq-p*p)*log_ratio))


def _both_outside(x, y, X, Y, order):
    """Volume in the negative quadrant for positive endpoints at lag one."""
    # Along -r*direction the section ends on the ellipse of focal sum one.
    mx, my = (x+X)/2, (y+Y)/2
    dx, dy = X-x, Y-y
    md = mx*dx+my*dy
    constant = mx*mx+my*my-md*md-(1-dx*dx-dy*dy)/4
    total = 0.
    for a, weight in zip(*_rule(order)):
        u, v = np.cos(pi*a/2), np.sin(pi*a/2)
        dot = dx*u+dy*v
        linear = mx*u+my*v-md*dot
        # If the origin is outside, distances only increase along this ray.
        depth = np.maximum(0, -constant)
        r = depth/(linear+np.sqrt(linear**2+(1-dot**2)*depth))
        volume = (r*r/2 - _radial_distance(x*u+y*v, x*x+y*y, r)
                  - _radial_distance(X*u+Y*v, X*X+Y*Y, r))
        total += weight*pi/2*volume
    return total


def _corners(order):
    nodes, weights = _rule(order)
    h, k = nodes[None, :, None], nodes[None, None, :]
    angle = pi*nodes[:, None, None]/2
    # Both signs in each normal axis, modulo simultaneous time reversal.
    angular_weights = pi*weights[:, None, None]*weights[None, :, None]*weights[None, None, :]
    times, time_weights = _rule(3*order)
    total = np.zeros_like(DENSITIES)
    for r, weight in zip(nodes, weights):
        a, b = r*np.cos(angle), r*np.sin(angle)
        tx, ty = np.sqrt(1-b*b), np.sqrt(1-a*a)
        x, y = (tx-a)*h/2, (ty-b)*k/2
        jac = angular_weights*weight*r*(tx-a)*(ty-b)/4
        full = C*(1-r*r)**1.5
        fx = missing_fraction(3, a/tx, h)
        fy = missing_fraction(3, b/ty, k)
        for x0, x1 in ((x, x+a), (x+a, x)):
            clipped = full*(1-fx-fy) + _both_outside(x0, y, x1, y+b, order)
            for i, rho in enumerate(DENSITIES):
                for t, w in zip(times, time_weights):
                    z = rho*t**3
                    diff = (_kernel(z*clipped) - _kernel(z*full*(1-fx))
                            - _kernel(z*full*(1-fy)) + _kernel(z*full))
                    total[i] += w*t**4*(1-t)*np.sum(jac*diff)
    return -4*BETA*DENSITIES**(5/3)*total


def cube_terms(order=16):
    """Rows: DLL Fig. 9 densities. Columns: embedded, single, double clips."""
    if order < 10:
        raise ValueError("use at least ten nodes per corner coordinate")
    smooth = [_embedded_and_faces(rho, 4*order) for rho in DENSITIES]
    return np.column_stack((smooth, _corners(order)))


def fitted_wall_coefficient(means):
    """Unweighted two-power fit divided by the cube's timelike area of four."""
    design = np.column_stack((DENSITIES**(1/3), DENSITIES**(-1/3)))
    return np.linalg.lstsq(design, means, rcond=None)[0][0]/4


if __name__ == '__main__':
    terms = cube_terms()
    print('density  embedded   single     double     isolated')
    for rho, row in zip(DENSITIES, terms):
        print(f'{rho:7.0f}  {row[0]:8.4f}  {row[1]:8.4f}   {row[2]:8.4f}   {sum(row):8.4f}')
    print(f'Finite two-power fit: {fitted_wall_coefficient(terms.sum(axis=1)):.6f}')
    print(f'Asymptotic formula:   {isolated_box_coefficient(3):.6f}')
