"""BDG action across a past/future cut; see notes/diamond-gluing.md.

crossing_layers uses only finite orders. crossing_layer_means instead uses
Poisson interval probabilities in the fixed round 4D Minkowski diamond.
Neither defines a quantum amplitude.
"""

import math

import numpy as np
from numpy.polynomial.legendre import leggauss

from calculations import null_cap_action
from null_mixed import ACTION_CONSTANT, INTERVAL_CONSTANT, SineMixedCap


def _strict_order(order):
    order = np.asarray(order)
    if (order.dtype != bool or order.ndim != 2 or order.shape[0] != order.shape[1]
            or order.diagonal().any() or ((order @ order) & ~order).any()):
        raise ValueError("expected a square Boolean, irreflexive, transitive order")
    return order


def crossing_layers(past, future, bridges):
    """Count crossing pairs with 0,1,2,3 strictly intermediate elements.

    past and future are Boolean strict order matrices (not Hasse diagrams).
    bridges[i,j] joins past event i to future event j. The actual crossing
    links suffice; transitively redundant bridges do not affect the result.
    No future-to-past relations are allowed. Intended for small finite orders.
    """
    past, future = _strict_order(past), _strict_order(future)
    bridges = np.asarray(bridges)
    if bridges.dtype != bool or bridges.shape != (len(past), len(future)):
        raise ValueError("bridges must be a Boolean past-by-future matrix")
    # Boolean products: several routes between the same endpoints give one pair.
    cross = ((past | np.eye(len(past), dtype=bool)) @ bridges
             @ (future | np.eye(len(future), dtype=bool)))
    # Integer products: count intermediate events, not routes through bridges.
    incidence = cross.astype(np.int64)
    interior = (past @ incidence + incidence @ future)[cross]
    return tuple(int(np.count_nonzero(interior == k)) for k in range(4))


def cross_action(rho, layers):
    """Signed normalized contribution (whole minus parts), for counts or means."""
    if not math.isfinite(rho) or rho <= 0:
        raise ValueError("density must be finite and positive")
    x0, x1, x2, x3 = layers
    return ACTION_CONSTANT / math.sqrt(rho) * (-x0 + 9*x1 - 16*x2 + 8*x3)


def crossing_layer_means(nu, order=48):
    """Direct positive-layer quadrature at nu = rho * waist_radius**4.

    Integrate displacements with opposite-side endpoints, not a subtraction
    of two actions. Geometry below is in units of the waist radius. Fixed
    Gauss rules and signed subtraction are for moderate nu, not asymptotics.
    """
    if not 0 < nu <= 256:
        raise ValueError("direct quadrature supports 0 < rho * radius**4 <= 256")
    if type(order) is not int or order < 4:
        raise ValueError("quadrature order must be an integer >= 4")
    nodes, weights = leggauss(order)
    u, weights = (nodes + 1) / 2, weights / 2
    means = np.zeros(4)
    for start in (0, 1):  # split the change in overlap formula at time lag 1
        w = start + u[:, None]
        bound = np.minimum(w, 2 - w)
        r = bound * u[None, :]
        sigma = (w - r) * (w + r)
        tip_sigma = (2 - w - r) * (2 - w + r)
        if start == 0:
            # Factor tip_sigma**2 - 16*(1-w)**4 to avoid cancellation.
            overlap = INTERVAL_CONSTANT * (4*w*(1-w) + sigma) * (tip_sigma + 4*(1-w)**2)
        else:
            overlap = INTERVAL_CONSTANT * tip_sigma**2
        z = INTERVAL_CONSTANT * nu * sigma**2
        pairs = (4 * math.pi * nu**2 * weights[:, None] * weights[None, :]
                 * bound * r**2 * overlap * np.exp(-z))
        for k in range(4):
            if k:
                pairs = pairs * z / k
            means[k] += pairs.sum()
    return tuple(float(x) for x in means)


if __name__ == "__main__":
    radius = 1.0
    area = 4 * math.pi * radius**2
    cap = SineMixedCap(T=radius, epsilon=0)
    print("Unit waist radius. Normalized mean actions divided by waist area.")
    print("     rho        whole         half   whole-2*half   direct cross")
    for rho in (1, 16, 100, 10**4, 10**8, 10**12):
        whole = float(null_cap_action(rho, 2*radius, 2*radius))
        half = cap.action(rho)
        direct = (f"{cross_action(rho, crossing_layer_means(rho))/area:13.8f}"
                  if rho <= 256 else "            —")
        print(f"{rho:8g} {whole/area:12.8f} {half/area:12.8f} "
              f"{(whole-2*half)/area:14.8f} {direct}")
