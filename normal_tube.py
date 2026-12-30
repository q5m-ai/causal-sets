"""Finite diagnostics for notes/normal-tube-limit.md, not limit certificates."""

from math import exp, gamma, pi, sin

from scipy.integrate import quad
from scipy.special import gammainc

from dimension_kernels import interval_coefficient


def plane_profile(d, t):
    """Signed density-one G_d by beta inversion (moderate arguments only)."""
    if not 0 <= t <= 5:
        raise ValueError("profile quadrature is for 0 <= t <= 5")
    c = float(interval_coefficient(d))
    scale = d * c**(2/d) / gamma(2/d)
    if d % 2:
        return scale * t * exp(-c*t**d)

    def derivative(theta):
        u = t * sin(theta)
        z = c*u**d
        return scale * u * (2 - d*z) * exp(-z)

    return quad(derivative, 0, pi/2, epsabs=1e-12)[0]


def tent_strip(epsilon, *, levels=60):
    """3D flat null tents: (tube area / epsilon, action), per unit rim length.

    Each block [r,4r] has roof h=s-r/2 then h=6r-s, s=1-|x|.
    Integrate (1-s) G_3(h/epsilon)/epsilon exactly on each linear piece
    via incomplete gamma functions, not a mesh trying to resolve all folds.
    The omitted strip has width 4**(-levels); the normalized tube error is
    at most that width / epsilon and the action error at most this times max G_3.
    """
    if epsilon <= 0 or levels < 1:
        raise ValueError("positive scale and at least one level required")
    c = pi/12
    tube = action = 0.0
    for j in range(1, levels + 1):
        r = 4.0**(-j)
        # s = intercept + slope*h, integrated in order of increasing h.
        for intercept, slope, low in ((r/2, 1, r/2), (6*r, -1, 2*r)):
            high = 11*r/4
            end = max(low, min(epsilon, high))
            tube += (end-low) * (1-intercept-slope*(low+end)/2)
            a, b = c*(low/epsilon)**3, c*(high/epsilon)**3
            mass = gammainc(2/3, b) - gammainc(2/3, a)
            first = (exp(-a) - exp(-b)) / (c**(1/3) * gamma(2/3))
            action += (1-intercept)*mass - slope*epsilon*first
    return tube/epsilon, action


if __name__ == "__main__":
    print("scale               tube/scale        action   (per unit rim length)")
    for j in (2, 6, 12):
        for phase in (1/2, 11/16):
            eps = phase * 4**(-j)
            tube, action = tent_strip(eps)
            print(f"{eps:14.7g} {tube:16.9f} {action:14.9f}")
