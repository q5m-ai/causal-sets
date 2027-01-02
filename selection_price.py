"""Flat sampling vs link-incidence scoring. See notes/selection-price.md."""

import math
from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ndtri

from causal_forks import _before, _diamond


@dataclass(frozen=True)
class Construction:
    # Each component is a complete three-level order of the given widths.
    blocks: tuple[tuple[int, int, int], ...]
    remaining: int
    links: int

    @property
    def slots(self):
        return (self.remaining//2) * (self.remaining-self.remaining//2)


def construct(n, profile):
    """Reserve exact nonlink counts; choose the remaining links freely."""
    if (type(n) is not int or n < 1 or not isinstance(profile, (list, tuple)) or not profile
            or any(type(x) is not int or x < 0 for x in profile)):
        raise ValueError('positive size and nonempty nonnegative integer profile required')
    links, *longer = profile
    blocks = []
    for j, count in enumerate(longer, 1):
        while count:
            a = math.isqrt(count)
            b, count = divmod(count, a)
            blocks.append((a, j, b))
            n -= a+j+b
            links -= j*(a+b)
    result = Construction(tuple(blocks), n, links)
    if n < 0 or not 0 <= links <= result.slots:
        raise ValueError('insufficient room for this construction')
    return result


def flat_loss(n, profile):
    """Whole bits in the uniform labelled flat-fraction upper bound."""
    result = construct(n, profile)
    if n < 5:
        raise ValueError('the sign-pattern bound requires at least five events')
    flat_bound = (6*(n-1))**(4*n)
    count = math.comb(result.slots, result.links)
    return max(0, (count//flat_bound).bit_length()-1)


def _threshold(slots, links):
    t = -float(ndtri(links/slots))
    return slots*math.exp(-t*t/2)/math.sqrt(2*math.pi), abs(t)


def gaussian_bounds(n, profile):
    """Analytic bounds (floating evaluation) on the mean maximum, in units A_N."""
    result = construct(n, profile)
    m, k = result.slots, result.links
    if not 0 < k < m or not 0 < profile[0] < n*(n-1):
        raise ValueError('require nontrivial link choices')
    estimate, t = _threshold(m, k)
    error = math.sqrt(k)*(t+math.sqrt(2*math.log(2*m)+2))
    upper, _ = _threshold(n*(n-1), profile[0])
    unit = profile[0]*math.sqrt(math.log(n))
    return max(0., estimate-error)/unit, upper/unit


def overlap(u):
    """Limiting best overlap at nonnegative score range u, not physical odds."""
    if not math.isfinite(u) or u < 0:
        raise ValueError('finite nonnegative range required')
    if u < .05:  # below binary64 even for the leading transformed term
        return 0.
    if u < 1.5:
        return 2*math.sqrt(2*math.pi)/u * sum(
            math.exp(-.5*(math.pi*(2*k+1)/u)**2) for k in range(8))
    if u > 10:
        return 1.
    return 1+2*sum((-1)**k * math.exp(-.5*(k*u)**2) for k in range(1, 10))


def log_moment(frequency):
    """Integrate the limiting response alone at 1/2 + i*frequency.

    Use integration by parts with the smaller tail on either side of 1.
    The step function at 1 contributes exactly 1.
    """
    if not math.isfinite(frequency) or abs(frequency) > 26:
        raise ValueError('require absolute frequency at most 26')
    s = .5+1j*frequency

    def integrand(x):
        tail = (x >= 0) - overlap(math.exp(x))
        return s*np.exp(s*x)*tail

    return 1 + sum(quad(integrand, left, right, complex_func=True,
                        epsabs=1e-11, epsrel=1e-11)[0]
                   for left, right in ((-3., 0.), (0., 2.5)))


def scan():
    """Scan the analytic limiting curve without zero data; not an exhaustive search."""
    previous = 0.
    for right in np.arange(.25, 26.01, .25):
        value = log_moment(right).imag
        if value*previous < 0:
            root = brentq(lambda g: log_moment(g).imag, right-.25, right)
            residual = abs(log_moment(root))
            if residual < 1e-11:
                yield root, residual
        previous = value


if __name__ == '__main__':
    print('N profile slots free_links loss_bits normalized_gaussian_bounds')
    for n in (512, 1024, 2048, 4096):
        points = _diamond(n, [20270115, n, 0])
        p = _before(points, points)
        sizes = (p.astype(float) @ p)[p].astype(int)
        counts = np.bincount(sizes, minlength=4)[:4].tolist()
        example = construct(n, counts)
        print(n, counts, example.slots, example.links, flat_loss(n, counts),
              *(round(v, 6) for v in gaussian_bounds(n, counts)), flush=True)
    for probability in (.1, .5, .9):
        print(probability, brentq(lambda u: overlap(u)-probability, .05, 10.))
    for frequency, error in scan():
        print('candidate frequency, complex residual', frequency, error)
