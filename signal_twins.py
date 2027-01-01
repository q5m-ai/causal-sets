"""Signal gains from a causal order, not the BDG action. See notes/signal-twins.md.

Three separate calculations: order-only finite SVD, continuum quadrature,
and arithmetic of continuum gain multiplicities and their first variations.
The last one does not resolve millions of modes from a finite sprinkling.
"""

import math

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.linalg import svdvals
from scipy.optimize import minimize_scalar
from scipy.sparse.linalg import LinearOperator, svds
from scipy.special import roots_legendre


def _normalization(k):
    if not 0 <= k < 1:
        raise ValueError('require 0 <= k < 1')
    return -k/math.log1p(-k) if k else 1.


def sprinkle(count, k, rng):
    """Fixed count, i.e. Poisson conditional on N. Return v-ranks in u-order."""
    _normalization(k)
    a, b = rng.random((2, count))
    u = -np.expm1(a*math.log1p(-k))/k if k else a
    v = b/(1-k*u*(1-b))
    return v[u.argsort()].argsort().argsort()


def causal_operator(ranks):
    """The strict past sum divided by N, without an N by N matrix.

    Each comparable pair occurs in opposite children of exactly one block.
    Prefix differences implement the sums in either time direction. No
    interval weights, mode numbers or inter-event distances enter.
    """
    v = np.asarray(ranks)
    n = v.size
    if v.ndim != 1 or n < 2 or n & (n-1) or not np.array_equal(np.sort(v), np.arange(n)):
        raise ValueError('require a permutation with power-of-two length >= 2')
    levels = []
    for level in range(n.bit_length()-1):
        half = 1 << level
        blocks = v.reshape(-1, 2*half)
        base = np.arange(0, n, 2*half)[:, None]
        order = blocks.argsort(axis=1)
        lo = (base + order[order < half].reshape(-1, half)).ravel()
        hi = (base + order[order >= half].reshape(-1, half)).ravel()
        pos = order.argsort(axis=1).ravel()
        start = np.repeat(base.ravel()//2, half)
        own = np.tile(np.arange(half), len(base))
        # Number of opposite-child ranks strictly below this one.
        levels.append((lo, hi, start, start+pos[hi]-own, start+pos[lo]-own, half))

    def apply(x, reverse=False):
        x = x.reshape(n)
        out = np.zeros(n)
        prefix = np.empty(n//2+1)
        prefix[0] = 0
        for lo, hi, start, past, before, half in levels:
            if reverse:
                np.cumsum(x[hi], out=prefix[1:])
                out[lo] += prefix[start+half]-prefix[before]
            else:
                np.cumsum(x[lo], out=prefix[1:])
                out[hi] += prefix[past]-prefix[start]
        return out/n

    return LinearOperator((n, n), apply, rmatvec=lambda x: apply(x, True), dtype=float)


def sampled_gains(ranks, modes=3):
    operator = causal_operator(ranks)
    if not 1 <= modes < operator.shape[0]:
        raise ValueError('require 1 <= modes < count')
    v0 = np.random.default_rng(17).normal(size=len(ranks))
    return svds(operator, k=modes, v0=v0, return_singular_vectors=False)[::-1]


def separation_trials(count, trials=256, seed=20270101):
    """Fresh draws for the two fixed model classes, not training data.

    Return ordered (flat, expanding) vectors of relative twin gaps. Use
    the 6% pilot rule unchanged. The event count is identical in both.
    """
    rng = np.random.default_rng([seed, count])
    gaps = np.empty((2, trials))
    for row, k in zip(gaps, (0., .5)):
        for j in range(trials):
            values = sampled_gains(sprinkle(count, k, rng))
            row[j] = 1-values[2]/values[1]
    return gaps


def volterra_grid(order):
    """Nodes, weights and the integrated Lagrange basis in weighted coordinates."""
    nodes, weights = roots_legendre(order)
    u, weights = (nodes+1)/2, weights/2
    polynomials = legvander(nodes, order)
    integrals = np.column_stack([u, (polynomials[:, 2:]-polynomials[:, :-2])/2])
    volterra = np.sqrt(np.outer(weights, weights)) * (integrals @ polynomials[:, :-1].T)
    return u, weights, volterra


def continuum_gains(k, order=20):
    """Independent discretization by integrating Lagrange polynomials.

    Returns singular values in descending order. Only the resolved leading
    ones should be used. Check by increasing the quadrature order.
    """
    scale = _normalization(k)
    u, _, volterra = volterra_grid(order)
    factor = np.sqrt(scale)/(1-k*np.outer(u, u).ravel())
    return svdvals(factor[:, None]*np.kron(volterra, volterra)*factor[None, :])


def multiplicities(limit):
    """Count ordered pairs of one-axis modes. No prime or zero list."""
    if not isinstance(limit, int) or limit < 1:
        raise ValueError('require a positive integer cutoff')
    mult = np.zeros(limit+1, dtype=np.int64)
    for a in range(1, math.isqrt(limit)+1, 2):
        # b = a, a+2, ... ; count the swapped pair except on the diagonal.
        mult[a*a::2*a] += 2
        mult[a*a] -= 1
    return mult


def tensor_prices(mult):
    """Exact and vanishing-relative-error spectral rates in normalized bits."""
    m = np.asarray(mult, dtype=float)
    if m.ndim != 1 or not np.any(m) or not np.all(np.isfinite(m) & (m >= 0) & (m == np.floor(m))):
        raise ValueError('expected nonnegative integer multiplicities, not all zero')
    m = m[m > 0]
    z2, z3 = (m**2).sum(), (m**3).sum()
    return math.log2(z2), math.log2(z3)-float(np.dot(m**3/z3, np.log2(m)))


def doublets(mult):
    """Return inverse gains, first relative gap slopes and fast/slow tags.

    Evaluate the elementary cosine integrals, not a character lookup.
    Sign +1 means slower than the fourth-power reference.
    """
    p = np.flatnonzero(np.asarray(mult) == 2)
    if np.any((p < 3) | (p % 2 == 0)):
        raise ValueError('not the continuum multiplicity array')

    def moment(j):
        return ((-1.)**j-1)/(math.pi*j)**2

    gaps = 4*(moment((p-1)//2)+moment((p+1)//2))**2
    return p, gaps, np.sign(256/math.pi**4-p.astype(float)**4*gaps)


def band_readings(mult, scales):
    """Normalized slow minus fast and its log-derivative (repeat) version.

    Both use a smooth window in inverse gain; powers above the supplied
    cutoff are omitted too. These are derived continuum statistics.
    """
    x = np.asarray(scales, dtype=float)
    if x.ndim != 1 or not np.all(np.isfinite(x) & (x > 0)):
        raise ValueError('expected a vector of finite positive scales')
    p, _, signs = doublets(mult)
    logs = np.log(p)
    locations, weights = [], []
    powers = p.copy()
    k = 1
    while len(powers):
        size = len(powers)
        locations.append(powers)
        weights.append(logs[:size]*signs[:size]**k)
        # Keep only powers <= limit; the bases are sorted.
        good = powers <= (len(mult)-1)//p[:size]
        powers = powers[good]*p[:size][good]
        k += 1
    if not locations:
        return np.zeros_like(x), np.zeros_like(x)
    r, weights = np.log(np.concatenate(locations)), np.concatenate(weights)
    raw, repeated = [], []
    for a in x:
        terms = weights / np.cosh(2*(r-math.log(a)))**2 / math.sqrt(a)
        raw.append(terms[:len(p)].sum())
        repeated.append(terms.sum())
    return np.array(raw), np.array(repeated)


def dominant_frequency(log_scales, signal):
    """Hann-window scan in [1,20], then refine the largest peak."""
    x = np.asarray(log_scales, dtype=float)
    y = np.asarray(signal, dtype=float)
    if (x.ndim != 1 or len(x) < 3 or x.shape != y.shape or not np.all(np.isfinite(y))
            or not np.all(np.isfinite(x)) or not np.all(np.diff(x) > 0)):
        raise ValueError('expected paired increasing log scales and finite readings')
    windowed = y*np.hanning(len(x))

    def power(t):
        return abs(windowed @ np.exp(1j*t*x))

    t = max(np.linspace(1, 20, 381), key=power)
    return minimize_scalar(lambda u: -power(u), bounds=(max(1, t-.05), min(20, t+.05)),
                           method='bounded').x


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', action='store_true', help='also run the fixed 6%% separation test')
    args = parser.parse_args()
    print('Continuum: inverse gains relative to the strongest')
    for k in (0, .25, .5, .75):
        values = continuum_gains(k)
        print(f'{k:.2f}', (values[0]/values[:10]).round(6))
    rng = np.random.default_rng(1307)
    print('Conditioned sprinklings: second and third gains / first')
    for k in (0, .75):
        values = sampled_gains(sprinkle(16384, k, rng))
        print(f'{k:.2f}', (values[1:]/values[0]).round(6))
    mult = multiplicities(2**20)
    p, gaps, _ = doublets(mult)
    print('First doublets:', p[:6], 'relative split slopes:', gaps[:6])
    for limit in (15, 1000, 1000000):
        print('Tensor rates through', limit, tensor_prices(mult[:limit+1]))
    scales = np.geomspace(20, 10000, 256)
    raw, repeated = band_readings(mult, scales)
    print('Fast excess (min/max on sampled grid):', -raw.max(), -raw.min())
    print('Strongest repeat frequency:', dominant_frequency(np.log(scales), repeated))
    if args.trials:
        for count in (256, 4096):
            flat, curved = separation_trials(count)
            print(f'{count} events, correct out of {len(flat)} per class:',
                  'flat', np.sum(flat <= .06), 'expanding', np.sum(curved > .06),
                  'median gaps', np.median(flat), np.median(curved))
