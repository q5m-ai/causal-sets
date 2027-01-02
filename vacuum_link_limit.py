"""Jacobi quadrature for the continuum readings in notes/vacuum-links.md."""

from itertools import product
from math import pi

import numpy as np
from scipy.special import poch, roots_legendre

from vacuum_links import Wave


def _moments(order):
    # Moments of the two null slacks and the two squared disk coordinates.
    shape = (1., 1., .5, .5)
    out = np.empty((4,)*order)
    for idx in product(range(4), repeat=order):
        out[idx] = np.prod(poch(shape, np.bincount(idx, minlength=4)))/poch(3., order)
    return out


class Integrals:
    """All v and transverse integrations are analytic; only u cuts remain."""

    def __init__(self, wave, order):
        if type(order) is not int or not 4 <= order <= 64:
            raise ValueError('use integer order in [4,64]')
        self.wave = wave
        x, w = roots_legendre(order)
        self.x, self.w = (x+1)/2, w/2
        self.full = self.volume(0., 1.)
        self.scale = pi/(3*np.sqrt(self.full))

    def cuts(self, start, end):
        a, b = np.asarray(start)[..., None], np.asarray(end)[..., None]
        s = a+(b-a)*self.x
        weights = self.w*(b-a)*self.wave.width(a, s)*self.wave.width(s, b)/self.wave.width(a, b)
        return s, weights

    def volume(self, start, end):
        return self.cuts(start, end)[1].sum(axis=-1)

    def cone(self, t, past):
        lo, hi = (0., t) if past else (t, 1.)
        s, weight = self.cuts(lo, hi)
        tip = np.asarray(t)[..., None]
        v = self.volume(s, tip) if past else self.volume(tip, s)
        return s, weight/np.sqrt(v)

    def first(self, t):
        return [self.cone(t, side)[1].sum(axis=-1) for side in (True, False)]

    def second(self, t):
        # Coefficient matrix of z^T M z, z the four barycentric variables.
        coefs = np.zeros((4, 4))
        f = self.wave.axes
        for j, past in enumerate((True, False)):
            s, w = self.cone(t, past)
            left, right = self.first(s)
            near, far = (left, right) if past else (right, left)
            odds = f(0., s)/f(s, 1.)
            tip = (f(0., t)/f(t, 1.))[:, None]
            d2 = odds/tip if past else tip/odds
            coefs[j] -= w @ far
            coefs[j, j] += w @ (near/2+far*(1-d2.sum(axis=0)/4))
            coefs[j, 2:] += d2 @ (far*w)
        return self.scale**2*coefs

    def summary(self):
        two, four = _moments(2), _moments(4)
        ts, weights = self.cuts(0., 1.)
        results = []
        for t in ts:
            i, j = self.first(t)
            first = self.scale*np.array([i, -j, 0., 0.])
            second = self.second(t)
            # Square roots of the observed predecessor/successor fractions.
            d = np.sqrt([self.volume(0., t), self.volume(t, 1.), 0., 0.])/np.sqrt(self.full)
            diff = d*np.array([1., -1., 0., 0.])
            reference = pi**2/3*(2*np.outer(diff, diff)-d[:, None])
            results.append([first @ two @ first,
                            *(np.einsum('ijkl,ij,kl', four, m, m)
                              for m in [second, second-reference])])
        return weights @ results/self.full


if __name__ == '__main__':
    print('front amplitude volume_ratio m2 m4 residual')
    for front, amplitude in [(False, 0.), (False, .2), (False, 1.), (True, 1.), (True, 9.)]:
        integrals = Integrals(Wave(amplitude, front), 20)
        print(front, amplitude, 6*integrals.full, *integrals.summary(), flush=True)
