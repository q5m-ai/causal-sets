import math
import unittest

from mpmath import mp
import numpy as np
from scipy.special import roots_legendre

from arithmetic_history import (direction, flat, interval_cost, local_average,
                                order_signal, packet, prime_terms, tangent, window)
from order_response import link_operator
from vacuum_link_limit import Integrals
from vacuum_links import Wave


def conformal_variation(scale, depth=22):
    # Direct four-dimensional rectangle integral of the perturbed cone
    # and both source variations for Omega = 1 + eps*time^2.
    grid, weights = roots_legendre(depth)
    grid, weights = (grid+1)/2, weights/2
    x, y, a, b = np.ix_(grid, grid, grid, grid)
    a, b = x*a, y*b
    k = 2*math.pi*scale

    def solutions(u, v):
        def sol(t):
            return math.sqrt(6)*(np.exp(-t*u)-np.exp(-t*v))/(-np.expm1(-t))
        return sol(k), sol(-k)

    p, n = solutions(x, y)
    r, m = solutions(a, b)
    t, s = (x+y)/2, (a+b)/2
    dg = 2*(t*t-4/15)*math.sqrt(6)*(y-x)
    db = 7/5*(t*t+s*s)-4/5*t*s-8/15
    values = (p+n)*dg-k*x*y*db*(n*r-p*m)
    return np.einsum('ijkl,i,j,k,l', values, weights, weights, weights, weights)


class HistoryTests(unittest.TestCase):
    def test_other_curvature_direction(self):
        for scale in [.125, .5, 1., 2., 4.]:
            self.assertAlmostEqual(conformal_variation(scale), flat(math.log(scale))[1]/15,
                                   delta=8e-12)

        # Pure trace on the null screen (not a vacuum solution).
        class Isotropic(Wave):
            def frame(self, t):
                f = super().frame(t)
                f[1] = f[0]
                return f

        def moments(e):
            return Integrals(Isotropic(e, False), 7).summary()[:2]
        slopes = (moments(.001)-moments(-.001))/.002/moments(0.)
        np.testing.assert_allclose(slopes, [1/60, 23/600], rtol=0., atol=1e-9)

    def test_bulk_and_trace(self):
        metric = np.diag([-1., 1., 1., 1.])
        rest = np.array([1., 0., 0., 0.])
        boosts = [math.sqrt(2)*rest+s*e for s in [-1, 1] for e in np.eye(4)[1:]]
        for u in [rest, *boosts]:
            self.assertAlmostEqual(direction(12., 3*metric, u), 1/24)
        ricci = np.diag([-6., 2., 2., 2.])
        self.assertAlmostEqual(direction(12., ricci, rest), 1/15)
        tensor = np.arange(16.).reshape(4, 4)
        tensor = tensor+tensor.T
        scalar = np.trace(metric @ tensor)
        base = direction(scalar, tensor, rest)
        bank = sum(direction(scalar, tensor, u) for u in boosts)
        self.assertAlmostEqual(36*(14*base-bank), scalar)

    def test_zoom_before_cutoff(self):
        a, b = local_average(np.diag([-1., 1., 1., 1.]), 1e-20)
        self.assertAlmostEqual(a, 5., delta=2e-8)
        self.assertEqual(b, 0.)
        k = np.array([1., 1., 0., 0.])
        a, b = local_average(np.outer(k, k), 1e-20)
        self.assertAlmostEqual(b, 18/35)
        self.assertAlmostEqual(a*1e-10, b, delta=1e-8)
        # Angular average invariant under spatial rotation.
        y = np.r_[1., np.ones(3)/math.sqrt(3)]
        np.testing.assert_allclose(local_average(np.outer(y, y), 1e-20, 96),
                                   [a, b], rtol=1e-12, atol=0.)

    def test_explicit_formula(self):
        np.testing.assert_array_equal(window([-2., -1., 0., 1., 2.]), [0., 0., 1., 0., 0.])
        coarse = prime_terms(tangent, 128)
        fine = prime_terms(tangent, 512)
        np.testing.assert_allclose(coarse, fine, atol=2e-16, rtol=0.)
        self.assertAlmostEqual(fine.sum(), 7.066891268e-8, delta=2e-17)
        with mp.workdps(22):
            zeros = [float(mp.zetazero(i).imag) for i in range(1, 13)]
        partial = np.sum(abs(packet(tangent, zeros))**2)
        self.assertLess(abs(fine.sum()-partial), 4e-15)

    def test_from_unnamed_order(self):
        order = np.triu(np.ones((6, 6), bool), 1)
        a = link_operator(order).toarray()
        for x in [-.4, 0., .6]:
            full = np.linalg.solve(np.eye(6)+math.exp(x)*a, np.ones(6)).mean()
            target = window(x)*(full-flat(x)[0])
            self.assertAlmostEqual(order_signal(order)(x), target)
        perm = [3, 1, 0, 4, 5, 2]
        cost = interval_cost(order, .5, .55)
        inner = order_signal(order[1:-1, 1:-1])
        expected = prime_terms(inner).sum()/math.sqrt(4/6)/30
        self.assertGreater(expected, 0.)
        self.assertAlmostEqual(cost, expected)
        self.assertAlmostEqual(interval_cost(order.T[np.ix_(perm, perm)], .5, .55), cost)
        self.assertEqual(interval_cost(order, .5, .75), 0.)

    def test_domains(self):
        with self.assertRaises(ValueError):
            direction(0., np.eye(4), [0., 1., 0., 0.])
        with self.assertRaises(ValueError):
            prime_terms(tangent, 0)
        with self.assertRaises(ValueError):
            interval_cost(np.eye(2, dtype=bool), 1., .4)
        with self.assertRaises(ValueError):
            interval_cost(np.zeros((2, 2), bool), 1., 0.)


if __name__ == '__main__':
    unittest.main()
