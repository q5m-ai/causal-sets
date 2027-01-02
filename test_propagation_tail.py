import math
import unittest

import numpy as np
from scipy.special import roots_legendre

from arithmetic_history import local_average, order_signal, packet, tangent
from propagation_tail import (compositions, displacement_density, glued, multiplier,
                              null_residue)


CONFORMAL = np.diag([-6., 2., 2., 2.])
EINSTEIN = np.diag([-1., 1., 1., 1.])


def integrate_sky(ricci, w, oscillatory=False):
    # Independent tensor product quadrature in null coordinates and on the sphere.
    z, weights = roots_legendre(9 if oscillatory else 52)
    if oscillatory:
        # Exact polynomial weights for 2*x^w dx on [0,1]. Solve at high precision
        # to avoid mistaking loss to rapid oscillations for a small geometric signal.
        from mpmath import mp
        with mp.workdps(45):
            nodes = [(1+mp.mpf(u))/2 for u in z]
            matrix = mp.matrix([[u**j for u in nodes] for j in range(len(z))])
            rhs = mp.matrix([2/(mp.mpc(w)+j+1) for j in range(len(z))])
            weights = np.array([complex(v) for v in mp.lu_solve(matrix, rhs)])
        w = 0
    x = (z[:, None]+1)/2
    y = x.T
    d, r, s = (x+y)/2, (y-x)/2, x*y
    pair = 1.5*np.outer(weights, weights)*((y-x)*(1-x)*(1-y))**2*s**w
    scalar = np.trace(EINSTEIN @ ricci)
    result = 0.
    for height, weight in zip(*roots_legendre(4)):
        for angle in np.arange(8)*math.pi/4:
            n = np.array([math.cos(angle), math.sin(angle), 0.])*math.sqrt(1-height**2)
            n[2] = height
            v = np.array([d, *(r*c for c in n)])
            num = scalar*s-6*np.einsum('ij,ikl,jkl->kl', ricci, v, v)
            result += weight*(pair*num**2).sum()/16
    return result


class PropagationTests(unittest.TestCase):
    def test_pair_multiplier(self):
        tensor = np.arange(16.).reshape(4, 4)/10
        for c in [EINSTEIN, CONFORMAL, tensor+tensor.T]:
            for w in [0., 1., 2., 5.+3j]:
                self.assertAlmostEqual(multiplier(c, w), integrate_sky(c, w), delta=3e-13)
        self.assertAlmostEqual(multiplier(CONFORMAL, 0.), 289/175)
        self.assertAlmostEqual(multiplier(EINSTEIN, 0.), 1/21)
        self.assertAlmostEqual(multiplier(EINSTEIN, -2.), 5.)
        self.assertAlmostEqual(multiplier(EINSTEIN, -3+1e-6)*1e-6, 100., delta=.001)

    def test_two_rates_from_displacements(self):
        for c, rate, residue in [(CONFORMAL, .25, 18/7), (EINSTEIN, .75, 100.)]:
            self.assertEqual(glued(c, -3.), 0.)
            num = glued(c, 96.)*math.exp(96*rate)
            ref = packet(tangent, [-1j*rate])[0].real**2*residue/4
            self.assertAlmostEqual(num, ref, delta=5e-9)
            self.assertAlmostEqual(math.log(glued(c, 96.)/glued(c, 100.))/4, rate, delta=2e-9)
            t, weights = roots_legendre(120)
            mass = 80*weights @ displacement_density(c, 80*(t+1))
            self.assertAlmostEqual(mass, multiplier(c, 0.), delta=1e-12)
        self.assertEqual(glued(np.zeros((4, 4)), 8.), 0.)

    def test_recover_null_obstruction(self):
        tensor = np.arange(16.).reshape(4, 4)/10
        for c in [EINSTEIN, CONFORMAL, tensor+tensor.T]:
            _, ref = local_average(c, .01)
            for z in [14.1347251417347, 21.02203963877]:
                phi = packet(tangent, [z])[0]
                exact = multiplier(c, -4j*z)
                integrated = integrate_sky(c, -4j*z, oscillatory=True)
                self.assertAlmostEqual(integrated, exact, delta=2e-18)
                forward = exact*phi**2
                back = multiplier(c, 0.)*abs(phi)**2
                value, gain, _ = null_residue(z, forward, back)
                self.assertAlmostEqual(value, ref, delta=2e-10)
                self.assertGreater(gain, 1e19)

    def test_unnamed_compositions(self):
        z = np.array([.1, 4., 14.1347])
        order = np.triu(np.ones((6, 6), bool), 1)
        forward, back = compositions(order, z)
        expected = np.zeros((2, len(z)), complex)
        for k in range(1, 5):
            entries = packet(order_signal(order[:k, :k]), z)
            expected[0] += (5-k)*entries**2*(k/6)**(-2j*z)
            expected[1] += (5-k)*abs(entries)**2
        np.testing.assert_allclose([forward, back], expected/30, rtol=1e-12)
        perm = [3, 0, 5, 1, 4, 2]
        np.testing.assert_allclose(compositions(order.T[np.ix_(perm, perm)], z), expected/30,
                                   rtol=1e-12)

    def test_domains(self):
        for bad in [np.eye(3), np.full((4, 4), np.nan), np.triu(np.ones((4, 4)))]:
            with self.assertRaises(ValueError):
                multiplier(bad, 0.)
        with self.assertRaises(ValueError):
            multiplier(CONFORMAL, -1.)
        with self.assertRaises(ValueError):
            null_residue(0., 1., 2.)
        with self.assertRaises(ValueError):
            glued(EINSTEIN, 1., 0)
        with self.assertRaises(ValueError):
            compositions(np.zeros((1, 1), bool), [1.])


if __name__ == '__main__':
    unittest.main()
