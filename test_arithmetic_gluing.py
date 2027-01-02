import math
import unittest

from mpmath import mp
import numpy as np
from scipy.integrate import quad

from arithmetic_gluing import (after_power, lag_kernel, residue_coefficient, reversal,
                               single_line)
from arithmetic_history import packet, prime_terms, tangent
from test_vacuum_links import boundary_action
from vacuum_links import Wave


class GluingTests(unittest.TestCase):
    def test_translated_intersection(self):
        self.assertAlmostEqual(lag_kernel(0.), prime_terms(tangent).sum(), delta=1e-17)
        with mp.workdps(22):
            zeros = np.array([float(mp.zetazero(i).imag) for i in range(1, 13)])
        weights = abs(packet(tangent, zeros))**2
        for lag in [0., .05, .1, .11000324, .15, .2, .25]:
            cross = lag_kernel(lag)
            self.assertAlmostEqual(lag_kernel(-lag, 128), cross, delta=2e-17)
            self.assertAlmostEqual(np.cos(lag*zeros) @ weights, cross, delta=4e-15)
        self.assertAlmostEqual(reversal(), .1100032433, delta=1e-10)
        self.assertLess(lag_kernel(.2), 0.)

    def test_single_line_subtraction(self):
        # Remove the endpoint value before integrating in -log s; add it back by continuation.
        for ordinate in [1., 14.1347251417347, -21.02203963877]:
            z = -2j*ordinate

            def integrand(t):
                s = math.exp(-t)
                u = math.sqrt(1-s)
                return s*(u-1/(1+u))*np.exp(-z*t)

            value = sum(quad(integrand, k, k+1, complex_func=True, epsabs=2e-13,
                             epsrel=2e-13)[0] for k in range(38))
            self.assertAlmostEqual(value+1/z, single_line(ordinate), delta=1e-13)

    def test_log_contact(self):
        for cut in [.9, .6, .1, .01, .001]:
            whole = quad(lambda s: (1+s)**2*math.sqrt(1-s)/s**2, cut, 1,
                         epsabs=1e-12, epsrel=1e-12)[0]
            self.assertAlmostEqual(after_power(cut), whole-1/cut, delta=4e-12)
        self.assertAlmostEqual(after_power(1e-10/4)-after_power(1e-10), 3*math.log(2), delta=1e-10)
        for sky in np.eye(3):
            self.assertEqual(residue_coefficient(np.diag([-1., 1., 1., 1.]), sky), 0.)
            self.assertEqual(residue_coefficient(np.diag([-6., 2., 2., 2.]), sky), 576.)

    def test_wave_symmetries(self):
        for front in [False, True]:
            wave = Wave(8., front)
            points = wave.sprinkle(149, 4269)
            points = points[points[:, 0].argsort()]
            original = boundary_action(wave, points)
            _, _, b, db = wave.frame(points[:, 0]).transpose((1, 0, 2))
            b, db = [frame.T*[.13, -.73] for frame in (b, db)]
            shifted = points.copy()
            shifted[:, 1] += (db*(points[:, 2:]+b/2)).sum(axis=1)
            shifted[:, 2:] += b
            np.testing.assert_array_equal(boundary_action(wave, shifted), original)
            scaled = shifted*[1., .04, .2, .2]
            np.testing.assert_array_equal(boundary_action(wave, scaled), original)

    def test_domains(self):
        for lag in [.26, -.26, np.nan]:
            with self.assertRaises(ValueError):
                lag_kernel(lag)
        with self.assertRaises(ValueError):
            single_line(0.)
        with self.assertRaises(ValueError):
            after_power(0.)
        with self.assertRaises(ValueError):
            residue_coefficient(np.eye(4), np.ones(3))


if __name__ == '__main__':
    unittest.main()
