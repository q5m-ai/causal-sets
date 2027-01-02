import math
import unittest

from mpmath import mp
import numpy as np
from scipy.integrate import quad

from arithmetic_balance import (coefficients, length_change, lines, log_packet,
                                radial_check, trace_integral)
from link_spectrum import couplings, link_operator, measure


class BalanceTests(unittest.TestCase):
    def test_log_density_on_one_order(self):
        order = np.triu(np.ones((8, 8), bool), 1)
        edges = couplings(link_operator(order), len(order))
        nodes, weights = measure(edges)
        nodes = np.r_[nodes, 0.]
        weights = np.r_[.9*weights, .1]
        frequencies = np.array([0., 1.5, -3., 14.13472514])
        result = log_packet(nodes, weights, frequencies)

        def density(x):
            z = np.exp(2*x)*nodes**2
            return weights @ (2*z/(1+z)**2)

        for q, target in zip(frequencies, result):
            def reading(part):
                return quad(density, -30., 30., weight=part, wvar=q, epsabs=1e-14,
                            epsrel=1e-13, limit=150)[0]
            self.assertLess(abs(reading('cos')+1j*reading('sin')-target), 2e-14)
        self.assertAlmostEqual(result[0].real, .9)
        self.assertEqual(log_packet([0.], [1.], [0.])[0], 0.)

    def test_tangent_from_real_scale_integrals(self):
        # Integrate -R' and -h' directly in log scale instead of using the Mellin formula.
        with mp.workdps(47):
            q = mp.zetazero(1).imag

            def integrand(x):
                a = mp.pi*mp.exp(x)
                r = 3*(a*mp.coth(a)-1)/a**2
                h = 3/a**2-3/mp.sinh(a)**2-r**2
                minus_dr = r-r**2-h
                minus_dh = 6/a**2-6*a*mp.coth(a)/mp.sinh(a)**2-2*r*minus_dr
                return mp.exp(1j*q*x)*(minus_dr+1j*minus_dh)
            integral = mp.quad(integrand, list(range(-23, 46, 4)), method='gauss-legendre')
        _, p, h = lines()
        self.assertLess(abs(complex(integral)-p[0]-1j*h[0]), 1e-16)
        self.assertAlmostEqual(coefficients()[3], 1351.63982021949, delta=1e-9)
        self.assertLess(coefficients(dilation=1.2)[3], -9094.)
        self.assertLess(abs(radial_check(128)-coefficients()[1]/coefficients()[0]), .01)

    def test_one_coherent_length(self):
        q, p, h = lines()
        for delta, lag in [(.1, -.3), (-.04, .02), (0., .4)]:
            y = .5*(p+delta*h)*(np.exp(.13j*q)+np.exp(1j*(.13+lag)*q))
            expected = np.vdot(y, y).real-np.vdot(p, p).real
            self.assertAlmostEqual(length_change(delta, lag), expected, delta=1e-30)

    def test_trace_without_a_frame(self):
        _, c, _, k = coefficients()
        g = np.diag([-1., 1., 1., 1.])
        v = np.array([.02, .01, -.03, -.01])
        ric = np.arange(16).reshape(4, 4)/16
        ric = ric+ric.T
        boost = np.eye(4)
        boost[:2, :2] = [[math.sqrt(2), 1.], [1., math.sqrt(2)]]
        for tensor, gradient in [(ric, v), (g, 0*v), (0*g, v), (0*g, [.02, .02, 0., 0.]),
                                 (k*np.outer(v, v), v)]:
            expected = np.trace(g @ tensor)-k*np.dot(gradient, g @ gradient)
            for b in (np.eye(4), boost):
                answer = -36*trace_integral(b.T @ tensor @ b, b.T @ gradient, 1e-5)/c
                self.assertAlmostEqual(answer, expected, delta=2e-8)

    def test_domains(self):
        with self.assertRaises(ValueError):
            lines(0)
        with self.assertRaises(ValueError):
            log_packet([1.], [1., 2.], [2.])
        with self.assertRaises(ValueError):
            trace_integral(np.eye(4), [0., 0.], .1)
        with self.assertRaises(ValueError):
            radial_check(5)


if __name__ == '__main__':
    unittest.main()
