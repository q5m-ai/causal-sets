import unittest
from math import log, pi

import numpy as np
from scipy.special import roots_legendre

from arithmetic_history import order_signal, packet
from exposure_price import incidence, price, scaled_bounds
from propagation_tail import compositions
from vacuum_link_limit import Integrals
from vacuum_links import Wave
from wave_exposure import _moment, wave_control


class ExposureTests(unittest.TestCase):
    def test_interval_and_witness_first(self):
        order = np.triu(np.ones((9, 9), bool), 1)
        order[1, 2] = order[2, 3] = order[5, 6] = False
        for gap in [0., .8451236338229648]:
            out = incidence(order, gap)
            # Independently enumerate a cube of ordered pairs and uniform event IDs.
            cube = np.zeros((9, 9, 9), complex)
            for i, j in zip(*np.nonzero(order)):
                ids = order[i] & order[:, j]
                if ids.any():
                    f = order_signal(order[np.ix_(ids, ids)])
                    u = ids.mean()
                    cube[i, j, ids] = packet(f, [gap])[0]**2*u**(-1-2j*gap)
            flat = cube[~np.eye(9, dtype=bool)]
            np.testing.assert_allclose(out.load, abs(flat).mean(axis=0), atol=1e-15)
            np.testing.assert_allclose(out.field, flat.mean(axis=0), atol=1e-15)
            self.assertAlmostEqual(out.field.mean(), compositions(order, [gap])[0, 0])
            self.assertAlmostEqual(out.blind_square, np.mean(abs(flat)**2))
            self.assertAlmostEqual(out.advance, np.sqrt(np.mean(abs(flat)**2, axis=1)).mean())
            self.assertLess(np.linalg.norm(out.load)/3, out.advance)
            idx = [1, 8, 2, 5, 6, 0, 3, 4, 7]
            rev = incidence(order.T[np.ix_(idx, idx)], gap)
            np.testing.assert_allclose(rev.field, out.field[idx], atol=1e-15)
            self.assertAlmostEqual(rev.advance, out.advance)

    def test_sparse_order(self):
        order = np.zeros((16, 16), bool)
        self.assertEqual(incidence(order).advance, 0.)
        order[:6, 6:] = True
        order[6, 7:] = True
        out = incidence(order)
        self.assertEqual(np.count_nonzero(out.load), 1)
        self.assertAlmostEqual(out.load[6]/4, out.advance)
        self.assertAlmostEqual(out.advance, 54/240*4*packet(order_signal(order[:1, :1]), [0.])[0].real**2)

    def test_tangent_prices_and_bounds(self):
        c = np.diag([-6., 2., 2., 2.])
        g = np.diag([-1., 1., 1., 1.])
        # Independent flat density in (d,s) with r used at the square root edge.
        a, w = roots_legendre(96)
        s = (.55+.45*a)[:, None]
        d = np.sqrt(s)+(1-np.sqrt(s))**2*((a+1)/2)**2/2
        r = np.sqrt(d*d-s)
        density = 48*r*(1-2*d+s)**2*.45*(1-np.sqrt(s))**2*(a+1)/4
        self.assertAlmostEqual(price(c, .1), w @ (density*(24*(d*d+s))**2/s) @ w, delta=1e-11)
        self.assertAlmostEqual(price(g, 1e-15), 1/3)
        self.assertAlmostEqual(price(c, 1e-18)-price(c, 1e-17), 18/7*log(10))
        lo, hi = scaled_bounds(c, 10**8)
        self.assertAlmostEqual(lo, 18.22559889, places=7)
        self.assertAlmostEqual(hi, 29.05145954, places=7)
        self.assertEqual(scaled_bounds(np.zeros((4, 4)), 100), (0., 0.))
        for m in [100, 10**8, 10**64]:
            lo, hi = scaled_bounds(g, m)
            self.assertLess(lo, hi)
            self.assertLessEqual(hi, 1/3+1e-12)

    def test_wave_span_and_pair_mass(self):
        x, w = roots_legendre(18)
        x, w = (1+x)/2, w/2
        for e in [.25, 1., 4.]:
            # Independent Jacobi integration: pair volume from one-event pasts.
            quad = Integrals(Wave(e, False), 18)
            t, density = quad.cuts(0., 1.)
            pair = density @ quad.volume(0., t)/(6*quad.full**2)
            coef, measured = wave_control(e)
            self.assertAlmostEqual(pair, measured, delta=1e-12)
            self.assertAlmostEqual(quad.summary()[0]*15/pi**2, _moment(1., e, x, w), delta=2e-11)
            self.assertAlmostEqual(coef, wave_control(e, 26)[0], delta=1e-11)
        self.assertAlmostEqual((4*wave_control(.125)[0]-wave_control(.25)[0])/3, 1/495, delta=2e-11)

    def test_domains(self):
        for bad in [np.eye(3), np.zeros((1, 1), bool), True]:
            with self.assertRaises(ValueError):
                incidence(bad)
        with self.assertRaises(ValueError):
            incidence(np.zeros((3, 3), bool), np.nan)
        with self.assertRaises(ValueError):
            price(np.eye(4), 0.)
        with self.assertRaises(ValueError):
            scaled_bounds(np.eye(4), 0)
        with self.assertRaises(ValueError):
            wave_control(0.)


if __name__ == '__main__':
    unittest.main()
