import math
import unittest

import mpmath as mp
import numpy as np

from link_spectrum import measure, response
import wave_response as wave


class WaveTests(unittest.TestCase):
    def test_flat_modes_and_continued_fraction(self):
        n = np.arange(1, 9)
        vals, weights = wave.radial_measure(0.)
        self.assertAlmostEqual(weights[-1], 0.)
        np.testing.assert_allclose(vals[-2:-10:-1], 1/n, atol=1e-13, rtol=0.)
        np.testing.assert_allclose(2*weights[-2:-10:-1], 6/(math.pi*n)**2, atol=1e-13, rtol=0.)
        j = np.arange(1, 80)
        edges = math.pi/np.sqrt((2*j+1)*(2*j+3))
        for t in [.1, 1., 2., 4., 16.]:
            self.assertAlmostEqual(response(edges, t), wave._flat_and_tangent(t)[0], places=12)

    def test_common_scale(self):
        # Two independent real normals per conjugate pair. Compare the
        # projected characteristic function with the unit logistic one.
        for m in [4, 16, 64, 256]:
            j = np.arange(1, m)
            edges = math.pi/np.sqrt((2*j+1)*(2*j+3))
            lam, _ = measure(edges)
            tail = math.pi**2/(2*m+1)
            self.assertAlmostEqual(math.pi**2/3-lam @ lam, tail)
            for u in [.3, 1., 2.]:
                projected = np.exp(-np.log1p((u*lam)**2).sum()/2)
                limit = math.pi*u/math.sinh(math.pi*u)
                self.assertGreater(projected, limit)
                self.assertLess(projected-limit, u*math.sqrt(tail))

    def test_curvature_from_full_weights(self):
        t = np.array([.25, 1., 2., 4.])
        r0, d = wave._flat_and_tangent(t)
        slopes = []
        for k in [.001, .0005]:
            h = 2*math.sqrt(k)/(1+math.sqrt(k))
            lam, mass = wave.radial_measure(h)
            r = (1/(1+(t[:, None]*lam)**2)) @ mass
            slopes.append(np.r_[(r-r0)/k, (lam[-2]-1)/k, (2*lam[-3]-1)/k, mass[-1]/k**2])
        target = np.r_[d, 1/6-1/(2*math.pi**2), 1/6-1/(8*math.pi**2), 1/180]
        np.testing.assert_allclose(2*slopes[1]-slopes[0], target, rtol=0, atol=5e-8)
        a, b = wave.radial_measure(.8, 48)
        x, y = wave.radial_measure(.8, 96)
        np.testing.assert_allclose(a[-5:], x[-5:], atol=2e-13, rtol=0.)
        np.testing.assert_allclose(b[-5:], y[-5:], atol=2e-13, rtol=0.)
        self.assertGreater(b[-1], .001)

    def test_integral_against_independent_special_functions(self):
        with mp.workdps(40):
            for g in [0., .5, 3., 6., 11., 14.1, 20., 25., 26., -8.5]:
                s = mp.mpc(.5, g)
                z = 2-s
                factor = 6/mp.pi**2*(1-2**(-z))*(1-2**(1-z))*mp.pi/(8*mp.sin(mp.pi*z/8))
                expected = [factor*mp.zeta(s), factor/6*((s-1)*mp.zeta(s)
                                                        -3*(3+s)/mp.pi**2*mp.zeta(s+2))]
                np.testing.assert_allclose(wave.transform(g), np.asarray(expected, complex),
                                           rtol=0, atol=3e-13)

    def test_scan(self):
        found = list(wave.scan())
        self.assertEqual(len(found), 3)
        for n, (freq, error, slope) in enumerate(found, 1):
            self.assertLess(abs(freq-float(mp.zetazero(n).imag)), 2e-7)
            self.assertLess(error, 1e-11)
            self.assertGreater(slope, 3e-5)

    def test_short_window(self):
        frequencies = np.array([2., 14., 26.])
        j = np.arange(1, 192)
        edges = math.pi/np.sqrt((2*j+1)*(2*j+3))
        np.testing.assert_allclose(wave.truncated(frequencies, edges),
                                   wave.truncated(frequencies), atol=2e-13, rtol=0.)
        self.assertGreater(abs(wave.truncated(14.)-wave.transform(14.)[0]), 1e-6)

    def test_domains(self):
        for x in [-7., np.nan, 26.]:
            with self.assertRaises(ValueError):
                wave.window(x)
        for h, m in [(.9, 64), (-.01, 32), (.1, 257), (0., 0), (.1, 2.5)]:
            with self.assertRaises(ValueError):
                wave.radial_measure(h, m)
        for g in [np.inf, 26.1, -27., np.nan]:
            with self.assertRaises(ValueError):
                wave.transform(g)


if __name__ == '__main__':
    unittest.main()
