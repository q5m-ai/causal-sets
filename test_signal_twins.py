"""Numerical and finite checks for notes/signal-twins.md; no proof of RH."""

from fractions import Fraction as Q
import math
import unittest

from mpmath import mp
import numpy as np
import sympy as sp

from signal_twins import (
    band_readings, causal_operator, continuum_gains, dominant_frequency,
    doublets, multiplicities, sampled_gains, sprinkle, tensor_prices,
)


class SignalTwinsTests(unittest.TestCase):
    def test_order_and_relabeling(self):
        rng = np.random.default_rng(51)
        for k in (0, .35, .75):
            ranks = sprinkle(128, k, rng)
            # Future rows and past columns. Jointly permute the event labels.
            matrix = np.tril(ranks[:, None] > ranks[None, :], -1)/128
            perm = rng.permutation(128)
            dense = np.linalg.svd(matrix[np.ix_(perm, perm)], compute_uv=False)
            op = causal_operator(ranks)
            x = rng.normal(size=128)
            np.testing.assert_allclose(op @ x, matrix @ x, atol=1e-14)
            np.testing.assert_allclose(op.T @ x, matrix.T @ x, atol=1e-14)
            np.testing.assert_allclose(sampled_gains(ranks, 10), dense[:10], atol=1e-13)

    def test_density_and_first_doublet(self):
        # The marginal ranks are uniform for EVERY geometry. Test the joint
        # ordering using an independent integral for the related pair fraction.
        rng = np.random.default_rng(1307)
        for k, expected in ((0, [1/3, 1/3]), (.75, [.336288423, .266990187])):
            ranks = sprinkle(16384, k, rng)
            gains = sampled_gains(ranks)
            np.testing.assert_allclose(gains[1:]/gains[0], expected, atol=.012)
            past = causal_operator(ranks) @ np.ones(len(ranks))
            # At (u,v) the normalized lower rectangle has volume
            # -log(1-k*u*v)/(-log(1-k)), with flat limit u*v.
            nodes, weights = np.polynomial.legendre.leggauss(30)
            uv = np.outer(nodes+1, nodes+1)/4
            c = -k/math.log1p(-k) if k else 1
            rectangle = -np.log1p(-k*uv)*c/k if k else uv
            target = np.sum(rectangle*c/(1-k*uv)**2*np.outer(weights, weights))/4
            self.assertAlmostEqual(past.sum()/(len(ranks)-1), target, delta=.006)

    def test_continuum_and_curvature_splitting(self):
        flat = continuum_gains(0)
        expected = [1, 3, 3, 5, 5, 7, 7, 9, 9, 9, 11, 11, 13, 13]
        np.testing.assert_allclose(flat[0]/flat[:14], expected, rtol=2e-9)
        self.assertAlmostEqual(flat[0], 4/math.pi**2, places=13)
        starts = np.array([1, 3, 5, 10, 12])

        def slopes(k):
            g = continuum_gains(k)
            gaps = (g[starts]-g[starts+1])/flat[starts]
            return np.r_[g[0]/flat[0]-1, gaps]/k

        # One-sided Richardson extrapolation. No use of the cosine moment
        # or doublet formula in solving the curved integral equation.
        measured = 2*slopes(.0001)-slopes(.0002)
        p, prediction, _ = doublets(multiplicities(13))
        self.assertEqual(p.tolist(), [3, 5, 7, 11, 13])
        np.testing.assert_allclose(measured, np.r_[8/math.pi**4, prediction], atol=5e-9, rtol=0)
        self.assertAlmostEqual(prediction[0]/prediction[1], 81)
        self.assertAlmostEqual(prediction[1], prediction[2])
        np.testing.assert_allclose(continuum_gains(.75, 16)[:5], continuum_gains(.75)[:5], atol=1e-8)

    def test_tensor_rates_and_types(self):
        mult = multiplicities(15)
        exact, approx = tensor_prices(mult)
        self.assertAlmostEqual(2**exact, 46)
        self.assertLess(approx, exact)
        m = mult[mult > 0]
        p, q = m**3/np.sum(m**3), m**2/np.sum(m**2)
        self.assertAlmostEqual(exact-approx, np.sum(p*np.log2(p/q)))
        # Two colors of blocks with sizes 1 and 2. Group all 2**n words by
        # type, both for spectral value and for squared Frobenius norm.
        for n in (1, 5, 13):
            for power in (2, 3):
                self.assertEqual(sum(math.comb(n, k)*(2**k)**power for k in range(n+1)),
                                 (1+2**power)**n)
        self.assertEqual(tensor_prices([2, 2]), (3, 3))

    def test_spectral_dirichlet_series_and_tags(self):
        m = multiplicities(65536)
        p, _, signs = doublets(m)
        self.assertEqual(p.tolist(), list(sp.primerange(3, len(m))))
        np.testing.assert_array_equal(signs, np.where(p % 4 == 1, 1, -1))
        s = 4.25+2.1j
        odd = lambda t: (1-2**(-t))*complex(mp.zeta(t))
        series = np.sum(m[1:]**2/np.arange(1, len(m))**s)
        self.assertLess(abs(series-odd(s)**4/odd(2*s)), 3e-14)

    def test_band_sums_against_independent_arithmetic(self):
        x = np.geomspace(6, 90, 12)
        m = multiplicities(1024)
        first, total = band_readings(m, x)
        oracle = np.zeros_like(x)
        for i in range(1, 1025, 2):
            f = sp.factorint(i)
            if len(f) != 1:
                continue
            base = next(iter(f))
            weight = math.log(base)*(-1)**((i-1)//2)
            oracle += weight*4*(i/x)**4/(1+(i/x)**4)**2/np.sqrt(x)
        np.testing.assert_allclose(total, oracle, atol=3e-14, rtol=0)
        self.assertTrue(np.all(first < 0))

    def test_frequency_and_independent_trace(self):
        # Estimate the peak from the continuum channel sums first. Only
        # then solve the Dirichlet equation for a separate trace prediction.
        scales = np.geomspace(20, 10000, 256)
        raw, total = band_readings(multiplicities(2**20), scales)
        self.assertLess(raw.max(), -.14)
        t = dominant_frequency(np.log(scales), total)
        self.assertAlmostEqual(t, 6.021, delta=.001)
        with mp.workdps(24):
            beta = lambda s: mp.dirichlet(s, [0, 1, 0, -1])
            roots = [complex(mp.findroot(beta, .5+1j*y)) for y in (t, 10.25, 13)]
        self.assertLess(abs(roots[0].imag-t), .0003)
        wave = -np.pi/(2*np.sqrt(2))*scales**-1.5  # first trivial zero
        for s in roots:
            self.assertAlmostEqual(s.real, .5)
            wave -= 2*np.real((np.pi*s/4)/np.sin(np.pi*s/4)*scales**(s-.5))
        self.assertLess(np.max(abs(total-wave)), .00025)

    def test_rational_bounds_for_bias(self):
        # Euler accelerate beta at 1. Enclose log of positive rationals
        # by range reduction and the power series for 2 atanh, with the
        # positive tail bounded geometrically. No beta zeros needed.
        def log_unit(x):
            assert 1 <= x <= 2
            t = (x-1)/(x+1)
            lo = 2*sum(t**j/j for j in range(1, 32, 2))
            return lo, lo+2*t**33/(33*(1-t*t))

        def log_bounds(x):
            k = 0
            while x > 2:
                x /= 2
                k += 1
            return [a+k*b for a, b in zip(log_unit(x), log_unit(Q(2)))]

        pi_lower = Q('3.14159')
        self.assertLess(log_bounds(4/pi_lower)[1], Q('.24157'))
        harmonic = sum(Q(1, j) for j in range(1, 513))
        self.assertGreater(harmonic-log_bounds(Q(512))[1]-Q(1, 1024), Q('.5772'))
        k = 30
        upper, lower = Q(0), Q(0)
        for r in range(k):
            a = (-1)**r * sum(Q(math.comb(j, r), 2**(j+1)) for j in range(r, k))/(2*r+1)
            lo, hi = log_bounds(Q(2*r+1))
            upper += -a*(lo if a >= 0 else hi)
            lower += a*(lo if a >= 0 else hi)**2
        self.assertLess(upper+Q(12, 2**k), Q('.192902'))
        self.assertGreater(lower-Q(12, 2**k), Q('-.154142'))
        u = Q('.192902')*4/pi_lower
        v = Q('-.154142')*4/pi_lower
        self.assertLess(2*(Q('.24157')-Q('.5772')+2*u-pi_lower**2/24-v+u*u), Q('.002'))

    def test_invalid_inputs(self):
        for v in ([0, 0], [0, 1, 2], [2, 3], [[0, 1]]):
            with self.assertRaises(ValueError):
                causal_operator(v)
        for k in (1, -.1, math.nan):
            with self.assertRaises(ValueError):
                continuum_gains(k)
        with self.assertRaises(ValueError):
            tensor_prices([0, 0])
        with self.assertRaises(ValueError):
            band_readings([0, 1], [0])


if __name__ == '__main__':
    unittest.main()
