"""Finite cross-checks of the ordinary diamond control, not curved limit proofs."""

import math
import unittest

from mpmath import mp
import numpy as np
from scipy.special import roots_jacobi, roots_legendre
import sympy as sp

from calculations import null_cap_action
import dimension_kernels as dk
from diamond_spectrum import (
    _interval_volume, expanding_ratios, log_slope_transform, mean_ratio, overlap_moment,
)


def direct_mean(d, n):
    """Integrate the original signed kernel against the allowed source volume.

    In a unit diamond a future displacement with null coordinates u <= v
    leaves a source diamond of relative volume ((1-u)(1-v))**(d/2).
    Use u = v*t, with Jacobi weights for the powers at the endpoints.
    """
    q = d/2
    c = float(dk.interval_coefficient(d))
    a, beta = map(float, dk.action_constants(d))
    rim = float(dk.sphere_area(d))/2**(d-2)
    v, wv = roots_jacobi(128, q, d-1)
    t, wt = roots_jacobi(128, d-2, 0)
    v, t = (v[:, None]+1)/2, (t+1)/2
    weights = wv[:, None]*wt / 2**(q+2*d-1)
    z = n * (t*v*v)**q
    kernel = sp.lambdify(dk.Z, dk.kernel_polynomial(d)*sp.exp(-dk.Z), 'numpy')
    pairs = d*(d-1)*np.sum(weights*(1-v*t)**q*kernel(z))
    return (n/c)**(1/q)*c*(a-beta*n*pairs)/rim


class DiamondSpectrumTests(unittest.TestCase):
    def test_signed_pair_integral(self):
        for d in (2, 3, 4):
            for n in (.2, 1, 7, 20):
                with self.subTest(d=d, n=n):
                    self.assertAlmostEqual(float(mean_ratio(d, n)), direct_mean(d, n), delta=2e-8)

    def test_beta_coefficients_against_interval_power_integrals(self):
        with mp.workdps(40):
            for d in (2, 3, 4, 5, 6, 9, 14):
                q = mp.mpf(d)/2
                a, beta = [mp.mpf(str(x.evalf(40))) for x in dk.action_constants(d)]
                c = dk.interval_coefficient(d)
                moments = [mp.mpf(str((dk.interval_power_moment(d, k)/c).evalf(40)))
                           for k in range(7)]
                for k in range(1, len(moments)):
                    layers = mp.rf(1+q*(k-1), dk.factor_count(d))/math.factorial(dk.factor_count(d))
                    original = beta/a * k * layers * moments[k-1] * moments[k]
                    mixture = overlap_moment(d, 1+q*k) / ((1+q*k)*overlap_moment(d, 1))
                    self.assertLess(abs(original/mixture-1), mp.mpf('1e-34'), (d, k))

    def test_high_density_four_dimensional_cap(self):
        with mp.workdps(32):
            for n in (100, 10000, 1000000):
                cap = null_cap_action(24*n/mp.pi, 1, 1)/mp.pi
                self.assertLess(abs(mean_ratio(4, n)-cap), mp.mpf('1e-26'))

    def test_physical_volume_in_expanding_chart(self):
        # Integrate the volume density in the boosted flat rest diamond,
        # without a proper-time or invariant-volume formula.
        nodes, weights = roots_legendre(24)
        width = (1+nodes[:, None])/4
        for start, lag, radius in ((0, 1, 0), (.1, .8, .41), (.32, .6, .599999)):
            h = .5
            sigma = lag**2-radius**2
            average = 0
            for t in (width, 1-width):
                eta = start+t*lag+radius*width*nodes
                average += np.sum(weights[:, None]*weights*6*width**3*(1-nodes**2)/(1-h*eta)**4)
            actual = _interval_volume(sigma, (1-h*start)*(1-h*(start+lag)), h)
            self.assertAlmostEqual(actual/(math.pi/24*sigma**2), average, delta=2e-13)

    def test_expanding_quadrature_and_flat_control(self):
        grid = [1, 10, 100, 1000, 10000]
        flat = [float(mean_ratio(4, count)) for count in grid]
        np.testing.assert_allclose(expanding_ratios(grid, 0, source_order=4), flat, atol=2e-8, rtol=0)
        curved = expanding_ratios(grid)
        np.testing.assert_allclose(curved, expanding_ratios(grid, order=116, source_order=16),
                                   atol=2e-8, rtol=0)
        np.testing.assert_array_equal(curved.round(3), [.186, .449, .733, .929, 1.035])

    def test_log_slope_by_direct_integration(self):
        # In 3D sqrt(X) has density 2(1-t); integrate dR/dx directly
        # before taking the Fourier transform, without complex gamma values.
        with mp.workdps(24):
            def slope(x):
                n = mp.exp(3*x)
                return 2*(mp.gammainc(1, 0, n)*mp.exp(-x)
                          - mp.gammainc(mp.mpf(4)/3, 0, n)*mp.exp(-2*x))/mp.gamma(mp.mpf(2)/3)

            for s in (mp.mpc(0, 2), mp.mpc(.5, 14.134725)):
                result = mp.quad(lambda x: mp.exp(-s*x)*slope(x), range(-24, 37, 2))
                self.assertLess(abs(result-log_slope_transform(3, s.imag, s.real)), mp.mpf('1e-14'))

    def test_no_notches(self):
        for d in (2, 3, 4, 5, 8):
            self.assertAlmostEqual(float(log_slope_transform(d, 0).real), 1)
            for tilt in (0, .5):
                values = [abs(log_slope_transform(d, t, tilt)) for t in
                          (0, 6.648453, 13.5, 14.134725, 15, 21.022040, 25.010858)]
                self.assertTrue(all(a > b > 0 for a, b in zip(values, values[1:])))

    def test_domains(self):
        for d, n in ((1, 2), (5, 1), (3, 0), (4, -1), (2, math.inf)):
            with self.assertRaises(ValueError):
                mean_ratio(d, n)
        for frequency, tilt in ((0, 2), (0, -.1), (math.nan, 0)):
            with self.assertRaises(ValueError):
                log_slope_transform(3, frequency, tilt)
        with self.assertRaises(ValueError):
            overlap_moment(3, -.5)
        for grid, h in (([0], 0), ([1, 10001], .5), ([1], .6)):
            with self.assertRaises(ValueError):
                expanding_ratios(grid, h)


if __name__ == '__main__':
    unittest.main()
