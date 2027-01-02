"""Independent controls for the clock, null-ray, SVD and price calculations."""

import math
import unittest

import numpy as np

from echo_spectrum import (band_prices, echo_matrices, frequency_scan, limiting_readings,
                           price_areas, rotated_wave_readings, thin_echoes, wave_density,
                           wave_readings)
from signal_twins import tensor_prices


class EchoSpectrumTests(unittest.TestCase):
    def test_folded_incidence(self):
        # Include disjoint, nested and interlaced echoes and exact tick ties.
        clock = np.array([[0, 1], [1, 3], [0, 5], [2, 4], [3, 6]], float)
        unfolded = np.vstack([clock, clock[:, ::-1]])
        causal = np.all(unfolded[:, None] > unfolded, axis=-1)/len(unfolded)
        eye = np.eye(len(clock))
        for sign, block in zip((1, -1), echo_matrices(clock)):
            basis = np.vstack([eye, sign*eye])/math.sqrt(2)
            np.testing.assert_allclose(basis.T @ causal @ basis, block, atol=1e-16)
        self.assertEqual(echo_matrices(clock)[0][3, 0], .2)
        self.assertEqual(echo_matrices(clock)[1][3, 0], 0)

    def test_two_clock_flat_sample(self):
        # Uniform 4D diamond: delay density 12 d² (1-d). Actual Euclidean
        # light distance to the offset probe, not the angular derivative.
        rng = np.random.default_rng(73)
        n, h = 2**18, 1/16
        delay = rng.beta(3, 2, n)
        a = rng.random(n)*(1-delay)
        cosine = rng.uniform(-1, 1, n)
        side = a+delay/2-np.sqrt((delay/2)**2+h**4-h*h*delay*cosine)
        echoes = thin_echoes(np.column_stack([a, a+delay]), side, h, rng)
        # At d >= h the two cosine cutoffs shift by the same amount; the
        # retained angular fraction is exactly 1/2. Remaining density ~1-d.
        self.assertAlmostEqual(len(echoes)/(3*n*h*h*(1-h)**2), 1, delta=.06)
        self.assertAlmostEqual(np.mean(echoes[:, 1]-echoes[:, 0]), h+(1-h)/3, delta=.015)
        self.assertAlmostEqual(echoes.mean(), .5, delta=.015)

    def test_angular_tide_and_trace_cancellation(self):
        for axis, tide in [('x', -.5), ('y', .5), ('z', 0.), ('sky', 0.)]:
            d = np.array([.02, .01])
            measured = (wave_density(d, axis)-1)/d**2
            self.assertAlmostEqual((4*measured[1]-measured[0])/3, 5*tide/32, delta=1e-9)
            np.testing.assert_allclose(wave_density(d, axis, 12), wave_density(d, axis), atol=2e-13, rtol=0)

    def test_full_rays_to_price(self):
        # Three windows remove the first two even corrections for a constant
        # profile. Neither the Jacobi solve nor either SVD uses the prediction.
        for axis, tide in [('x', -.5), ('y', .5), ('z', 0.), ('sky', 0.)]:
            expected = limiting_readings(13, tide)
            for order in (24, 26):
                samples = [np.array(wave_readings(t, axis, order)[1:]) for t in (.2, .1, .05)]
                readings = (samples[0]-20*samples[1]+64*samples[2])/45
                np.testing.assert_allclose(readings, expected[1:], atol=5e-8, rtol=0)
                prices = band_prices((expected[0], *readings), 3)
                np.testing.assert_allclose(prices, band_prices(expected, 3), atol=5e-8, rtol=0)

    def test_rotated_wave_blind_spots(self):
        # Numerical paths and first-pair centers, not a sampled spacetime
        # history. The diagonal misses A and B. The second axis minimizes
        # the sum of squares. Both signs occur away from the coordinate axes.
        directions = [np.sqrt([1/3]*3), np.sqrt([0, 2/5, 3/5]),
                      np.sqrt([.6, .3, .1])*[-1, 1, 1]]
        estimates = []
        for axis in directions:
            a, b, c = (rotated_wave_readings(t, axis) for t in (.2, .1, .05))
            result = (a-20*b+64*c)/45
            estimates.append(result)
            x, y, z = axis
            expected = [(y*y-x*x)/2, (z*z-y*y)/2, x*y]
            np.testing.assert_allclose(result, expected, rtol=0, atol=2e-9)
            self.assertGreaterEqual(result @ result, .05-2e-9)
        np.testing.assert_allclose(estimates[0], [0, 0, 1/3], atol=2e-9)
        self.assertAlmostEqual(estimates[1] @ estimates[1], 1/20, delta=2e-9)

    def test_bank_from_blocks(self):
        scores = np.array([-.3, 0., .8, .8, -.1, .3, -.85, -.4])
        knots = np.unique(abs(scores))
        expected = np.zeros(2)
        for left, right in zip(knots, knots[1:]):
            for sign in (1, -1):
                mult = []
                for score in scores:
                    mult.extend([2] if sign*score > (left+right)/2 else [1, 1])
                expected += sign*(right-left)*np.array(tensor_prices(mult))
        np.testing.assert_allclose(price_areas(scores), expected, atol=1e-15)
        np.testing.assert_allclose(price_areas(-scores), -expected, atol=1e-15)
        np.testing.assert_array_equal(price_areas(np.zeros(10)), [0., 0.])

    def test_ratio_and_sign_from_the_sweep(self):
        ratios = []
        for scale in (16, 64, 256, 1024, 2048):
            theory = limiting_readings(scale**2, -.5)
            exact, average, linear = band_prices(theory, scale)
            self.assertLess(exact, 0)
            self.assertLess(average, 0)
            ratios.append(average/exact)
        self.assertGreater(ratios[0], .5)
        self.assertAlmostEqual(ratios[-1], 3-4*math.log(2), delta=.007)
        self.assertAlmostEqual(exact*math.log(2), linear, delta=.00004)
        self.assertAlmostEqual(average/(3/math.log(2)-4), linear, delta=.0012)

    def test_finite_scan_without_repeats(self):
        # Not a precision zero finder. Peak locations depend on the band.
        exact, average = frequency_scan(2**18, 100, 10000, 129)
        for peak in (exact, average):
            self.assertAlmostEqual(peak, 6.02, delta=.03)

    def test_domains(self):
        for f, args in ((wave_density, (0,)), (wave_density, (.1, 'bad')),
                        (wave_density, (.1, [1, 1, 1])), (wave_readings, (1.1,)),
                        (echo_matrices, ([[1, 1]],)),
                        (thin_echoes, ([[0, 1]], [], .1, None)),
                        (limiting_readings, (1, 0.)), (price_areas, ([math.nan],)),
                        (band_prices, (None, -1))):
            with self.assertRaises(ValueError):
                f(*args)


if __name__ == '__main__':
    unittest.main()
