"""Local controls; no simulation or verification of the collapse construction."""

import math
import unittest

import numpy as np

from horizon_orders import binary_prices, scaled_pair_loss, wave_diamond
from signal_twins import tensor_prices


class HorizonOrderTests(unittest.TestCase):
    def test_archive_limits(self):
        for count in (2, 13, 100):
            for hits in range(count+1):
                rates = binary_prices(hits/count)
                finite = tensor_prices([hits, count-hits])
                np.testing.assert_allclose(np.subtract(finite, 2*math.log2(count)), rates, atol=5e-14)
                self.assertTrue(-1 <= rates[1] <= rates[0]+1e-14 <= 1e-14)
        self.assertEqual(binary_prices(0), (0, 0))
        self.assertEqual(binary_prices(.5), (-1, -1))

    def test_order_law_from_pooled_prices(self):
        # The five unlabelled three-event orders. Only the probability
        # vectors matter here; they need not come from smooth geometries.
        first = np.array([7, 2, 1, 0, 3])/13
        second = np.array([1, 1, 5, 2, 4])/13
        tv = np.sum(abs(first-second))/2
        contrasts = []
        for mask in range(32):
            take = [bool(mask & (1 << j)) for j in range(5)]
            p, q = first[take].sum(), second[take].sum()
            a, b, c = [2**binary_prices(t)[0] for t in (p, q, (p+q)/2)]
            contrasts.append(a+b-2*c)
            self.assertAlmostEqual(contrasts[-1], (p-q)**2)
        self.assertAlmostEqual(max(contrasts), tv**2)

    def test_flat_and_wave(self):
        for r in (.5, .75, 1.):
            v, p = wave_diamond(r, 0)
            self.assertAlmostEqual(v, math.pi*(2*r)**4/6, places=12)
            self.assertAlmostEqual(p, .1, places=14)
            curved = wave_diamond(r)
            self.assertGreater(curved[0], v)
            self.assertLess(curved[1], p)
            # Interchanging the two transverse axes changes the sign.
            np.testing.assert_allclose(wave_diamond(r, -1., 64), curved, rtol=2e-12)
        self.assertAlmostEqual(wave_diamond(1)[1], .09999213234263, places=12)

    def test_jacobi_versus_green(self):
        for r in (.5, .75, 1.):
            def loss(e):
                prob = wave_diamond(r, e, 56)[1]
                return (1-10*prob)*math.exp(2/r)/(r**10*e**2)

            # Remove the next even power of wave amplitude in the full ODE
            # calculation. The other route uses only two field times.
            estimated = (4*loss(.25)-loss(.5))/3
            self.assertAlmostEqual(estimated, scaled_pair_loss(r, 64), delta=5e-9)

    def test_log_slope(self):
        def slope(j, order):
            r = 2.**-j
            return (scaled_pair_loss(r, order)-scaled_pair_loss(2*r, order))/math.log(2)

        errors = []
        for j in (10, 12, 14, 16):
            observed = slope(j, 48)
            self.assertAlmostEqual(observed, slope(j, 64), delta=5e-5)
            errors.append(abs(observed-4))
        self.assertEqual(sorted(errors, reverse=True), errors)
        self.assertLess(errors[-1], .016)

    def test_domains(self):
        for bad in (-1, 1.1, math.nan):
            with self.assertRaises(ValueError):
                binary_prices(bad)
            with self.assertRaises(ValueError):
                wave_diamond(bad)
        for args in ((0,), (.5, -2), (.5, 0, 1)):
            with self.assertRaises(ValueError):
                wave_diamond(*args)
        with self.assertRaises(ValueError):
            scaled_pair_loss(1e-8)


if __name__ == '__main__':
    unittest.main()
