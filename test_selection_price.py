"""Checks on the counting construction and limiting response, not the ATG theorem."""

import itertools
import math
import unittest

import mpmath as mp
import numpy as np
from scipy.special import kolmogorov

import selection_price as price


class PriceTests(unittest.TestCase):
    def test_free_bipartite_completion(self):
        n, histogram = 23, (23, 6, 4, 1)
        plan = price.construct(n, histogram)
        p = np.zeros((n, n), dtype=bool)
        start = 0
        for a, j, b in plan.blocks:
            mid, top, end = start+a, start+a+j, start+a+j+b
            p[start:mid, mid:end] = True
            p[mid:top, top:end] = True
            start = end
        cut = start + plan.remaining//2
        slots = list(itertools.product(range(start, cut), range(cut, n)))
        self.assertEqual(len(slots), plan.slots)
        seen = set()
        for subset in itertools.combinations(slots, plan.links):
            q = p.copy()
            for cell in subset:
                q[cell] = True
            self.assertFalse(((q @ q) & ~q).any())
            counts = [int((q[i] & q[:, j]).sum()) for i, j in zip(*q.nonzero())]
            self.assertEqual(tuple(np.bincount(counts)), histogram)
            seen.add(q.tobytes())
        self.assertEqual(len(seen), 126)

    def test_integer_loss_bound(self):
        n, profile = 1024, (18615, 6412, 3931, 2773)
        plan = price.construct(n, profile)
        self.assertEqual((plan.slots, plan.links), (87616, 17833))
        loss = price.flat_loss(n, profile)
        self.assertEqual(loss, 12316)
        count = math.comb(plan.slots, plan.links)
        scaled = (6*(n-1))**(4*n) << loss
        self.assertTrue(scaled <= count < 2*scaled)

    def test_gaussian_envelope(self):
        # Exact small-profile construction has no gadgets here. Compare to
        # independent empirical top-k sums on the two ambient sets of slots.
        n, k = 128, 300
        lo, hi = price.gaussian_bounds(n, [k])
        rng = np.random.default_rng(38015)
        self.assertGreater(lo, 0)
        for m in (n*n//4, n*(n-1)):
            batch = rng.normal(size=(256, m))
            means = np.partition(batch, -k, axis=1)[:, -k:].mean(axis=1)
            estimate = means.mean()/math.sqrt(math.log(n))
            self.assertTrue(lo-.003 < estimate < hi+.003)

    def test_kolmogorov_and_moments(self):
        values = np.linspace(0, 10, 257)
        curve = np.array([price.overlap(x) for x in values])
        np.testing.assert_allclose(curve[1:], 1-kolmogorov(values[1:]/2), atol=1e-14, rtol=0)
        with mp.workdps(50):
            exact = [float(mp.jtheta(4, 0, mp.exp(-mp.mpf(x)**2/2))) for x in values[1:]]
        np.testing.assert_allclose(curve[1:], exact, atol=1e-15, rtol=0)
        self.assertEqual(curve[0], 0.)
        self.assertTrue(np.all(np.diff(curve) >= 0))
        self.assertAlmostEqual(price.overlap(1.6551471103798154), .5, places=13)
        for frequency in (0, -5, 10, 15, 21, 26):
            with mp.workdps(32):
                s = mp.mpc(.5, frequency)
                exact = 2**(1+s/2) * mp.gamma(1+s/2) * mp.altzeta(s)
            self.assertLess(abs(price.log_moment(frequency)-complex(exact)), 1e-12)

    def test_frequency_scan(self):
        hits = list(price.scan())
        self.assertEqual(len(hits), 3)
        for i, (value, residual) in enumerate(hits, 1):
            self.assertLess(residual, 1e-11)
            self.assertLess(abs(value-float(mp.im(mp.zetazero(i)))), 1e-6)

    def test_domains(self):
        for n, profile in ((0, [1]), (3, []), (4, [-1]), (10, [1.]), (2, [0, 1]),
                           (8, [0, 1]), (8, [17])):
            with self.assertRaises(ValueError):
                price.construct(n, profile)
        with self.assertRaises(ValueError):
            price.flat_loss(3, [1])
        with self.assertRaises(ValueError):
            price.gaussian_bounds(8, [16])
        for x in (-1., math.inf, math.nan):
            with self.assertRaises(ValueError):
                price.overlap(x)
        with self.assertRaises(ValueError):
            price.log_moment(27)


if __name__ == '__main__':
    unittest.main()
