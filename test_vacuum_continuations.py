"""Checks of the wave threshold and probability comparison, not of collapse."""

from fractions import Fraction
import math
import unittest

import numpy as np
from scipy.optimize import brentq

import vacuum_continuations as vc


class ContinuationTests(unittest.TestCase):
    def test_point_source_versus_plane(self):
        self.assertIsNone(vc.first_focus(0.))
        self.assertIsNone(vc.first_focus(.001))  # finite integration range only
        self.assertAlmostEqual(vc.first_focus(1.), 2.90531782, places=7)
        self.assertGreater(vc.first_focus(.5), 3.)
        zeros = [vc.first_focus(1., 1/u) for u in (1, 10, 100)]
        self.assertGreater(zeros[0], 3.)
        self.assertTrue(zeros[0] > zeros[1] > zeros[2] > vc.first_focus(1.))

    def test_green_versus_shooting(self):
        critical = brentq(lambda a: vc._frame(a).sol(3.)[0], .5, 1.)
        self.assertAlmostEqual(vc.first_focus(critical), 3., places=9)
        estimates = [vc.critical_amplitude(n) for n in (64, 128, 256)]
        errors = np.abs(np.array(estimates)-critical)
        self.assertTrue(np.all(errors[1:] < .3*errors[:-1]))
        self.assertLess(abs((4*estimates[2]-estimates[1])/3-critical), 1e-8)

    def test_trial_function_certificate(self):
        # Integrate (1-(u/3)^3)^2 times the degree-5 Taylor lower bound
        # on [1/2,3], retaining the rational and log(6) terms separately.
        const = log = Fraction()
        for j, weight in ((0, 1), (3, Fraction(-2, 27)), (6, Fraction(1, 729))):
            for k in range(6):
                c = weight*Fraction((-1)**k, math.factorial(k))
                p = j-k+1
                if p:
                    const += c*(Fraction(3)**p-Fraction(1, 2)**p)/p
                else:
                    log += c
        self.assertEqual(const, Fraction(14180575, 5878656))
        self.assertEqual(log, Fraction(-325, 324))
        self.assertGreater(sum(Fraction(9, 5)**j/math.factorial(j) for j in range(7)), 6)
        self.assertGreater(const+log*Fraction(9, 5), Fraction(3, 5)+Fraction(1, 200))

    def test_agreement_with_concentrated_errors(self):
        rng = np.random.default_rng(256)
        for d in (2, 3, 13, 32):
            i = np.arange(d)
            target = np.zeros((d, d, d))
            target[i, i, i] = 1/d
            for t in (target.copy(), rng.exponential(size=target.shape),
                      np.ones_like(target), np.eye(d)[:, :, None]*np.ones_like(target)):
                t /= t.sum()
                for spike in (0., .001, .9, 1.):
                    mixed = (1-spike)*t
                    mixed[0, 1, 0] += spike
                    overlap, cosine = vc.shared_overlap(mixed)
                    self.assertAlmostEqual(1-overlap, .5*np.abs(mixed-target).sum())
                    self.assertGreaterEqual(cosine**2+1e-14, overlap**3)
            self.assertEqual(vc.shared_bound(d, 1.5*math.log2(d)), 1.)
        self.assertAlmostEqual(vc.shared_bound(2**30, 30), 2**(-10/3))
        self.assertEqual(vc.shared_bound(2**30, 30, 2**10), 1.)

    def test_domains(self):
        for a, slope in ((-1., 0.), (2., 0.), (1., -1.), (1., math.nan)):
            with self.assertRaises(ValueError):
                vc.first_focus(a, slope)
        for n in (0, 4.5, 1025):
            with self.assertRaises(ValueError):
                vc.critical_amplitude(n)
        for t in ([], np.ones((2, 2, 2)), np.zeros((1, 2, 2)), [[[-1]]]):
            with self.assertRaises(ValueError):
                vc.shared_overlap(t)
        for args in ((0, 0), (3, -2), (4, 1, 0)):
            with self.assertRaises(ValueError):
                vc.shared_bound(*args)


if __name__ == '__main__':
    unittest.main()
