"""Finite diagnostics, not a proof of the power-law or reciprocity limits."""

import json
import math
from pathlib import Path
import subprocess
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import digamma, roots_legendre
from sympy import kronecker_symbol, primerange

from timelike_boundary import embedded_coefficient
from timelike_reciprocity import (
    directional_coefficients, geometry_gap, lane_widths, pulse_loss, reciprocity_gap,
)


def translated_pulses_5(a, h, periods):
    """Actual time mask, q=5, p=1, truncated below 1/(5*periods+a).

    Prefix lengths integrate the intersection with a translate, including
    overlap with *different* pulses. The omitted part costs <= 2/(5*periods)
    in unscaled loss. The separated compensating interval costs exactly 2h.
    """
    k = 5*np.arange(periods, 1, -1, dtype=float)
    lo, hi = 1/(k+a), 1/k
    prefix = np.r_[0., np.cumsum(hi-lo)]
    starts = np.r_[lo, 1.]

    def volume_to(x):
        j = np.searchsorted(hi, x)
        return prefix[j] + np.maximum(0, x-starts[j])

    overlap = np.sum(volume_to(hi+h) - volume_to(lo+h))
    return 2*(prefix[-1]-overlap+h) / math.sqrt(h)


class TimelikeReciprocityTests(unittest.TestCase):
    def test_perimeter_endpoint_and_signed_cap_moment(self):
        for d in range(2, 11):
            wall, cap = directional_coefficients(d, 1)
            self.assertAlmostEqual(wall, embedded_coefficient(d), places=13)
            self.assertEqual(cap, 0)
        # Compute the time response from the original 3D signed slice,
        # not from the gamma quotient or a positive surrogate kernel.
        c = math.pi/12
        beta = 2*c**(2/3)/math.gamma(5/3)
        for alpha in (.25, .5, .9):
            def moment(t):
                z = c*t**3
                return math.pi*t**(2+alpha)*(1-.75*z)*math.exp(-z)

            direct = beta/2*quad(moment, 0, 10, epsabs=1e-13, epsrel=1e-13)[0]
            wall, cap = directional_coefficients(3, alpha)
            self.assertAlmostEqual(cap, direct, places=12)
            self.assertGreater(wall, cap)
            self.assertGreater(cap, 0)

    def test_prime_splitting_and_character_projection(self):
        for q in (5, 8, 12, 13, 17, 24, 29, 40, 60):
            minus, plus = lane_widths(q)
            self.assertEqual(len(minus), len(plus))

            def chi(n):
                a = min(n % q, (-n) % q)
                return int(a in plus)-int(a in minus)

            # Split/inert/ramified from the maximal order's generator,
            # including the prime 2 and all ramified primes of these fields.
            for ell in primerange(2, 71):
                nroots = 0
                for x in range(ell):
                    y = x*x-x+(1-q)//4 if q % 4 == 1 else x*x-q//4
                    nroots += int(y % ell == 0)
                self.assertEqual(chi(ell), nroots-1)
            for n in range(q):
                def weight(a):
                    return math.sin(math.pi*n*a/q)**2

                diff = sum(map(weight, minus))-sum(map(weight, plus))
                self.assertAlmostEqual(diff, math.sqrt(q)*chi(n)/4, delta=1e-12)

    def test_finite_translation_not_just_period_average(self):
        self.assertEqual(lane_widths(5), ((2,), (1,)))
        for a in (1, 2):
            target = pulse_loss(5, a, 1)
            errors = []
            for h in (1e-4, 1e-5, 1e-6):
                actual = translated_pulses_5(a, h, 200000)
                errors.append(abs(actual-target))
            self.assertLess(errors[-1], .003)
            self.assertLess(errors[-1], errors[0])

    def test_signed_time_projection_against_reciprocity(self):
        # R4, not the full finite-density action. Below lag 7h the upper
        # bridge and compensating interval are separated, and their losses
        # cancel in the difference. The lanes have variable width 1/2.
        c = math.pi/12
        beta = 2*c**(2/3)/math.gamma(5/3)
        h = 1e-5
        estimate = 0.
        for x, weight in zip(*roots_legendre(32)):
            t = 3.5*(1+x)
            z = c*t**3
            signed_slice = math.pi*t*t*(1-.75*z)*math.exp(-z)
            gap = (translated_pulses_5(2, h*t, 20000)
                   - translated_pulses_5(1, h*t, 20000))
            estimate += weight * signed_slice * math.sqrt(t) * gap
        self.assertAlmostEqual(3.5*beta/4*estimate, reciprocity_gap(3, 5, 1), delta=2e-4)

    def test_real_space_against_L_value(self):
        for d, p in ((2, .5), (3, 1), (4, 3)):
            for q in (5, 8, 12, 13, 17, 24, 40):
                with self.subTest(d=d, q=q, p=p):
                    prediction = reciprocity_gap(d, q, p)
                    self.assertGreater(prediction, 0)
                    self.assertAlmostEqual(geometry_gap(d, q, p), prediction, delta=1e-12)
        self.assertAlmostEqual(reciprocity_gap(3, 5, 1), .0245897465893, places=12)

    def test_site_geometry_and_partial_products(self):
        # The browser uses elementary sums with tails instead of quadrature,
        # and counts roots mod each prime instead of using a character table.
        script = """
            import {comparison, discriminants} from './site/reciprocity-model.js';
            console.log(JSON.stringify(discriminants.map(comparison)));
        """
        cases = json.loads(subprocess.check_output(
            ['node', '--input-type=module', '-e', script], cwd=Path(__file__).parent))
        self.assertEqual([case['q'] for case in cases], [5, 8, 12, 13, 17, 24, 40])
        _, cap = directional_coefficients(3, .5)
        for case in cases:
            q = case['q']
            with self.subTest(q=q):
                widths = lane_widths(q)
                n = len(widths[0])
                self.assertEqual(case['volume'], 11*n/8)
                self.assertEqual(case['area'], n+1+11*n/4)
                self.assertAlmostEqual(case['gap'], reciprocity_gap(3, q, 1), delta=1e-10)
                for region, group in zip(case['regions'], widths, strict=True):
                    expected = cap/2 * sum(pulse_loss(q, a, 1) for a in group)
                    self.assertAlmostEqual(region['coefficient'], expected, delta=1e-10)
                    for lane, a in zip(region['lanes'], group, strict=True):
                        self.assertEqual(lane['a'], a)
                        # The first period can be clipped at t = 1/8. Sum
                        # the remaining full inverse-time pulses via digamma.
                        k = math.ceil(8/q)
                        duration = max(0, 1/8 - 1/((k-1)*q+a)) + (digamma(k+a/q)-digamma(k))/q
                        self.assertAlmostEqual(lane['tabEnd'] + duration, .5, delta=2e-9)

                product = cap/(2*math.pi)
                for step, prime in zip(case['steps'], primerange(2, 312), strict=True):
                    sign = int(kronecker_symbol(q, prime))
                    product /= 1 - sign/prime**1.5
                    self.assertEqual((step['prime'], step['sign']), (prime, sign))
                    if sign:
                        self.assertIn(step['a'], widths[int(sign > 0)])
                        self.assertIn(prime % q, (step['a'], q-step['a']))
                    else:
                        self.assertIsNone(step['a'])
                    self.assertAlmostEqual(step['value'], product, delta=1e-14)

    def test_invalid_inputs(self):
        for q in (-4, 0, 1, 4, 9, 16, 20, 25, 45, 72, 5.):
            with self.assertRaises(ValueError):
                lane_widths(q)
        for p in (0, -1, math.inf, math.nan):
            with self.assertRaises(ValueError):
                reciprocity_gap(3, 5, p)
        with self.assertRaises(ValueError):
            pulse_loss(5, 3, 1)
        with self.assertRaises(ValueError):
            directional_coefficients(3, 1.5)


if __name__ == '__main__':
    unittest.main()
