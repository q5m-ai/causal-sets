"""Finite checks for the draft in notes/boundary-spectrum.md."""

import json
import math
from pathlib import Path
import subprocess
import unittest

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

from boundary_spectrum import (
    BETA, C, ETA, PATTERNS, bend, blind_modes, completed_gap, mode_bend,
    pulse_integral, response, translated_remainder,
)


def arithmetic_loss(pattern, s):
    """Independent S6 including the geometric prefactor, not a zero lookup."""
    with mp.workdps(32):
        s = mp.mpc(s)
        lam = 2-s
        series = (3*(1-3**(-s))*mp.zeta(s) if pattern == 'thirds' else
                  mp.sqrt(5)*mp.dirichlet(s, [0, 1, -1, -1, 1]))
        return complex((2*mp.pi)**lam * series /
                       (2*mp.pi*mp.gamma(1+lam)*mp.sin(mp.pi*lam/2)))


class BoundarySpectrumTests(unittest.TestCase):
    def test_period_integral_and_signed_slice(self):
        for name, sides in PATTERNS.items():
            for s in (.33+4j, .5+13.5j, .50+22j, .83+25.6j, .65+14.13472514j):
                with self.subTest(name=name, s=s):
                    loss = arithmetic_loss(name, s)
                    actual = sum(sign*pulse_integral(a, s) for a, sign in sides)
                    self.assertLess(abs(actual-loss), 2e-12)

                    def integrand(t):
                        z = C*t**3
                        return math.pi * t**(4-s)*(1-.75*z)*math.exp(-z)

                    moment = quad(integrand, 0, 8, complex_func=True, epsabs=1e-12)[0]
                    expected = ETA*BETA*3**(s-1)/4 * loss * moment
                    self.assertLess(abs(response(name, s.real, s.imag)-expected), 2e-12)

    def test_candidates_recovered_from_geometry(self):
        for name, count in (('thirds', 3), ('fifths', 8)):
            modes = list(blind_modes(name))
            self.assertEqual(len(modes), count)
            for i, t in enumerate(modes, 1):
                self.assertLess(abs(arithmetic_loss(name, .5+1j*t)), 1e-10)
                self.assertLess(abs(response(name, .5, t)), 1e-11)
                self.assertGreater(abs(response(name, .6, t)), 1e-8)
                if name == 'thirds':
                    self.assertAlmostEqual(t, float(mp.zetazero(i).imag), places=8)
        self.assertGreater(abs(response('fifths', .5, 14.13472514)), .001)

    def test_finite_loss_against_all_intersections(self):
        for a, lag in ((.4, .0002), (1/3, .003), (.2, .00001)):
            sigma, t = .58, 12.2
            intervals = [((n+a)**-3, n**-3) for n in range(2, 41)]

            def direct(sign):
                widths = [n**(4*sigma-5)*(1+sign*ETA*math.cos(4*t*math.log(n)))
                          for n in range(2, 41)]
                area = sum(w*(hi-lo) for w, (lo, hi) in zip(widths, intervals))
                common = sum(min(w, u)*max(0, min(b+lag, d)-max(a+lag, c))
                             for w, (a, b) in zip(widths, intervals)
                             for u, (c, d) in zip(widths, intervals))
                return 2*(area-common-lag*sum(widths))/lag**(2-sigma)

            self.assertAlmostEqual(translated_remainder(a, sigma, t, lag, 40),
                                   direct(1)-direct(-1), delta=1e-9)

    def test_lag_projection_with_cross_shelf_partners(self):
        # No asymptotic pulse integral in the numerical input. Project the
        # actual 39,999-shelf masks on each side onto the signed time slice.
        x, weights = roots_legendre(64)
        u = 3.5*(1+x)
        z = C*u**3
        h = 5000**-4
        for name, t, tolerance in (('thirds', 13.5, 2e-6), ('thirds', 14.13472514, 2e-6),
                                   ('fifths', 6., 3e-5), ('fifths', 6.64845334, 3e-5)):
            remainders = np.array([sum(sign*translated_remainder(a, .5, t, h*v, 40000)
                                       for a, sign in PATTERNS[name]) for v in u])
            actual = BETA/2 * 3.5 * np.sum(
                weights*math.pi*u**3.5*(1-.75*z)*np.exp(-z)*remainders)
            target = (response(name, .5, t)*h**(-1j*t)).real
            self.assertAlmostEqual(actual, target, delta=tolerance)

    def test_cross_geometry_readout(self):
        for x in (.5, 1., 1.5):
            s = .5+math.sqrt(x)
            independent = (5/math.pi)**(s/2)*math.gamma(s/2)*float(
                mp.dirichlet(s, [0, 1, -1, -1, 1]))
            self.assertAlmostEqual(completed_gap(x), independent, delta=2e-14)
        modes = list(blind_modes('fifths'))
        partial = sum(map(mode_bend, modes))
        self.assertAlmostEqual(partial/bend(), .9845301369, places=8)
        # Heat integral of just the recovered modes, counting each once.
        def heat(u):
            return (4*math.sinh(u/4)**2/u * math.exp(-u) *
                    sum(math.exp(-t*t*u) for t in modes))
        self.assertAlmostEqual(quad(heat, 0, 1, epsabs=1e-14)[0], partial, delta=1e-13)

    def test_browser_scan_and_turns(self):
        # The browser integrates the signed slice in log time and uses a
        # smaller period cutoff and a rotation recurrence across the map.
        script = """
            import {patterns, scan, findDips, bend, modeBend, oldGap, shelfWidth}
                from './site/spectrum-model.js';
            const readings = Object.keys(patterns).map(name => {
                const dips = findDips(name);
                const rows = [2.2, 3, 3.8].map(b => scan(name,b,4,.05,441).filter((_,i)=>i%20===0));
                return {name, dips, rows, terms:dips.map(modeBend)};
            });
            console.log(JSON.stringify({readings, bend, oldGap, shelf:shelfWidth(33,2.5,14,-1)}));
        """
        result = json.loads(subprocess.check_output(
            ['node', '--input-type=module', '-e', script], cwd=Path(__file__).parent))
        self.assertEqual(len(result['readings']), 2)
        self.assertAlmostEqual(result['shelf'], 33**-2.5*(1-.5*math.cos(56*math.log(33))), places=15)
        np.testing.assert_allclose(result['oldGap'], [completed_gap(x) for x in (.5, 1, 1.5)], atol=1e-13, rtol=0)
        self.assertAlmostEqual(result['bend'], bend(), places=13)
        for reading in result['readings']:
            name = reading['name']
            expected = list(blind_modes(name))
            for t, dip, term in zip(expected, reading['dips'], reading['terms'], strict=True):
                self.assertEqual(dip['turns'], 1)
                self.assertAlmostEqual(dip['t'], t, places=8)
                self.assertAlmostEqual(term, mode_bend(t), places=13)
            for sigma, row in zip((.7, .5, .3), reading['rows'], strict=True):
                self.assertEqual(len(row), 23)
                for frequency, item in enumerate(row, start=4):
                    self.assertEqual(item['t'], frequency)
                    target = response(name, sigma, frequency)
                    self.assertLess(abs(complex(item['re'], item['im'])-target), 1e-11)
                    self.assertAlmostEqual(item['peak'], abs(target), delta=1e-11)

    def test_domain(self):
        for s in (.25+2j, 1+1j):
            with self.assertRaises(ValueError):
                pulse_integral(.3, s)
        for a in (0, .5):
            with self.assertRaises(ValueError):
                translated_remainder(a, .5, 1, .01, 20)


if __name__ == '__main__':
    unittest.main()
