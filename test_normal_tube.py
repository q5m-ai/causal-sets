"""Check the scale filter, smooth-face cancellation and accumulated null tents."""

import math
import unittest

from scipy.integrate import quad

from normal_tube import plane_profile, tent_strip
from test_dimension_kernels import _plane_quadrature


class NormalTubeTests(unittest.TestCase):
    def test_beta_inversion_against_whole_signed_cone(self):
        for d in range(2, 9):
            for t in (.75, 1.8):
                with self.subTest(d=d, t=t):
                    actual = _plane_quadrature(d, 1, t)
                    self.assertAlmostEqual(plane_profile(d, t), actual, delta=2e-9)

    def test_positive_scale_average_includes_negative_tail(self):
        for d, c in ((2, .5), (4, math.pi/24), (6, math.pi**2/360)):
            self.assertLess(plane_profile(d, 4), 0)
            for t in (.9, 3.5):
                # v=sin^2(theta) removes both endpoint singularities in N4.
                mass = 2/math.pi * quad(lambda a: math.sin(a) *
                    plane_profile(d, t*math.sin(a)), 0, math.pi/2, epsabs=1e-11)[0]
                positive = d*c**(2/d) / math.gamma(2/d) * t * math.exp(-c*t**d)
                self.assertAlmostEqual(mass, positive, delta=2e-10)

    def test_volume_jacobian_is_needed_for_zero_face_mass(self):
        # Plane floor, d=3. Vary A(t)=1+b*t near zero, in scaled coordinates.
        # The exact diamond average is 1+b*(u-lag/2). The radial primitive
        # for the original K_3 at this average is pi*lag^2*(1-3z/4)*exp(-z).
        # Differentiate the *finite* truncated cone including the point.
        c = math.pi/12
        a = 2*c**(2/3)/math.gamma(5/3)

        def density(u, b, jacobian):
            def integrand(t):
                z = c*t**3*(1+b*(u-t/2))
                return (1+b*(u-t))*math.pi*t*t*(1-.75*z)*math.exp(-z)

            pair = quad(integrand, 0, u, epsabs=1e-12, epsrel=1e-12)[0]
            return a*(1-pair)*(1+b*u if jacobian else 1)

        def first(u, jacobian):
            b = 2e-5
            return (density(u, b, jacobian)-density(u, -b, jacobian))/(2*b)

        # At u=1 use the primitive pi*t^4*exp(-c*t^3)/4 for t*F_3(t).
        expected_first = a * math.exp(-c) * (1 - 3*c - math.pi/6*(1-.75*c) + math.pi/12)
        self.assertAlmostEqual(first(1, True), expected_first, delta=1e-8)
        for jacobian, expected in ((True, 0), (False, 1)):
            mass = quad(lambda u: first(u, jacobian), 0, 6, epsabs=1e-8)[0]
            self.assertAlmostEqual(mass, expected, delta=1e-7)

    def test_tent_action_against_direct_radial_integral(self):
        eps = .21
        tube, action = tent_strip(eps)
        radial = 0.0
        for j in range(1, 18):
            r = 4**(-j)
            radial += quad(lambda s: (1-s)/eps * plane_profile(3,
                min(s-r/2, 6*r-s)/eps), r, 4*r, points=[13*r/4])[0]
        self.assertAlmostEqual(radial, action, places=11)
        self.assertGreater(tube, 0)

    def test_two_scales_of_one_fixed_roof_not_two_different_regions(self):
        for phase, ratio, response in ((.5, 5/4, 1.566803), (11/16, 19/11, 1.387787)):
            scale = phase*4**-12
            tube, action = tent_strip(scale)
            self.assertAlmostEqual(tube, ratio, delta=1e-7)
            self.assertAlmostEqual(action, response, delta=1e-6)
            self.assertAlmostEqual(tent_strip(scale, levels=36)[1], action, places=12)

    def test_regression_domains(self):
        for d, t in ((1, 1), (3, -1), (4, 6)):
            with self.assertRaises(ValueError):
                plane_profile(d, t)
        with self.assertRaises(ValueError):
            tent_strip(0)
        with self.assertRaises(ValueError):
            tent_strip(1, levels=0)


if __name__ == "__main__":
    unittest.main()
