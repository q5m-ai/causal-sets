"""Independent timelike BDG checks. Quadrature does not prove a limit."""

import cmath
import math
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import j0, roots_legendre

from timelike_boundary import (
    embedded_coefficient, isolated_box_coefficient, missing_fraction,
)
from timelike_cube import _both_outside, cube_terms, fitted_wall_coefficient


def clipped_volume(d, x, y):
    """Direct time/normal integration on the WRONG side of the wall.

    Endpoints at times 0,1, wall distances x,y, zero relative tangential
    displacement. No boost of the diamond and no null-coordinate fraction.
    """
    unit_ball = math.pi**((d-2)/2) / math.gamma(d/2)

    def section(z):
        a, b = x+z, y+z
        switch = (1+a*a-b*b)/2
        return unit_ball*quad(lambda t: min(t*t-a*a, (1-t)**2-b*b)**((d-2)/2),
                              a, 1-b, points=[switch], epsabs=1e-13)[0]

    return quad(section, 0, (1-x-y)/2, epsabs=1e-12)[0]


def finite_slab_increment_3d(duration, order):
    """Isolated minus embedded, per wall area, density one, width >= duration.

    Direct signed K difference. At fixed tangential proper lag s the finite
    time-cap integral gives acosh(T/s)-sqrt(1-(s/T)^2). No Mellin multiplier
    or fitted limit. Both quadrature panels are retained, including the tail.
    """
    nodes, w = roots_legendre(order)
    u = (1+nodes[:, None])/2
    h = (1+nodes[None, :])/2
    a = 1-u*u
    tau = u*np.sqrt(1+a)
    loss = missing_fraction(3, a, h)
    limit = tau*duration
    split = np.minimum(9, limit)
    total = np.zeros_like(loss)

    def kernel(z):
        return (1-27*z/8+9*z*z/8)*np.exp(-z)

    for lo, hi in ((0., split), (split, limit)):
        for x, weight in zip((nodes+1)/2, w/2):
            r = lo+(hi-lo)*x  # r = s*tau
            z = math.pi/12*r**3
            cap = np.arccosh(limit/r) - np.sqrt(1-(r/limit)**2)
            total += weight*(hi-lo)*r**3*cap*(kernel(z*(1-loss))-kernel(z))
    beta = 2*(math.pi/12)**(2/3) / math.gamma(5/3)
    return -2*beta*(w @ (total*2*u**3/tau**4) @ w)/4


class TimelikeBoundaryTests(unittest.TestCase):
    def test_embedded_agrees_with_dll_38_in_and_beyond_table(self):
        for d in (*range(2, 19), 23, 30):
            candidate = ((math.pi/2 if d % 2 == 0 else 1)
                         * (2*math.sqrt(math.pi)*d*math.gamma((d+1)/2))**(-1/d)
                         / math.gamma(.5+1/d))
            self.assertAlmostEqual(embedded_coefficient(d), candidate, places=14)

    def test_lorentz_fourier_laplace_reduction_against_signed_bessel_slice(self):
        # Original d=3 causal kernel, with actual spatial Fourier transform.
        c = math.pi/12
        for z, k in ((2+.4j, 1.5), (2+3j, 1.0)):
            def physical(t):
                def radial(v):
                    x = c*t**3*(1-v*v)**1.5
                    return v*j0(k*t*v)*(1-27*x/8+9*x*x/8)*math.exp(-x)
                return 2*math.pi*t*t*cmath.exp(-z*t)*quad(radial, 0, 1,
                    points=[.9, .99], epsabs=1e-11)[0]

            w = cmath.sqrt(z*z+k*k)
            direct = quad(physical, 0, 18, complex_func=True, epsabs=2e-10)[0]
            reduced = quad(lambda t: math.pi*t*t*(1-.75*c*t**3)*
                cmath.exp(-w*t-c*t**3), 0, 18, complex_func=True)[0]
            self.assertLess(abs(direct-reduced), 2e-9)

    def test_spacelike_and_timelike_normals_are_different(self):
        c = math.pi/12
        beta = 2*c**(2/3) / math.gamma(5/3)
        def t_slice(t):
            return math.pi*t**3*(1-.75*c*t**3)*math.exp(-c*t**3)

        # Time-normal radial integral vanishes. Space-normal log moment does not.
        self.assertAlmostEqual(quad(t_slice, 0, 8)[0], 0, places=12)
        log_moment = quad(lambda t: math.log(t)*t_slice(t), 0, 8)[0]
        self.assertAlmostEqual(-beta*log_moment/math.pi, embedded_coefficient(3), places=11)
        # Euclidean 3-ball: integrate the induced measure only on its timelike belt.
        belt = quad(lambda t: 2*math.pi*math.sqrt(1-2*t*t),
                    -1/math.sqrt(2), 1/math.sqrt(2))[0]
        self.assertAlmostEqual(belt, math.pi**2/math.sqrt(2), places=11)

    def test_clipping_fraction_by_independent_spacetime_volumes(self):
        for d in (2, 3, 4, 6):
            c = math.pi**((d-1)/2)/(2**(d-1)*d*math.gamma((d+1)/2))
            for x, y in ((0, 0), (.1, .3), (.4, .12), (0, .8)):
                a = abs(y-x)
                f = missing_fraction(d, a, 2*min(x, y)/(1-a))
                direct = clipped_volume(d, x, y) / (c*(1-a*a)**(d/2))
                self.assertAlmostEqual(f, direct, delta=2e-10)
            self.assertAlmostEqual(missing_fraction(d, 0, 0), .5, places=12)
            self.assertEqual(missing_fraction(d, .2, 1), 0)
            self.assertEqual(missing_fraction(d, 1, 0), 0)

    def test_isolated_2d_exact_and_3d_finite_slab(self):
        self.assertAlmostEqual(isolated_box_coefficient(2), math.pi**1.5/8, places=13)
        prediction = isolated_box_coefficient(3)-embedded_coefficient(3)
        self.assertAlmostEqual(prediction, .0696732939, delta=1e-10)
        for duration in (10, 100, 1000):
            coarse = finite_slab_increment_3d(duration, 40)
            fine = finite_slab_increment_3d(duration, 68)
            self.assertAlmostEqual(coarse, fine, delta=3e-8)
            self.assertLess(abs(fine-prediction), .5/duration**2)

    def test_two_walls_retain_the_intersection_of_the_losses(self):
        # Independent Cartesian slices of the common past/future outside both.
        def section(u):
            def height(v):
                return max(0., 1-math.hypot(u+.1, v+.2)-math.hypot(u+.3, v+.08))
            return quad(height, 0, .5, epsabs=2e-10)[0]

        direct = quad(section, 0, .5, epsabs=2e-9)[0]
        self.assertGreater(direct, 0)
        self.assertAlmostEqual(_both_outside(.1, .2, .3, .08, 24), direct, delta=1e-7)
        self.assertEqual(_both_outside(.4, .4, .4, .4, 24), 0)

    def test_cube_fit_on_synthetic_finite_means_is_not_the_limit(self):
        coarse, fine = cube_terms(12), cube_terms(16)
        np.testing.assert_allclose(coarse, fine, atol=5e-5, rtol=0)
        means = fine.sum(axis=1)
        np.testing.assert_allclose(means, [6.8351, 9.0776, 11.9046, 15.4810], atol=1e-4)
        self.assertGreater(fine[0, 2], 0)
        self.assertLess(fine[-1, 2], 0)
        fit = fitted_wall_coefficient(means)
        self.assertAlmostEqual(fit, .43224, delta=2e-5)
        self.assertGreater(isolated_box_coefficient(3)-fit, .04)

    def test_quadrature_refinement_and_input_domain(self):
        for d in range(2, 9):
            coarse = isolated_box_coefficient(d, order=20)
            fine = isolated_box_coefficient(d, order=48)
            self.assertGreater(fine, embedded_coefficient(d))
            self.assertAlmostEqual(coarse, fine, delta=2e-8)
        for a, h in ((1.01, .5), (0, -.1), (math.nan, 0)):
            with self.assertRaises(ValueError):
                missing_fraction(3, a, h)
        for d in (1, True, 2.5):
            with self.assertRaises(ValueError):
                embedded_coefficient(d)


if __name__ == '__main__':
    unittest.main()
