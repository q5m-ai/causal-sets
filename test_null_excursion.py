import math
import unittest

import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import roots_legendre

from arithmetic_balance import coefficients
from null_excursion import bound, excursion, shoot, speed


class ExcursionTests(unittest.TestCase):
    def test_sharp_shooting(self):
        for a, b in [(.01, .17), (.25, .75), (1/3, 2/3), (.249, .251), (.72, .98)]:
            self.assertAlmostEqual(excursion(a, b), bound(a, b), delta=5e-13)
            self.assertAlmostEqual(bound(a, b), bound(1-b, 1-a), delta=1e-14)
            self.assertLess(np.max(abs(shoot(a, b))), 4e-12)
            self.assertTrue(np.all(shoot(a, b, .99) > 0))
            self.assertTrue(np.all(shoot(a, b, 1.01) < 0))
        self.assertAlmostEqual(math.exp(bound(1/3, 2/3)), 1.05196408622201)

    def test_green_operator(self):
        # Independent Dirichlet Green matrix for the transverse quadratic form.
        a, b = .23, .7
        for depth in (48, 128):
            x, w = roots_legendre(depth)
            u = a+(b-a)*(1+x)/2
            factors = np.array([speed(t, a, b) for t in u])*np.sqrt(w*(b-a)*coefficients()[3]/4)
            gram = (np.minimum.outer(u, u)-np.outer(u, u))*np.outer(factors, factors)
            value = eigvalsh(gram)[-1]
            self.assertLess(abs(value-1), 2/depth**2)

    def test_smooth_and_sheared(self):
        a, b = 1/3, 2/3
        values = [excursion(a, b, t) for t in [.1, .01, .001, 0.]]
        self.assertTrue(np.all(np.diff(values) > 0))
        self.assertLess(values[-1]-values[-2], 1e-4)
        self.assertGreater(shoot(a, b, taper=.01)[0], 0.)
        self.assertLess(shoot(a, b, 1.02, .01)[0], 0.)
        x, y = shoot(a, b, shear=1.)
        self.assertGreater(x, .05)
        self.assertLess(y, -.048)
        np.testing.assert_allclose(shoot(a, b, shear=-1.), [y, x], atol=1e-12, rtol=0.)
        self.assertEqual(speed(.2, a, b), 0.)

    def test_domains(self):
        with self.assertRaises(ValueError):
            bound(.3, .2)
        with self.assertRaises(ValueError):
            shoot(.1, .8, factor=-1.)
        with self.assertRaises(ValueError):
            excursion(.3, .7, .8)


if __name__ == '__main__':
    unittest.main()
