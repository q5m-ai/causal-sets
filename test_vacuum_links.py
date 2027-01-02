import math
import unittest

import numpy as np

from order_response import link_operator
from vacuum_link_limit import Integrals
from vacuum_links import Wave, read_order, trial


def relations(wave, points):
    n = len(points)
    full = np.zeros((n, n), bool)
    offset = 0
    for block in wave.blocks(points):
        full[offset:offset+len(block), :block.shape[1]] = block
        offset += len(block)
    return full.T


def boundary_action(wave, points):
    # Recompute from the Jacobi endpoint action, not the optical coordinates.
    u, v = points[:, :2].T
    i, j = np.triu_indices(len(u), 1)
    gap = 2*(v[j]-v[i])
    for z, (f, df, g, dg) in zip(points[:, 2:].T, wave.frame(u)):
        np.testing.assert_allclose(f*dg-df*g, 1., atol=5e-12, rtol=0.)
        b = f[i]*g[j]-f[j]*g[i]
        left, right = dg[i]*f[j]-df[i]*g[j], f[i]*dg[j]-g[i]*df[j]
        gap -= (left*z[i]**2-2*z[i]*z[j]+right*z[j]**2)/b
    out = np.zeros((len(u), len(u)), bool)
    out[i, j] = gap > 0
    return out


class VacuumTests(unittest.TestCase):
    def test_same_past_and_full_order(self):
        flat = Wave(0.)
        past = flat.sprinkle(23, 842)*[.25, .75, math.sqrt(3)/4, math.sqrt(3)/4]
        for e in [0., 9., -9.]:
            wave = Wave(e)
            points = wave.with_past(399, 136, past, True)
            np.testing.assert_array_equal(past, points[:len(past)])
            ids = points[:, 0].argsort()
            order = relations(wave, points[ids])
            np.testing.assert_array_equal(order, boundary_action(Wave(e, step=.013), points[ids]))
            before = ids < len(past)
            self.assertFalse(order[np.ix_(~before, before)].any())
            np.testing.assert_array_equal(order[np.ix_(before, before)],
                                          relations(flat, past[past[:, 0].argsort()]))
            a = link_operator(order)
            x = a @ np.ones(len(points))
            p, q = [np.sqrt(order.sum(axis=j)/(len(points)-1)) for j in range(2)]
            y = a @ x
            expected = [(x*x).mean(), (y*y).mean(),
                        ((y-math.pi**2/3*(2*(p-q)**2-p-q))**2).mean()]
            np.testing.assert_allclose(read_order(len(points), wave.blocks(points[ids])), expected)
            swapped = points[ids][:, [0, 1, 3, 2]]
            np.testing.assert_array_equal(relations(Wave(-e), swapped), order)

    def test_fixed_count(self):
        a, b = trial(512, 6, True)
        self.assertEqual(a[:2], b[:2])
        self.assertEqual(a[1], 512)
        self.assertGreater(a[0], 0)

    def test_flat_and_constant_wave(self):
        model = Integrals(Wave(0.), 6)
        m2, m4, residual = model.summary()
        self.assertAlmostEqual(m2, math.pi**2/15)
        self.assertAlmostEqual(m4, 2*math.pi**4/315)
        self.assertLess(residual, 1e-26)
        slopes = []
        for e in [.04, .02]:
            wave = Wave(e, False)
            a = math.sqrt(e)
            np.testing.assert_allclose(wave.axes(0., 1.), [math.sinh(a)/a, math.sin(a)/a],
                                       atol=2e-13, rtol=0.)
            obj = Integrals(wave, 7)
            values = obj.summary()
            slopes.append(np.array([6*obj.full-1, values[0]/m2-1, values[2]])/e**2)
        np.testing.assert_allclose((4*slopes[1]-slopes[0])/3,
                                   [1/252, -11/5292, math.pi**4/1749600], rtol=0., atol=1e-10)

    def test_smooth_front(self):
        wave = Wave(9.)
        np.testing.assert_allclose(wave.axes(.05, .24), .19, atol=1e-13, rtol=0.)
        obj = Integrals(wave, 16)
        self.assertLess(abs(6*obj.full-wave.volume_ratio()), 3e-6)
        np.testing.assert_allclose(obj.summary(), [.589007, .489790, .004740], atol=5e-6, rtol=0.)

    def test_domains(self):
        for a in [np.nan, 10., -10.]:
            with self.assertRaises(ValueError):
                Wave(a)
        with self.assertRaises(ValueError):
            Integrals(Wave(1.), 2)
        with self.assertRaises(ValueError):
            Wave(1., False).with_past(20, 10, np.empty((0, 4)))
        with self.assertRaises(ValueError):
            list(Wave(0.).blocks(np.zeros((4, 4))))
        with self.assertRaises(ValueError):
            list(trial(1, 1))


if __name__ == '__main__':
    unittest.main()
