import unittest

import numpy as np
from scipy.special import roots_legendre

from arithmetic_history import local_average, order_signal, tangent
from propagation_tail import displacement_density
from shared_clocks import from_beat, shared, tangent_bank


PAIR = np.array([111.02953554317, 111.87465917699])


class ClockTests(unittest.TestCase):
    def test_same_scale_before_averaging(self):
        # One interval through all five middle events, also smaller intervals.
        order = np.triu(np.ones((7, 7), bool), 1)
        order[2, 3] = order[4, 5] = False
        clocks = np.r_[PAIR, 106., PAIR[0]]
        x, w = roots_legendre(96)
        ref = np.zeros((len(clocks), len(clocks)), complex)
        for a, b in zip(*np.nonzero(order)):
            i = np.flatnonzero(order[a] & order[:, b])
            if len(i):
                y = 2*np.log(len(order)/len(i))
                f = order_signal(order[np.ix_(i, i)])(x)*w
                # Direct integration: run both clocks on each convolution sample.
                scale = (y+x[:, None]+x).ravel()
                modes = np.exp(1j*np.outer(clocks, scale))
                ref += (modes*np.outer(f, f).ravel()) @ modes.conj().T
        ref /= 42
        idx = [4, 6, 2, 0, 1, 5, 3]
        for sample in [order, order.T[np.ix_(idx, idx)]]:
            np.testing.assert_allclose(shared(sample, clocks), ref, atol=2e-15, rtol=0.)
        np.testing.assert_allclose(shared(order, clocks-clocks[0]), ref, atol=2e-15, rtol=0.)

    def test_tangent_by_scale_integration(self):
        clocks = np.r_[PAIR, 110.]
        q = clocks[:, None]-clocks[None, :]
        x, w = roots_legendre(128)
        shape = np.exp(1j*q[..., None]*x) @ (w*tangent(x))
        y = (np.arange(48)[:, None]*4+2*(x+1)).ravel()
        for c in [np.diag([-6., 2., 2., 2.]), np.diag([-1., 1., 1., 1.])]:
            density = displacement_density(c, y, 96)*np.tile(2*w, 48)
            ref = shape**2*(np.exp(1j*q[..., None]*y) @ density)
            matrix = tangent_bank(c, clocks)
            np.testing.assert_allclose(matrix, ref, atol=2e-14, rtol=0.)
            self.assertGreater(np.linalg.eigvalsh(matrix)[0], 0.)
            value, beat_gain, mass_gain = from_beat(q[1, 0], ref[1, 0], ref[0, 0].real)
            self.assertAlmostEqual(value, local_average(c, .01)[1], delta=2e-10)
            self.assertAlmostEqual(beat_gain, 19197.20, delta=.01)
            self.assertAlmostEqual(mass_gain, 1474.807, delta=.001)

    def test_domains(self):
        for z in ([], [0., 30.], [np.nan], [[1., 2.]]):
            with self.assertRaises(ValueError):
                shared(np.zeros((3, 3), bool), z)
        for args in [(0., 1., 1.), (1., 1., 1j), (np.inf, 0., 1.)]:
            with self.assertRaises(ValueError):
                from_beat(*args)


if __name__ == '__main__':
    unittest.main()
