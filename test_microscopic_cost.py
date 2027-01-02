import itertools
import math
import unittest

import numpy as np
from mpmath import mp

from arithmetic_history import interval_cost, order_signal, packet
from causal_forks import _before, _diamond
from microscopic_cost import SIZES, costs, limiting_terms, small_intervals


def direct(order):
    counts = np.zeros(7, dtype=int)
    for i, j in zip(*np.nonzero(order)):
        ids = np.flatnonzero(order[i] & order[:, j])
        if 1 <= len(ids) <= 3:
            edges = order[np.ix_(ids, ids)].sum()
            counts[np.flatnonzero(SIZES == len(ids))[edges]] += 1
    return counts


class MicroscopicTests(unittest.TestCase):
    def test_all_five_vertex_interiors(self):
        for edges in itertools.product([False, True], repeat=10):
            order = np.zeros((5, 5), bool)
            order[np.triu_indices(5, 1)] = edges
            for k in range(5):
                order |= order[:, k, None] & order[None, k, :]
            np.testing.assert_array_equal(small_intervals(order), direct(order))
        points = _diamond(203, 39852)
        full = _before(points, points)
        np.testing.assert_array_equal(small_intervals(full.T), direct(full))

    def test_three_layers_against_full_statistic(self):
        energy = costs(128)
        orders = [np.triu(np.ones((5, 5), bool), 1)]
        for edges in [[], [(1, 2)], [(1, 2), (1, 3)], [(1, 3), (2, 3)]]:
            order = np.zeros((5, 5), bool)
            order[0, 1:] = order[:-1, 4] = True
            for i, j in edges:
                order[i, j] = True
            orders.append(order)
        for order in orders:
            value = small_intervals(order) @ (energy/SIZES)/4
            self.assertAlmostEqual(value, interval_cost(order, 1., .01, 128), delta=1e-16)

    def test_energies_and_flat_weights(self):
        energy = costs(256)
        np.testing.assert_allclose(energy, costs(512), rtol=0, atol=2e-16)
        np.testing.assert_allclose(energy[[1, 3]], energy[0], rtol=0, atol=2e-16)
        self.assertTrue((energy > 0).all())
        self.assertAlmostEqual(limiting_terms(energy)[0], math.sqrt(math.pi)*energy[0]/4)
        self.assertAlmostEqual(limiting_terms(energy).sum(), 2.2190755349e-6, delta=1e-15)
        with mp.workdps(22):
            zeros = [float(mp.zetazero(j).imag) for j in range(1, 13)]
        e = packet(order_signal(np.zeros((1, 1), bool)), zeros)
        self.assertAlmostEqual((abs(e)**2).sum(), energy[0], delta=2e-13)

    def test_domains(self):
        for order in [np.eye(2, dtype=bool), np.eye(2), np.zeros((1, 1), bool),
                      np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]], bool)]:
            with self.assertRaises(ValueError):
                small_intervals(order)


if __name__ == '__main__':
    unittest.main()
