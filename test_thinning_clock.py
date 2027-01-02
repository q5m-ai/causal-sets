import math
import unittest

import numpy as np

from causal_forks import _before, _diamond
from thinning_clock import (census, draw, gradient_trials, layer_law, ratio,
                            readings, split_reading, trials)


class ClockTests(unittest.TestCase):
    def test_layers_against_matrix_square(self):
        # All closures on five naturally numbered vertices, with duplicates.
        ids = np.repeat(np.arange(5), [1, 2, 3, 1, 2])
        for mask in range(1024):
            sites = np.zeros((5, 5), bool)
            sites[np.triu_indices(5, 1)] = (mask >> np.arange(10)) & 1
            for k in range(5):
                sites |= sites[:, k:k+1] & sites[k:k+1]
            order = sites[np.ix_(ids, ids)]
            m = (order.astype(int) @ order)[order]
            counts, sizes = census(order)
            self.assertEqual(counts, tuple((m == j).sum() for j in range(3)))
            self.assertEqual(sizes.sum(), len(ids))

    def test_independent_deletion(self):
        for a in [.01, .1, .4]:
            mark = np.array([a, 1-2*a, a])
            for t in [.1, .3, .75, 1.]:
                law = np.array([sum(mark[k-1]*math.comb(k, j)*t**j*(1-t)**(k-j)
                                    for k in range(j, 4)) for j in range(1, 4)])
                p, q, _ = law/law.sum()
                recovered = layer_law([1., p/2, q/2+3*p*p/8])
                np.testing.assert_allclose(recovered, law/law.sum(), atol=2e-15, rtol=0.)
                self.assertAlmostEqual(ratio([1, 2, 3], recovered), 3*a/(1+a)**2, delta=2e-13)

    def test_unmarked_and_time_reversal(self):
        points = _diamond(173, 987)
        full, half = draw(_before(points, points), .25+.2*points[:, 0], 321)
        for order in (full, half):
            ids = np.random.default_rng(83).permutation(len(order))
            turned = order.T[np.ix_(ids, ids)]
            np.testing.assert_equal(readings(order), readings(turned))
            np.testing.assert_equal(split_reading(order), split_reading(turned)[::-1])
        self.assertEqual(trials(100, 1).shape, (1, 5, 2))
        self.assertEqual(gradient_trials(100, 1).shape, (1, 2, 2))

    def test_unresolved_and_domains(self):
        self.assertTrue(np.isnan(readings(np.zeros((3, 3), bool))[0]))
        self.assertTrue(np.isnan(split_reading(np.zeros((5, 5), bool))).all())
        self.assertTrue(np.isnan(ratio([1, 2, 3], layer_law([1, 2, 3]))))
        self.assertTrue(np.isnan(ratio([1, 1, 1])))
        for bad in (np.eye(3, dtype=bool), np.eye(3, k=1, dtype=bool), np.zeros(3)):
            with self.assertRaises(ValueError):
                census(bad)
        with self.assertRaises(ValueError):
            ratio([2, .3])
        with self.assertRaises(ValueError):
            ratio([2, 3], [1])
        with self.assertRaises(ValueError):
            layer_law([2., -1., 0.])
        with self.assertRaises(ValueError):
            draw(np.zeros((5, 5), bool), .6, 0)


if __name__ == '__main__':
    unittest.main()
