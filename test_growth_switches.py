"""Check actual toggles by recounting intervals, not by the guard criterion."""

from itertools import product
import unittest

import numpy as np

from causal_forks import _before, _diamond
from growth_switches import flat_switches, placement_loss, switches


def change(order, squares, settings):
    result = order.copy()
    for (x, w, y, z), bits in zip(squares, settings, strict=True):
        if bits & 1:
            result[[x, w], y] ^= True
        if bits & 2:
            result[[x, w], z] ^= True
    return result


def profile(order, k=3):
    interior = order.astype(float) @ order
    if np.any((interior > 0) & ~order):
        raise AssertionError('lost transitivity')
    return np.array([order.sum(0)] + [(order & (interior == j)).sum(0) for j in range(k+1)])


def signature(order):
    # Use the multiset of *all* neighbor degrees rather than their sums.
    degrees = list(zip(order.sum(0).tolist(), order.sum(1).tolist()))
    keys = []
    for i, (a, b) in enumerate(degrees):
        neighbors = order[:, i] if a < b else order[i]
        keys.append((a, b, tuple(sorted(degrees[j] for j in neighbors.nonzero()[0]))))
    return tuple(sorted((keys[i], keys[j]) for i, j in zip(*order.nonzero())))


class SwitchTests(unittest.TestCase):
    def test_every_column_setting_and_unlabelled_full_swaps(self):
        n, trial = 384, 5
        cloud = _diamond(n, [20270115, n, trial])
        order = _before(cloud, cloud)
        squares = flat_switches(n, trial)
        self.assertEqual(len(squares), 3)
        expected = profile(order)
        seen = set()
        for setting in product(range(4), repeat=3):
            new = change(order, squares, setting)
            np.testing.assert_array_equal(profile(new), expected)
            if set(setting) <= {0, 3}:
                np.testing.assert_array_equal(profile(new.T), profile(order.T))
                seen.add(signature(new))
        self.assertEqual(len(seen), 8)

    def test_shared_endpoints_and_larger_cutoff(self):
        cloud = _diamond(512, [20270115, 512, 4])
        order = _before(cloud, cloud)
        early, late = cloud[:, 0] < -.16, cloud[:, 0] > .16
        rng = np.random.default_rng(91204)
        for k in (0, 3, 5):
            squares = switches(order, early, late, k)
            self.assertTrue(squares)
            pairs = [(x, y) for a, b, c, d in squares for x in (a, b) for y in (c, d)]
            self.assertEqual(len(set(pairs)), 4*len(squares))
            self.assertLess(len(set(x for x, _ in pairs)), 2*len(squares))
            for x, w, y, z in squares:
                self.assertTrue(order[x, y] and order[w, z])
                self.assertFalse(order[w, y] or order[x, z])
            expected = profile(order, k)
            for _ in range(8):
                new = change(order, squares, rng.integers(4, size=len(squares)))
                np.testing.assert_array_equal(profile(new, k), expected)
            # Even unbalanced single-cell edits must be legal.
            new = order.copy()
            for pair in pairs:
                new[pair] = rng.integers(2)
            np.testing.assert_array_equal(profile(new, k)[2:], expected[2:])

    def test_exact_rounding_of_placement_bound(self):
        self.assertEqual(placement_loss([]), 0)
        # Twelve toggles on the same two columns: each has at most
        # 1+12+66+220+495 = 794 sign patterns, between 512 and 1024.
        squares = [(2*i, 2*i+1, 24, 25) for i in range(12)]
        self.assertEqual(placement_loss(squares), 2)
        self.assertEqual(placement_loss(squares[:4]), 0)
        self.assertEqual(placement_loss((x, w, y, 25+x) for x, w, y, _ in squares), 1)

    def test_domains(self):
        p = np.triu(np.ones((3, 3), dtype=bool), 1)
        a, b = p[:, 1], p[1]
        self.assertEqual(switches(p, a, b), ())
        bad = p.copy()
        bad[0, 2] = False
        for inputs in ((p, a, b, -1), (p, b, a), (p, a, a), (p, a, b[:2]),
                       (p, a.astype(float), b), (bad, a, b), (p | p.T, a, b),
                       (p.astype(float), a, b), (p[:, :2], a, b)):
            with self.assertRaises(ValueError):
                switches(*inputs)
        for args in ((0, 1), (1, -1), (1., 1)):
            with self.assertRaises(ValueError):
                flat_switches(*args)


if __name__ == '__main__':
    unittest.main()
