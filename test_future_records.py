"""Small-order tests of the transitivity certificate, not the asymptotics."""

import itertools
import unittest

import numpy as np

import future_records as records
from causal_forks import _before, _diamond
from test_causal_forks import direct


class FutureRecordTests(unittest.TestCase):
    def test_two_genuine_positions_and_only_two_possible_triples(self):
        old, parts, choices = records.two_places()
        signatures = []
        for y in choices:
            points = np.vstack((old, y))
            order = _before(points, points)
            sizes = [np.count_nonzero(order[i] & order[:, j]) for i, j in zip(*order.nonzero())]
            self.assertEqual(np.bincount(sizes).tolist(), [186, 26, 3])
            self.assertEqual(direct(order), 129-186+9*26-16*3)
            signatures.append(np.bincount(order.sum(axis=0), weights=order.sum(axis=1)))
        self.assertFalse(np.array_equal(*signatures))
        survivors = []
        for bits in itertools.product(range(2), repeat=3):
            if not any(records._compare(old, parts, choices[[bits[i]]], choices[[bits[j]]], i, j)
                       for i, j in itertools.combinations(range(3), 2)):
                survivors.append(bits)
        self.assertEqual(survivors, [(0, 0, 0), (1, 1, 1)])

    def test_matching_ignores_both_label_orders(self):
        rng = np.random.default_rng(713)
        for seed in range(8):
            cloud = _diamond(256, seed)
            old, future = cloud[cloud[:, 0] < 0], cloud[cloud[:, 0] >= 0]
            rng.shuffle(old)
            past = _before(old, old)
            incidence = _before(old, future)
            for k in (0, len(old)//2, len(old)):
                second = incidence[k:, rng.permutation(len(future))]
                self.assertEqual(records.matching_deficit(past, incidence[:k], second), 0)
        self.assertEqual(records.flat_trial(512, 4), (251, 1))

    def test_not_a_named_matching(self):
        # a < b, and b may only be paired with a column containing a.
        p = np.array([[0, 1], [0, 0]], dtype=bool)
        a = np.array([[1, 0, 0]], dtype=bool)
        b = np.array([[0, 1, 1]], dtype=bool)
        self.assertEqual(records.matching_deficit(p, a, b), 1)
        self.assertEqual(records.matching_deficit(p.T, b, a), 1)
        # The two old rows in the second block are interchangeable in it.
        # Their reported past can be reassigned to the unrelated vertex.
        p = np.array([[0, 1, 0], [0, 0, 0], [0, 0, 0]], dtype=bool)
        self.assertEqual(records.matching_deficit(p, ~a, np.vstack((a, ~a))), 0)
        self.assertEqual(records.matching_deficit(p, ~a, np.vstack((~a, a))), 0)

    def test_domains(self):
        p = np.triu(np.ones((3, 3), dtype=bool), 1)
        a, b = p[:1], p[1:]
        for inputs in ((p.astype(int), a, b), (p, a, b.T), (p, a, ~b),
                       (p, a, b[:, :2]), (p | p.T, a, b)):
            with self.assertRaises(ValueError):
                records.matching_deficit(*inputs)
        for n, r in ((0, 1), (2, -1), (1., 0)):
            with self.assertRaises(ValueError):
                records.flat_trial(n, r)


if __name__ == '__main__':
    unittest.main()
