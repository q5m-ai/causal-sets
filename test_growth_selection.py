"""Small exhaustive checks, independent of the ATG determinant limit."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
import unittest

import numpy as np

import growth_selection as growth
from causal_forks import _before
from future_records import two_places


def induced(n, edges, bits):
    order = np.zeros((n, n), dtype=bool)
    for (i, j), active in zip(edges, bits):
        order[i, j] = active
    for k in range(n):
        order |= order[:, k, None] & order[k, None, :]
    return order.tobytes()


class GrowthTests(unittest.TestCase):
    def test_law_per_labelling_and_consistent_prefixes(self):
        # Enumerate *raw* forward graphs and signed permutations of normal
        # magnitudes, not the link/absence test or the recursion on constraints.
        for n in range(1, 6):
            edges = list(combinations(range(n), 2))
            fair = Counter(induced(n, edges, bits)
                           for bits in product((0, 1), repeat=len(edges)))
            threshold = Counter()
            for ranks in permutations(range(1, n+1)):
                for signs in product((-1, 1), repeat=n):
                    z = [r*s for r, s in zip(ranks, signs)]
                    threshold[induced(n, edges, (z[i]+z[j] > 0 for i, j in edges))] += 1
            for law, counts in ((growth.fair_mass, fair), (growth.endpoint_mass, threshold)):
                prefixes = Counter()
                for key in fair:
                    p = np.frombuffer(key, dtype=bool).reshape(n, n)
                    q = Fraction(counts[key], counts.total())
                    self.assertEqual(law(p), q)
                    self.assertEqual(law(p[::-1, ::-1]), q)
                    prefixes[p[:-1, :-1].tobytes()] += q
                for key, mass in prefixes.items():
                    p = np.frombuffer(key, dtype=bool).reshape(n-1, n-1)
                    self.assertEqual(law(p), mass)

    def test_same_histogram_different_predictions(self):
        parent = np.zeros((3, 3), dtype=bool)
        parent[0, 1] = True
        for model, matching in ((growth.fair_mass, Fraction(1, 8)), (growth.endpoint_mass, 0)):
            self.assertEqual(growth.next_event(parent, np.arange(3) == 0, model), Fraction(1, 8))
            self.assertEqual(growth.next_event(parent, np.arange(3) == 2, model), matching)
        for a in (0, 1/3, 1/2):
            counts = growth.fork_counts(a, 32768, 6543)
            self.assertEqual(counts, growth.fork_counts(a, 32768, 6543, batch=143))
            u, v = counts
            if a == 0:
                self.assertAlmostEqual(u/(4*v), 1, delta=.1)
            elif a == 1/2:
                self.assertEqual(v, 0)
            else:
                self.assertTrue(3.5 < u/(4*v) < 6)

    def test_first_variation(self):
        old, _, choices = two_places()
        responses = []
        for y in choices:
            points = np.vstack((old, y))
            responses.append(growth.sign_response(_before(points, points)))
        self.assertEqual(responses, [(186, 8041, 952915), (186, 8041, 952798)])
        for i in (0, 2):
            p = np.zeros((4, 4), dtype=bool)
            p[0, 1] = p[i, 3] = True
            signs = {(a, b): 1 if p[a, b] else -1 for a, b in combinations(range(4), 2)}
            w = sum(signs[a]*signs[b] for a, b in combinations(signs, 2) if set(a) & set(b))
            self.assertEqual(growth.sign_response(p), (2, 4, w))

    def test_action_normalizers(self):
        chain = np.triu(np.ones((3, 3), dtype=bool), 1)
        fork = chain.copy()
        fork[1, 2] = False
        antichain = np.zeros((2, 2), dtype=bool)
        self.assertEqual(growth.birth_normalizer(antichain), {1: 1, 0: 2, -1: 1})
        self.assertEqual(growth.birth_normalizer(chain[:2, :2]), {1: 1, 0: 1, 9: 1})
        self.assertEqual(growth.birth_normalizer(chain), {1: 1, 0: 1, 9: 1, -7: 1})
        self.assertEqual(growth.birth_normalizer(fork), {1: 1, 0: 1, 9: 2, -17: 1})

    def test_domains(self):
        p = np.zeros((4, 4), dtype=bool)
        p[0, 1] = p[2, 3] = True
        for bad in (p.astype(int), p[:2], p | p.T):
            with self.assertRaises(ValueError):
                growth.endpoint_mass(bad)
        for bad in (np.zeros(4, dtype=bool), np.arange(4) == 1, np.zeros(4)):
            with self.assertRaises(ValueError):
                growth.next_event(p, bad)
        for a, n in ((-.1, 10), (.51, 12), (0., 0), (0, 1.)):
            with self.assertRaises(ValueError):
                growth.fork_counts(a, n, 0)


if __name__ == '__main__':
    unittest.main()
