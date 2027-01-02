import itertools
import math
import unittest

import numpy as np

from causal_forks import _before
import link_spectrum as links


class LinkTests(unittest.TestCase):
    def test_every_forward_graph(self):
        for n in range(1, 6):
            pairs = np.triu_indices(n, 1)
            for settings in itertools.product([False, True], repeat=len(pairs[0])):
                order = np.zeros((n, n), bool)
                order[pairs] = settings
                if ((order @ order) & ~order).any():
                    with self.assertRaises(ValueError):
                        links.link_operator(order)
                    continue
                cover = (order & ~(order @ order)).astype(float)
                np.testing.assert_allclose(links.link_operator(order).toarray(),
                                           (cover.T-cover)*math.sqrt(math.pi/n)/3)

    def test_streamed_and_permuted(self):
        for h in [0., .8]:
            n, seed = 387, 776
            pts = links._points(n, seed, h)
            order = _before(pts, pts)
            a = links.link_operator(order)
            streamed = links.sample_operator(n, seed, h)
            ids = pts[:, 0].argsort()
            self.assertEqual((a[ids][:, ids] != streamed).nnz, 0)
            rng = np.random.default_rng(600)
            p = rng.permutation(n)
            swapped = links.link_operator(order[np.ix_(p, p)].T)
            self.assertEqual((a[p][:, p] != -swapped).nnz, 0)
            np.testing.assert_allclose(links.diagnostics(a), links.diagnostics(swapped), atol=2e-9)

    def test_weighted_spectrum_not_full_trace(self):
        a = links.sample_operator(63, 8754).toarray()
        edges = links.couplings(a, 63)
        nodes, mass = links.measure(edges)
        self.assertAlmostEqual(mass.sum(), 1.)
        self.assertAlmostEqual(edges[0]**2, (a.sum(axis=1)**2).mean())
        self.assertAlmostEqual(mass @ nodes**2, edges[0]**2)
        self.assertNotAlmostEqual(mass @ nodes**2, (a*a).sum()/len(a))
        lam, modes = np.linalg.eigh(1j*a)
        for t in [0., 1., 3., 10.]:
            direct = np.linalg.solve(np.eye(len(a))+t*a, np.ones(len(a))).mean()
            self.assertAlmostEqual(links.response(edges, t), direct)
            self.assertAlmostEqual((abs(modes.sum(axis=0))**2/(1+(t*lam)**2)).mean(), direct)
            truncated = links.couplings(a, 16)
            # Arnoldi residual: omitted coupling times last solution entry.
            tri = np.diag(truncated, -1)-np.diag(truncated, 1)
            approx = np.linalg.solve(np.eye(16)+t*tri, np.eye(16)[0])
            self.assertLessEqual(abs(links.response(truncated, t)-direct),
                                 t*edges[15]*abs(approx[-1])+1e-14)

    def test_link_count_signal(self):
        # Same total number of links and all higher interval counts; the
        # constant-source second moment can already separate these orders.
        fork = np.zeros((4, 4), bool)
        fork[0, [1, 3]] = True
        matching = fork.copy()
        matching[0, 3], matching[2, 3] = False, True
        for order, expected in ((fork, 6), (matching, 4)):
            b = links.couplings(links.link_operator(order), 4)
            self.assertAlmostEqual(144*b[0]**2/math.pi, expected)

    def test_domains_and_early_stop(self):
        for order in [np.zeros((0, 0), bool), np.zeros((1, 2), bool), np.eye(2),
                      np.eye(1, dtype=bool), ~np.eye(2, dtype=bool)]:
            with self.assertRaises(ValueError):
                links.link_operator(order)
        for n, h in [(0, 0.), (2, 1.), (3, np.nan), (1.5, .2)]:
            with self.assertRaises(ValueError):
                links.sample_operator(n, 0, h)
        a = links.link_operator(np.zeros((5, 5), bool))
        with self.assertRaises(ValueError):
            links.couplings(a, 0)
        with self.assertRaises(ValueError):
            links.diagnostics(a)
        self.assertEqual(links.response(links.couplings(a, 10), 12.), 1.)


if __name__ == '__main__':
    unittest.main()
