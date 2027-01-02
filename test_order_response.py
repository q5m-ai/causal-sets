import math
import unittest
from unittest.mock import patch

import numpy as np

from causal_forks import _before, _diamond
import order_response as response


class OperatorTests(unittest.TestCase):
    def test_block_reduction_and_relations(self):
        # Exhaust all forward edge sets on five vertices. The Boolean square
        # checks transitivity and identifies every non-cover independently.
        pairs = np.triu_indices(5, 1)
        for code in range(1024):
            a = np.zeros((5, 5), bool)
            a[pairs] = (code >> np.arange(10)) & 1
            indirect = a @ a
            if (indirect & ~a).any():
                with self.assertRaises(ValueError):
                    response.link_operator(a)
                continue
            links = (a & ~indirect).astype(float)
            expected = (links.T-links)*math.sqrt(math.pi/5)/3
            for order, matrix in [(a, expected), (a.T, -expected)]:
                np.testing.assert_allclose(response.link_operator(order).toarray(), matrix)
            blocks = [a[:2, :2].T, a[:, 2:].T]
            np.testing.assert_allclose(response.reduce_blocks(5, blocks).toarray(), expected)

    def test_streamed_sample_and_source(self):
        x = _diamond(145, 272)
        a = response.link_operator(_before(x, x))
        perm = np.argsort(x[:, 0])
        streamed = response.sample_operator(len(x), 272)
        self.assertEqual((streamed-a[perm][:, perm]).nnz, 0)
        for skew in [a, response.sample_operator(145, 364, .8)]:
            nodes, mass = response.measure(response.couplings(skew, 145))
            self.assertAlmostEqual(mass.sum(), 1.)
            for t in (.1, 1., 10.):
                direct = np.linalg.solve(np.eye(145)+t*skew.toarray(), np.ones(145))
                self.assertAlmostEqual(mass @ (1/(1+(nodes*t)**2)), direct.mean())

    def test_weighted_control(self):
        for h, ratio in [(.2, 1.185186), (.4, 1.185211), (.6, 1.185439), (.8, 1.187248)]:
            nodes, mass = response.radial_measure(h)
            self.assertAlmostEqual(mass.sum(), 1.)
            self.assertEqual(nodes[-1], 0.)
            self.assertGreater(mass[-1], 0.)
            a, b, c = nodes[-2:-5:-1]
            self.assertAlmostEqual((3*c-a)/(2*b-a), ratio, delta=6e-7)

    def test_nearly_split_chain_retry(self):
        # This strict interior triggered STEMR nonconvergence on one LAPACK
        # build. Force the failure portably, but use the real QR solver.
        x = _diamond(1024, [20270124, 1024, 7])
        inside = _before(x[[172]], x)[0] & _before(x, x[[0]])[:, 0]
        self.assertEqual(inside.sum(), 69)
        a = response.link_operator(_before(x[inside], x[inside]))
        edges = response.couplings(a, 69)
        solver = response.eigh_tridiagonal

        def retry(d, e, **options):
            if not options:
                raise np.linalg.LinAlgError('did not converge')
            self.assertEqual(options['lapack_driver'], 'stev')
            return solver(d, e, **options)

        with patch.object(response, 'eigh_tridiagonal', side_effect=retry):
            nodes, w = response.measure(edges)
        self.assertEqual(len(w), len(edges)+1)
        for t in [.5, 1., 2.]:
            direct = np.linalg.solve(np.eye(69)+t*a.toarray(), np.ones(69)).mean()
            self.assertAlmostEqual(w @ (1/(1+(t*nodes)**2)), direct, delta=1e-13)

    def test_domains(self):
        for a in (np.eye(2), np.eye(2, dtype=bool), np.zeros((0, 0), bool),
                  np.zeros((2, 3), bool), np.array([[False, True], [True, False]])):
            with self.assertRaises(ValueError):
                response.link_operator(a)
        for rows in ([], [np.zeros((2, 1), bool)], [np.zeros((1, 2), bool)]):
            with self.assertRaises(ValueError):
                response.reduce_blocks(1, rows)
        with self.assertRaises(ValueError):
            response.sample_operator(10, 123, 1.)
        with self.assertRaises(ValueError):
            response.couplings(np.eye(2), 0)
        with self.assertRaises(ValueError):
            response.radial_measure(0., 1)


if __name__ == '__main__':
    unittest.main()
