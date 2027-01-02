"""Finite-order checks for notes/causal-forks.md, not the ATG theorem."""

import itertools
import math
import unittest

import numpy as np

import causal_forks as forks


def direct(order):
    """Full bracket, independently enumerating all strictly intermediate events."""
    total = len(order)
    for a, b in zip(*order.nonzero()):
        inside = np.count_nonzero(order[a] & order[:, b])
        total += {0: -1, 1: 9, 2: -16, 3: 8}.get(inside, 0)
    return total


def append(order, ancestors):
    new = np.pad(order, (0, 1))
    new[:-1, -1] = ancestors
    return new


def star(h):
    # One root below h forced events and three options.
    order = np.zeros((4+h, 4+h), dtype=bool)
    order[0, 1:] = True
    return order, np.arange(len(order)) <= h


class CausalForkTests(unittest.TestCase):
    def test_birth_from_full_brackets(self):
        rng = np.random.default_rng(311)
        for n in (0, 7, 24, 55):
            p = forks._diamond(n, n)
            order = forks._before(p, p)
            for _ in range(10):
                marked = rng.random(n) < .2
                j = marked | order[:, marked].any(axis=1)
                delta = direct(append(order, j)) - direct(order)
                self.assertEqual(forks.birth_bracket(order, j), delta)
                # Incomparable future events can be removed without changing this birth.
                sub = order[np.ix_(j, j)]
                self.assertEqual(delta, direct(append(sub, True))-direct(sub))

    def test_layer_differences_and_legal_options(self):
        for h, expected in enumerate((84, -81, 40, -8, 0)):
            order, j = star(h)
            found = forks.fork_witness(order, j)
            self.assertEqual(len(found), int(h < 4))
            if found:
                self.assertEqual(found[0].layer, h)
            total = 0
            for bits in itertools.product((0, 1), repeat=3):
                mask = j.copy()
                mask[-3:] = bits
                delta = direct(append(order, mask)) - direct(order)
                total += (-1)**(3-sum(bits)) * delta
            self.assertEqual(total, expected)
            self.assertEqual(forks.interaction(h), total)

    def test_coprime_layers_cannot_both_be_removed_by_a_phase(self):
        self.assertEqual(math.gcd(forks.interaction(1), forks.interaction(3)), 1)
        # At eighth roots the third layer is blind but the first is not.
        for k in range(1, 8):
            z = np.exp(1j*math.pi*k/4)
            self.assertAlmostEqual(z**forks.interaction(3), 1.)
            self.assertGreater(abs(z**forks.interaction(1) - 1), .7)

    def test_parity_unitary_and_correlation(self):
        order, j = star(0)
        table = np.empty((2, 2, 2))
        for bits in np.ndindex(table.shape):
            mask = j.copy()
            mask[-3:] = bits
            table[bits] = (-1)**(direct(append(order, mask))-direct(order))
        # For this star the point term and empty-root weight cancel,
        # and the optional links contribute one sign per bit.
        basis = np.array([[1, -1j], [1, 1j]]) / math.sqrt(2)
        diag = np.einsum('ia,jb,kc,abc->ijk', basis, basis, basis, table)
        np.testing.assert_allclose(abs(diag), 2*np.einsum('ij,ik->ijk', np.eye(2), np.eye(2)),
                                   atol=1e-14)
        self.assertEqual(forks.parity_bound(30, 45), 1.)
        self.assertEqual(forks.parity_bound(30, 30), 1/32)
        self.assertEqual(forks.parity_bound(30, 30, 4), 1/16)

    def test_two_disjoint_futures_do_not_interact(self):
        p = forks._diamond(20, 909)
        base = forks._before(p, p)
        # Both sets of new events can depend on the same past.
        a = p[:, 0] < .25
        b = p[:, 0] < 0
        left = append(append(base, a), np.r_[a, True])
        right = append(base, b)
        whole = append(left, np.r_[b, False, False])
        self.assertEqual(direct(whole)+direct(base), direct(left)+direct(right))

    def test_packed_witness_from_unpatterned_order(self):
        p = forks._diamond(512, [20270102, 512, 0])
        order = forks._before(p, p)
        base = p[:, 0] < 0
        found = forks._sparse_witness(p)
        self.assertGreaterEqual(len(found), 3)
        used = set()
        for f in found:
            self.assertEqual(order[f.root, base].sum(), f.layer)
            common = set()
            for a, b in itertools.combinations(f.options, 2):
                common.update(np.flatnonzero(base & order[:, a] & order[:, b]
                                             & (order[:, base].sum(axis=1) < 4)))
            self.assertEqual(common, {f.root})
            for v in f.options:
                self.assertFalse(base[v] or order[~base, v].any())
                for w in used:
                    self.assertFalse((base & order[:, v] & order[:, w]
                                      & (order[:, base].sum(axis=1) < 4)).any())
            used.update(f.options)
        # Recheck simultaneous choices against whole-order interval counts.
        linear = {}
        empty = direct(append(order, base))
        for f in found:
            for v in f.options:
                mask = base.copy()
                mask[v] = True
                linear[v] = direct(append(order, mask))-empty
        weights = [-1, 9, -16, 8, 0, 0, 0]
        for seed in (3, 7, 101):
            choose = np.random.default_rng(seed).random(len(order)) < .6
            mask = base.copy()
            expected = empty
            for f in found:
                chosen = [i for i in f.options if choose[i]]
                mask[chosen] = True
                d, h = len(chosen), f.layer
                expected += sum(linear[i] for i in chosen)
                expected += weights[h+d]-weights[h]-d*(weights[h+1]-weights[h])
            self.assertEqual(direct(append(order, mask)), expected)

    def test_sparse_matches_order_only(self):
        for n in (1, 36, 170):
            points = forks._diamond(n, 5)
            dense = forks.fork_witness(forks._before(points, points), points[:, 0] < 0)
            for batch in (1, 23, 256):
                self.assertEqual(forks._sparse_witness(points, batch), dense)
            self.assertEqual(sum(forks.flat_counts(n, 5)), len(dense))
        # Two common active ancestors invalidate a clean fork.
        order, base = star(1)
        order[1, 2:] = True
        self.assertEqual(forks.fork_witness(order, base), ())

    def test_domains(self):
        order, base = star(1)
        for operation in (forks.birth_bracket, forks.fork_witness):
            for bad in (~base, base.astype(int), base[:-1]):
                with self.assertRaises(ValueError):
                    operation(order, bad)
            with self.assertRaises(ValueError):
                operation(~order, base)
        for args in ((0, 0), (1, -1), (2, np.inf), (3, 1, 0)):
            with self.assertRaises(ValueError):
                forks.parity_bound(*args)
        with self.assertRaises(ValueError):
            forks.interaction(-1)
        with self.assertRaises(ValueError):
            forks.flat_counts(0, 0)


if __name__ == '__main__':
    unittest.main()
