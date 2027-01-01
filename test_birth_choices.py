"""Whole-order checks for tied-birth witnesses; see notes/tied-births.md."""

import itertools
import math
from collections import Counter
import unittest

import numpy as np

import birth_choices as choices
from causal_forks import _before, _diamond
from test_causal_forks import append, direct


def toggle(base, ties, settings):
    chosen = base.copy()
    for tie, setting in zip(ties, settings, strict=True):
        for j, v in enumerate(tie.options):
            chosen[v] = bool(setting & (1 << j))
    return chosen


def histogram(order):
    return np.bincount(order.sum(axis=0), weights=order.sum(axis=1), minlength=len(order))


class TiedBirthTests(unittest.TestCase):
    def test_open_minkowski_configuration(self):
        # Strict margins permit small open balls, not a null coincidence.
        p = [(-.1, 0., 0., 0.)]
        p += [(-.1, .18, s, 0.) for s in (-.06, -.02, .02, .06)]
        p += [(-.04, 0., 0., s) for s in (-.05, .05)]
        p += [(-.04, .235, .02, 0.)]
        p += [(-.04, .235, .06, s) for s in (-.005, 0., .005)]
        p += [(.04, .08*math.cos(t), .08*math.sin(t), 0.)
              for t in (0., 2*math.pi/3, 4*math.pi/3)]
        points = np.array(p)
        for a, b in itertools.combinations(points, 2):
            self.assertGreater(abs(abs(a[0]-b[0])-np.linalg.norm(a[1:]-b[1:])), .001)
        base = points[:, 0] < 0
        order = _before(points, points)
        self.assertEqual(order[:5, base].sum(axis=1).tolist(), [2, 0, 0, 1, 3])
        (tie,) = choices.tied_births(order, base)
        self.assertEqual(tie.changes, (0, 10, 23, 1, 23, 1, 14, 0))
        self.assertEqual(tie.minima, (0, 7))
        for i in range(8):
            changed = append(order, toggle(base, [tie], [i]))
            self.assertEqual(direct(changed)-direct(append(order, base)), tie.changes[i])

    def test_all_tied_settings_in_an_ordinary_sample(self):
        seed = [20270103, 512, 0]
        points = _diamond(512, seed)
        order = _before(points, points)
        base = points[:, 0] < 0
        ties = choices.tied_births(order, base)
        self.assertEqual(len(ties), 3)
        self.assertEqual(choices.flat_ties(512, seed), (3, 3))
        reference = direct(append(order, base))
        minimum = reference + sum(min(t.changes) for t in ties)
        # Compute each full interval size once for the old order. A new
        # endpoint preserves them. For the 512 settings use an independent
        # incidence product rather than the search's difference formulas.
        old = direct(order)
        degrees = order.sum(axis=0)
        table = np.array([toggle(base, ties, s) for s in itertools.product(range(8), repeat=3)])
        inside = order.astype(float) @ table.T
        self.assertFalse(np.any((inside > 0) & ~table.T))
        weights = np.array([-1, 9, -16, 8, 0])
        brackets = old+1+(weights[np.minimum(inside.astype(int), 4)]*table.T).sum(axis=0)
        self.assertEqual(brackets.min(), minimum)
        self.assertEqual(np.sum(brackets == minimum), 8)
        signatures = set()
        for mask in table[brackets == minimum]:
            new = append(order, mask)
            self.assertEqual(direct(new), minimum)
            diff = histogram(new)[:-1]-histogram(order)
            np.testing.assert_array_equal(diff, np.bincount(degrees[mask], minlength=512))
            signatures.add(tuple(histogram(new)))
        self.assertEqual(len(signatures), 8)

    def test_realizable_whole_actions(self):
        seed = [20270103, 512, 0]
        points = _diamond(512, seed)
        order = _before(points, points)
        base = points[:, 0] < 0
        ties = choices.tied_births(order, base)
        outcomes = Counter()
        for settings in itertools.product(*(tie.minima for tie in ties)):
            chosen = toggle(base, ties, settings)
            kept = order[np.ix_(chosen, chosen)]
            final = append(kept, np.ones(len(kept), dtype=bool))
            outcomes[len(final), direct(final)] += 1
        self.assertEqual(choices.flat_classes(512, seed), max(outcomes.values()))
        self.assertEqual(choices.flat_classes(2048, [20270103, 2048, 2]), 2)
        steps = [(3, -7), (1, -1), (-1, 1), (-3, 7), (1, 0)]
        totals = Counter(tuple(np.asarray(mask) @ steps)
                         for mask in itertools.product(range(2), repeat=len(steps)))
        self.assertEqual(choices._joint_mode(steps), max(totals.values()))
        with self.assertRaises(ValueError):
            choices._joint_mode([(1, 1)]*63)

    def test_mod_two_certificate_can_reject_dependent_triples(self):
        ties = [choices.Tie((i, i+1, i+2), (0, 1, 1, 1, 1, 1, 1, 0))
                for i in (0, 3, 6)]
        degrees = [2, 6, 6, 1, 1, 2, 3, 3, 8]
        self.assertEqual(choices._independent(ties, degrees), (ties[0], ties[2]))

    def test_no_triples_and_invalid_domains(self):
        self.assertEqual(choices.flat_ties(1, 0), (0, 0))
        with self.assertRaises(ValueError):
            choices.flat_ties(0, 1)
        with self.assertRaises(ValueError):
            choices.tied_births(np.array([[False, True], [False, False]]), [False, True])


if __name__ == '__main__':
    unittest.main()
