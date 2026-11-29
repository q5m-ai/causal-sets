import math
from pathlib import Path
import re
import unittest
import xml.etree.ElementTree as ET

import numpy as np

from calculations import null_cap_action
from diamond_gluing import crossing_layers, crossing_layer_means, cross_action
from mixed_poisson import discrete_action
from null_mixed import ACTION_CONSTANT, SineMixedCap


def chain(n):
    return np.arange(n)[:, None] < np.arange(n)[None, :]


class FiniteGluingTests(unittest.TestCase):
    def test_all_layers_and_omitted_long_intervals(self):
        # An eight-event chain cut at the waist. Only one crossing Hasse link.
        bridge = np.zeros((4, 4), dtype=bool)
        bridge[-1, 0] = True
        layers = crossing_layers(chain(4), chain(4), bridge)
        self.assertEqual(layers, (1, 2, 3, 4))  # six longer pairs get no weight
        points = np.c_[np.arange(-7, 9, 2) / 8, np.zeros((8, 3))]
        for rho in (0.5, 12):
            whole = discrete_action(rho, points)
            halves = discrete_action(rho, points[:4]) + discrete_action(rho, points[4:])
            self.assertAlmostEqual(cross_action(rho, layers), whole - halves)

    def test_bridge_incidence_not_merely_number_of_links(self):
        # Same two induced orders and one crossing link in each case.
        late = crossing_layers(chain(2), chain(1), np.array([[False], [True]]))
        early = crossing_layers(chain(2), chain(1), np.array([[True], [False]]))
        self.assertEqual(late, (1, 1, 0, 0))
        self.assertEqual(early, (1, 0, 0, 0))
        self.assertEqual(cross_action(1, late), 8 * ACTION_CONSTANT)
        self.assertEqual(cross_action(1, early), -ACTION_CONSTANT)

    def test_multiple_routes_count_one_pair_and_are_label_independent(self):
        # a precedes b,c; both b,c link to d, which precedes e.
        past = np.array([[0, 1, 1], [0, 0, 0], [0, 0, 0]], dtype=bool)
        future = chain(2)
        bridges = np.array([[0, 0], [1, 0], [1, 0]], dtype=bool)
        self.assertEqual(crossing_layers(past, future, bridges), (2, 2, 1, 1))
        bridges[0, 1] = True  # redundant, not a third path to be counted
        p, f = [2, 0, 1], [1, 0]
        self.assertEqual(crossing_layers(past[np.ix_(p, p)], future[np.ix_(f, f)],
                                         bridges[np.ix_(p, f)]), (2, 2, 1, 1))
        self.assertEqual(crossing_layers(future.T, past.T, bridges.T), (2, 2, 1, 1))

    def test_regrouping_two_cuts_retains_links_that_skip_the_middle(self):
        points = np.array([[-6, 0], [-3, -2], [-1, 6], [1, 5], [3, 0], [6, 1]]) / 8
        points = np.c_[points, np.zeros((6, 2))]
        dt = points[None, :, 0] - points[:, None, 0]
        dx = points[None, :, 1] - points[:, None, 1]
        order = (dt > 0) & (dt >= np.abs(dx))
        links = order & ~(order @ order)
        a, b, c = [0, 1], [2, 3], [4, 5]
        self.assertTrue(links[np.ix_(a, c)].any())

        def defect(left, right):
            layers = crossing_layers(order[np.ix_(left, left)], order[np.ix_(right, right)],
                                     links[np.ix_(left, right)])
            return cross_action(5, layers)

        actual = discrete_action(5, points) - sum(discrete_action(5, points[i]) for i in (a, b, c))
        self.assertAlmostEqual(defect(a, b) + defect(a+b, c), actual)
        self.assertAlmostEqual(defect(b, c) + defect(a, b+c), actual)

    def test_empty_cut_and_malformed_orders(self):
        for p, f in ((0, 0), (0, 2), (2, 0), (2, 2)):
            self.assertEqual(crossing_layers(chain(p), chain(f), np.zeros((p, f), dtype=bool)),
                             (0, 0, 0, 0))
        with self.assertRaises(ValueError):
            crossing_layers(np.eye(2, dtype=bool), chain(1), np.ones((2, 1), dtype=bool))
        with self.assertRaises(ValueError):
            crossing_layers(np.eye(3, k=1, dtype=bool), chain(1), np.ones((3, 1), dtype=bool))
        with self.assertRaises(ValueError):
            crossing_layers(chain(2), chain(1), np.ones((1, 2), dtype=bool))


class PoissonGluingTests(unittest.TestCase):
    def test_direct_cross_pairs_against_independent_whole_and_half_actions(self):
        for radius, nu in ((1, 1), (0.75, 16), (2, 256)):
            rho = nu / radius**4
            direct = crossing_layer_means(nu)
            self.assertTrue(all(x > 0 for x in direct))
            np.testing.assert_allclose(direct, crossing_layer_means(nu, 64), rtol=1e-11, atol=0)
            whole = float(null_cap_action(rho, 2*radius, 2*radius))
            half = SineMixedCap(T=radius, epsilon=0).action(rho, angular_order=8)
            self.assertAlmostEqual(cross_action(rho, direct), whole - 2*half, delta=1e-8 * radius**2)

    def test_dense_unit_waist_uses_resolved_one_tip_reductions(self):
        # Numerical calibration, not a proof or use of high-density layer quadrature.
        rho = 1e8
        area = 4 * math.pi
        whole = float(null_cap_action(rho, 2, 2))
        half = SineMixedCap(T=1, epsilon=0).action(rho, angular_order=8)
        self.assertAlmostEqual(whole / area, 1, delta=0.002)
        self.assertAlmostEqual(half / area, 1, delta=0.002)
        self.assertAlmostEqual((whole - 2*half) / area, -1, delta=0.002)

    def test_homepage_plot_uses_reproducible_mean_differences(self):
        html = (Path(__file__).parent / 'site/index.html').read_text()
        table = re.search(r'<details id="gluing-values"[^>]*>.*?(<table>.*?</table>)', html, re.S)
        self.assertIsNotNone(table)
        points = [(float(row.find('th/data').attrib['value']), float(row.findtext('td').replace('−', '-')))
                  for row in ET.fromstring(table[1]).findall('tbody/tr')]
        self.assertEqual([nu for nu, _ in points], [1, 16, 100, 1e4, 1e8, 1e12])
        cap = SineMixedCap(T=1, epsilon=0)
        for nu, ratio in points:
            whole = float(null_cap_action(nu, 2, 2))
            half = cap.action(nu, angular_order=8)
            self.assertAlmostEqual(ratio, (whole - 2*half)/(4*math.pi), delta=5.1e-9)

    def test_dilute_pairs_and_direct_evaluator_domain(self):
        # At nu=0 the bare ordered cross-pair volume is 2*pi^2/105 (R=1).
        nu = 1e-8
        links = crossing_layer_means(nu)[0] / nu**2
        volume = 2 * math.pi**2 / 105
        self.assertLess(links, volume)
        self.assertGreater(links, volume * math.exp(-nu * 2*math.pi/3))
        for bad in (0, -2, math.nan, math.inf, 1e8):
            with self.assertRaises(ValueError):
                crossing_layer_means(bad)
        with self.assertRaises(ValueError):
            cross_action(0, (0, 0, 0, 0))


if __name__ == "__main__":
    unittest.main()
