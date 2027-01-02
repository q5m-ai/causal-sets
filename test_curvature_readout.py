import math
import unittest

import numpy as np

import curvature_readout as readout
from link_spectrum import link_operator, sample_operator
from wave_response import radial_measure


class ReadoutTests(unittest.TestCase):
    def test_bands_against_full_spectral_projections(self):
        a = sample_operator(72, 298).toarray()*2
        lam, basis = np.linalg.eigh(1j*a)
        weights = abs(basis.sum(axis=0))**2/len(a)
        centers = []
        for lo, hi in [(3/4, np.inf), (5/12, 3/4), (7/24, 5/12)]:
            take = (lam >= lo) & (lam < hi)
            self.assertTrue(take.any())
            centers.append(np.average(lam[take], weights=weights[take]))
        direct = [(a.sum(axis=1)**2).mean(), 2*centers[1]/centers[0]-1,
                  3*centers[2]/centers[0]-1]
        np.testing.assert_allclose(readout.readings(a), direct, atol=1e-12, rtol=0)
        np.testing.assert_allclose(readout.readings(-a), direct, atol=1e-12, rtol=0)

    def test_flat_and_weak_curvature(self):
        # Independently vary the full weighted continuum operator.
        slopes = []
        for k in [.002, .001]:
            lam, w = radial_measure(2*math.sqrt(k)/(1+math.sqrt(k)))
            x = lam[-2:-5:-1]
            d = np.arange(1, 4)*x/x[0]-1
            m = readout.estimate_moment(w @ lam**2, math.pi**2/15)
            slopes.append([d[2]/d[1], m/k])
        result = 2*np.array(slopes[1])-slopes[0]
        np.testing.assert_allclose(result, [32/27, 1.], rtol=0., atol=1e-6)

    def test_unresolved_is_not_a_flat_answer(self):
        for order in [np.zeros((3, 3), bool), np.triu(np.ones((3, 3), bool), 1)]:
            self.assertTrue(np.isnan(readout.readings(link_operator(order))[1:]).all())
        for group, i in [(5, 0), (0, -1)]:
            with self.assertRaises(ValueError):
                readout.sample(50, group, i)
        for ref in [0., -1., np.inf]:
            with self.assertRaises(ValueError):
                readout.estimate_moment(1., ref)


if __name__ == '__main__':
    unittest.main()
