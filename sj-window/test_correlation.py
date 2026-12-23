import unittest
import numpy as np
from correlation import perturb, approximation, SIGMA


class PairedNoise(unittest.TestCase):
    def test_endpoints(self):
        z = np.random.default_rng(1).normal(size=(4,100))
        for sign in (-1, 1):
            x = perturb(z, sign)
            np.testing.assert_allclose(x[0], sign*x[1])
        with self.assertRaises(ValueError):
            perturb(z, 1.1)

    def test_covariance(self):
        z = np.random.default_rng(23).normal(size=(4,100000))
        x = perturb(z, -.6)
        np.testing.assert_allclose(x.std(axis=1), SIGMA, rtol=.012)
        self.assertAlmostEqual(np.corrcoef(x)[0,1], -.6, delta=.008)

    def test_linear_prediction(self):
        self.assertLess(approximation(10.5, -1), .99)
        self.assertGreater(approximation(10.5, 0), .99)
        self.assertGreater(approximation(10, -1), .99)
