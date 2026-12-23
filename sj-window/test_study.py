import unittest
import numpy as np
import study as s


class Physics(unittest.TestCase):
    def test_original_limit(self):
        v, r = s.evaluate(20, 10, np.zeros(4), pitch=1e-8)
        self.assertAlmostEqual(v, 600)
        self.assertAlmostEqual(r, 4.993207, places=6)

    def test_symmetry(self):
        noise = np.array([.02, -.01, .005, 0])
        other = np.array([-.01, .02, -.005, 0])
        self.assertAlmostEqual(s.evaluate(30, 10, noise)[0], s.evaluate(30, 10, other)[0])

    def test_field_integration(self):
        # Integrate a periodic charge profile independently on 1000 cells.
        rho = s.Q * np.repeat([1.01e16, -1e16], [505, 495])
        ex = np.r_[0, np.cumsum(rho-rho.mean())] * 2e-4/1000/s.EPS
        ex -= ex[:-1].mean()
        length = .003
        ez = np.sqrt(s.EC**2 - np.max(abs(ex))**2) - abs(rho.mean())*length/(2*s.EPS)
        self.assertAlmostEqual(ez*length, s.evaluate(30, 10, [.01, 0, .005, 0])[0])

    def test_out_of_range(self):
        with self.assertRaises(ValueError):
            s.evaluate(30, 10, [0, 0, .5, 0])
        self.assertEqual(s.evaluate(30, 100, np.zeros(4))[0], 0)

    def test_statistics(self):
        self.assertLess(s.wilson(99, 100)[0], .99)
        self.assertGreater(s.wilson(4096, 4096)[0], .99)
        with self.assertRaises(ValueError):
            s.choose([s.score(20, 10, s.sample(50, 1))])

    def test_replication(self):
        self.assertEqual(s.score(29, 10.5, s.sample(1000, 42)),
                         s.score(29, 10.5, s.sample(1000, 42)))


if __name__ == '__main__':
    unittest.main()
