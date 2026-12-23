"""Numerical checks for the five device models. Run from the repository root."""
import importlib.util
from pathlib import Path
import unittest

import numpy as np


def load(folder):
    path = next((Path(__file__).resolve().parent / folder).glob("*_sim.py"))
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


pn = load("pn-junction-simulation")
mos = load("power-mosfet-simulation")
sj = load("superjunction-mosfet")
sic = load("sic-schottky-diode")
gan = load("gan-hemt-2deg")


class DeviceTests(unittest.TestCase):
    def test_pn_boundary_and_fd(self):
        for bias in [0, -1, -3]:
            args = pn.NA0, pn.ND0, bias
            p = pn.depletion_params(*args)
            _, _, _, psi = pn.analytic_profiles(*args, [-p["W"], p["W"]])
            np.testing.assert_allclose(psi, [0, p["Vbi"] - bias])
            x, num = pn.poisson_fd(*args)
            exact = pn.analytic_profiles(*args, x)[-1]
            self.assertLess(np.max(abs(exact-num)), .001*p["Vj"])

    def test_pn_domain(self):
        with self.assertRaises(ValueError):
            pn.depletion_params(pn.NA0, pn.ND0, 1.5)

    def test_mos_threshold(self):
        v = np.linspace(0, 10, 501)
        threshold = mos.threshold_voltage()
        current = mos.drain_current(v, 10, threshold, .2)
        self.assertAlmostEqual(mos.extract_vth_linear(current, v), threshold)
        self.assertTrue(np.all(current[v < threshold] == 0))

    def test_silicon_limit(self):
        nd = np.logspace(13, 17, 50)
        bv = mos.breakdown_voltage(nd)
        np.testing.assert_allclose(mos.r_on_specific(nd), mos.silicon_limit(bv))
        np.testing.assert_allclose([bv[0], bv[-1]], [29096, 2.9096], rtol=.0001)

    def test_superjunction_reference(self):
        length = sj.column_height_for_bv(600)
        self.assertAlmostEqual(sj.sj_breakdown(length), 600)
        ratio = sj.conventional_rsp(600)/sj.sj_rsp(length, 1e16)
        self.assertAlmostEqual(ratio, 20.62, places=2)

    def test_sic_series_resistance(self):
        v = np.array([-.3, 0, .001, .6, 1.5, 3])
        for temp in [273, 300, 450]:
            i = sic.solve_with_rs(v, temp)
            self.assertTrue(np.all(np.diff(i) > 0))
            np.testing.assert_allclose(i, sic.thermionic_current(v-i*sic.R_S, temp),
                                       rtol=1e-8, atol=1e-25)

    def test_sic_extraction(self):
        phi = sic.richardson_extraction(np.linspace(280, 450, 60))[-1]
        self.assertAlmostEqual(phi, 1.073668, places=5)

    def test_gate_cutoff(self):
        for x in [.10, .25]:
            vt = gan.threshold_voltage(x, 25)
            self.assertLess(vt, 0)
            self.assertEqual(gan.sheet_density(x, 25, vt-.01), 0)
            self.assertGreater(gan.sheet_density(x, 25, 0), 0)
        with self.assertRaises(ValueError):
            gan.sheet_density(.25, 0)


if __name__ == "__main__":
    unittest.main()
