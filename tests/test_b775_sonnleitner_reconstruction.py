import csv
import unittest
from collections import Counter
from math import pi

from scipy.integrate import quad
from scripts.b775_dielectric_spectra.sonnleitner_reconstruction import (
    PARAMETERS, gaussian, permittivity,
)


class ReconstructionTests(unittest.TestCase):
    def test_table_endpoints_and_denominators(self):
        with PARAMETERS.open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(Counter(r["source_name"] for r in rows), {"EAN": 7, "PAN": 7, "d3-EAN": 1})
        self.assertEqual(len({r["experimental_source_cluster"] for r in rows}), 1)
        for row in rows:
            static = permittivity(row, 0)
            self.assertLess(abs(static.real - float(row["epsilon_static"])), 0.07)
            self.assertEqual(static.imag, 0)
            self.assertAlmostEqual(permittivity(row, 1e6).real, float(row["epsilon_infinity"]), places=6)

    def test_gaussian_loss_dispersion_normalization(self):
        # Independent zero-frequency Kramers-Kronig integral of positive loss.
        for width in (0.7, 2.1):
            integral, _ = quad(lambda f: -gaussian(f, 4.5, width).imag / f, 0, 50)
            self.assertAlmostEqual(2 * integral / pi, 1, places=9)

    def test_pan_figure_3_6_low_frequency_peak(self):
        # Visual bounds on the published overall loss maximum at 25 Celsius.
        with PARAMETERS.open() as stream:
            row = next(r for r in csv.DictReader(stream)
                       if r["source_name"] == "PAN" and r["T_K"] == "298.15")
        frequencies = [i * 1e-5 for i in range(10, 201)]
        loss, frequency = max((-permittivity(row, f).imag, f) for f in frequencies)
        self.assertTrue(0.0004 < frequency < 0.0007)
        self.assertTrue(5.5 < loss < 6.5)
