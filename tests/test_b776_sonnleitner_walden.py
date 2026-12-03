import csv
import unittest

from scripts.b776_liquid_properties.sonnleitner_walden import SOURCE, exponent, match


class WaldenTest(unittest.TestCase):
    def test_source_denominators_and_units(self):
        with SOURCE.open() as source:
            observations = list(csv.DictReader(source))
        rows = list(match(observations))
        valid = [r for r in rows if not r["missing"]]
        self.assertEqual((len(observations), len(rows), len(valid)), (52, 26, 6))
        self.assertEqual({r["salt"] for r in valid}, {"EAN"})
        point = next(r for r in valid if r["T_K"] == 288.15)
        sigma = next(float(r["value"]) for r in observations if r["source_name"] == "EAN"
                     and r["T_K"] == "288.15" and r["endpoint_id"] == "CONDUCTIVITY")
        self.assertAlmostEqual(point["walden_S_m2_Pa_s_mol"], sigma * 0.108097 * 0.056 / 1216.57)
        self.assertTrue(all(r["lambda_S_m2_mol"] == "" for r in rows if r["missing"]))
        with self.assertRaises(ValueError):
            list(match(observations + observations[:1]))

    def test_fractional_exponent(self):
        rows = [{"eta_Pa_s": v, "lambda_S_m2_mol": 0.002 * v ** -0.8} for v in (1, 2, 5)]
        self.assertAlmostEqual(exponent(rows), 0.8)
