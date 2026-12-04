import csv
import unittest

from scripts.b773_corrected_transfer.deletion_sensitivity import FOLDER, sensitivity, summarize


class DeletionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with (FOLDER / "predictions.csv").open() as stream:
            cls.rows = list(sensitivity(list(csv.DictReader(stream))))

    def test_full_scoring_reproduces_audited_baselines(self):
        import json
        comparisons = json.loads((FOLDER / "summary.json").read_bytes())["comparisons"]
        for row in self.rows:
            if row["axis"] == "none":
                original = comparisons[row["split"]]
                self.assertEqual(row["eligible_rows"], original["n_rows"])
                self.assertEqual(row["evaluated_pairs"], original["evaluated_rows"])
                self.assertAlmostEqual(row["delta_mae"], original["delta_mae_A1_minus_A0"])

    def test_novel_salt_unevaluated_rows_stay_in_denominator(self):
        row = next(r for r in self.rows if r["split"] == "LEAVE_SOURCE_OUT_NOVEL_SALT"
                   and r["deleted"] == "10.1002/cphc.200800483")
        self.assertEqual((row["eligible_rows"], row["evaluated_pairs"]), (24, 3))
        self.assertGreater(row["delta_mae"], -1)

    def test_empty_scoring_set(self):
        self.assertIsNone(summarize([])["delta_mae"])
