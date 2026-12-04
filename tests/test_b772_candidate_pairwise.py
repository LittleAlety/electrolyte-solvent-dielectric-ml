import json
import unittest

import numpy as np

from scripts.b772_multiconformer_orca.compare_proton_candidates import BASE, compare, proper_rmsd


class CandidateComparisons(unittest.TestCase):
    def test_rigid_motion_without_reflection(self):
        a = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
        self.assertLess(proper_rmsd(a, a[:, [1, 2, 0]] + 5), 1e-10)
        self.assertGreater(proper_rmsd(a, -a), 0.1)

    def test_archived_log_coordinate_energy_and_pairs(self):
        rows = json.loads((BASE / "acceptance.json").read_bytes())["runs"]
        pairs = list(compare(rows))
        self.assertEqual(len(pairs), 3)
        self.assertAlmostEqual(float(pairs[0][3]), -7.237217, places=5)
        self.assertLess(float(pairs[1][2]), 0.03)
        self.assertGreater(float(pairs[2][2]), 1.2)
