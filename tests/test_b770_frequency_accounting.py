import importlib.util
import unittest
from pathlib import Path

MODULE = Path(__file__).resolve().parents[1] / "scripts/b770_geometry_remediation/collect_frequency.py"
SPEC = importlib.util.spec_from_file_location("b770_frequency", MODULE)
frequency = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(frequency)


class FrequencyAccountingTests(unittest.TestCase):
    def test_archived_pilot_and_candidate_arrays(self):
        pilot = "4821687_1|RUNNING|0:0\n4821687_[2-9%1]|PENDING|0:0"
        states = frequency.array_states(pilot, "4821687", 9)
        self.assertEqual(states["1"][0], "RUNNING")
        self.assertEqual([states[str(i)][0] for i in range(2, 10)], ["PENDING"] * 8)
        candidate = frequency.array_states("4830935_[1-3%1]|PENDING|0:0", "4830935", 3)
        self.assertEqual(list(candidate.values()), [["PENDING", "0:0"]] * 3)

    def test_explicit_task_precedence_and_missing_tasks(self):
        accounting = "12_2|COMPLETED|0:0\n12_[1-2,4%1]|PENDING|0:0\n13_3|RUNNING|0:0"
        self.assertEqual(frequency.array_states(accounting, "12", 4), {
            "1": ["PENDING", "0:0"], "2": ["COMPLETED", "0:0"], "4": ["PENDING", "0:0"],
        })

    def test_pass_requires_terminal_success_and_remote_identity(self):
        passed = "NUMERICAL_MINIMUM_SCREEN_PASS"
        for state, code in [("CANCELLED", "0:0"), ("COMPLETED", "1:0")]:
            self.assertEqual(frequency.terminal_screen(passed, state, code, True),
                             "REVIEW_SCHEDULER_EXIT")
        self.assertEqual(frequency.terminal_screen(passed, "COMPLETED", "0:0", False),
                         "REVIEW_REMOTE_INPUT_IDENTITY")
        self.assertEqual(frequency.terminal_screen(passed, "COMPLETED", "0:0", True), passed)
        self.assertEqual(frequency.terminal_screen("REJECTED_IMAGINARY_MODE", "FAILED", "1:0", False),
                         "REJECTED_IMAGINARY_MODE")
