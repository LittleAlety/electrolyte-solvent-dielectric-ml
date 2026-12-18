"""Cancellation ranges retain all tasks, raw state text and explicit precedence."""
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import slurm_array_states_20261212 as parser


def test_real_cancelled_ranges_do_not_lose_ten_tasks():
    a = "".join(f"5062035_{i}|COMPLETED|0:0\n" for i in range(1, 7)) + "5062035_[7-12%2]|CANCELLED by 59540|0:0\n"
    b = "".join(f"5068390_{i}|COMPLETED|0:0\n" for i in range(1, 8)) + "5068390_[8-11%2]|CANCELLED by 59540|0:0\n"
    assert len(parser.array_states(a, "5062035", 12)) == 12
    assert len(parser.array_states(b, "5068390", 11)) == 11


def test_all_states_and_explicit_precedence_preserve_full_state_text():
    result = parser.array_states("1_[1-3%2]|CANCELLED by 59540|0:0\n1_2|RUNNING|0:0\n", "1", 3)
    assert result == {"1": ["CANCELLED by 59540", "0:0"], "2": ["RUNNING", "0:0"], "3": ["CANCELLED by 59540", "0:0"]}
    assert parser.base_state(result["1"][0]) == "CANCELLED"


@pytest.mark.parametrize("text", ["1_[0-3]|PENDING|0:0", "1_[1-4]|PENDING|0:0", "1_[3-1]|PENDING|0:0",
                                  "1_[1-x]|PENDING|0:0", "1_1|ALIEN|0:0", "1_1|RUNNING|bad",
                                  "1_1|RUNNING|0:0", "garbled", "2_[1-3]|PENDING|0:0"])
def test_malformed_out_of_scope_unknown_or_missing_denominator_rejected(text):
    with pytest.raises(ValueError):
        parser.array_states(text, "1", 3)
