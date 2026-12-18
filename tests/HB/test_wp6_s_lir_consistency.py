"""WPB6 S_LiR ensemble conclusions must match the ensemble table.

Two arithmetic errors survived in CONCLUSIONS_S_LiR_ENS.md (DME|SL written as
-0.1262 instead of -0.135925; DOL|SL as +0.0520 instead of +0.042244), and the
conclusion "all three pairs exceed 0.05 eV" followed from them.  The generated
report WP6_S_LiR_ENS_REPORT.md always had the correct pairs, so this is a
report-vs-data consistency check, not a physics dispute.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "explicit_solvation" / "liMR_ensemble"
TABLE = D / "s_lir_ens_table.csv"
CONCLUSIONS = D / "CONCLUSIONS_S_LiR_ENS.md"
AUTO_REPORT = D / "WP6_S_LiR_ENS_REPORT.md"
H = 0.05


def _values() -> dict:
    with TABLE.open(encoding="utf-8") as fh:
        return {r["molecule"]: float(r["S_LiR_ens_ev"])
                for r in csv.DictReader(fh) if r["status"] == "COMPUTED"}


def test_ensemble_pairs_recomputed_from_the_table():
    v = _values()
    assert set(v) == {"DME", "DOL", "SL"}
    assert v["DME"] - v["DOL"] == pytest.approx(-0.178169, abs=1e-5)
    assert v["DME"] - v["SL"] == pytest.approx(-0.135925, abs=1e-5)
    assert v["DOL"] - v["SL"] == pytest.approx(+0.042244, abs=1e-5)
    # the corrected conclusion: only two of three exceed the 0.05 eV floor
    above = [p for p in ((v["DME"] - v["DOL"]), (v["DME"] - v["SL"]),
                         (v["DOL"] - v["SL"])) if abs(p) > H]
    assert len(above) == 2
    assert abs(v["DOL"] - v["SL"]) < H


def test_written_conclusions_carry_the_corrected_numbers():
    text = CONCLUSIONS.read_text(encoding="utf-8")
    assert "修正记录" in text
    for good in ("-0.135925", "+0.042244", "-0.178169"):
        assert good in text or good.replace("-", "−") in text, good
    # the wrong numbers may appear ONLY in the correction note (the '>' block);
    # outside it they must no longer stand as conclusions or table entries
    body = "\n".join(line for line in text.splitlines()
                     if not line.lstrip().startswith(">"))
    assert "−0.1262" not in body and "-0.1262" not in body
    assert "−0.0520" not in body and "+0.0520" not in body
    assert "仍低于 0.05" in text


def test_auto_report_and_conclusions_agree():
    auto = AUTO_REPORT.read_text(encoding="utf-8")
    for good in ("-0.1782", "-0.1359", "+0.0422"):
        assert good in auto, good
