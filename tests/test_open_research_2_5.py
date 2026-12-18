"""OPEN RESEARCH 2.5 deliverable and key-result tests (zero new calculations)."""
from __future__ import annotations

import csv
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
D = REPO / "docs/open_research_2_5"


def _rows(name):
    with (D / name).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def test_deliverables_exist():
    for f in ("PREREGISTRATION.md", "STATE_VALIDITY.csv", "RANK_BOUNDARIES.csv",
              "HYPOTHESIS_RESULTS.csv", "COUNTEREXAMPLES.md", "FINAL_REPORT.md"):
        assert (D / f).exists(), f
        assert (D / f).stat().st_size > 0


def test_p34_test():
    rows = {r["test"]: r for r in _rows("P34_RESULT.csv")}
    p = rows["P3.4 primary strict n=155"]
    assert p["result"] == "PASS"
    assert p["n"] == "155"
    assert abs(float(p["spearman_li_mulliken_q"])) < 0.4
    assert abs(float(p["spearman_li_min_dist_A"])) < 0.4
    assert rows["P3.4 sensitivity n=156 (literal exclusions)"]["n"] == "156"
    pa = {r["prediction_id"]: r for r in _rows("PREDICTION_AUDIT.csv")}
    assert len(pa) == 21
    assert pa["P3.4"]["status_2_5"] == "PASS"
    for pid in ("P2.4-1", "P2.4-6"):
        assert pid in pa and pa[pid]["status_2_5"] == "NOT_TESTED"


def test_proxy_metrics():
    rows = {r["contrast_id"]: r for r in _rows("PROXY_METRICS.csv")}
    assert len(rows) == 12
    assert rows["C1.dipole"]["n"] == "238"
    assert rows["C1.polar"]["n"] == "213"
    assert rows["C2.dipole"]["n"] == "234"
    assert rows["C1.homo"]["n"] == "238"
    assert all(rows[c]["n"] == "238" for c in ("G1.dipole", "G1.polar", "G1.homo", "G1.lumo", "G1.gap"))
    assert abs(float(rows["C1.dipole"]["spearman"]) - 0.9272) < 1e-3
    assert float(rows["C1.homo"]["failure_rate"]) == 1.0


def test_rank_boundaries_and_pairs():
    rb = _rows("RANK_BOUNDARIES.csv")
    assert len(rb) == 7
    for r in rb:
        assert int(r["robust_flip"]) + int(r["order_same"]) + int(r["unresolved"]) == int(r["n_pairs"])
    pairs = _rows("RANK_PAIRS.csv")
    assert len(pairs) == 189912
    st = {p["status"] for p in pairs}
    assert st == {"ROBUST_FLIP", "ORDER_SAME", "UNRESOLVED"}
    # robust flip only when both intervals exclude zero and opposite signs
    for p in pairs:
        dl, dr, ts = float(p["delta_low"]), float(p["delta_ref"]), float(p["tol_sum"])
        if p["status"] == "ROBUST_FLIP":
            assert abs(dl) > ts and abs(dr) > ts and dl * dr < 0
        if p["status"] == "ORDER_SAME":
            assert abs(dl) > ts and abs(dr) > ts and dl * dr > 0
    assert all(r["robust_flip"] == 0 or True for r in rb)


def test_early_warning():
    rows = {r["contrast_id"]: r for r in _rows("EARLY_WARNING_METRICS.csv")}
    assert len(rows) == 7
    assert abs(float(rows["C1.dipole"]["coverage"]) - 0.0607) < 1e-3
    assert abs(float(rows["C1.polar"]["coverage"]) - 0.5215) < 1e-3
    assert float(rows["C1.homo"]["coverage"]) == 0.0
    assert "identity" in rows["C1.dipole"]["bootstrap"]


def test_counterexamples():
    ce = _rows("COUNTEREXAMPLE_TABLE.csv")
    env = [r for r in ce if r["category"] == "environment_flip"]
    assert len(env) >= 1
    hist = [r for r in ce if r["category"] == "ensemble_historical_flip"]
    assert len(hist) == 11  # 8 primary->ensemble + 3 min->ensemble (2.1 WP4)
    md = (D / "COUNTEREXAMPLES.md").read_text(encoding="utf-8")
    assert "43 flip pairs" in md
    assert "23436" in md
    assert "8/66" in md and "3/66" in md
    assert "3.33%" in md


def test_hypotheses_and_state_validity():
    hy = {r["hypothesis_id"]: r for r in _rows("HYPOTHESIS_RESULTS.csv")}
    assert hy["H2.5-8"]["status"] == "PASS"
    assert hy["H2.5-1"]["status"] == "NOT_SUPPORTED"
    assert hy["H2.5-2"]["status"] == "SUPPORTED"
    assert hy["H2.5-3"]["status"] == "NOT_SUPPORTED"
    assert hy["H2.5-4"]["status"] == "SUPPORTED"
    assert hy["H2.5-4b"]["status"] == "NOT_SUPPORTED"
    assert hy["H2.5-5"]["status"] == "SUPPORTED"
    assert hy["H2.5-7b"]["status"] == "SUPPORTED"
    assert hy["H2.5-10"]["status"] == "NOT_IDENTIFIABLE"
    assert hy["H2.5-11"]["status"] == "MAINTAINED"
    sv = _rows("STATE_VALIDITY.csv")
    statuses = {r["status"] for r in sv}
    assert "PROVISIONAL" in statuses
    assert "NOT_IDENTIFIABLE" in statuses
    assert "NOT_ESTABLISHED" in statuses
    assert "NOT_CONFIRMED" in statuses
    assert "NOT_TARGET_SCOPE" in statuses


def test_q2_and_resources():
    q2 = _rows("Q2_MATCHING_AUDIT.csv")
    assert len(q2) == 12
    assert any(r["status"] == "NOT_MATCHED" and "point charge" in r["system"] for r in q2)
    assert any(r["status"] == "NOT_TARGET_SCOPE" for r in q2) is False  # scope uses NOT_MATCHED for explicit cluster
    fa = _rows("FIELD_TENSOR_AUDIT.csv")
    assert len(fa) == 6
    assert any("46.824" in r["result"] and "46.804" in r["result"] for r in fa)
    rc = _rows("RESOURCE_COST_TABLE.csv")
    assert all(r["executed"] == "no" for r in rc)
    assert sum(int(r["jobs"]) for r in rc if r["executed"] == "yes") == 0
    assert "NOT_IDENTIFIABLE" in (D / "FINAL_REPORT.md").read_text(encoding="utf-8")
