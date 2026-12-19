"""UER031: migrated historical layers with WP-labelled subfolders stay legal."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.classification import classify, is_wp_directory, is_legacy_exception  # noqa: E402


class TestHistoricalExceptions:
    def test_historical_layers_allowed(self):
        for p in ("08_evidence/06_独立审计与历史复验/HB/outputs/physics_completion/open_research_2_4/wp2401_20261218/wp2401_audit.json",
                  "07_runs/01_量子化学/HB/work/or_2_4/wp2423/DMC/gas/job.out",
                  "03_ai_logs/01_原始会话/HB/wp2/session.md",
                  "99_local/scratch/wp9/plan.md"):
            assert is_wp_directory(p), p
            assert is_legacy_exception(p), p
            assert classify(p)["valid"] is True, p

    def test_new_wp_production_still_forbidden(self):
        for p in ("06_data/07_wp023/foo.csv", "08_evidence/wp128/report.md",
                  "09_papers/UER016/manuscript.md", "07_runs/WP090/run.log"):
            assert classify(p)["valid"] is False, p
