"""UER v1.0 section 6: mandatory research-file classification tests."""
from __future__ import annotations

from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.classification import classify, is_wp_directory  # noqa: E402


class TestAssetClassification:
    def test_new_wp_production_directory_is_forbidden(self):
        for path in ["06_data/07_wp023/foo.csv", "08_evidence/wp128/report.md",
                     "09_papers/UER016/manuscript.md", "07_runs/WP090/run.log"]:
            assert is_wp_directory(path), path
            assert classify(path)["valid"] is False, path

    def test_forbidden_wp_output_forms(self):
        for path in ["outputs/WP001/a.csv", "outputs/uer_v1/wp001/b.csv",
                     "results/WP010/c.csv", "deliverables/WP099/d.md",
                     "04_research_topics/WP003/note.md"]:
            assert classify(path)["valid"] is False, path

    def test_scientific_category_layout_is_valid(self):
        for path in [
            "06_data/01_原始实验与外部数据/thermoml/obs.csv",
            "06_data/02_标准化数据/dielectric/panel.parquet",
            "07_runs/01_量子化学/dipole/CALC-000001/job.out",
            "08_evidence/02_环境与构象/evidence.md",
            "04_research_topics/Q1_微观计算可靠性/note.md",
            "09_papers/01_论文项目/draft.md",
        ]:
            assert classify(path)["valid"] is True, path

    def test_historical_wp_directories_remain_legal(self):
        for path in ["90_migration/01_旧工作区资产清单/wp01/status.csv",
                     "03_ai_logs/01_原始会话/HB/wp2/session.md",
                     "99_local/scratch/wp9/plan.md"]:
            assert is_wp_directory(path)
            assert classify(path)["valid"] is True

    def test_unknown_category_rejected(self):
        assert classify("05_code/random/file.csv")["valid"] is True  # code is allowed
        assert classify("13_new_thing/file.csv")["valid"] is False

    def test_domain_layer_is_inferred(self):
        c = classify("08_evidence/02_环境与构象/evidence.md")
        assert c["category"] == "08_evidence"
        assert c["asset_type"] == "evidence_report"
