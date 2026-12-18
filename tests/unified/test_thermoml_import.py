"""UER026/UER029: normalized ThermoML layer and frozen panel invariants."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _ws():
    return workspace()


def _read(p: Path):
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


class TestThermoMLImport:
    def test_normalized_layers_exist(self):
        ws = _ws()
        for name in ("dielectric_observations_normalized_v1.csv",
                     "viscosity_observations_normalized_v1.csv",
                     "density_observations_normalized_v1.csv"):
            p = ws / "06_data/02_标准化数据/thermoml" / name
            assert p.exists(), p
            rows = _read(p)
            assert rows, name
            assert {"obs_id", "property", "inchikey", "T_K", "value", "unit",
                    "original_doi", "model_ready", "eligibility_reason"} <= set(rows[0])

    def test_admission_rules_hold(self):
        ws = _ws()
        for name in ("dielectric_observations_normalized_v1.csv",
                     "viscosity_observations_normalized_v1.csv"):
            rows = _read(ws / "06_data/02_标准化数据/thermoml" / name)
            for r in rows:
                if r["model_ready"] == "true":
                    assert r["phase"].lower() == "liquid", (name, r["phase"])
                    assert 293.15 <= float(r["T_K"]) <= 303.15, (name, r["T_K"])
                    assert r["value"] not in ("", "nan")

    def test_dielectric_static_only_when_ready(self):
        ws = _ws()
        rows = _read(ws / "06_data/02_标准化数据/thermoml/dielectric_observations_normalized_v1.csv")
        for r in rows:
            if r["model_ready"] == "true":
                f = r["frequency_Hz"]
                assert f in ("", "nan", "0", "0.0"), r["frequency_Hz"]

    def test_excluded_rows_have_reason(self):
        ws = _ws()
        rows = _read(ws / "06_data/02_标准化数据/thermoml/dielectric_observations_normalized_v1.csv")
        for r in rows:
            if r["model_ready"] == "false":
                assert r["eligibility_reason"] != "", r

    def test_frozen_panel_deterministic_and_registered(self):
        ws = _ws()
        man = json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER026_THERMOML_IMPORT.json")
                         .read_text(encoding="utf-8"))
        assert man["results"]["panel"]["deterministic"] is True
        panel = _read(ws / "06_data/04_冻结研究面板/panel_dielectric_static_293_303K_v1.csv")
        assert len(panel) == man["results"]["panel"]["n_molecules"]
        assert all(r["panel_id"] == "P_DIELECTRIC_STATIC_293_303K_v1" for r in panel)
        assert len({r["inchikey"] for r in panel}) == len(panel)

    def test_raw_layer_untouched(self):
        ws = _ws()
        raw = ws / "06_data/90_隔离与冲突/待分层/ML/data/raw/thermoml_full/eps_observations.csv"
        assert raw.exists()
        # raw must still be the isolated original (no new normalized columns)
        header = raw.open(encoding="utf-8").readline()
        assert "model_ready" not in header
