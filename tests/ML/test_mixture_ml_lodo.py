"""Contract tests for the mixture ML LODO (source-grouped) check."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov3_new_mixtures" / "mixture_ml_lodo.json"


def test_lodo_kills_loso_improvement():
    d = json.loads(OUT.read_text(encoding="utf-8"))
    assert d["n_dois"] == 19
    assert d["n_units"] == 56
    m = d["system_equal_MAE"]
    # under leave-one-DOI-out, GBM residual is worse than the classical rules
    assert m["GBM_on_Licht_residual"]["mean"] > m["Lichtenecker"]["mean"]
    assert m["GBM_on_Licht_residual"]["mean"] > m["Looyenga"]["mean"]
    assert m["Looyenga"]["mean"] < m["mole_linear"]["mean"]
