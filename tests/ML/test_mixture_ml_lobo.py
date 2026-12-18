"""Contract tests for the mixture ML residual exploration (round 18)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov3_new_mixtures" / "mixture_ml_lobo.json"


def load():
    return json.loads(OUT.read_text(encoding="utf-8"))


def test_mixture_ml_lobo_result_and_caveats():
    d = load()
    assert d["n_units"] == 56
    m = d["system_equal_MAE"]
    assert m["GBM_on_Licht_residual"]["mean"] < m["Lichtenecker"]["mean"]
    assert m["Looyenga"]["mean"] < m["mole_linear"]["mean"]
    assert m["GBM_direct"]["mean"] > 3
    bs = d["by_source"]
    # on dev the best classical rule (Looyenga) still beats the GBM residual
    assert bs["dev"]["Looyenga"] < bs["dev"]["GBM_on_Licht_residual"]
