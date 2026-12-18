"""WPB7 T2: the coordination decomposition must close exactly."""
from __future__ import annotations

import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "wpb7_20261216"
DEC = D / "coordination_decomposition.json"
FEAT = D / "electronic_features.csv"
DEM = D / "decision_model.json"


def test_closure_is_exact():
    doc = json.loads(DEC.read_text(encoding="utf-8"))
    assert doc["closure"]["passed"] is True
    assert doc["closure"]["identity_max_abs_ev"] < 1e-8
    assert doc["closure"]["G_equals_Eel_plus_thermal_max_abs_ev"] < 1e-6
    # D_coord must equal D_electronic + D_thermal for every molecule
    for row in doc["focus"].values():
        assert abs(row["D_coord_ev"] - (row["D_electronic_ev"] + row["D_thermal_ev"])) < 1e-5


def test_focus_values_and_vertical_registered():
    doc = json.loads(DEC.read_text(encoding="utf-8"))
    f = doc["focus"]
    assert f["TEGDME"]["D_coord_ev"] == 1.791309
    assert f["PS"]["D_coord_ev"] == -0.098667 or abs(f["PS"]["D_coord_ev"] + 0.0987) < 0.001
    assert f["SN"]["D_coord_ev"] == 0.059687
    assert doc["missing_vertical_relaxation"]["status"] == "REGISTERED_NOT_COMPUTED"


def test_features_and_decision_outputs_exist():
    assert FEAT.is_file()
    hdr = FEAT.read_text(encoding="utf-8").splitlines()[0]
    for col in ("HOMO_eV", "LUMO_eV", "Li_min_donor_A", "thermal_eh"):
        assert col in hdr
    dem = json.loads(DEM.read_text(encoding="utf-8"))
    assert "S_f" in dem["axes"] and "D_coord" in dem["axes"]
