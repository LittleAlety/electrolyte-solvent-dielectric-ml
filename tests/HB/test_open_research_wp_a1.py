"""OPEN RESEARCH WP-A1: unified physical response DB contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research" / "wp_a1_20261217"


def _rows():
    with (D / "unified_physical_response.csv").open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_unified_table_shape_and_identities():
    rows = _rows()
    assert len(rows) == 23
    cols = set(rows[0])
    for c in ("S_f_ev", "S_Li_ev", "D_coord_ev", "D_coord_single_ev",
              "D_electronic_ev", "D_thermal_ev", "D_ens_ev",
              "dG_attach_neutral_ev", "dG_attach_cation_ev",
              "Li_min_donor_LiM_plus_ang", "xtb_dipole_debye"):
        assert c in cols, c
    for r in rows:
        # exact identities: S_Li - S_f == D_coord ; D_single == elec + thermal
        assert abs(float(r["S_Li_ev"]) - float(r["S_f_ev"]) - float(r["D_coord_ev"])) < 1e-5
        assert abs(float(r["D_coord_single_ev"])
                   - (float(r["D_electronic_ev"]) + float(r["D_thermal_ev"]))) < 1e-5
        # convention: D_coord(ensemble) = D_coord_single - D_ens
        assert abs(float(r["D_coord_single_ev"]) - float(r["D_ens_ev"])
                   - float(r["D_coord_ev"])) < 1e-4


def test_catalog_and_export():
    cat = json.loads((D / "response_catalog.json").read_text(encoding="utf-8"))
    assert cat["n_molecules"] == 23
    assert cat["columns"]["S_f_ev"]["kind"] == "derived"
    exp = list(csv.DictReader((D / "cross_repo_export.csv").open(encoding="utf-8")))
    assert len(exp) == 23
    assert all(r["inchikey"] for r in exp)
    assert all("NOT a liquid-phase solvation free energy" in r["usage_boundary"]
               for r in exp)


def test_d_ens_is_not_all_zero_for_main_set():
    rows = _rows()
    main = [r for r in rows if r["cohort"] == "main"]
    ens = [float(r["D_ens_ev"]) for r in main]
    assert max(abs(x) for x in ens) > 0.1, "D_ens should be non-zero after the fix"
