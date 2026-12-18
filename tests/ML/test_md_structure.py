"""Contract tests for the methanol MD structure check (RDF / H-bond / diffusion)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs" / "innovation" / "innov4"


def test_structure_analysis():
    d = json.loads((INN4 / "md_methanol_structure.json").read_text(encoding="utf-8"))
    r = np.array(d["rdf_r_nm"]); goo = np.array(d["rdf_OO"]); goh = np.array(d["rdf_OH"])
    assert 0.2 < r[goo.argmax()] < 0.35
    assert goo.max() > 2.0
    assert 0.12 < r[goh.argmax()] < 0.22
    assert 0.3 < d["hbonds_per_molecule"] < 1.5
    assert d["D_crude_m2_s"] is not None and d["D_crude_m2_s"] > 0
    assert len(d["msd_nm2"]) == 100


def test_figure_exists():
    assert (ROOT / "PUBLICATION_FIGURES" / "07_md_structure.png").exists()
