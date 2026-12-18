"""Contracts for the frozen v7.5.1 scientific handoff."""

import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
for name in (
    "b751_transfer",
    "b752_mixture",
    "b753_liquid",
    "b754_multipoles",
    "b755_polarizable_md",
):
    sys.path.insert(0, str(ROOT / "scripts" / name))

from analyze_pilot import parse, tensor
from expand_safe_liquid_panel import coverage
from run_drude_preflight import direct_kirkwood
from run_full_cohort_transfer import ARMS, accepted, chemical_family, design, grouped_gain
from run_hbd_hba_factorial import cm_f, inverse_cm

OUT = ROOT / "outputs"
BATCH = OUT / "b750_completion/retry_batch_20261128"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def test_original_retry_denominator_and_resolution():
    manifest = read_json(BATCH / "manifest.json")
    ledger = read_csv(OUT / "b751_transfer/orca_acceptance_ledger.csv")
    retry = {r["inchikey"]: r["diagnosis"] for r in manifest["jobs"]}
    resolved = {r["inchikey"]: r["original_failure"] for r in ledger if r["original_failure"]}
    assert retry == resolved
    assert sorted(Counter(retry.values()).values()) == [1, 7, 21]
    assert len(ledger) == len({r["inchikey"] for r in ledger}) == 67
    assert all(accepted(row) for row in ledger)


def test_normal_termination_does_not_replace_geometry_convergence():
    row = read_csv(OUT / "b751_transfer/orca_acceptance_ledger.csv")[0]
    assert accepted(row)
    assert not accepted({**row, "opt_converged": False})
    assert not accepted({**row, "charge_multiplicity_verified": False})


def test_fixed_identity_strata_and_families():
    ledger = read_csv(OUT / "b751_transfer/orca_acceptance_ledger.csv")
    assert Counter(r["fragment_stratum"] for r in ledger) == {"neutral": 40, "salt": 27}
    assert chemical_family("CCCCn1cc[n+](C)c1.[Cl-]") == "imidazolium"
    assert chemical_family("CC#N") == "nitrile"
    assert chemical_family("CC(=O)OC") == "ester"
    assert len({r["family"] for r in ledger if r["fragment_stratum"] == "neutral"}) >= 8


def test_all_four_predictions_have_the_same_locked_rows():
    predictions = read_csv(OUT / "b751_transfer/paired_predictions.csv")
    eligible = {
        r["inchikey"]
        for r in read_csv(OUT / "b751_transfer/orca_acceptance_ledger.csv")
        if r["label_status"] == "ELIGIBLE"
    }
    assert len(predictions) == len(eligible) == 65
    assert {r["inchikey"] for r in predictions} == eligible
    assert all(
        all(np.isfinite(float(row[f"prediction_{arm}"])) for arm in ARMS) for row in predictions
    )


@pytest.mark.parametrize("column", ("lippert_mataga_delta_f", "g_app", "epsilon", "gap_v7"))
def test_target_leakage_is_rejected_at_design_entry(column):
    with pytest.raises(ValueError, match="Unapproved feature"):
        design([{column: 1}], [column])


def test_cm_round_trip_and_pole():
    for e in (1, 2, 50, 160):
        assert inverse_cm(cm_f(e)) == pytest.approx(e)
    with pytest.raises(ValueError):
        inverse_cm(1)


def test_bootstrap_preserves_whole_doi_clusters():
    result = grouped_gain(np.asarray([1.0, 1.0, 9.0, -3.0]), np.asarray(["a", "a", "b", "c"]))
    assert result["clusters"] == 3
    assert result["leave_one_cluster_out"]["a"] == pytest.approx(3)
    assert result["leave_one_cluster_out"]["b"] == pytest.approx(-1 / 3)
    assert result["ci95"][0] < 0 < result["ci95"][1]


def test_liquid_panel_temperature_matching_requires_pair_agreement():
    core = [{"inchikey": "A", "T_K": "298.15"}]
    data = {
        ("A", "density"): [(298.142, 800.0, "doi", "density.xml")],
        ("A", "refractive_index"): [(298.158, 1.3, "doi", "index.xml")],
    }
    assert coverage(core, data, 0.01) == []
    data["A", "refractive_index"].append((298.15, 1.3, "doi", "index.xml"))
    assert coverage(core, data, 0.01)[0]["nD"][0] == 298.15


def test_quadrupole_origin_and_active_rotation():
    pilot = OUT / "b754_multipoles"
    manifest = read_json(pilot / "manifest.json")
    key = next(r["inchikey"] for r in manifest["jobs"] if r["job"].endswith("_frame_check"))
    text = (pilot / "results" / key / "job.out").read_text(encoding="utf8")
    before, a = parse(text)
    after, b = parse(
        (pilot / "results" / f"{key}_frame_check" / "job.out").read_text(encoding="utf8")
    )
    rotation = np.asarray(manifest["frame_control_rotation"])
    shift = np.asarray(manifest["frame_control_shift_angstrom"])
    assert np.allclose(rotation @ before @ rotation.T, after, rtol=0, atol=0.002)
    assert np.allclose(rotation @ a + shift, b, rtol=0, atol=1e-5)
    assert tensor([1, 2, 3, 4, 5, 6])[0, 2] == 5
    with pytest.raises(ValueError, match="origin"):
        parse(text.replace("Center of mass", "Center of charge"))


def test_direct_pair_observable_is_not_a_total_fluctuation_conversion():
    moments_a = np.asarray([[[1.0, 0, 0], [-1.0, 0, 0]], [[1.0, 0, 0], [-1.0, 0, 0]]])
    moments_b = np.asarray([[[1.0, 0, 0], [1.0, 0, 0]], [[1.0, 0, 0], [1.0, 0, 0]]])
    assert (
        np.var(moments_a.sum(axis=1), axis=0).sum() == np.var(moments_b.sum(axis=1), axis=0).sum()
    )
    assert direct_kirkwood(moments_a)[0] == pytest.approx(0)
    assert direct_kirkwood(moments_b)[0] == pytest.approx(2)


def test_historical_file_sha256_freeze():
    manifest = read_json(OUT / "b751_closure/HISTORICAL_SHA256.json")
    for name, expected in manifest.items():
        data = (ROOT / name).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(data).hexdigest() == expected, name
