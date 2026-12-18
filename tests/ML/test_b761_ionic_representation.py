"""B761 checks for ionic structure identity and label-free feature generation."""

import json
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b761_ionic_representation"))
from build_representation import (
    HYPOTHESES,
    OUT,
    identify_salt,
    m1_features,
    pooled_additive_features,
    read_csv,
)


def test_formula_unit_invariant_to_fragment_order_and_common_multiple():
    reference = identify_salt("[Mg+2].[Cl-].[Cl-]")
    duplicate_reverse = identify_salt("[Cl-].[Cl-].[Cl-].[Cl-].[Mg+2].[Mg+2]")
    assert duplicate_reverse == reference
    assert reference.cations[0].count == 1
    assert reference.anions[0].count == 2
    assert reference.cations[0].charge == 2
    assert reference.anions[0].charge == -1
    assert sum(ion.count * ion.charge for ion in reference.ions) == 0
    assert m1_features(reference)["m1_an_count"] == 2


@pytest.mark.parametrize("smiles", ["[Mg+2].[Cl-]", "CC(=O)O.NCCO", "[Na+].[Cl-].O"])
def test_quarantine_non_electroneutral_and_unassigned_fragments(smiles):
    with pytest.raises(ValueError):
        identify_salt(smiles)


def test_shared_cation_changes_only_anion_features_and_identity():
    bf4 = identify_salt("CCCCn1cc[n+](C)c1.F[B-](F)(F)F")
    pf6 = identify_salt("F[P-](F)(F)(F)(F)F.CCCCn1cc[n+](C)c1")
    a, b = m1_features(bf4), m1_features(pf6)
    assert bf4.salt_id != pf6.salt_id
    assert bf4.cations == pf6.cations
    assert {k: v for k, v in a.items() if k.startswith("m1_cat_")} == {
        k: v for k, v in b.items() if k.startswith("m1_cat_")
    }
    assert a["m1_an_n_halogen"] == 4
    assert b["m1_an_n_halogen"] == 6
    assert pooled_additive_features(bf4)["add_ion_count"] == 2


def test_frozen_roster_and_protic_hypotheses():
    audit = read_csv(OUT / "identity_audit.csv")
    features = read_csv(OUT / "features.csv")
    hypotheses = read_csv(OUT / "protic_hypotheses.csv")
    manifest = json.loads((OUT / "manifest.json").read_text(encoding="utf-8"))
    assert len(audit) == len(features) == len({row["inchikey"] for row in audit}) == 67
    assert {
        row["inchikey"] for row in audit if row["m1_status"] == "NOT_TESTABLE_LIQUID_SPECIATION"
    } == set(HYPOTHESES)
    assert {row["inchikey"] for row in hypotheses} == set(HYPOTHESES)
    assert all(row["status"] == "HYPOTHESIS_ONLY" for row in hypotheses)
    expected_m1 = manifest["feature_columns"]["M1_ionic"]
    for row in features:
        assert not (
            {"epsilon", "dipole_D", "polarizability_au", "doi", "ad_distance_A"} & row.keys()
        )
        if row["m1_status"] == "READY":
            assert row["salt_id"] and all(row[column] != "" for column in expected_m1)
        else:
            assert row["salt_id"] == "" and all(row[column] == "" for column in expected_m1)


def test_butylsulfonate_remains_a_graph_without_implying_label_identity():
    audit = {row["inchikey"]: row for row in read_csv(OUT / "identity_audit.csv")}
    row = audit["JYPJLAPMBJKRDG-UHFFFAOYSA-M"]
    assert row["m1_status"] == "READY"
    assert row["anion_family"] == "sulfonate"
    assert "CONFLICT" in row["source_label_identity_status"]
