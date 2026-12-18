"""CROSS-REPO 1.0 (A side) contract tests.

Valid synthetic package must pass; each mandatory break must fail.
"""
from __future__ import annotations

import csv
import json
import shutil
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "scripts/cross_repo_v1"
sys.path.insert(0, str(SCRIPTS))
import common  # noqa: E402
import diff as diffmod  # noqa: E402
import export as exportmod  # noqa: E402
import make_synthetic  # noqa: E402
import validate  # noqa: E402

FORMAL = REPO / "outputs/cross_repo_v1/export"
SYNTHETIC = REPO / "outputs/cross_repo_v1/synthetic"


def _rewrite(path: Path, fn):
    with path.open(encoding="utf-8", newline="") as fh:
        r = csv.DictReader(fh)
        header = list(r.fieldnames)
        rows = list(r)
    fn(rows)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _validate_errors(pkg: Path):
    ok, issues, warnings, info = validate.validate_package(pkg)
    return ok, issues


def _copy_synthetic(tmp_path, name="pkg"):
    dst = tmp_path / name
    shutil.copytree(SYNTHETIC, dst)
    return dst


def test_valid_synthetic_package_passes(tmp_path):
    pkg = make_synthetic.build(tmp_path / "syn")
    ok, issues, warnings, info = validate.validate_package(pkg)
    assert ok, issues
    assert info["package_status"] == "SYNTHETIC"
    assert "SYNTHETIC" in (pkg / "PACKAGE_STATUS.txt").read_text(encoding="utf-8")
    assert json.loads((pkg / "manifest.json").read_text(encoding="utf-8"))["synthetic"] is True


def test_formal_export_valid_and_counts():
    ok, issues, warnings, info = validate.validate_package(FORMAL)
    assert ok, issues
    assert info["package_status"] == "FORMAL"
    master = list(csv.DictReader((FORMAL / "MOLECULE_IDENTITY_MASTER.csv").open(encoding="utf-8")))
    micro = list(csv.DictReader((FORMAL / "MICROSTATES.csv").open(encoding="utf-8")))
    src = list(csv.DictReader((FORMAL / "SOURCE_MAP.csv").open(encoding="utf-8")))
    obs = list(csv.DictReader((FORMAL / "COMPUTATIONAL_OBSERVATIONS.csv").open(encoding="utf-8")))
    cat = list(csv.DictReader((FORMAL / "FEATURE_CATALOG.csv").open(encoding="utf-8")))
    fv = list(csv.DictReader((FORMAL / "FEATURE_VALUES.csv").open(encoding="utf-8")))
    conf = list(csv.DictReader((FORMAL / "CONFLICTS.csv").open(encoding="utf-8")))
    assert len(master) == 364
    assert len(micro) == 401
    assert len(src) == 556
    assert len(obs) == 11573
    assert len(cat) == 70
    assert len(fv) == 11573
    assert all(c["uses_target"] == "false" for c in cat)
    assert all(c["available_before_decision"] in ("true", "false") for c in cat)
    # invalid Li conflicts = 62 (the 62 zero-donor rows)
    inv = [c for c in conf if c["kind"] == "invalid_li_state"]
    assert len(inv) == 62
    # 156 valid neutral donor molecules; 155 keep Li features eligible because
    # the N-methylacetamide tautomer conflict is isolated
    li_feats = {c["feature_id"] for c in cat if c["requires_li"] == "true"}
    assert li_feats
    valid_li = [r for r in fv if r["feature_id"] in li_feats and r["eligible"] == "true"]
    assert len({r["molecule_id"] for r in valid_li}) == 155
    nma = [r for r in fv if r["molecule_id"] == "MOL-OHLUUHNLEMFGTQ-UHFFFAOYSA-N"]
    assert nma and all(r["eligible"] == "false" for r in nma)
    # n-Hexane / Ethylcyclobutane: Li features masked; neutral features kept
    for mid in ("MOL-VLKZOEOYAKHREP-UHFFFAOYSA-N", "MOL-NEZRFXZYPAIZAD-UHFFFAOYSA-N"):
        mol_rows = [r for r in fv if r["molecule_id"] == mid]
        assert mol_rows
        assert all(r["value"] == "" and r["eligible"] == "false" for r in mol_rows if r["feature_id"] in li_feats)
        assert any(r["eligible"] == "true" for r in mol_rows if r["feature_id"] not in li_feats)
    # A23 extension constructed zeros: observations constructed -> feature values null/non-eligible
    cons = [o for o in obs if o["value_origin"] == "constructed"]
    assert len(cons) == 21
    cons_ids = {o["observation_id"] for o in cons}
    for r in fv:
        ids = json.loads(r["source_observation_ids"])
        if any(o in cons_ids for o in ids):
            assert r["eligible"] == "false"
            assert r["value"] == ""
    # A23-only four are isolated
    a23_only = ["MOL-FSSPGSAQUIYDCN-UHFFFAOYSA-N", "MOL-IAHFWCOBPZCAEA-UHFFFAOYSA-N",
                "MOL-ISXOBTBCNRIIQO-UHFFFAOYSA-N", "MOL-WDXYVJKNSMILOQ-UHFFFAOYSA-N"]
    for mid in a23_only:
        rows = [r for r in fv if r["molecule_id"] == mid]
        assert rows and all(r["eligible"] == "false" for r in rows)
    # tautomer conflict: both microstates present, no eligible features
    ms_c = ["MS-OHLUUHNLEMFGTQ-UHFFFAOYSA-N-01", "MS-OHLUUHNLEMFGTQ-UHFFFAOYSA-N-02"]
    assert all(any(m["microstate_id"] == x for m in micro) for x in ms_c)
    assert not any(r["eligible"] == "true" for r in fv if r["microstate_id"] in ms_c)


def test_formal_export_reproducible_and_illegal_li_invariant(tmp_path):
    # rebuild to a fresh path
    fresh = exportmod.build(tmp_path / "fresh", verbose=False)
    res = diffmod.diff_packages(FORMAL, fresh, ignore_manifest=True)
    assert res["identical"], json.dumps(res, ensure_ascii=False)[:1000]
    # replace invalid-Li raw values by a huge sentinel in the source table; the
    # export must not change (illegal Li values are never carried into features)
    w21 = common.read_csv(common.src_path("A/" + common.SRC_W21))
    for r in w21:
        if str(r.get("donor_atoms", "")).strip() in ("0", "0.0"):
            for col in ("gfn2_homo_li_gas_ev", "gfn2_lumo_li_gas_ev", "gfn2_gap_li_gas_ev",
                        "gfn2_homo_li_water_ev", "gfn2_D_orb_gas_ev", "gfn2_D_orb_water_ev",
                        "gfn2_environment_amp_li_ev", "gfn2_IP_C1_gas_ev", "gfn2_IP_C1_water_ev",
                        "gfn2_EA_C1_gas_ev", "gfn2_EA_C1_water_ev", "gfn2_D_IP_gas_ev", "gfn2_D_IP_water_ev"):
                if r.get(col, "").strip() != "":
                    r[col] = "999999999"
    tmp_csv = tmp_path / "w21_sentinel.csv"
    with tmp_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(w21[0].keys()), lineterminator="\n")
        w.writeheader(); w.writerows(w21)
    fresh2 = exportmod.build(tmp_path / "fresh_sentinel", w21_override=tmp_csv, verbose=False)
    res2 = diffmod.diff_packages(FORMAL, fresh2, ignore_manifest=True)
    assert res2["identical"], json.dumps(res2, ensure_ascii=False)[:1000]


def test_tamper_duplicate_primary_key(tmp_path):
    pkg = _copy_synthetic(tmp_path)
    _rewrite(pkg / "MOLECULE_IDENTITY_MASTER.csv",
             lambda rows: rows.append(dict(rows[0])))
    ok, issues = _validate_errors(pkg)
    assert not ok and any("duplicate primary key" in x for x in issues)


def test_tamper_orphan_foreign_key(tmp_path):
    pkg = _copy_synthetic(tmp_path)
    _rewrite(pkg / "MICROSTATES.csv",
             lambda rows: rows[0].__setitem__("molecule_id", "MOL-NOPE"))
    ok, issues = _validate_errors(pkg)
    assert not ok and any("orphan foreign key" in x for x in issues)


def test_tamper_unit_conflict(tmp_path):
    pkg = _copy_synthetic(tmp_path)

    def mut(rows):
        for r in rows:
            if r["feature_id"] == "syn.dipole_D":
                r["unit"] = "K"
                break
    _rewrite(pkg / "FEATURE_VALUES.csv", mut)
    ok, issues = _validate_errors(pkg)
    assert not ok and any("unit" in x for x in issues)


def test_tamper_manifest_hash(tmp_path):
    pkg = _copy_synthetic(tmp_path)

    def mut(rows):
        rows[0]["value"] = "123.0"
    _rewrite(pkg / "FEATURE_VALUES.csv", mut)
    ok, issues = _validate_errors(pkg)
    assert not ok and any("manifest sha256 mismatch" in x for x in issues)


def test_tamper_same_key_isomer(tmp_path):
    pkg = _copy_synthetic(tmp_path)

    def mut(rows):
        rows.append({"molecule_id": "MOL-SYN-X", "standard_inchikey": "SYNTHETIC-A",
                     "parent_smiles": "CO", "family": "synthetic", "entity_type": "neutral_single",
                     "identity_status": "resolved"})
    _rewrite(pkg / "MOLECULE_IDENTITY_MASTER.csv", mut)
    ok, issues = _validate_errors(pkg)
    assert not ok and any("duplicate standard_inchikey" in x for x in issues)


def test_tamper_illegal_li_leak(tmp_path):
    pkg = _copy_synthetic(tmp_path)

    def mut(rows):
        for r in rows:
            if r["molecule_id"] == "MOL-SYN-E" and r["feature_id"] == "syn.li_shift_ev":
                r["value"] = "999999999"
                r["qc_grade"] = "QC-A"
                r["eligible"] = "true"
                r["missing_reason"] = ""
    _rewrite(pkg / "FEATURE_VALUES.csv", mut)
    ok, issues = _validate_errors(pkg)
    assert not ok and any("illegal Li" in x for x in issues)


def test_tamper_missing_imputed(tmp_path):
    pkg = _copy_synthetic(tmp_path)

    def mut(rows):
        for r in rows:
            if r["molecule_id"] == "MOL-SYN-B" and r["feature_id"] == "syn.dipole_D":
                r["value"] = "0.0"
                r["qc_grade"] = "QC-A"
                r["eligible"] = "true"
                r["missing_reason"] = ""
    _rewrite(pkg / "FEATURE_VALUES.csv", mut)
    ok, issues = _validate_errors(pkg)
    assert not ok and any("imputed/missing source observation" in x for x in issues)


def test_tamper_constructed_fake_zero(tmp_path):
    pkg = _copy_synthetic(tmp_path)

    def mut(rows):
        for r in rows:
            if r["molecule_id"] == "MOL-SYN-B" and r["feature_id"] == "syn.d_ens_ev":
                r["value"] = "0.0"
                r["qc_grade"] = "QC-A"
                r["eligible"] = "true"
                r["missing_reason"] = ""
    _rewrite(pkg / "FEATURE_VALUES.csv", mut)
    ok, issues = _validate_errors(pkg)
    assert not ok and any("constructed observation" in x for x in issues)


def test_tamper_fold_overlap(tmp_path):
    pkg = _copy_synthetic(tmp_path)
    (pkg / "FOLD_MANIFEST.csv").write_text(
        "task_id,obs_id,group_id,outer_fold,inner_fold,split_version\n"
        "T1,O1,G1,0,0,v1\nT2,O2,G1,1,0,v1\n", encoding="utf-8", newline="\n")
    ok, issues = _validate_errors(pkg)
    assert not ok and any("crosses outer folds" in x for x in issues)


def test_tamper_label_pollution(tmp_path):
    pkg = _copy_synthetic(tmp_path)

    def mut(rows):
        rows[0]["uses_target"] = "true"
    _rewrite(pkg / "FEATURE_CATALOG.csv", mut)
    ok, issues = _validate_errors(pkg)
    assert not ok and any("uses_target must be false" in x for x in issues)


def test_tamper_missing_required_file(tmp_path):
    pkg = _copy_synthetic(tmp_path)
    (pkg / "QC_COUNTS.csv").unlink()
    ok, issues = _validate_errors(pkg)
    assert not ok and any("required file missing: QC_COUNTS.csv" in x for x in issues)


def test_diff_detects_change(tmp_path):
    pkg = _copy_synthetic(tmp_path, "changed")

    def mut(rows):
        rows[0]["value"] = "777.0"
    _rewrite(pkg / "FEATURE_VALUES.csv", mut)
    res = diffmod.diff_packages(SYNTHETIC, pkg, ignore_manifest=True)
    assert not res["identical"]
    assert res["files"]["FEATURE_VALUES.csv"]["n_changed"] >= 1


def test_contract_sha_consistency():
    schema = common.load_schema()
    assert common.contract_sha() == schema["contract_sha256"]
    assert (FORMAL / "CROSS_REPO_CONTRACT_v1.md").read_bytes() == common.CONTRACT_PATH.read_bytes()
    assert (SYNTHETIC / "CROSS_REPO_CONTRACT_v1.md").read_bytes() == common.CONTRACT_PATH.read_bytes()
