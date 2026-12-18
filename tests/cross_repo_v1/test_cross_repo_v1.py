"""CROSS-REPO 1B tests: contract corruption, strict bool, tune/factory, leakage, folds, budget, D7 log, end-to-end."""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1"))
sys.path.insert(0, str(ROOT / "scripts/design04")); sys.path.insert(0, str(ROOT / "scripts/design01"))
import contract  # noqa: E402
import mlfix  # noqa: E402

OUT = ROOT / "outputs/cross_repo_v1"; DOC = ROOT / "docs/cross_repo_v1"; AUD = OUT / "audit"; MET = OUT / "metrics"; IMP = OUT / "import"


def test_strict_boolean_and_contract_cli_cases():
    assert contract.strict_bool(True)[0] is True and contract.strict_bool(False)[0] is False
    assert contract.strict_bool("true")[0] is True and contract.strict_bool("false")[0] is False
    for v in ["False", "TRUE", "", "0", "1", "yes", None, 0]:
        b, reason = contract.strict_bool(v, "model_ready", "test")
        assert b is None and reason
    valid = contract.validate_package(IMP / "synthetic_valid")
    assert valid["ok"], valid["errors"]
    cases = pd.read_csv(IMP / "synthetic_contract_tests.csv")
    assert len(cases) == 10 and cases.rejected.all() and cases.found_expected.all()
    for name in cases.case:
        res = contract.validate_package(IMP / "corrupt" / name)
        assert not res["ok"], name
        assert res["errors"]


def test_tune_case_factory_grids_and_unknown():
    for nm, cls in [("Ridge", "Ridge"), ("ridge", "Ridge"), ("RIDGE", "Ridge"), ("ElasticNet", "ElasticNet"), ("elasticnet", "ElasticNet")]:
        assert type(mlfix.factory(nm, 1.0)).__name__ == cls
    with pytest.raises(ValueError):
        mlfix.factory("ElasticNet_model", 1.0)
    for nm in ["Ridge", "ridge", "RIDGE", "ElasticNet", "elasticnet"]:
        assert isinstance(mlfix.tune_linear_fixed(pd.DataFrame({"x": [1.0, 2.0, 3.0, 4.0]}), np.array([1.0, 2.0, 3.0, 4.0]),
                                                   np.array([0, 0, 1, 1]), ["x"], [], nm), tuple)
    with pytest.raises(ValueError):
        mlfix.tune_linear_fixed(pd.DataFrame({"x": [1.0, 2.0, 3.0, 4.0]}), np.array([1.0, 2.0, 3.0, 4.0]),
                                np.array([0, 0, 1, 1]), ["x"], [], "bogus")
    unit = json.loads((MET / "tune_unit_check.json").read_text(encoding="utf-8"))
    assert unit["unknown_raised"] and unit["ridge"] in unit["ridge_grid"] and unit["elasticnet"] in unit["elasticnet_grid"]
    # grid validation: Ridge default grid has 8 values, ElasticNet 5
    assert len(unit["ridge_grid"]) == 8 and len(unit["elasticnet_grid"]) == 5


def test_masked_test_labels_do_not_change_predictions():
    rng = np.random.default_rng(3)
    X = pd.DataFrame(rng.normal(size=(30, 3)), columns=["a", "b", "c"])
    y = 1.0 + X["a"].to_numpy() - 0.4 * X["b"].to_numpy()
    groups = np.array([i % 5 for i in range(30)])
    folds = np.array([i % 3 for i in range(30)])
    o1, _ = mlfix.oof_fixed(X, y, groups, folds, ["a", "b", "c"], [], "eta", seed=7, models=("Ridge", "ElasticNet"))
    y2 = y.copy(); y2[folds == 0] += 100.0
    o2, _ = mlfix.oof_fixed(X, y2, groups, folds, ["a", "b", "c"], [], "eta", seed=7, models=("Ridge", "ElasticNet"))
    assert np.allclose(o1["Ridge"][folds == 0], o2["Ridge"][folds == 0])
    assert np.allclose(o1["ElasticNet"][folds == 0], o2["ElasticNet"][folds == 0])


def test_fold_manifest_no_group_leakage():
    fm = pd.read_csv(AUD / "FOLD_MANIFEST.csv")
    assert len(fm) > 0
    go = fm.groupby("group_id")["outer_fold"].nunique()
    assert (go == 1).all()
    # inner fold key includes parent outer fold
    assert all(str(inner).startswith(str(outer) + ":") for inner, outer in zip(fm["inner_fold"], fm["outer_fold"]))
    # synthetic fold leakage is rejected by validator
    res = contract.validate_package(IMP / "corrupt" / "fold_leakage")
    assert not res["ok"]
    assert any("fold leakage" in e for e in res["errors"])


def test_nma_quarantine_duplicate_identity_and_illegal_li_no_effect_primary():
    # NMA absent from 1111 primary predictions; duplicate identity rejected
    pred = pd.read_csv(OUT / "predictions/eps_1111_primary_common_complete_case_A6.csv")
    assert "OHLUUHNLEMFGTQ-UHFFFAOYSA-N" not in set(pred.inchikey)
    assert len(pred) == 87
    # factorial B main effect is zero on primary common (all primary complete-case molecules are legal Li)
    eff = pd.read_csv(MET / "factorial_main_effects.csv")
    for tgt in ["eps", "eta"]:
        row = eff[(eff.target == tgt) & (eff.regime == "primary_common_complete_case") & (eff.factor == "B")].iloc[0]
        assert abs(row["main_effect"]) < 1e-12
    # illegal Li corruption rejected by contract validator
    res = contract.validate_package(IMP / "corrupt" / "illegal_li_derived")
    assert not res["ok"] and any("non-QC-A" in e for e in res["errors"])


def test_non_nested_information_levels_and_blocked_levels():
    info = pd.read_csv(MET / "information_levels_pure.csv")
    for tgt in ["eps", "eta"]:
        levels = info[info.target == tgt]["level"].tolist()
        assert levels[:6] == ["L0_structure", "L1_static_electronic", "L2_dipole", "L3_polarizability", "L4_environment", "L5_legal_li"]
        nf = info[info.target == tgt]["n_features"].tolist()
        assert all(nf[i] <= nf[i + 1] for i in range(len(nf) - 1))
    st = json.loads((MET / "information_level_status.json").read_text(encoding="utf-8"))
    assert "nesting asserted for L0-L5" in st["chain"] and "L6 real ensemble BLOCKED" in st["chain"] and "L8 many-body BLOCKED" in st["chain"]


def test_budget_and_denominator_consistency():
    fac = pd.read_csv(MET / "factorial_cells.csv", dtype={"config": str}); fac["config"] = fac["config"].str.zfill(4)
    assert fac.config.nunique() == 16 and set(fac.config) == {f"{i:04b}" for i in range(16)}
    assert set(fac.target) == {"eps", "eta"}
    # each cell is a diagnostic crossing, not 16 independent experiments; state has no HPC/wet-lab command
    st = pd.read_csv(OUT / "state.csv")
    assert not st["command"].astype(str).str.contains("sbatch|qsub|sacct|hpc").any()
    # D07 primary denominator preserved
    h = json.loads((ROOT / "outputs/design07/metrics/h701_contrast.json").read_text(encoding="utf-8"))
    assert h["n_tasks"] == 1104 and h["n_clusters"] == 36
    # QC_COUNTS arithmetic in synthetic valid package
    qc = pd.read_csv(IMP / "synthetic_valid/QC_COUNTS.csv")
    assert (pd.to_numeric(qc["total"]) == pd.to_numeric(qc["passed"]) + pd.to_numeric(qc["excluded"])).all()


def test_d7_log_fix_and_no_prediction_change():
    res = json.loads((AUD / "d7_r42_logfix.json").read_text(encoding="utf-8"))
    assert res["original_bug_confirmed"] and res["selected_lambda_unchanged_all_folds"] and res["predictions_affected"] is False
    df = pd.read_csv(AUD / "d7_r42_logfix.csv")
    assert len(df) == 5 and (df.logged_equals_selected_lambda == False).all()
    src = (ROOT / "scripts/design07/pipeline.py").read_text(encoding="utf-8")
    assert "inner_scores[lam][1]" in src and "next(v[1] for v in inner_scores.values())" not in src
    # inverse_R42 file hash matches record and was not regenerated
    inv = ROOT / "outputs/design07/decision/inverse_R42.csv.gz"
    assert hashlib.sha256(inv.read_bytes()).hexdigest() == res["inverse_R42_sha256"]


def test_cross_process_reproducibility():
    p = ROOT / "scripts/cross_repo_v1/d7_logfix.py"
    before = hashlib.sha256((AUD / "d7_r42_logfix.json").read_bytes()).hexdigest()
    for _ in range(2):
        r = subprocess.run([sys.executable, str(p)], cwd=ROOT, capture_output=True, text=True)
        assert r.returncode == 0
        h = hashlib.sha256((AUD / "d7_r42_logfix.json").read_bytes()).hexdigest()
        assert h == before


def test_end_to_end_docs_gates_and_frozen_immutability():
    for f in ["CROSS_REPO_CONTRACT_v1.md", "ERRATUM.md", "PREREGISTRATION.md", "GATE_REASSESSMENT.csv", "IMPACT_MATRIX.csv",
              "RETURN_TO_A.csv", "DESIGN08_RELEASE_MATRIX.csv", "REPRODUCIBILITY.md", "FINAL_REPORT.md", "SHA256SUMS.txt"]:
        assert (DOC / f).exists()
    g = pd.read_csv(DOC / "GATE_REASSESSMENT.csv")
    assert "D4-G5 / H405" in set(g.gate) and "D5-G3/H508" in set(g.gate)
    # original historical gates retained as FAIL, new scheme not retroactively promoted
    assert (g["historical_gate_action"].astype(str).str.contains("original FAIL retained")).all()
    rel = pd.read_csv(DOC / "DESIGN08_RELEASE_MATRIX.csv")
    assert "BLOCKED_INPUT" in set(rel.status) and "WP29-WP30" in set(rel.wp_or_branch)
    ret = pd.read_csv(DOC / "RETURN_TO_A.csv")
    assert "RTA-001" in set(ret.issue_id) and ret.loc[ret.issue_id == "RTA-001", "status"].iloc[0] == "RESOLVED"
    rc = json.loads((IMP / "IMPORT_RECEIPT.json").read_text(encoding="utf-8"))
    assert rc["status"] in ("BLOCKED_INPUT", "READY", "READY_IMPORT_VERIFIED")
    assert rc["synthetic_contract_tests"]["all_rejected"] and rc["synthetic_contract_tests"]["all_expected_found"]
    assert rc["contract_sha256"] == hashlib.sha256((DOC / "CROSS_REPO_CONTRACT_v1.md").read_bytes()).hexdigest()
    # anchors: n reproduced, MAE not exactly, no retroactive pass
    anc = pd.read_csv(MET / "anchor_reconciliation.csv")
    assert "NOT_EXACTLY_REPRODUCIBLE" in set(anc.status)
    # frozen originals unchanged vs baseline.  After the migration consolidation
    # (86dd0e14) the pristine baseline 6b13726 lives on a legacy branch while the
    # unified tree keeps moved/repacked copies.  Verify those copies against the
    # 6b13726 blobs (comparing object ids first; byte-compare only when they
    # differ, tolerating the CRLF normalization the migration applied).  The
    # migration rewrote only the ROOT resolution line in scripts/design04|05.
    def _git_blob_ids(ref, paths):
        out = subprocess.run(["git", "ls-tree", "-r", ref], cwd=ROOT,
                             capture_output=True, encoding="utf-8", errors="replace").stdout
        m = {}
        for line in out.splitlines():
            meta, path = line.split("\t", 1)
            m[path] = meta.split()[2]
        return m

    def _git_cat(sha):
        return subprocess.run(["git", "cat-file", "-p", sha], cwd=ROOT,
                              capture_output=True).stdout

    head_ids = _git_blob_ids("HEAD", None)
    base_ids = _git_blob_ids("6b13726", None)

    old_root = "ROOT = Path(__file__).resolve().parents[2]"
    new_root = ('ROOT = __import__("uer.paths", fromlist=["legacy_project_root"])'
                '.legacy_project_root("ML")')
    for old_prefix, new_prefix in (("scripts/design04", "scripts/ML/scripts/design04"),
                                   ("scripts/design05", "scripts/ML/scripts/design05")):
        for old_path, base_sha in base_ids.items():
            if not old_path.startswith(old_prefix + "/"):
                continue
            new_path = new_prefix + old_path[len(old_prefix):]
            head_sha = head_ids.get(new_path)
            assert head_sha is not None, new_path
            if head_sha == base_sha:
                continue
            bt = _git_cat(base_sha).decode("utf-8", "replace").replace("\r\n", "\n")
            ht = _git_cat(head_sha).decode("utf-8", "replace").replace("\r\n", "\n")
            assert old_root in bt and new_root in ht, old_path
            assert bt.replace(old_root, new_root) == ht, old_path

    checked = 0
    for base_prefix, frozen_prefix in (("outputs/design04", "outputs/cross_repo_v1/frozen/outputs/design04"),
                                       ("outputs/design05", "outputs/cross_repo_v1/frozen/outputs/design05"),
                                       ("data", "outputs/cross_repo_v1/frozen/data")):
        for old_path, base_sha in base_ids.items():
            if not old_path.startswith(base_prefix + "/"):
                continue
            suffix = old_path[len(base_prefix) + 1:]
            if not (suffix.endswith(".csv") or suffix.endswith(".json") or suffix.endswith(".md")):
                continue
            head_sha = head_ids.get(frozen_prefix + "/" + suffix)
            if head_sha is None:
                continue
            if head_sha != base_sha:
                b = _git_cat(base_sha)
                h = _git_cat(head_sha)
                assert (h == b or h.replace(b"\r\n", b"\n") == b
                        or b.replace(b"\r\n", b"\n") == h), frozen_prefix + "/" + suffix
            checked += 1
    assert checked > 0
    # docs SHA verify
    for line in (DOC / "SHA256SUMS.txt").read_text(encoding="utf-8").strip().splitlines():
        h, p = line.split("  ", 1)
        assert hashlib.sha256((ROOT / p).read_bytes()).hexdigest() == h, p
    assert (OUT / "manifest.json").exists() and (OUT / "state.csv").exists()


def test_a_package_transfer_and_import_lock():
    rc = json.loads((IMP / "IMPORT_RECEIPT.json").read_text(encoding="utf-8"))
    assert rc["status"] == "READY_IMPORT_VERIFIED"
    assert rc["a_package_expected_commit"] == "23149a307be304539b5921cf008c8077bfa94a62"
    assert rc["a_package_manifest_sha256"] == "6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8"
    assert rc["a_committed_1a_package"]["locked_ok"] is True
    at = json.loads((MET / "a_package_transfer.json").read_text(encoding="utf-8"))
    assert at["a_package_release_commit"] == rc["a_package_expected_commit"]
    pc = at["pure_contrasts"]
    eps_core = next(r for r in pc if r["target"] == "eps" and r["regime"] == "primary_common_complete_case" and r["feature_set"] == "B0_A_core_vs_B0")
    assert eps_core["delta_mae"] < 0 and eps_core["ci95_high"] < 0
    eta_li = next(r for r in pc if r["target"] == "eta" and r["regime"] == "primary_common_complete_case" and r["feature_set"] == "B0_A_legalLi_vs_B0")
    assert eta_li["ci95_low"] < 0 < eta_li["ci95_high"]
    mc = at["mixture_contrasts"]
    assert all(r["ci95_low"] < 0 < r["ci95_high"] for r in mc)
    cov = pd.read_csv(MET / "a_package_feature_coverage.csv")
    ens = cov[(cov.target == "eps") & (cov.regime == "primary_common_complete_case") & (cov.family == "ens")].iloc[0]
    assert ens["n_molecules_with_any"] < 10  # L6 too sparse for primary claim
