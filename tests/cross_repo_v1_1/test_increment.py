"""CROSS-REPO 1.1A batch A2 (CR135-138) increment tests."""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
INC = REPO / "outputs/cross_repo_v1_1/export"
AUD = REPO / "outputs/cross_repo_v1_1/audits"
PARENT = REPO / "outputs/cross_repo_v1/export"
sys.path.insert(0, str(REPO / "scripts/cross_repo_v1_1"))
import validate_increment as vi  # noqa: E402


def _rows(p):
    with Path(p).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _copy(tmp, name="inc"):
    dst = tmp / name
    shutil.copytree(INC, dst)
    return dst


def _rewrite(path, fn):
    with Path(path).open(encoding="utf-8", newline="") as fh:
        r = csv.DictReader(fh)
        fields = list(r.fieldnames)
        rows = list(r)
    fn(rows)
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _valid(pkg, parent=PARENT):
    return vi.validate_increment(pkg, parent)


def test_increment_valid_and_counts(tmp_path):
    ok, issues, info = _valid(INC)
    assert ok, issues
    assert len(_rows(INC / "FEATURE_CATALOG_DELTA.csv")) == 4
    assert len(_rows(INC / "FEATURE_DELTA.csv")) == 24
    assert len(_rows(INC / "COMPUTATIONAL_OBSERVATIONS_DELTA.csv")) == 24
    assert len(_rows(INC / "CONTEXT_SELECTION.csv")) == 11597
    sel = Counter(r["action"] for r in _rows(INC / "CONTEXT_SELECTION.csv"))
    assert sel == {"KEEP": 6999, "EXCLUDE": 4467, "REVIEW": 131}
    assert len(_rows(INC / "QC_EXCLUSIONS.csv")) == 4598
    assert len(_rows(INC / "COVERAGE.csv")) == 74
    assert len(_rows(INC / "CORE_PROVENANCE.csv")) == 17
    v = _rows(AUD / "TWO_POINT_FOUR_VERDICTS.csv")
    assert len(v) == 35
    assert sum(1 for r in v if r["normal_exit"] == "true") == 33
    assert sum(1 for r in v if r["normal_exit"] == "false") == 2
    assert sum(1 for r in v if r["numeric_convergence"] == "true") == 35
    assert sum(1 for r in v if r["wavefunction_stability"] == "unstable") == 2
    assert sum(1 for r in v if r["wavefunction_stability"] == "stable") == 1
    idx = _rows(AUD / "TWO_POINT_FOUR_OUTPUT_INDEX.csv")
    assert len(idx) == 38
    c = Counter(r["primary_category"] for r in idx)
    assert c["allowed_feature"] == 2 and c["forbidden_training"] == 8


def test_clean_rebuild_identical_data(tmp_path):
    out = tmp_path / "export"
    aud = tmp_path / "audits"
    subprocess.run([sys.executable, "-X", "utf8", str(REPO / "scripts/cross_repo_v1_1/build_v1_1_export.py"),
                    "--out", str(out), "--audits-out", str(aud)], check=True,
                   stdout=subprocess.DEVNULL, cwd=str(REPO))
    for p in sorted(INC.iterdir()):
        if p.name == "manifest.json" or not p.is_file():
            continue
        assert _sha(p) == _sha(out / p.name), p.name
    for p in sorted(AUD.iterdir()):
        if p.is_file() and p.suffix == ".csv":
            assert _sha(p) == _sha(aud / p.name), p.name


def test_tamper_duplicate_pk(tmp_path):
    pkg = _copy(tmp_path)
    _rewrite(pkg / "FEATURE_DELTA.csv", lambda rows: rows.append(dict(rows[0])))
    ok, issues, info = _valid(pkg)
    assert not ok and any("duplicate" in x for x in issues)


def test_tamper_nonresolved_microstate(tmp_path):
    pkg = _copy(tmp_path)

    def mut(rows):
        rows[0]["microstate_id"] = "MS-OHLUUHNLEMFGTQ-UHFFFAOYSA-N-01"
        rows[0]["molecule_id"] = "MOL-OHLUUHNLEMFGTQ-UHFFFAOYSA-N"
    _rewrite(pkg / "FEATURE_DELTA.csv", mut)
    ok, issues, info = _valid(pkg)
    assert not ok and any("non-resolved microstate" in x for x in issues)


def test_tamper_cross_environment_li_state(tmp_path):
    pkg = _copy(tmp_path)

    def mut(rows):
        rows[0]["microstate_id"] = "MS-IEJIGPNLZYLLBP-UHFFFAOYSA-N-LiM_plus"
        rows[0]["molecule_id"] = "MOL-IEJIGPNLZYLLBP-UHFFFAOYSA-N"
    _rewrite(pkg / "FEATURE_DELTA.csv", mut)
    ok, issues, info = _valid(pkg)
    assert not ok and any("non-resolved microstate" in x for x in issues)


def test_tamper_fake_zero(tmp_path):
    pkg = _copy(tmp_path)
    # find one alpha_iso_water feature value and its observation
    fd = _rows(pkg / "FEATURE_DELTA.csv")
    row = next(r for r in fd if r["feature_id"] == "p24.alpha_iso_water_au")
    oid = json.loads(row["source_observation_ids"])[0]

    def mut_fd(rows):
        for r in rows:
            if r["feature_value_id"] == row["feature_value_id"]:
                r["value"] = "0.0"
    _rewrite(pkg / "FEATURE_DELTA.csv", mut_fd)

    def mut_obs(rows):
        for r in rows:
            if r["observation_id"] == oid:
                r["value"] = "0.0"
    _rewrite(pkg / "COMPUTATIONAL_OBSERVATIONS_DELTA.csv", mut_obs)
    ok, issues, info = _valid(pkg)
    assert not ok and any("non-positive polarizability" in x for x in issues)


def test_tamper_failure_propagation(tmp_path):
    pkg = _copy(tmp_path)

    def mut(rows):
        rows[0]["requires_li"] = "true"
    _rewrite(pkg / "FEATURE_CATALOG_DELTA.csv", mut)
    ok, issues, info = _valid(pkg)
    assert not ok and any("requires_li must be false" in x for x in issues)


def test_tamper_parent_hash(tmp_path):
    pkg = _copy(tmp_path)
    pp = tmp_path / "parent"
    shutil.copytree(PARENT, pp)
    p = pp / "FEATURE_VALUES.csv"
    p.write_text(p.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    ok, issues, info = _valid(pkg, parent=pp)
    assert not ok and any("parent file hash mismatch" in x for x in issues)
    # also manifest parent hash tamper
    pkg2 = _copy(tmp_path, "inc2")
    m = json.loads((pkg2 / "manifest.json").read_text(encoding="utf-8"))
    m["parent_manifest_sha256"] = "0" * 64
    (pkg2 / "manifest.json").write_text(json.dumps(m, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    ok2, issues2, _ = _valid(pkg2)
    assert not ok2 and any("parent_manifest_sha256" in x for x in issues2)


def test_tamper_unit(tmp_path):
    pkg = _copy(tmp_path)

    def mut(rows):
        rows[0]["unit"] = "K"
    _rewrite(pkg / "FEATURE_DELTA.csv", mut)
    ok, issues, info = _valid(pkg)
    assert not ok and any("unit mismatch" in x for x in issues)


def test_tamper_target_leakage(tmp_path):
    pkg = _copy(tmp_path)

    def mut(rows):
        rows[0]["uses_target"] = "true"
    _rewrite(pkg / "FEATURE_CATALOG_DELTA.csv", mut)
    ok, issues, info = _valid(pkg)
    assert not ok and any("uses_target must be false" in x for x in issues)


def test_audits_and_2_4_split():
    v = _rows(AUD / "TWO_POINT_FOUR_VERDICTS.csv")
    by = {r["job_dir"]: r for r in v}
    assert by["work/or_2_4/wp2450/AN_anion_water"]["wavefunction_stability"] == "unstable"
    assert by["work/or_2_4/wp2450/DME_anion_water"]["target_physical_state"] == "ILLEGAL"
    assert by["work/or_2_4/wp2450/DMC_anion_water"]["wavefunction_stability"] == "stable"
    assert by["work/or_2_4/wp2450/DMC_anion_water"]["target_physical_state"] == "PROVISIONAL"
    assert any(r["group"] == "wp2446" and r["target_physical_state"] == "PROVISIONAL" for r in v)
    assert any(r["group"] == "wp2412" and r["target_physical_state"] == "NOT_TARGET" for r in v)
    assert any(r["group"] == "wp2433" and r["target_physical_state"] == "NOT_TARGET" for r in v)
    split = _rows(AUD / "TWO_POINT_FOUR_SPLIT.csv")
    assert any("polarizability panel" in r["item"] and r["category"] == "allowed_feature" for r in split)
    assert all("2.5" not in r["feature_id"] for r in _rows(INC / "FEATURE_DELTA.csv"))
    # no forbidden 2.4 scope leaked into delta features
    fids = {r["feature_id"] for r in _rows(INC / "FEATURE_CATALOG_DELTA.csv")}
    assert all(f.startswith("p24.") and "li" not in f and "cluster" not in f and "anion" not in f for f in fids)


def test_parent_v1_0_unmodified():
    m = json.loads((PARENT / "manifest.json").read_text(encoding="utf-8"))
    assert _sha(PARENT / "manifest.json") == "6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8"
    for f in m["files"]:
        assert _sha(PARENT / f["path"]) == f["sha256"]
