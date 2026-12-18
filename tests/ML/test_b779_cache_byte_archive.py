"""Byte-preserving cache preparation must reject drift before writing output."""
import gzip
import hashlib
import importlib.util
import json
import sqlite3
import subprocess
from pathlib import Path

import pytest

MODULE = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML") / "scripts/b779_multiscale_evaluation/archive_cache_bytes_20261210.py"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


@pytest.fixture
def case(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("cache_archive", MODULE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "COUNTS", {"pubchem_mp_b100": 1, "pubchem_smiles_b100": 1})
    root = tmp_path / "repo"
    root.mkdir()
    subprocess.run(["git", "init", "-q", str(root)], check=True)
    raw = b'{\r\n  "value": 3\r\n}\r\n'
    rows = []
    for folder in module.COUNTS:
        path = f"data/external/{folder}/a.json"
        file = root / path
        file.parent.mkdir(parents=True)
        file.write_bytes(raw.replace(b"\r\n", b"\n"))
        subprocess.run(["git", "-C", str(root), "-c", "core.autocrlf=false", "add", path], check=True)
        file.write_bytes(raw)
        rows.append({"path": path, "bytes": len(raw), "raw_sha256": sha(raw),
                     "lf_sha256": sha(raw.replace(b"\r\n", b"\n"))})
    census = root / "census.json"
    census.write_text(json.dumps({"offenders": rows}))
    catalog = root / "files.sqlite"
    with sqlite3.connect(catalog) as db:
        db.execute("create table files(path text, bytes integer, sha256 text)")
        db.executemany("insert into files values(?,?,?)",
                       [(r["path"], r["bytes"], r["raw_sha256"]) for r in rows])
    return module, root, census, catalog, sha(catalog.read_bytes()), rows


def build(case):
    module, root, census, catalog, pin, _ = case
    return module.build(root, census, catalog, root / "archive", pin)


def test_roundtrip_deduplicates_and_binds_every_object(case):
    result = build(case)
    _, root, _, _, _, rows = case
    assert result["status"] == "ARCHIVE_PREPARATION_ONLY_NOT_HYGIENE_REMEDIATION"
    assert len(result["mapping"]) == 2 and len(result["objects"]) == 1
    assert set(result["objects"]) == {p.relative_to(root / "archive").as_posix()
                                     for p in (root / "archive/objects").glob("*.gz")}
    for row in result["mapping"]:
        restored = gzip.decompress((root / "archive" / row["object"]).read_bytes())
        assert restored == (root / row["old_path"]).read_bytes()
        assert sha(restored) == row["raw_sha256"]
        assert row["index_raw_sha256"] == rows[0]["lf_sha256"] != row["raw_sha256"]
        assert json.loads(restored) == json.loads(restored.replace(b"\r\n", b"\n"))


@pytest.mark.parametrize("kind", ["object", "status"])
def test_independent_verification_rejects_archive_tampering(case, kind):
    result = build(case)
    module, root, census, catalog, pin, _ = case
    if kind == "object":
        path = root / "archive" / next(iter(result["objects"]))
        path.write_bytes(path.read_bytes() + b"tampered")
    else:
        result["status"] = "HYGIENE_FIXED"
        (root / "archive/manifest.json").write_text(json.dumps(result))
    with pytest.raises(ValueError):
        module.verify(root, census, catalog, root / "archive", pin)


@pytest.mark.parametrize("kind", ["source", "catalog", "index", "scope", "overwrite"])
def test_rejects_drift_scope_and_overwrite_before_archive(case, kind):
    _, root, census, catalog, _, rows = case
    if kind == "source":
        (root / rows[0]["path"]).write_bytes(b"{}")
    elif kind == "catalog":
        catalog.write_bytes(catalog.read_bytes() + b"changed")
    elif kind == "index":
        path = root / rows[0]["path"]
        raw = path.read_bytes()
        path.write_bytes(b"{}")
        subprocess.run(["git", "-C", str(root), "add", rows[0]["path"]], check=True)
        path.write_bytes(raw)
    elif kind == "scope":
        census.write_text(json.dumps({"offenders": rows[:1]}))
    else:
        (root / "archive").mkdir()
    with pytest.raises(ValueError):
        build(case)
    assert not (root / "archive/manifest.json").exists()
