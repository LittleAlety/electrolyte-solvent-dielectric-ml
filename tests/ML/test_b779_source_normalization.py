"""Source LF migration preserves executable index modes and historical bytes."""
import importlib.util
import json
import sqlite3
import subprocess
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


@pytest.fixture
def case(tmp_path):
    spec = importlib.util.spec_from_file_location("source_normalizer", ROOT / "scripts/b779_multiscale_evaluation/normalize_reviewed_sources_20261211.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    root = tmp_path / "repo"
    root.mkdir()
    m.git(tmp_path, "init", "-q", str(root))
    (root / ".gitattributes").write_bytes(b"* text=auto eol=lf\n")
    migration = root / "outputs/migration"
    migration.mkdir(parents=True)
    science = root / "src/science.txt"
    science.parent.mkdir()
    science.write_bytes(b"science evidence")
    registry = migration / "science.json"
    registry.write_text(json.dumps({"files": {str(science): m.sha(science.read_bytes())}}))
    paths = [f"scripts/source_{i}.py" for i in range(24)] + ["tests/a.py", "tests/b.py", "docs/a.md"]
    originals = {}
    for i, p in enumerate(paths):
        file = root / p
        file.parent.mkdir(exist_ok=True)
        raw = f"x = {i}\r\n# historical\r\n".encode() if p.endswith(".py") else b"# Historical\r\nText\r\n"
        originals[p] = raw
        file.write_bytes(raw.replace(b"\r\n", b"\n"))
    m.git(root, "-c", "core.autocrlf=false", "add", ".gitattributes", *paths)
    m.git(root, "update-index", "--chmod=+x", *paths[:24])
    index, state = m.index_state(root, paths)
    rows = []
    for path in paths:
        raw = originals[path]
        (root / path).write_bytes(raw)
        rows.append({"path": path, "bytes": len(raw), "raw_sha256": m.sha(raw),
                     "lf_sha256": m.sha(raw.replace(b"\r\n", b"\n")),
                     "python_ast_equal": True if path.endswith(".py") else None,
                     **{k: v for k, v in index[path].items() if k != "raw"}})
    obs = root / "outputs/observation.json"
    obs.write_text(json.dumps([r["raw_sha256"] for r in rows]))
    scope = {"scope": rows, **state, "baseline_head": None,
             "current_scientific_registry": registry.relative_to(root).as_posix(),
             "current_scientific_registry_sha256": m.sha(registry.read_bytes()), "scientific_source_count": 1,
             "provenance_audit": obs.relative_to(root).as_posix(), "provenance_audit_sha256": m.sha(obs.read_bytes())}
    scope_path = migration / "scope.json"
    scope_path.write_text(json.dumps(scope))
    policy = {"scope_sha256": m.sha(scope_path.read_bytes()), "roots": ["scripts", "tests", "docs", "src", "outputs"],
              "observational_raw_hash_mentions": {obs.relative_to(root).as_posix(): m.sha(obs.read_bytes())},
              "excluded_inventory_globs": ["outputs/catalog/**"], "excluded_current_migration_glob": "outputs/migration/**",
              "explicit_test_fixture_exclusion": None, "scope_limit": "Textual pins only"}
    policy_path = migration / "policy.json"
    policy_path.write_text(json.dumps(policy))
    catalog = root / "outputs/catalog/files.sqlite"
    catalog.parent.mkdir()
    with sqlite3.connect(catalog) as db:
        db.execute("create table files(path text, bytes integer, sha256 text)")
        db.executemany("insert into files values(?,?,?)", [(r["path"], r["bytes"], r["raw_sha256"]) for r in rows])
    pins = (m.sha(scope_path.read_bytes()), m.sha(policy_path.read_bytes()), m.sha(catalog.read_bytes()))
    return m, root, scope_path, policy_path, catalog, migration / "archive", pins, originals


def prepared(case):
    m, root, scope, policy, catalog, archive, pins, _ = case
    m.prepare(root, scope, policy, catalog, archive, *pins)
    return m.sha((archive / "manifest.json").read_bytes())


def checked(case, pin):
    m, root, scope, policy, catalog, archive, pins, _ = case
    return m.check(root, scope, policy, catalog, archive, pin, *pins)


def applied(case, pin, name="run"):
    m, root, scope, policy, catalog, archive, pins, _ = case
    return m.apply(root, scope, policy, catalog, archive, archive.parent / name, pin, *pins)


def test_last_drift_rejects_entire_batch_before_first_replace(case, monkeypatch):
    pin = prepared(case)
    m, root, _, _, _, archive, _, originals = case
    (root / "docs/a.md").write_bytes(b"drift")
    calls = []
    monkeypatch.setattr(m.os, "replace", lambda *args: calls.append(args))
    with pytest.raises(ValueError):
        applied(case, pin)
    assert calls == []
    assert not (archive.parent / "run").exists()
    assert (root / "scripts/source_0.py").read_bytes() == originals["scripts/source_0.py"]


def test_success_only_lf_preserves_raw_index_modes_and_is_idempotent(case):
    pin = prepared(case)
    m, root, _, _, _, _, _, originals = case
    _, before = m.index_state(root, list(originals))
    result = applied(case, pin)
    assert result["status"] == "SOURCE_LF_BATCH_COMPLETED_HYGIENE_STILL_FAIL"
    assert result["states"] == {"LF_CANONICAL": 27}
    for path, raw in originals.items():
        assert (root / path).read_bytes() == raw.replace(b"\r\n", b"\n")
    index, after = m.index_state(root, list(originals))
    assert before == after
    assert sum(r["index_mode"] == "100755" for r in index.values()) == 24
    assert checked(case, pin)["archive_integrity"] == "PASS"
    assert applied(case, pin, "again")["changed"] == 0


@pytest.mark.parametrize("kind", ["object", "missing", "status", "newpin", "scanerror", "science_drift", "index", "attribute"])
def test_check_or_apply_rejects_tampering_before_writes(case, monkeypatch, kind):
    pin = prepared(case)
    m, root, _, _, _, archive, _, originals = case
    if kind in {"object", "missing"}:
        p = next((archive / "objects").glob("*.gz"))
        p.unlink() if kind == "missing" else p.write_bytes(p.read_bytes() + b"changed")
    elif kind == "status":
        p = archive / "manifest.json"
        data = json.loads(p.read_bytes())
        data["status"] = "HYGIENE_FIXED"
        p.write_text(json.dumps(data))
        pin = m.sha(p.read_bytes())
    elif kind == "newpin":
        digest = m.sha(next(iter(originals.values())))
        (root / "outputs/new_raw_pin.txt").write_text(digest)
    elif kind == "scanerror":
        original = m.subprocess.run

        def broken(args, **kwargs):
            if args[0] == "rg":
                return subprocess.CompletedProcess(args, 2, b"", b"unknown error")
            return original(args, **kwargs)

        monkeypatch.setattr(m.subprocess, "run", broken)
    elif kind == "science_drift":
        (root / "src/science.txt").write_bytes(b"changed")
    elif kind == "index":
        m.git(root, "update-index", "--chmod=-x", "scripts/source_0.py")
    else:
        (root / ".gitattributes").write_bytes(b"* -text\n")
    with pytest.raises((ValueError, FileNotFoundError)):
        applied(case, pin)
    assert not (archive.parent / "run").exists()


def test_partial_failure_journal_keeps_oldbytes_recoverable(case, monkeypatch):
    pin = prepared(case)
    m, _, _, _, _, archive, _, _ = case
    original = m.os.replace
    calls = []

    def fail_second(src, dst):
        calls.append(dst)
        if len(calls) == 2:
            raise OSError("simulated")
        original(src, dst)

    monkeypatch.setattr(m.os, "replace", fail_second)
    with pytest.raises(OSError, match="simulated"):
        applied(case, pin)
    journal = archive.parent / "run"
    events = [json.loads(line)["event"] for line in (journal / "journal.jsonl").read_text().splitlines()]
    assert events == ["INTENT", "DONE", "INTENT", "FAILED"]
    failure = json.loads((journal / "journal.jsonl").read_text().splitlines()[-1])
    retained = failure["retained_temporary_files"]
    assert len(retained) == 1 and Path(retained[0]).is_file()
    assert b"\r\n" not in Path(retained[0]).read_bytes()
    assert not (journal / "completion.json").exists()
    result = checked(case, pin)
    assert result["states"] == {"LF_CANONICAL": 1, "OLD_RAW": 26}


def test_ast_change_is_rejected():
    spec = importlib.util.spec_from_file_location("ast_normalizer", ROOT / "scripts/b779_multiscale_evaluation/normalize_reviewed_sources_20261211.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    with pytest.raises(ValueError, match="AST changed"):
        m.ast_proof("test.py", b"x=1\r\n", b"x=2\n")


def test_scientific_overlap_rejected_before_archive_creation(case):
    m, root, scope_path, policy_path, catalog, archive, pins, originals = case
    scope = json.loads(scope_path.read_bytes())
    registry_path = root / scope["current_scientific_registry"]
    path = next(iter(originals))
    registry_path.write_text(json.dumps({"files": {str(root / path): m.sha(originals[path])}}))
    scope["current_scientific_registry_sha256"] = m.sha(registry_path.read_bytes())
    scope_path.write_text(json.dumps(scope))
    policy = json.loads(policy_path.read_bytes())
    policy["scope_sha256"] = m.sha(scope_path.read_bytes())
    policy_path.write_text(json.dumps(policy))
    with pytest.raises(ValueError, match="Scientific source scope overlap"):
        m.prepare(root, scope_path, policy_path, catalog, archive,
                  m.sha(scope_path.read_bytes()), m.sha(policy_path.read_bytes()), pins[2])
    assert not archive.exists()


def test_exact_dangling_fixture_directory_is_excluded_without_hiding_other_errors(case):
    m, root, scope, policy_path, catalog, archive, pins, originals = case
    directory = root / "outputs/rollback_fixture"
    target = directory / "missing_target"
    target.mkdir(parents=True)
    link = directory / "retained_junction"
    subprocess.run(["cmd", "/c", "mklink", "/J", str(link), str(target)], check=True, capture_output=True)
    target.rmdir()
    policy = json.loads(policy_path.read_bytes())
    policy["explicit_test_fixture_exclusion"] = {
        "directory": directory.relative_to(root).as_posix(),
        "target": target.relative_to(root).as_posix(), "broken_junction": link.name}
    policy_path.write_text(json.dumps(policy))
    updated = (m, root, scope, policy_path, catalog, archive,
               (pins[0], m.sha(policy_path.read_bytes()), pins[2]), originals)
    result = checked(updated, prepared(updated))
    assert result["states"] == {"OLD_RAW": 27} and result["fresh_scan"]["stderr_bytes"] == 0
