"""Archive/check/apply an exact reviewed source LF migration.

Raw catalog remains historical: restored old bytes retain its pins; current LF
paths deliberately change raw SHA. Textual pin search is not proof about binary
or dynamic consumers. Apply is per-file replacement, never a batch transaction.
"""
import argparse
import ast
import gzip
import hashlib
import io
import json
import os
import re
import sqlite3
import subprocess
import tempfile
from collections import Counter
from pathlib import Path, PurePosixPath

SCOPE_SHA = "7c1ce20b4bc8732f47365ad7ce255d6f6d01e56ddeae99b6668389e4ea0ae2e6"
POLICY_SHA = "f1197516267337142380483905a9d660d56adca8a5bf2c9668d6c7132b2be1b7"
CATALOG_SHA = "3c189c3690fc406bb0f54012888cafec66c596aff3156f7751973d03ccdf9d35"
STATUS = "ARCHIVE_PREPARATION_ONLY_NOT_NORMALIZED"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path, expected=None):
    raw = Path(path).read_bytes()
    require(expected is None or sha(raw) == expected, f"Source hash mismatch: {path}")
    return raw


def git(root, *args, payload=None):
    return subprocess.run(["git", "--no-optional-locks", "-C", str(root), *args],
                          input=payload, check=True, capture_output=True).stdout


def safe(root, path):
    p = PurePosixPath(str(path).replace("\\", "/"))
    require(not p.is_absolute() and ".." not in p.parts and ":" not in str(p), "Unsafe relative path")
    resolved = root / str(p)
    require(resolved.resolve().is_relative_to(root.resolve()) and not resolved.is_symlink(), "Unsafe source path")
    return resolved


def ast_proof(path, raw, lf):
    if Path(path).suffix != ".py":
        return None
    a, b = ast.dump(ast.parse(raw), include_attributes=False), ast.dump(ast.parse(lf), include_attributes=False)
    require(a == b, "Python AST changed")
    return sha(a.encode())


def index_state(root, paths):
    entries_raw = git(root, "ls-files", "--stage", "-z")
    entries = {}
    for line in entries_raw.split(b"\0"):
        if line:
            meta, path = line.split(b"\t", 1)
            entries.setdefault(path.decode(), []).append(meta.decode().split())
    selected = {}
    for path in paths:
        item = entries.get(path, [])
        require(len(item) == 1 and item[0][0] in {"100644", "100755"} and item[0][2] == "0",
                "Missing, conflicted or unexpected index entry")
        selected[path] = {"index_mode": item[0][0], "index_blob_oid": item[0][1]}
    batch = git(root, "cat-file", "--batch", payload=("\n".join(v["index_blob_oid"] for v in selected.values()) + "\n").encode())
    offset = 0
    for value in selected.values():
        end = batch.index(b"\n", offset)
        oid, kind, size = batch[offset:end].decode().split()
        require(oid == value["index_blob_oid"] and kind == "blob", "Index batch differs")
        offset = end + 1
        value["raw"] = batch[offset:offset + int(size)]
        value["index_raw_sha256"] = sha(value["raw"])
        offset += int(size) + 1
    require(offset == len(batch), "Index trailing data")
    attr = git(root, "check-attr", "-z", "--stdin", "text", "eol", payload=b"\0".join(p.encode() for p in paths) + b"\0").split(b"\0")
    for i in range(0, len(attr) - 1, 3):
        path, key, value = (x.decode() for x in attr[i:i + 3])
        selected[path].setdefault("git_attributes", {})[key] = value
    index_path = Path(git(root, "rev-parse", "--git-path", "index").decode().strip())
    if not index_path.is_absolute():
        index_path = root / index_path
    return selected, {"index_entries_sha256": sha(entries_raw), "index_file_sha256": sha(read(index_path)),
                      "git_attributes_sha256": sha(read(root / ".gitattributes"))}


def fresh_scan(root, scope, policy, registry):
    for path, digest in policy["observational_raw_hash_mentions"].items():
        read(safe(root, path), digest)
    excluded = list(policy["excluded_inventory_globs"]) + [policy["excluded_current_migration_glob"]]
    fixture = policy.get("explicit_test_fixture_exclusion")
    if fixture:
        directory = safe(root, fixture["directory"])
        target = safe(root, fixture["target"])
        require(not target.exists(), "Rollback fixture target unexpectedly exists")
        require(not any(Path(p).resolve().is_relative_to(directory.resolve()) for p in registry),
                "Excluded fixture overlaps scientific registry")
        link = directory / fixture["broken_junction"]
        link.lstat()
        actual_target = os.readlink(link).removeprefix("\\\\?\\")
        require(Path(actual_target).resolve() == target.resolve(), "Fixture junction target differs")
        exact_directory = fixture["directory"].replace("\\", "/")
        excluded += [exact_directory, exact_directory + "/**"]
    args = ["rg", "--json", "--fixed-strings", "--file", "-", "--no-ignore", "--hidden", "--follow"]
    for glob in excluded:
        args += ["--glob", "!" + glob]
    args += policy["roots"]
    process = subprocess.run(args, cwd=root, input=("\n".join(r["raw_sha256"] for r in scope["scope"]) + "\n").encode(), capture_output=True, check=False)
    require(process.returncode in (0, 1) and not process.stderr,
            f"Raw-pin scan error rc={process.returncode}: {process.stderr.decode(errors='replace')}")
    allowed = set(policy["observational_raw_hash_mentions"])
    matches, lines = set(), 0
    for line in process.stdout.splitlines():
        event = json.loads(line)
        if event["type"] == "match":
            path = event["data"]["path"]["text"].replace("\\", "/")
            require(path in allowed, f"Unexpected raw pin: {path}")
            matches.add(path)
            lines += 1
    return {"returncode": process.returncode, "stderr_bytes": len(process.stderr),
            "stdout_sha256": sha(process.stdout), "match_paths": sorted(matches), "match_lines": lines,
            "limit": policy["scope_limit"]}


def preflight(root, scope_path, policy_path, catalog, scope_sha, policy_sha, catalog_sha):
    scope = json.loads(read(scope_path, scope_sha))
    policy = json.loads(read(policy_path, policy_sha))
    require(policy["scope_sha256"] == scope_sha, "Policy scope binding differs")
    rows = scope["scope"]
    paths = [r["path"] for r in rows]
    require(len(set(paths)) == len(paths) == 27, "Source scope must contain exactly27 distinct paths")
    require(Counter(r["index_mode"] for r in rows) == {"100755": 24, "100644": 3}, "Mode scope differs")
    require(sum(Path(p).suffix == ".py" for p in paths) == 26
            and sum(Path(p).suffix == ".md" for p in paths) == 1, "Source type scope differs")
    for path in paths:
        safe(root, path)
    if scope.get("baseline_head"):
        require(git(root, "rev-parse", "HEAD").decode().strip() == scope["baseline_head"], "HEAD drift")
    registry = json.loads(read(root / scope["current_scientific_registry"], scope["current_scientific_registry_sha256"]))["files"]
    require(len(registry) == scope["scientific_source_count"], "Scientific denominator differs")
    require(not {str((root / p).resolve()) for p in paths} & {str(Path(p).resolve()) for p in registry},
            "Scientific source scope overlap")
    for path, digest in registry.items():
        read(path, digest)
    read(root / scope["provenance_audit"], scope["provenance_audit_sha256"])
    read(catalog, catalog_sha)
    with sqlite3.connect(catalog.resolve().as_uri() + "?mode=ro", uri=True) as db:
        pins = {p: (size, digest) for p, size, digest in db.execute("select path,bytes,sha256 from files")}
    index, state = index_state(root, paths)
    require(all(scope[k] == v for k, v in state.items()), "Index or attributes drift")
    for row in rows:
        item = index[row["path"]]
        require(all(item[k] == row[k] for k in ("index_mode", "index_blob_oid", "index_raw_sha256", "git_attributes")),
                "Index entry or attribute differs")
        require(pins.get(row["path"]) == (row["bytes"], row["raw_sha256"]), "Catalog raw pin differs")
        require(sha(item["raw"]) == row["lf_sha256"], "Index LF pin differs")
    scan = fresh_scan(root, scope, policy, registry)
    return scope, index, {**state, "scope_sha256": scope_sha, "policy_sha256": policy_sha,
                          "catalog_sha256": catalog_sha, "scientific_registry_sha256": scope["current_scientific_registry_sha256"],
                          "scientific_sources": len(registry)}, scan


def compressed(raw):
    buffer = io.BytesIO()
    with gzip.GzipFile(fileobj=buffer, filename="", mode="wb", compresslevel=9, mtime=0) as stream:
        stream.write(raw)
    return buffer.getvalue()


def prepare(root, scope_path, policy_path, catalog, archive, scope_sha=SCOPE_SHA, policy_sha=POLICY_SHA, catalog_sha=CATALOG_SHA):
    root, scope_path, policy_path, catalog, archive = map(Path, (root, scope_path, policy_path, catalog, archive))
    require(not archive.exists(), "Archive destination exists")
    scope, index, bindings, scan = preflight(root, scope_path, policy_path, catalog, scope_sha, policy_sha, catalog_sha)
    mapping, objects = [], {}
    for row in scope["scope"]:
        raw = read(safe(root, row["path"]), row["raw_sha256"])
        lf = raw.replace(b"\r\n", b"\n")
        require(len(raw) == row["bytes"] and lf == index[row["path"]]["raw"], "Raw/LF bytes differ")
        proof = ast_proof(row["path"], raw, lf)
        require(row["python_ast_equal"] == (True if proof else None), "AST proof declaration differs")
        name = "objects/" + row["raw_sha256"] + ".gz"
        objects[name] = compressed(raw)
        mapping.append({**row, "ast_sha256": proof, "object": name, "object_sha256": sha(objects[name]),
                        "catalog_pin": row["raw_sha256"], "new_bytes": len(lf)})
    archive.mkdir(parents=True, exist_ok=False)
    (archive / "objects").mkdir()
    for name, raw in objects.items():
        with (archive / name).open("xb") as stream:
            stream.write(raw)
        require(read(archive / name) == raw, "Archive write differs")
    result = {"status": STATUS, "bindings": bindings, "mapping": mapping,
              "objects": {name: sha(raw) for name, raw in objects.items()}, "preparation_scan": scan,
              "catalog_meaning": "Historical raw catalog retained; current LF paths change rawSHA, restored old bytes retain catalog pins."}
    for row in mapping:
        require(gzip.decompress(read(archive / row["object"])) == read(root / row["path"], row["raw_sha256"]), "Archive roundtrip differs")
    _, _, after, _ = preflight(root, scope_path, policy_path, catalog, scope_sha, policy_sha, catalog_sha)
    require(after == bindings, "Bindings drift during preparation")
    with (archive / "manifest.json").open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
    return result


def check(root, scope_path, policy_path, catalog, archive, manifest_sha, scope_sha=SCOPE_SHA, policy_sha=POLICY_SHA, catalog_sha=CATALOG_SHA):
    root, scope_path, policy_path, catalog, archive = map(Path, (root, scope_path, policy_path, catalog, archive))
    require(isinstance(manifest_sha, str) and re.fullmatch(r"[0-9a-f]{64}", manifest_sha) is not None,
            "Externally reviewed manifest SHA required")
    manifest = json.loads(read(archive / "manifest.json", manifest_sha))
    require(manifest["status"] == STATUS, "Archive status differs")
    scope, index, bindings, scan = preflight(root, scope_path, policy_path, catalog, scope_sha, policy_sha, catalog_sha)
    require(bindings == manifest["bindings"], "Archive bindings differ")
    require({r["path"] for r in manifest["mapping"]} == {r["path"] for r in scope["scope"]}
            and len(manifest["mapping"]) == 27, "Archive scope differs")
    actual = {p.relative_to(archive).as_posix() for p in archive.rglob("*") if p.is_file()}
    require(actual == set(manifest["objects"]) | {"manifest.json"}, "Archive file set differs")
    restored = {}
    for name, digest in manifest["objects"].items():
        require(re.fullmatch(r"objects/[0-9a-f]{64}\.gz", name) is not None, "Unsafe object path")
        restored[name] = gzip.decompress(read(archive / name, digest))
    require({r["object"] for r in manifest["mapping"]} == set(restored), "Archive object mapping differs")
    old_rows = {r["path"]: r for r in scope["scope"]}
    mapping = []
    for row in manifest["mapping"]:
        require(all(row[k] == v for k, v in old_rows[row["path"]].items()), "Archived scope row differs")
        raw = restored[row["object"]]
        lf = raw.replace(b"\r\n", b"\n")
        require(sha(raw) == row["raw_sha256"] == row["catalog_pin"] and len(raw) == row["bytes"]
                and sha(lf) == row["lf_sha256"] and len(lf) == row["new_bytes"]
                and lf == index[row["path"]]["raw"]
                and row["object_sha256"] == manifest["objects"][row["object"]], "Archive bytes/pins differ")
        require(ast_proof(row["path"], raw, lf) == row["ast_sha256"], "Archived AST proof differs")
        current = read(safe(root, row["path"]))
        state = "LF_CANONICAL" if current == lf else "OLD_RAW" if current == raw else "DRIFT"
        mapping.append({**row, "state": state, "current_sha256": sha(current)})
    return {"archive_integrity": "PASS", "bindings": bindings, "manifest_sha256": manifest_sha,
            "mapping": mapping, "states": dict(Counter(r["state"] for r in mapping)), "fresh_scan": scan}


def apply(root, scope_path, policy_path, catalog, archive, journal, manifest_sha,
          scope_sha=SCOPE_SHA, policy_sha=POLICY_SHA, catalog_sha=CATALOG_SHA):
    root, archive, journal = map(Path, (root, archive, journal))
    require(not journal.exists(), "Journal destination exists")
    args = (root, scope_path, policy_path, catalog, archive, manifest_sha, scope_sha, policy_sha, catalog_sha)
    before = check(*args)
    require(before["states"].get("DRIFT", 0) == 0, "Source drift; rejected before first write")
    journal.mkdir(parents=True, exist_ok=False)
    changed = 0
    retained_temporary = []
    with (journal / "journal.jsonl").open("x", encoding="utf-8", newline="\n") as stream:
        def record(value):
            stream.write(json.dumps(value, sort_keys=True) + "\n")
            stream.flush()
            os.fsync(stream.fileno())

        try:
            for row in before["mapping"]:
                require(row["state"] != "DRIFT", "Source drift")
                source = safe(root, row["path"])
                current = read(source, row["current_sha256"])
                raw = gzip.decompress(read(archive / row["object"], row["object_sha256"]))
                lf = raw.replace(b"\r\n", b"\n")
                require(current in (raw, lf), "Unexpected current bytes")
                if current == lf:
                    record({"event": "ALREADY_LF", **row})
                    continue
                record({"event": "INTENT", **row})
                temporary = None
                try:
                    with tempfile.NamedTemporaryFile(mode="wb", dir=source.parent,
                                                     prefix=source.name + ".normalize-", suffix=".tmp", delete=False) as temp:
                        temporary = Path(temp.name)
                        temp.write(lf)
                        temp.flush()
                        os.fsync(temp.fileno())
                    require(read(temporary) == lf, "Temporary bytes differ")
                    read(source, row["current_sha256"])
                    os.replace(temporary, source)
                    require(read(source) == lf, "Replacement bytes differ")
                    ast_proof(row["path"], raw, lf)
                    changed += 1
                    record({"event": "DONE", **row, "new_sha256": sha(lf)})
                finally:
                    if temporary is not None and temporary.exists():
                        retained_temporary.append(str(temporary))
            after = check(*args)
            require(after["states"] == {"LF_CANONICAL": 27} and after["bindings"] == before["bindings"],
                    "Post-normalization verification failed")
            result = {**after, "changed": changed, "status": "SOURCE_LF_BATCH_COMPLETED_HYGIENE_STILL_FAIL"}
            temporary_completion = journal / "completion.partial"
            with temporary_completion.open("x", encoding="utf-8", newline="\n") as completion:
                json.dump(result, completion, indent=2, sort_keys=True)
                completion.write("\n")
                completion.flush()
                os.fsync(completion.fileno())
            os.replace(temporary_completion, journal / "completion.json")
            return result
        except BaseException as exc:
            record({"event": "FAILED", "changed": changed, "error": repr(exc),
                    "retained_temporary_files": retained_temporary,
                    "recovery": "Inspect INTENT/DONE/current bytes. Archive restores oldraw; no automatic batch rollback."})
            raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "check", "apply"))
    parser.add_argument("--root", type=Path, default=__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML"))
    parser.add_argument("--scope", type=Path, required=True)
    parser.add_argument("--policy", type=Path, required=True)
    parser.add_argument("--catalog", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--manifest-sha256")
    parser.add_argument("--journal", type=Path)
    args = parser.parse_args()
    positional = (args.root, args.scope, args.policy, args.catalog, args.archive)
    if args.action == "prepare":
        result = prepare(*positional)
        print(json.dumps({"status": result["status"], "paths": len(result["mapping"])}))
    else:
        require(args.manifest_sha256 is not None, "Externally reviewed manifest SHA required")
        if args.action == "apply":
            require(args.journal is not None, "--journal required")
            result = apply(*positional, args.journal, args.manifest_sha256)
        else:
            result = check(*positional, args.manifest_sha256)
        print(json.dumps(result, indent=2, sort_keys=True))
