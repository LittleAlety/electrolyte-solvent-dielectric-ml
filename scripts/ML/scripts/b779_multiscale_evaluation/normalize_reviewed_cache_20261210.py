"""Normalize reviewed historical parsed JSON caches, retaining archived old bytes.

Check is read-only. Apply uses per-file atomic replacement and a durable journal,
not a transaction across files. Interrupted runs retain intent/DONE records and
must be inspected or rerun with a new journal directory. No index writes occur.
"""
import argparse
import gzip
import json
import os
import sqlite3
import sys
import tempfile
from collections import Counter
from pathlib import Path, PurePosixPath

sys.path.insert(0, str(Path(__file__).resolve().parent))
from archive_cache_bytes_20261210 import CATALOG_SHA, COUNTS, git, index_blobs, require, sha

MANIFEST_SHA = "f3f592069741718fb88959fea76fbe5d1d9a22f503bf3e83badb5cc2e37f2353"


def _inspect(root, archive, catalog, manifest_sha, catalog_sha):
    manifest_raw = (archive / "manifest.json").read_bytes()
    require(sha(manifest_raw) == manifest_sha, "Reviewed archive manifest hash differs")
    manifest = json.loads(manifest_raw)
    require(manifest["status"] == "ARCHIVE_PREPARATION_ONLY_NOT_HYGIENE_REMEDIATION",
            "Unexpected archive status")
    require(sha(catalog.read_bytes()) == catalog_sha == manifest["catalog_sha256"],
            "Catalog hash differs")
    rows = manifest["mapping"]
    paths = [r["old_path"] for r in rows]
    require(len(set(paths)) == len(paths), "Duplicate cache path")
    counts = Counter()
    for path in paths:
        p = PurePosixPath(path)
        require(len(p.parts) == 4 and p.parts[:2] == ("data", "external")
                and p.parts[2] in COUNTS and p.suffix == ".json" and ".." not in p.parts,
                "Unexpected cache scope")
        counts[p.parts[2]] += 1
    require(counts == COUNTS, "Incomplete cache scope")
    with sqlite3.connect(catalog.resolve().as_uri() + "?mode=ro", uri=True) as db:
        pins = {p: (size, digest) for p, size, digest in
                db.execute("select path, bytes, sha256 from files")}
    snapshot, blobs, attrs = index_blobs(root, paths)
    require(sha(snapshot) == manifest["index_snapshot_sha256"], "Full index entries drift")
    index_path = Path(git(root, "rev-parse", "--git-path", "index").decode().strip())
    if not index_path.is_absolute():
        index_path = root / index_path
    index_sha = sha(index_path.read_bytes())
    attribute_path = root / ".gitattributes"
    attribute_sha = sha(attribute_path.read_bytes()) if attribute_path.exists() else None
    actual = {p.relative_to(archive).as_posix() for p in archive.rglob("*") if p.is_file()}
    require(actual == set(manifest["objects"]) | {"manifest.json"}, "Archive file set differs")
    restored = {}
    for name, digest in manifest["objects"].items():
        p = PurePosixPath(name)
        require(len(p.parts) == 2 and p.parts[0] == "objects" and p.name.endswith(".json.gz")
                and ".." not in p.parts, "Unsafe archive object path")
        raw = (archive / name).read_bytes()
        require(sha(raw) == digest, "Archive object hash differs")
        restored[name] = gzip.decompress(raw)
    require({r["object"] for r in rows} == set(restored), "Object mapping differs")
    mapping, targets = [], {}
    for row in rows:
        path, name = row["old_path"], row["object"]
        raw = restored[name]
        lf = raw.replace(b"\r\n", b"\n")
        require((len(raw), sha(raw), sha(lf)) == (row["bytes"], row["raw_sha256"], row["lf_sha256"])
                and sha(raw) == row["catalog_pin"], "Archived source mapping differs")
        require(pins.get(path) == (len(raw), sha(raw)), "Catalog source pin differs")
        require(row["object_sha256"] == manifest["objects"][name], "Object pin differs")
        blob = blobs[path]
        require(blob["raw"] == lf and blob["index_blob_oid"] == row["index_blob_oid"]
                and blob["index_raw_sha256"] == row["index_raw_sha256"], "Index blob differs")
        require(attrs[path] == row["git_attributes"], "Git attributes drift")
        require(json.loads(raw) == json.loads(lf), "JSON semantics differ")
        source = root / path
        require(source.resolve().is_relative_to(root.resolve()) and not source.is_symlink(),
                "Unsafe source path")
        require(source.is_file(), f"Missing source: {path}")
        current = source.read_bytes()
        state = "LF_CANONICAL" if current == lf else "OLD_RAW" if current == raw else "DRIFT"
        mapping.append({**row, "state": state, "current_sha256": sha(current),
                        "new_sha256": sha(lf)})
        targets[path] = (current, lf)
    return {"archive_integrity": "PASS", "manifest_sha256": manifest_sha,
            "catalog_sha256": catalog_sha, "index_entries_sha256": sha(snapshot),
            "index_file_sha256": index_sha, "attributes_file_sha256": attribute_sha,
            "states": dict(Counter(r["state"] for r in mapping)), "mapping": mapping}, targets


def check(root, archive, catalog, manifest_sha=MANIFEST_SHA, catalog_sha=CATALOG_SHA):
    """Verify archive independently of current raw/LF state; report any source drift."""
    return _inspect(*map(Path, (root, archive, catalog)), manifest_sha, catalog_sha)[0]


def apply(root, archive, catalog, journal, manifest_sha=MANIFEST_SHA, catalog_sha=CATALOG_SHA):
    root, archive, catalog, journal = map(Path, (root, archive, catalog, journal))
    require(not journal.exists(), "Journal destination already exists")
    before, targets = _inspect(root, archive, catalog, manifest_sha, catalog_sha)
    require(before["states"].get("DRIFT", 0) == 0, "Source drift; batch rejected before first write")
    journal.mkdir(parents=True, exist_ok=False)
    changed = 0
    with (journal / "journal.jsonl").open("x", encoding="utf-8", newline="\n") as stream:
        def record(data):
            stream.write(json.dumps(data, sort_keys=True) + "\n")
            stream.flush()
            os.fsync(stream.fileno())

        try:
            for row in before["mapping"]:
                source = root / row["old_path"]
                current, lf = targets[row["old_path"]]
                require(source.read_bytes() == current, "Source changed after preflight")
                require(row["state"] != "DRIFT", "Source drift")
                if row["state"] == "LF_CANONICAL":
                    record({"event": "ALREADY_LF", **row})
                    continue
                record({"event": "INTENT", **row})
                temporary = None
                try:
                    with tempfile.NamedTemporaryFile(mode="wb", dir=source.parent,
                                                     prefix=source.name + ".normalize-",
                                                     suffix=".tmp", delete=False) as temp:
                        temporary = Path(temp.name)
                        temp.write(lf)
                        temp.flush()
                        os.fsync(temp.fileno())
                    require(temporary.read_bytes() == lf, "Temporary bytes differ")
                    require(source.read_bytes() == current, "Source changed before replacement")
                    os.replace(temporary, source)
                    require(source.read_bytes() == lf, "Post-replacement source differs")
                    changed += 1
                    record({"event": "DONE", **row, "current_sha256": sha(lf)})
                finally:
                    if temporary is not None and temporary.exists():
                        temporary.unlink()
            after, _ = _inspect(root, archive, catalog, manifest_sha, catalog_sha)
            require(after["states"] == {"LF_CANONICAL": len(targets)}, "Incomplete LF migration")
            require(before["index_file_sha256"] == after["index_file_sha256"]
                    and before["attributes_file_sha256"] == after["attributes_file_sha256"],
                    "Index or attributes bytes changed")
            result = {**after, "changed": changed, "status": "CACHE_LF_BATCH_COMPLETED_HYGIENE_STILL_FAIL"}
            completion_temp = journal / "completion.partial"
            with completion_temp.open("x", encoding="utf-8", newline="\n") as completion:
                json.dump(result, completion, indent=2, sort_keys=True)
                completion.write("\n")
                completion.flush()
                os.fsync(completion.fileno())
            os.replace(completion_temp, journal / "completion.json")
            return result
        except BaseException as exc:
            record({"event": "FAILED", "changed": changed, "error": repr(exc),
                    "recovery": "Archive retains old bytes; inspect INTENT/DONE and current states; no cross-file rollback"})
            raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML"))
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--catalog", type=Path, required=True)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--check", action="store_true")
    action.add_argument("--apply", action="store_true")
    parser.add_argument("--journal", type=Path)
    args = parser.parse_args()
    if args.apply:
        if args.journal is None:
            parser.error("--journal is required for --apply")
        result = apply(args.root, args.archive, args.catalog, args.journal)
    else:
        result = check(args.root, args.archive, args.catalog)
    print(json.dumps(result, indent=2, sort_keys=True))
