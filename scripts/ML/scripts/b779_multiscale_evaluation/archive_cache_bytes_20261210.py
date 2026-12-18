"""Prepare a byte-preserving archive of historical parsed PubChem JSON caches.

This does not migrate working files, change Git attributes, or resolve hygiene.
All preflight checks precede directory creation; manifest.json is written last.
A failed write can leave a partial directory, which is never reusable as output.
"""
import argparse
import gzip
import hashlib
import json
import sqlite3
import subprocess
from collections import Counter
from pathlib import Path, PurePosixPath

COUNTS = {"pubchem_mp_b100": 236, "pubchem_smiles_b100": 257}
CATALOG_SHA = "3c189c3690fc406bb0f54012888cafec66c596aff3156f7751973d03ccdf9d35"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def git(root, *args, payload=None):
    return subprocess.run(["git", "-C", str(root), *args], input=payload,
                          check=True, capture_output=True).stdout


def index_blobs(root, paths):
    snapshot = git(root, "ls-files", "--stage", "-z")
    entries = {}
    for line in snapshot.split(b"\0"):
        if line:
            meta, path = line.split(b"\t", 1)
            mode, oid, stage = meta.decode().split()
            entries.setdefault(path.decode("utf-8"), []).append((mode, oid, stage))
    oids = []
    for path in paths:
        row = entries.get(path, [])
        require(len(row) == 1 and row[0][2] == "0" and row[0][0] == "100644",
                f"Missing, conflicted or unexpected index entry: {path}")
        oids.append(row[0][1])
    batch = git(root, "cat-file", "--batch", payload=("\n".join(oids) + "\n").encode())
    blobs, offset = {}, 0
    for path, oid in zip(paths, oids):
        end = batch.index(b"\n", offset)
        header_oid, kind, size = batch[offset:end].decode().split()
        require(header_oid == oid and kind == "blob", "Unexpected index object")
        offset = end + 1
        raw = batch[offset:offset + int(size)]
        offset += int(size) + 1
        blobs[path] = {"index_blob_oid": oid, "index_raw_sha256": sha(raw), "raw": raw}
    require(offset == len(batch), "Unexpected cat-file trailing bytes")
    attr = git(root, "check-attr", "-z", "--stdin", "text", "eol",
               payload=b"\0".join(p.encode() for p in paths) + b"\0").split(b"\0")
    attrs = {p: {} for p in paths}
    for i in range(0, len(attr) - 1, 3):
        p, key, value = (v.decode() for v in attr[i:i + 3])
        attrs[p][key] = value
    return snapshot, blobs, attrs


def preflight(root, census, catalog, catalog_sha):
    census_raw, catalog_raw = census.read_bytes(), catalog.read_bytes()
    require(sha(catalog_raw) == catalog_sha, "Catalog hash mismatch")
    rows = []
    for row in json.loads(census_raw)["offenders"]:
        p = PurePosixPath(row["path"])
        if len(p.parts) >= 3 and p.parts[:2] == ("data", "external") and p.parts[2] in COUNTS:
            require(len(p.parts) == 4 and p.suffix == ".json" and ".." not in p.parts,
                    "Invalid cache scope")
            rows.append(row)
    paths = [r["path"] for r in rows]
    require(len(set(paths)) == len(paths), "Duplicate census paths")
    require(Counter(PurePosixPath(p).parts[2] for p in paths) == COUNTS, "Wrong cache scope")
    with sqlite3.connect(catalog.resolve().as_uri() + "?mode=ro", uri=True) as db:
        catalog_rows = {p: (size, digest) for p, size, digest in
                        db.execute("select path, bytes, sha256 from files")}
    snapshot, blobs, attrs = index_blobs(root, paths)
    objects, mapping = {}, []
    for row in sorted(rows, key=lambda r: r["path"]):
        p = root / row["path"]
        require(p.resolve().is_relative_to(root.resolve()) and not p.is_symlink(), "Unsafe source")
        raw = p.read_bytes()
        digest, lf = sha(raw), sha(raw.replace(b"\r\n", b"\n"))
        require((len(raw), digest, lf) == (row["bytes"], row["raw_sha256"], row["lf_sha256"]),
                f"Source drift: {p}")
        require(catalog_rows.get(row["path"]) == (len(raw), digest), "Catalog source pin differs")
        blob = blobs[row["path"]]
        require(blob["raw"] == raw.replace(b"\r\n", b"\n"), "Index LF bytes differ")
        require(json.loads(raw) == json.loads(blob["raw"]), "JSON semantics differ")
        name = f"objects/{digest}.json.gz"
        objects[name] = gzip.compress(raw, compresslevel=9, mtime=0)
        mapping.append({"old_path": row["path"], "bytes": len(raw), "raw_sha256": digest,
                        "lf_sha256": lf, "catalog_pin": digest,
                        "index_blob_oid": blob["index_blob_oid"],
                        "index_raw_sha256": blob["index_raw_sha256"],
                        "git_attributes": attrs[row["path"]],
                        "worktree_vs_index": "CRLF_WORKTREE_LF_INDEX" if digest != lf else "IDENTICAL",
                        "object": name, "object_sha256": sha(objects[name])})
    return {"census_sha256": sha(census_raw), "catalog_sha256": catalog_sha,
            "index_snapshot_sha256": sha(snapshot), "mapping": mapping}, objects


def verify(root, census, catalog, output, catalog_sha=CATALOG_SHA):
    root, census, catalog, output = map(Path, (root, census, catalog, output))
    manifest = json.loads((output / "manifest.json").read_bytes())
    require(manifest["status"] == "ARCHIVE_PREPARATION_ONLY_NOT_HYGIENE_REMEDIATION",
            "Archive must not claim hygiene remediation")
    fresh, expected_objects = preflight(root, census, catalog, catalog_sha)
    require(all(manifest[k] == value for k, value in fresh.items()), "Archive provenance drift")
    require(manifest["objects"] == {p: sha(raw) for p, raw in expected_objects.items()},
            "Object manifest differs")
    actual = {p.relative_to(output).as_posix() for p in output.rglob("*") if p.is_file()}
    require(actual == set(expected_objects) | {"manifest.json"}, "Unmanifested archive files")
    for name, expected in expected_objects.items():
        raw = (output / name).read_bytes()
        require(raw == expected, "Archive object tampering")
        digest = Path(name).name.split(".")[0]
        require(sha(gzip.decompress(raw)) == digest, "Archive restoration hash differs")
    return manifest


def build(root, census, catalog, output, catalog_sha=CATALOG_SHA):
    root, census, catalog, output = map(Path, (root, census, catalog, output))
    require(not output.exists(), "Output already exists")
    before, objects = preflight(root, census, catalog, catalog_sha)
    output.mkdir(parents=True, exist_ok=False)
    (output / "objects").mkdir()
    for name, raw in objects.items():
        with (output / name).open("xb") as stream:
            stream.write(raw)
        require((output / name).read_bytes() == raw, "Archive write mismatch")
        original = root / next(r["old_path"] for r in before["mapping"] if r["object"] == name)
        require(gzip.decompress(raw) == original.read_bytes(), "Roundtrip bytes differ")
    after, _ = preflight(root, census, catalog, catalog_sha)
    require(before == after, "Source or index changed during archive")
    result = {"status": "ARCHIVE_PREPARATION_ONLY_NOT_HYGIENE_REMEDIATION",
              "description": "Historical parsed JSON cache bytes; source files and index retained",
              **before, "objects": {p: sha(raw) for p, raw in sorted(objects.items())}}
    with (output / "manifest.json").open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2, sort_keys=True)
        stream.write("\n")
    return verify(root, census, catalog, output, catalog_sha)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML"))
    parser.add_argument("--census", type=Path, required=True)
    parser.add_argument("--catalog", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = (verify if args.verify else build)(args.root, args.census, args.catalog, args.output)
    print(json.dumps({"status": result["status"], "paths": len(result["mapping"]),
                      "objects": len(result["objects"])}))
