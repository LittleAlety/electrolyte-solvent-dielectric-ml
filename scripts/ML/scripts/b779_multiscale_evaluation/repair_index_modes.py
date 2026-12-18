"""Prepare/review mode-only index repairs; apply preserves every staged blob."""
import argparse
import hashlib
import json
import os
import subprocess
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
LINT_ROOTS = {"scripts", "src", "tests", "notebooks", "probes"}


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def git(root, *args, index=None, data=None):
    env = dict(os.environ)
    if index is not None:
        env["GIT_INDEX_FILE"] = str(index)
    return subprocess.check_output(["git", "-C", str(root), *args], env=env, input=data)


def entries(root, index=None):
    result = {}
    for row in git(root, "ls-files", "-s", "-z", index=index).split(b"\0"):
        if not row:
            continue
        meta, name = row.split(b"\t", 1)
        mode, oid, stage = meta.decode("ascii").split()
        if stage != "0":
            raise ValueError("Unmerged index is not supported")
        path = name.decode("utf8")
        if path in result:
            raise ValueError("Duplicate index path")
        result[path] = [mode, oid, stage]
    return result


def index_path(root):
    name = Path(git(root, "rev-parse", "--git-path", "index").decode("utf8").strip())
    return (name if name.is_absolute() else root / name).resolve()


def worktree_digest(root, targets):
    hasher = hashlib.sha256()
    for path in sorted(targets):
        hasher.update(path.encode("utf8") + b"\0")
        hasher.update(hashlib.sha256((root / path).read_bytes()).digest())
    return hasher.hexdigest()


def validate_candidate(before, after, targets):
    expected = {p: list(value) for p, value in before.items()}
    for path in targets:
        expected[path][0] = "100755"
    if after != expected:
        raise ValueError("Candidate changes more than the selected index modes")


def prepare(root, output, expected_count):
    root, output = Path(root).resolve(), Path(output).resolve()
    if os.environ.get("GIT_INDEX_FILE"):
        raise ValueError("Refusing an inherited custom index")
    if output.exists():
        raise ValueError("Plan directory already exists; plans are immutable")
    head = git(root, "rev-parse", "HEAD").decode("ascii").strip()
    actual = index_path(root)
    baseline = actual.read_bytes()
    before = entries(root)
    grep = subprocess.run(["git", "-C", str(root), "grep", "--cached", "-l", "-z", "-e", "^#!",
                           "--", "*.py", "*.pyi", "*.ipynb"], capture_output=True, check=False)
    if grep.returncode not in (0, 1):
        raise ValueError("Cannot inspect cached shebangs")
    possible = [name.decode("utf8") for name in grep.stdout.split(b"\0") if name]
    targets = []
    for path in sorted(possible):
        if Path(path).parts[0] not in LINT_ROOTS or before[path][0] != "100644":
            continue
        if git(root, "cat-file", "blob", before[path][1]).startswith(b"#!"):
            targets.append(path)
    if len(targets) != expected_count or expected_count < 1:
        raise ValueError(f"Unexpected target count: {len(targets)} != {expected_count}")
    tree = {}
    for row in git(root, "ls-tree", "-r", "-z", "HEAD").split(b"\0"):
        if row:
            meta, path = row.split(b"\t", 1)
            mode, kind, oid = meta.decode("ascii").split()
            tree[path.decode("utf8")] = [mode, oid, "0"] if kind == "blob" else None
    if any(before[p] != tree.get(p) for p in targets):
        raise ValueError("Selected index content/mode differs from HEAD; preserve staged changes")
    flags = git(root, "ls-files", "-v", "-z").split(b"\0")
    by_flag = {row[2:].decode("utf8"): row[:1] for row in flags if row}
    if any(by_flag[p] != b"H" for p in targets):
        raise ValueError("Refusing special index flags on selected paths")
    output.mkdir(parents=True)
    (output / "before.index").write_bytes(baseline)
    candidate = output / "candidate.index"
    candidate.write_bytes(baseline)
    records = b"".join(f"100755 {before[p][1]}\t{p}\0".encode() for p in targets)
    git(root, "update-index", "-z", "--index-info", index=candidate, data=records)
    validate_candidate(before, entries(root, candidate), targets)
    if actual.read_bytes() != baseline:
        raise ValueError("Actual index changed while planning")
    plan = {"root": str(root), "head": head, "index_path": str(actual),
            "before_index_sha256": digest(baseline), "candidate_index": str(candidate),
            "candidate_sha256": digest(candidate.read_bytes()), "before_entries": before,
            "targets": targets, "count": len(targets),
            "worktree_digest": worktree_digest(root, targets), "status": "PREPARED_NOT_APPLIED"}
    (output / "plan.json").write_text(json.dumps(plan, indent=2) + "\n", encoding="utf8", newline="\n")
    return plan


def apply(root, output):
    root, output = Path(root).resolve(), Path(output).resolve()
    plan = json.loads((output / "plan.json").read_bytes())
    actual, candidate = index_path(root), Path(plan["candidate_index"])
    if str(root) != plan["root"] or str(actual) != plan["index_path"]:
        raise ValueError("Plan belongs to a different repository/index")
    payload = candidate.read_bytes()
    if digest(payload) != plan["candidate_sha256"]:
        raise ValueError("Candidate index changed")
    validate_candidate(plan["before_entries"], entries(root, candidate), plan["targets"])
    lock = Path(str(actual) + ".lock")
    owned = False
    try:
        with lock.open("xb") as handle:
            owned = True
            if digest(actual.read_bytes()) != plan["before_index_sha256"]:
                raise ValueError("Actual index changed after plan")
            if git(root, "rev-parse", "HEAD").decode("ascii").strip() != plan["head"]:
                raise ValueError("HEAD changed after plan")
            if worktree_digest(root, plan["targets"]) != plan["worktree_digest"]:
                raise ValueError("Selected working files changed after plan")
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(lock, actual)
        owned = False
    finally:
        if owned:
            lock.unlink()
    validate_candidate(plan["before_entries"], entries(root), plan["targets"])
    if worktree_digest(root, plan["targets"]) != plan["worktree_digest"]:
        raise ValueError("Working files changed during apply; no automatic rollback over user changes")
    result = {"status": "APPLIED_MODE_ONLY", "count": plan["count"],
              "index_sha256": digest(actual.read_bytes()), "all_blob_oids_unchanged": True,
              "all_worktree_bytes_unchanged": True, "backup": str(output / "before.index")}
    (output / "applied.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8", newline="\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--expected-count", type=int, default=168)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    result = apply(args.root, args.output) if args.apply else prepare(args.root, args.output, args.expected_count)
    print(json.dumps({k: result[k] for k in ("status", "count")}))


if __name__ == "__main__":
    main()
