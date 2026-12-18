"""Recover the v7.6 test-source identity without executing historical code."""
import ast
import hashlib
import json
import subprocess
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
COMMIT = "daa9a312339ec533970d6ad55c33c7b58df59255"
NEW = {"test_explicit_optimization_protocols_are_recognized",
       "test_nonoptimization_keywords_do_not_satisfy_method_gate"}
OUT = ROOT / "outputs/b779_multiscale_evaluation/final/historical255_recovery_20261217_v1"


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True).stdout


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def main():
    if OUT.exists():
        raise ValueError("Immutable recovery already exists")
    verification_path = "outputs/b762_ionic_transfer/closure/verification.json"
    verification_raw = git("show", f"{COMMIT}:{verification_path}")
    verification = json.loads(verification_raw)
    assert verification["pytest_exit"] == 0 and "255 passed" in verification["pytest"]
    files = git("ls-tree", "-r", "--name-only", COMMIT, "--", *verification["tests"]).decode().splitlines()
    records, originals = [], {}
    for name in files:
        if not name.endswith(".py"):
            continue
        original = git("show", f"{COMMIT}:{name}")
        current = (ROOT / name).read_bytes()
        before, after = ast.parse(original.decode("utf-8-sig")), ast.parse(current.decode("utf-8-sig"))
        added = [node.name for node in after.body if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name in NEW]
        after.body = [node for node in after.body if not (isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name in NEW)]
        assert ast.dump(before, include_attributes=False) == ast.dump(after, include_attributes=False), name
        records.append({"path": name, "original_raw_sha256": digest(original),
                        "current_raw_sha256": digest(current), "all_original_module_semantics_AST_exact": True,
                        "normalized_bytes_exact": original.replace(b"\r\n", b"\n") == current.replace(b"\r\n", b"\n"),
                        "added_functions": added})
        originals[name] = original
    assert len(records) == 15 and sum(len(x["added_functions"]) for x in records) == 2
    node_path = ROOT / "outputs/b779_multiscale_evaluation/final/scientific_contract_inventory_20261214_v1/current_historical_scope_nodeids.json"
    nodes = json.loads(node_path.read_bytes())["nodeids"]
    assert len(nodes) == len(set(nodes)) == 261
    added_nodes = [node for node in nodes if any(f"::{name}[" in node for name in NEW)]
    retained = [node for node in nodes if node not in added_nodes]
    assert len(added_nodes) == 6 and len(retained) == 255
    assert {node.split("::")[0].replace("\\", "/") for node in retained} == set(originals)
    report = {"schema": "v77.historical255_recovery/20261217-v1",
              "status": "ORIGINAL_TEST_SOURCE_SEMANTICS_RECOVERED_WITH_EXPLICIT_NODE_MAPPING",
              "commit": COMMIT, "verification_raw_sha256": digest(verification_raw),
              "original_verification": verification, "entrypoints": verification["tests"],
              "module_count": 15, "module_records": records,
              "node_mapping_source": str(node_path.relative_to(ROOT)), "node_mapping_source_sha256": digest(node_path.read_bytes()),
              "historical_nodes_mapped": retained, "new_nodes_separate": added_nodes,
              "scope": "Direct historical source and AST comparison plus the independently reviewed current261 collection/execution. Original255 identities are reconstructed, not falsely described as a recovered original nodeid log. No historical test code executed by this recovery.",
              "source_availability_change": "Commit unavailable in earlier audit is now readable after externally observed repository advance; earlier limitation remains a dated historical fact.",
              "independent_review_of_this_recovery": False, "goal_complete": False}
    OUT.mkdir()
    for name, raw in originals.items():
        destination = OUT / "source_text" / (name + ".txt")
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(raw)
    (OUT / "original_verification.json").write_bytes(verification_raw)
    (OUT / "RECOVERY.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf8", newline="\n")
    print(json.dumps({"original_modules": 15, "mapped_original_nodes": 255, "new_nodes": 6, "AST_original_semantics_exact": True}))


if __name__ == "__main__":
    main()
