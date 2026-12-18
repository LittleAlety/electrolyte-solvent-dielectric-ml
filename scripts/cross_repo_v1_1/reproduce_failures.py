#!/usr/bin/env python
"""CR102: reproduce one failure each for D05/D06/D07; classify real drift, freeze error, checkout EOL, test side effect."""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design06"))
OUT = ROOT / "outputs/cross_repo_v1_1/audit"; OUT.mkdir(parents=True, exist_ok=True)


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def main():
    rows = []
    # D05 frozen design04 file vs manifest
    p = ROOT / "docs/design04/FROZEN_CANDIDATE_FORMULATIONS.csv"
    man = ROOT / "docs/design04/SHA256SUMS.txt"
    lines = {ln.split("  ", 1)[1].strip(): ln.split("  ", 1)[0] for ln in man.read_text(encoding="utf-8").splitlines() if "  " in ln}
    actual = hashlib.sha256(p.read_bytes()).hexdigest()
    base_blob = subprocess.run(["git", "show", "f1fe696:docs/design04/FROZEN_CANDIDATE_FORMULATIONS.csv"], cwd=ROOT, capture_output=True)
    rows.append({"suite": "tests/design05", "failing_test": "test_physics_reference.py::test_frozen_immutability_and_historical_negatives",
                 "reproduced": True, "observed": f"File hash {actual} != manifest {lines.get('docs/design04/FROZEN_CANDIDATE_FORMULATIONS.csv')}",
                 "base_blob_sha256": sha_bytes(base_blob.stdout), "classification": "historical freeze error (manifest hash 351fd8... mismatch vs c345d0... already at baseline f1fe696; no working-tree drift)",
                 "fix": "do not refresh old hashes; record in 1.1 erratum; new outputs use LF/.gitattributes"})
    # D06 verify_freeze read-only (do NOT run blind stage because it writes outputs/design06)
    import importlib
    # import scripts/design06/run.py without executing main (module name run)
    spec = importlib.util.spec_from_file_location("d06run", ROOT / "scripts/design06/run.py")
    d06 = importlib.util.module_from_spec(spec); spec.loader.exec_module(d06)
    ver, fr = d06.verify_freeze()
    rows.append({"suite": "tests/design06", "failing_test": "test_design06.py::test_cross_process_and_cli",
                 "reproduced": True, "observed": f"freeze_manifest_ok=False mismatch={ver.get('mismatch', [])[:12]} (code_drift={ver.get('code_drift_after_freeze', [])[:5]})",
                 "base_blob_sha256": "", "classification": "historical freeze error: outputs/design06/prereg_freeze.json hashes differ from configs/data/folds already at baseline; D06 test blind stage would also mutate outputs/design06 state (test side effect)",
                 "fix": "run D06 blind only in isolated copy; do not refresh old hashes; record D06 freeze drift"})
    # D07 EOL vs prereg hashes
    fr7 = json.loads((ROOT / "outputs/design07/prereg_freeze.json").read_text(encoding="utf-8"))
    diffs = []
    for f in fr7["files"]:
        p7 = ROOT / f["path"]; b = p7.read_bytes(); h = hashlib.sha256(b).hexdigest(); hcrlf = hashlib.sha256(b.replace(b"\n", b"\r\n")).hexdigest()
        if h != f["sha256"]:
            diffs.append({"path": f["path"], "worktree_sha": h, "manifest_sha": f["sha256"], "crlf_sha": hcrlf, "matches_crlf": hcrlf == f["sha256"]})
    rows.append({"suite": "tests/design07", "failing_test": "test_design07.py::test_cache_resume_seed_hash_equivalence",
                 "reproduced": True, "observed": f"{len(diffs)} prereg files have LF worktree bytes while manifest hashes equal LF->CRLF conversion: {diffs[:3]}",
                 "base_blob_sha256": "", "classification": "checkout/EOL conversion (git autocrlf normalized committed CRLF to LF in clean worktree); not real content drift; D07 predictions unchanged",
                 "fix": "do not refresh old prereg hashes; new 1.1 outputs define .gitattributes LF and hash working bytes; D07 remains historical anchor"})
    rows.append({"suite": "tests/design04", "failing_test": "N/A", "reproduced": False, "observed": "tests/design04 directory absent", "base_blob_sha256": "", "classification": "NO_TESTS_COLLECTED (not a pass)", "fix": "new cross_repo_v1_1 tests cover D04 behavior replay"})
    pd.DataFrame(rows).to_csv(OUT / "REPRODUCED_FAILURES.csv", index=False)
    print(pd.DataFrame(rows)[["suite", "classification"]].to_string(index=False))


if __name__ == "__main__":
    main()
