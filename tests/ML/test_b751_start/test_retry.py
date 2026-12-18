import hashlib
import importlib.util
import json
import sys
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b751_transfer"))
from run_full_cohort_transfer import verify_frozen_text

BATCH = ROOT / "outputs/b750_completion/retry_batch_20261128"
BASE = ROOT / "outputs/b740_expansion/dft_expansion"


def test_retry_inputs_preserve_frozen_method_and_exact_identity():
    document = json.loads((BATCH / "manifest.json").read_bytes())
    frozen = BASE / "package_opt/manifest.json"
    verify_frozen_text(frozen, document["original_manifest_sha256"])
    jobs = document["jobs"]
    assert len(jobs) == len({r["inchikey"] for r in jobs}) == 29
    assert {r["array_index"] for r in jobs} == set(range(1, 30))
    for job in jobs:
        key = job["inchikey"]
        original = BASE / "package_opt/jobs" / key
        new = BATCH / "jobs" / key
        inp = (new / "job.inp").read_bytes()
        geo = (new / "geom.xyz").read_bytes()
        assert hashlib.sha256(inp).hexdigest() == job["input_sha256"]
        assert hashlib.sha256(geo).hexdigest() == job["geometry_sha256"]
        assert [line.split()[0] for line in geo.splitlines()[2:]] == [
            line.split()[0] for line in (original / "geom.xyz").read_bytes().splitlines()[2:]
        ]
        raw = verify_frozen_text(original / "job.inp", job["inp_sha256"])
        nl = b"\r\n" if b"\r\n" in raw else b"\n"
        if job["restart_source"] == "frozen_geom.xyz":
            assert inp == raw
            assert geo == verify_frozen_text(original / "geom.xyz", job["geom_sha256"])
        else:
            assert inp.replace(nl.join([b"%geom", b"  MaxIter 300", b"end", b"", b""]), b"") == raw


def test_closed_states_do_not_admit_batch_steps():
    spec = importlib.util.spec_from_file_location(
        "collector", ROOT / "scripts/b750_completion/collect_retry_batch_v2.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.account_states("100_1|TIMEOUT\n100_1.batch|CANCELLED\n100_2|RUNNING\n") == {
        "100_1": "TIMEOUT",
        "100_2": "RUNNING",
    }
