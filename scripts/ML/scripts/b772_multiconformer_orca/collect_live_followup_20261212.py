"""Collect immutable terminal followup evidence through the protected HPC bridge.

These are numerical frequency screens, never scientific admission decisions.
"""
import argparse
import json
import re
import sys
import tempfile
from collections import Counter
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
sys.path.insert(0, str(ROOT / "scripts/b770_geometry_remediation"))
from collect_live_followup import (
    digest,
    hash_records,
    immutable_store,
    parse_frequencies,
    terminal_screen,
)
from slurm_array_states_20261212 import TERMINAL, array_states, base_state
from submit_live_followup_bridge import invoke

BASE = ROOT / "outputs/b772_multiconformer_orca"


def verify_helpers():
    for path, expected in (
        (ROOT / "scripts/b772_multiconformer_orca/collect_live_followup.py", "29aa695e3d5c103d719740d69e49698a9e3162bb268bc655774cc4dc24f4fc06"),
        (ROOT / "scripts/b770_geometry_remediation/collect_frequency.py", "23ca0d768a91676ac7aaa05880cb9e316e0b7277c74fd5d99ffc7fa71f64d3b7"),
        (ROOT / "scripts/b772_multiconformer_orca/submit_live_followup_bridge.py", "1be56934cf99216ef40d4f66fe92adf38c538077bdfca6109c604727ff60ce79"),
    ):
        if digest(path.read_bytes()) != expected:
            raise ValueError(f"Immutable helper hash mismatch: {path}")


def collect(inputs, receipt_path, output, bridge=invoke):
    verify_helpers()
    code_paths = [Path(__file__), Path(__file__).with_name("slurm_array_states_20261212.py"),
                  Path(__file__).with_name("collect_live_followup.py"),
                  ROOT / "scripts/b770_geometry_remediation/collect_frequency.py"]
    code_hashes = {str(p.resolve()): digest(p.read_bytes()) for p in code_paths}
    if (output / "report.json").exists():
        raise ValueError("Completed recovery is immutable; use a new snapshot directory")
    receipt_bytes = receipt_path.read_bytes()
    receipt = json.loads(receipt_bytes)
    manifest_bytes = (inputs / "manifest.json").read_bytes()
    if digest(manifest_bytes) != receipt["manifest_sha256"]:
        raise ValueError("Receipt and manifest hash differ")
    jobs = json.loads(manifest_bytes)["jobs"]
    names = [job["run"] for job in jobs]
    if (len(jobs) != receipt["count"] or not jobs or len(set(names)) != len(names)
            or any(not re.fullmatch(r"[A-Za-z0-9_-]+", name) for name in names)
            or receipt["array_index"] != {str(i): name for i, name in enumerate(names, 1)}):
        raise ValueError("Invalid receipt array mapping or run identifiers")
    job_id, remote = receipt["job_id"], receipt["remote_directory"]
    if (not re.fullmatch(r"[0-9]+", job_id)
            or not re.fullmatch(r"/project/pengqihang/[A-Za-z0-9_/-]+", remote)
            or ".." in remote.split("/")):
        raise ValueError("Unsafe receipt remote directory or job id")
    expected_inputs = {}
    for job in jobs:
        for name, field in (("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")):
            if digest((inputs / job["run"] / name).read_bytes()) != job[field]:
                raise ValueError("Local input hash mismatch")
            expected_inputs[f"{remote}/{job['run']}/{name}"] = job[field]
    remote_expected = {f"{remote}/manifest.json": receipt["manifest_sha256"], **expected_inputs}
    hash_text = bridge("run", "sha256sum " + " ".join(remote_expected))
    remote_hashes = hash_records(hash_text, remote_expected)
    if remote_hashes != remote_expected:
        raise ValueError("Remote input or manifest hash mismatch")

    checked_at = bridge("run", "date -Is").strip()
    accounting = bridge("run", f"sacct -nPX -j {job_id} -o JobID,State,ExitCode").strip()
    states = array_states(accounting, job_id, len(jobs))
    queue_error = None
    try:
        queue = bridge("run", f"squeue -h -j {job_id} -o '%i|%T|%R'")
    except RuntimeError as error:
        all_terminal = set(states) == {str(i) for i in range(1, len(jobs) + 1)} and all(
            base_state(state) in TERMINAL for state, _ in states.values())
        if str(error).strip() != "slurm_load_jobs error: Invalid job id specified" or not all_terminal:
            raise
        queue, queue_error = "", str(error)
    immutable_store(output / "receipt.json", receipt_bytes)
    immutable_store(output / "input_manifest.json", manifest_bytes)
    immutable_store(output / "remote_inputs.sha256", hash_text.encode("utf8"))
    immutable_store(output / "accounting.txt", accounting.encode("utf8"))
    immutable_store(output / "queue.txt", queue.encode("utf8"))
    if queue_error is not None:
        immutable_store(output / "queue_query_error.txt", queue_error.encode("utf8"))
    rows = []
    for index, job in enumerate(jobs, 1):
        state, exit_code = states[str(index)]
        row = {"array_index": index, "run": job["run"], "inchikey": job["inchikey"],
               "scheduler_state": state, "scheduler_base_state": base_state(state), "exit_code": exit_code,
               "status": "AWAITING_TERMINAL_JOB", "scientific_admission": "NOT_EVALUATED"}
        if base_state(state) in TERMINAL:
            folder = output / "raw" / job["run"]
            directory = remote + "/" + job["run"]
            listing = bridge("run", f"cd {directory} && ls -1")
            available = set(listing.splitlines())
            if not {"geom.xyz", "job.inp"}.issubset(available):
                raise ValueError("Terminal input disappeared after verification")
            filenames = [name for name in ("job.out", "job.hess", "geom.xyz", "job.inp", "job.xyz")
                         if name in available]
            text = bridge("run", "sha256sum " + " ".join(directory + "/" + name for name in filenames))
            remote_files = hash_records(text, [directory + "/" + name for name in filenames])
            hashes = {}
            for name in filenames:
                source = directory + "/" + name
                if name in {"geom.xyz", "job.inp"} and remote_files[source] != expected_inputs[source]:
                    raise ValueError("Terminal input hash changed")
                destination = folder / name
                if destination.exists():
                    payload = destination.read_bytes()
                    if digest(payload) != remote_files[source]:
                        raise ValueError("Existing immutable raw evidence differs from remote hash")
                else:
                    with tempfile.TemporaryDirectory(prefix="download-", dir=output) as staging:
                        partial = Path(staging) / name
                        bridge("get", source, str(partial))
                        payload = partial.read_bytes()
                    if digest(payload) != remote_files[source]:
                        raise ValueError("download bytes and remote hash differ")
                    immutable_store(destination, payload)
                hashes[name] = digest(payload)
            row.update(output_sha256=hashes,
                       remote_sha256={name: remote_files[directory + "/" + name] for name in filenames},
                       remote_inputs_match_manifest=True,
                       native_job_xyz_present="job.xyz" in hashes,
                       native_xyz_note="Only downloaded native job.xyz; none synthesized from geom.xyz")
            if "job.out" not in hashes:
                row["status"] = "MISSING_TERMINAL_OUTPUT"
            else:
                n_atoms = int((inputs / job["run"] / "geom.xyz").read_bytes().splitlines()[0])
                numerical = parse_frequencies((folder / "job.out").read_bytes().decode("utf8", errors="replace"), n_atoms)
                row.update(numerical)
                row["numerical_status"] = numerical["status"]
                row["status"] = (terminal_screen(numerical["status"], state, exit_code, True)
                                 if "job.hess" in hashes else "MISSING_TERMINAL_HESSIAN")
            row["missing_terminal_files"] = sorted({"job.out", "job.hess", "job.xyz"} - set(hashes))
            if base_state(state) == "CANCELLED":
                row["status"] = "CANCELLED_OPERATIONAL"
                row["operational_disposition"] = "CANCELLED_NOT_A_CHEMICAL_OUTCOME"
        rows.append(row)
    verify_helpers()
    if any(digest(Path(p).read_bytes()) != expected for p, expected in code_hashes.items()):
        raise ValueError("Collector source drift during recovery")
    report = {"schema": "b772.followup_numerical_recovery/20261212", "job_id": job_id,
              "collector_source_hashes": code_hashes,
              "checked_at": checked_at, "local_input_files_verified": len(expected_inputs),
              "remote_input_files_verified": len(expected_inputs), "remote_manifest_verified": True,
              "manifest_sha256": receipt["manifest_sha256"], "denominator": len(jobs),
              "runs": rows, "statuses": dict(Counter(row["status"] for row in rows)),
              "scope": "Numerical frequency screens only. Parent optimization, chemical identity, electronic state and Hessian binding remain unreviewed; no scientific admission."}
    immutable_store(output / "report.json", (json.dumps(report, indent=2, allow_nan=False) + "\n").encode("utf8"))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=BASE / "followup_20261206_retry1_inputs")
    parser.add_argument("--receipt", type=Path, default=BASE / "followup_20261206_retry1_submission.json")
    parser.add_argument("--output", type=Path, default=BASE / "followup_20261206_recovery_1243")
    args = parser.parse_args()
    result = collect(args.inputs, args.receipt, args.output)
    print(json.dumps({"checked_at": result["checked_at"], "statuses": result["statuses"],
                      "local_inputs_verified": result["local_input_files_verified"],
                      "remote_inputs_verified": result["remote_input_files_verified"],
                      "denominator": result["denominator"]}))


if __name__ == "__main__":
    main()
