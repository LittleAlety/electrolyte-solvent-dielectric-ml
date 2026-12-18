"""Recover closed attempts and qualify them using the frozen v7.5 gate."""

import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path

from paramiko import SSHClient

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b740_expansion/dft_expansion"
BATCH = ROOT / "outputs/b750_completion/retry_batch_20261128"
TERMINAL = {
    "COMPLETED",
    "FAILED",
    "TIMEOUT",
    "CANCELLED",
    "OUT_OF_MEMORY",
    "NODE_FAIL",
    "PREEMPTED",
    "BOOT_FAIL",
    "DEADLINE",
    "REVOKED",
}


def account_states(lines):
    states = {}
    for line in lines.splitlines():
        identity, _, state = line.partition("|")
        if "_" in identity and "." not in identity:
            states[identity] = state.split()[0].rstrip("+")
    return states


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, data):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(data, indent=2), encoding="utf8")
    os.replace(temp, path)


def collect(client, batch=BATCH):
    manifest = read_json(batch / "manifest.json")
    receipt = read_json(batch / "submission_record.json")
    jobs = {job["array_index"]: job for job in manifest["jobs"]}
    attempts = {}
    for wave in receipt["jobs"]:
        first, last = map(int, wave["array"].split("%")[0].split("-"))
        for index in range(first, last + 1):
            attempts[index] = wave["job_id"]
    ids = ",".join(sorted(set(attempts.values())))
    _, stdout, stderr = client.exec_command(
        f"sacct -X -P -n -j {ids} -o JobID%60,State%32", timeout=30
    )
    raw = stdout.read().decode()
    err = stderr.read().decode()
    if stdout.channel.recv_exit_status():
        raise RuntimeError(err)
    states = account_states(raw)
    spec = importlib.util.spec_from_file_location(
        "v75_gate", ROOT / "scripts/b740_expansion/validate_new_orca_results.py"
    )
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    parser = gate.load_parser()
    latest = {}
    certificates = []
    with client.open_sftp() as ftp:
        for index, job in jobs.items():
            ik = job["inchikey"]
            job_id = attempts.get(index)
            state = states.get(f"{job_id}_{index}", "UNKNOWN") if job_id else "DEFERRED"
            row = {"inchikey": ik, "array_index": index, "slurm_state": state, "files": {}}
            if state in TERMINAL:
                folder = batch / "results" / ik
                folder.mkdir(parents=True, exist_ok=True)
                for name in ("job.out", "job.xyz", "job_trj.xyz"):
                    destination = folder / name
                    try:
                        with ftp.open(f"{manifest['remote_dir']}/jobs/{ik}/{name}", "rb") as f:
                            data = f.read()
                    except FileNotFoundError:
                        continue
                    if destination.exists() and destination.read_bytes() != data:
                        raise ValueError(f"Closed attempt changed: {destination}")
                    if not destination.exists():
                        temp = destination.with_suffix(".partial")
                        temp.write_bytes(data)
                        os.replace(temp, destination)
                    row["files"][name] = hashlib.sha256(data).hexdigest()
                output = folder / "job.out"
                if output.exists():
                    text = output.read_text(encoding="utf8", errors="replace")
                    row.update(gate.parse_validated(text, parser(text)))
                    row["output_sha256"] = row["files"]["job.out"]
                else:
                    row.update(status="REJECTED", reason="NO_OUTPUT")
                if row["status"] == "REJECTED":
                    certificates.append(row)
            latest[ik] = row
    with (BASE / "results_opt/validation/validation_ledger.csv").open(encoding="utf8") as f:
        baseline = list(csv.DictReader(f))
    assert len(baseline) == len({r["inchikey"] for r in baseline}) == 67
    assert not any(r["status"] == "ACCEPTED" and r["inchikey"] in latest for r in baseline)
    for row in baseline:
        attempt = latest.get(row["inchikey"])
        if attempt and attempt.get("status") == "ACCEPTED":
            row.update({key: value for key, value in attempt.items() if key in row})
            row["source_output"] = str(
                (batch / "results" / row["inchikey"] / "job.out").relative_to(ROOT)
            )
    with (batch / "validation_ledger.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(baseline[0]))
        writer.writeheader()
        writer.writerows(baseline)
    summary = {
        "expected": 67,
        "accepted": sum(r["status"] == "ACCEPTED" for r in baseline),
        "attempts_expected": 29,
        "attempts_submitted": len(attempts),
        "attempts_accepted": sum(r.get("status") == "ACCEPTED" for r in latest.values()),
        "attempts": list(latest.values()),
    }
    write_json(batch / "failure_certificates.json", certificates)
    write_json(batch / "retry_summary.json", summary)
    return summary


if __name__ == "__main__":
    import argparse

    args = argparse.ArgumentParser()
    args.add_argument("--key", required=True)
    args.add_argument("--known-hosts", required=True)
    config = args.parse_args()
    with SSHClient() as client:
        client.load_host_keys(config.known_hosts)
        client.connect("202.114.96.180", username="pengqihang", key_filename=config.key, timeout=15)
        print(json.dumps(collect(client)))
