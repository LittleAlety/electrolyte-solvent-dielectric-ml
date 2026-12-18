"""Submit the staged followup only through the protected WHU-HPC bridge."""

import argparse
import hashlib
import json
import re
import shutil
import subprocess
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b772_multiconformer_orca"
INPUTS = BASE / "followup_20261206_inputs"
RECEIPT = BASE / "followup_20261206_submission.json"
BRIDGE = Path("E:/软件/超算连接/hpc/hpc.ps1")


def invoke(*args):
    result = subprocess.run(
        [shutil.which("pwsh"), "-NoProfile", "-File", str(BRIDGE), *args],
        cwd=BRIDGE.parent.parent, capture_output=True, encoding="utf8", errors="replace",
        timeout=120, check=False)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    return result.stdout + result.stderr


def digest(data):
    return hashlib.sha256(data).hexdigest()


def validate_joblist(payload, jobs):
    expected = ("\n".join(j["run"] for j in jobs) + "\n").encode("ascii")
    if payload != expected:
        raise ValueError("Joblist must be exactly the manifest run order with LF newlines")


def validate_count(jobs, expected_count=12):
    if (not 1 <= expected_count <= 12 or len(jobs) != expected_count
            or len({job["run"] for job in jobs}) != expected_count):
        raise ValueError("Manifest count must exactly equal expected-count (1..12), with unique runs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=INPUTS)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--job-name", default="b77_followup_1206")
    parser.add_argument("--expected-count", type=int, choices=range(1, 13), default=12)
    parser.add_argument("--dry-run", action="store_true", help="Validate via bridge without uploads or submission")
    args = parser.parse_args()
    inputs, receipt_path = args.inputs.resolve(), args.receipt.resolve()
    if receipt_path.exists():
        print(receipt_path.read_text())
        return
    manifest = (inputs / "manifest.json").read_bytes()
    jobs = json.loads(manifest)["jobs"]
    validate_count(jobs, args.expected_count)
    for job in jobs:
        if not re.fullmatch(r"[A-Za-z0-9_-]+", job["run"]):
            raise ValueError("Unsafe run identifier")
        for file, field in [("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")]:
            if digest((inputs / job["run"] / file).read_bytes()) != job[field]:
                raise ValueError("Staged input checksum mismatch")
    joblist = (inputs / "joblist").read_bytes()
    validate_joblist(joblist, jobs)
    checksum = digest(manifest)
    remote = f"/project/pengqihang/b742/b77_followup_{checksum[:12]}"
    name = args.job_name
    if not re.fullmatch(r"b77_[a-z0-9_]+", name):
        raise ValueError("Unsafe job name")
    array = f"1-{len(jobs)}%2"
    script = f'''#!/bin/bash
#SBATCH --job-name={name}
#SBATCH --partition=hpxg
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --array={array}
#SBATCH --no-requeue
#SBATCH --output={remote}/slurm-%A_%a.out
set -euo pipefail
module load openmpi/5.0
source "$HOME/project/soft/orca/env.sh"
cd "{remote}"
sha256sum -c SHA256SUMS
name=$(sed -n "${{SLURM_ARRAY_TASK_ID}}p" joblist)
test -n "$name"
cd "$name"
(set -o noclobber; "$ORCA_DIR/orca" job.inp > job.out 2>&1)
'''
    script_path = inputs / "run.sbatch"
    script_path.write_bytes(script.encode())
    files = [inputs / "manifest.json", inputs / "joblist", script_path]
    files += [inputs / job["run"] / filename for job in jobs for filename in ("geom.xyz", "job.inp")]
    checksums = "".join(f"{digest(path.read_bytes())}  {path.relative_to(inputs).as_posix()}\n"
                        for path in files)
    (inputs / "SHA256SUMS").write_bytes(checksums.encode())
    dry = invoke("submit", str(script_path), "--cores", "4", "--time", "24:00:00",
                 "--workdir", remote, "--dry-run")
    (inputs / "bridge_dry_run.txt").write_text(dry, encoding="utf8")
    if args.dry_run:
        print(dry)
        return
    queue = invoke("run", "squeue -h -u pengqihang -o '%i|%j|%T'")
    if f"|{name}|" in queue:
        raise RuntimeError("Existing matching job requires receipt reconciliation")
    # An exclusive directory prevents duplicate submissions after an interrupted attempt.
    invoke("run", "mkdir -p " + remote + " " + " ".join(remote + "/" + j["run"] for j in jobs))
    invoke("run", "mkdir " + remote + "/submit.lock")
    for path in files + [inputs / "SHA256SUMS"]:
        invoke("put", str(path), remote + "/" + path.relative_to(inputs).as_posix())
    verified = invoke("run", f"cd {remote} && sha256sum -c SHA256SUMS")
    (inputs / "remote_checksum_verification.txt").write_text(verified, encoding="utf8")
    trial = invoke("run", f"cd {remote} && sbatch --test-only run.sbatch")
    (inputs / "scheduler_preflight.txt").write_text(trial, encoding="utf8")
    print("All input hashes verified; submitting policy-validated array", flush=True)
    output = invoke("submit", str(script_path), "--cores", "4", "--time", "24:00:00",
                    "--workdir", remote)
    (inputs / "bridge_submission.txt").write_text(output, encoding="utf8")
    match = re.search(r"JobID\s*=\s*(\d+)", output)
    if not match:
        raise RuntimeError("Submission may have happened; reconcile bridge output before retry")
    job_id = match[1]
    receipt = {"kind": "mixed_frequency_and_optimization", "job_id": job_id,
               "remote_directory": remote, "manifest_sha256": checksum, "count": len(jobs),
               "array": array, "tasks_per_job": 4, "walltime": "24:00:00",
               "array_index": {str(i): j["run"] for i, j in enumerate(jobs, 1)},
               "transport": "protected WHU-HPC bridge", "preflight": trial}
    # Save the scheduler receipt immediately, before any subsequent network operation.
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf8")
    invoke("run", f"echo {job_id} > {remote}/submitted.id")
    receipt["checked_at"] = invoke("run", "date -Is").strip()
    receipt["queue"] = invoke("run", f"squeue -h -j {job_id} -o '%i|%T|%R'")
    receipt["accounting"] = invoke("run", f"sacct -nPX -j {job_id} -o JobID,State,ExitCode")
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf8")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
