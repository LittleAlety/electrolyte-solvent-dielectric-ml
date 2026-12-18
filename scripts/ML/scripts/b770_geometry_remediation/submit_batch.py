"""Submit a checksum-locked v7.7 batch through the existing WHU-HPC account."""

import argparse
import hashlib
import json
import re
import shlex
from pathlib import Path

import paramiko

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b770_geometry_remediation"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=["optimization", "frequency"])
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--receipt", type=Path)
    parser.add_argument("--job-name")
    args = parser.parse_args()
    source = args.inputs or BASE / (args.kind + "_inputs")
    manifest = (source / "manifest.json").read_bytes()
    jobs = json.loads(manifest)["jobs"]
    digest = hashlib.sha256(manifest).hexdigest()
    if not jobs or len({j["run"] for j in jobs}) != len(jobs):
        raise ValueError("Empty or duplicated job manifest")
    payloads = {
        "manifest.json": manifest,
        "joblist": ("\n".join(j["run"] for j in jobs) + "\n").encode(),
    }
    for job in jobs:
        name = job["run"]
        if not re.fullmatch(r"[A-Za-z0-9_-]+_[123]", name):
            raise ValueError("Invalid run name")
        for file, field in [("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")]:
            data = (source / name / file).read_bytes()
            if hashlib.sha256(data).hexdigest() != job[field]:
                raise ValueError(f"Checksum mismatch {name}/{file}")
            payloads[f"{name}/{file}"] = data
    name = args.job_name or "b77_" + args.kind[:3]
    if not re.fullmatch(r"b77_[a-z0-9_]+", name):
        raise ValueError("Invalid scheduler job name")
    script = f"""#!/bin/bash
#SBATCH --job-name={name}
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=slurm-%A_%a.out
set -eo pipefail
module load openmpi/5.0
source "$HOME/project/soft/orca/env.sh"
name=$(sed -n "${{SLURM_ARRAY_TASK_ID}}p" "$SLURM_SUBMIT_DIR/joblist")
test -n "$name"
cd "$SLURM_SUBMIT_DIR/$name"
(set -o noclobber; "$ORCA_DIR/orca" job.inp > job.out 2>&1)
"""
    payloads["run.sbatch"] = script.encode()
    payloads["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {path}\n" for path, data in payloads.items()
    ).encode()
    remote = f"/project/pengqihang/b742/{name}_{digest[:12]}"
    array = f"1-{len(jobs)}%{2 if args.kind == 'optimization' else 1}"
    ssh_home = Path("C:/Users/Little Alety/.ssh")
    with paramiko.SSHClient() as client:
        client.load_host_keys(str(ssh_home / "known_hosts"))
        client.connect(
            "202.114.96.180",
            username="pengqihang",
            key_filename=str(ssh_home / "id_ed25519_whu"),
            timeout=15,
            auth_timeout=15,
            banner_timeout=15,
            look_for_keys=False,
            allow_agent=False,
        )

        def command(line):
            _, out, err = client.exec_command(line, timeout=30)
            result, error = out.read().decode().strip(), err.read().decode().strip()
            return out.channel.recv_exit_status(), result, error

        def must(line):
            status, result, error = command(line)
            if status:
                raise RuntimeError(f"{line}: {result} {error}")
            return result

        status, old_id, _ = command(f"cat {remote}/submitted.id")
        if status == 0:
            job_id, trial = old_id, "Existing recorded submission"
        else:
            queue = must("squeue -h -u pengqihang -o '%i|%j|%T'")
            if any(f"|{name}|" in line for line in queue.splitlines()):
                raise RuntimeError("An existing batch with this name requires reconciliation")
            must(
                f"mkdir -p {remote} && cd {remote} && test ! -d submit.lock && mkdir -p "
                + " ".join(shlex.quote(j["run"]) for j in jobs)
            )
            with client.open_sftp() as sftp:
                for path, data in payloads.items():
                    with sftp.open(f"{remote}/{path}", "wb") as stream:
                        stream.write(data)
            must(f"cd {remote} && sha256sum -c SHA256SUMS")
            must(
                'bash -lc \'module load openmpi/5.0 && source "$HOME/project/soft/orca/env.sh"'
                ' && test -x "$ORCA_DIR/orca"\''
            )
            status, result, error = command(
                f"cd {remote} && sbatch --test-only --array={array} run.sbatch"
            )
            if status:
                raise RuntimeError("Preflight failed " + result + " " + error)
            trial = result + " " + error
            job_id = must(
                f"cd {remote} && mkdir submit.lock && "
                f"sbatch --parsable --array={array} run.sbatch > submitted.id && cat submitted.id"
            )
        if not re.fullmatch(r"[0-9]+(?:;[a-zA-Z0-9_.-]+)?", job_id):
            raise RuntimeError("Unexpected scheduler receipt " + job_id)
        numeric = job_id.split(";")[0]
        receipt = {
            "kind": args.kind,
            "job_id": numeric,
            "scheduler_receipt": job_id,
            "remote_directory": remote,
            "checked_at": must("date -Is"),
            "manifest_sha256": digest,
            "count": len(jobs),
            "array": array,
            "partition": "hpxg",
            "tasks_per_job": 4,
            "walltime": "24:00:00",
            "preflight": trial,
            "queue": must(f"squeue -h -j {numeric} -o '%i|%j|%T|%R'"),
            "accounting": must(f"sacct -nPX -j {numeric} -o JobID,State,Elapsed,ExitCode"),
            "array_index": {str(i): job["run"] for i, job in enumerate(jobs, 1)},
        }
        (args.receipt or BASE / (args.kind + "_submission.json")).write_text(
            json.dumps(receipt, indent=2) + "\n", encoding="utf8"
        )
        print(json.dumps(receipt))


if __name__ == "__main__":
    main()
