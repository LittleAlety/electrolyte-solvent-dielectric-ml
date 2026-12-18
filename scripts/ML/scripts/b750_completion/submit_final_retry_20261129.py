import argparse
import hashlib
import json
import math
import shlex
from datetime import UTC, datetime
from pathlib import Path

import paramiko

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
PREVIOUS = ROOT / "outputs/b750_completion/retry_batch_20261128"
BATCH = ROOT / "outputs/b750_completion/retry_final_20261129"
REMOTE = "/project/pengqihang/b742/retry_final_20261129"
SETTINGS = {
    8: (4661760, 4, 12, "  coordsys cartesian\n  Trust -0.10\n"),
    12: (4661760, 2, 12, ""),
    21: (4665634, 4, 24, "  coordsys cartesian\n  Trust -0.10\n"),
}


def xyz_atoms(text):
    lines = text.splitlines()
    size = int(lines[0])
    if len(lines) != size + 2:
        raise ValueError("Incomplete XYZ")
    atoms = []
    for line in lines[2:]:
        symbol, *xyz = line.split()
        if len(xyz) != 3 or not all(math.isfinite(float(v)) for v in xyz):
            raise ValueError("Invalid XYZ coordinates")
        atoms.append(symbol)
    return atoms


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare():
    baseline = json.loads((PREVIOUS / "manifest.json").read_bytes())
    snapshot = json.loads((PREVIOUS / "acceptance_snapshot_20261129.json").read_bytes())
    assert snapshot["accepted_total"] == 64
    rejected = {r["index"]: r for r in snapshot["attempts"] if r["status"] != "ACCEPTED"}
    assert set(rejected) == set(SETTINGS)
    jobs = []
    for entry in baseline["jobs"]:
        index = entry["array_index"]
        if index not in SETTINGS:
            continue
        parent, cores, hours, geom = SETTINGS[index]
        key = entry["inchikey"]
        folder = PREVIOUS / "results" / key
        old_input = PREVIOUS / "jobs" / key / "job.inp"
        old_geo = PREVIOUS / "jobs" / key / "geom.xyz"
        assert digest(folder / "job.out") == rejected[index]["sha256"]
        geo = (folder / "job.xyz").read_text(encoding="utf8")
        assert xyz_atoms(geo) == xyz_atoms(old_geo.read_text(encoding="utf8"))
        assert len(xyz_atoms(geo)) == entry["n_atoms"]
        inp = old_input.read_text(encoding="utf8")
        assert inp.count("nprocs 4") == 1 and inp.count("%geom\n  MaxIter 300\n") == 1
        inp = inp.replace("nprocs 4", f"nprocs {cores}").replace(
            "%geom\n  MaxIter 300\n", "%geom\n  MaxIter 300\n" + geom
        )
        dest = BATCH / "jobs" / key
        dest.mkdir(parents=True, exist_ok=True)
        (dest / "job.inp").write_bytes(inp.encode())
        (dest / "geom.xyz").write_bytes(geo.encode())
        script = (
            "\n".join(
                [
                    "#!/bin/bash",
                    f"#SBATCH --job-name=b750_final_{index}",
                    "#SBATCH -p hpxg",
                    "#SBATCH -N 1",
                    f"#SBATCH --ntasks={cores}",
                    "#SBATCH --cpus-per-task=1",
                    f"#SBATCH --time={hours}:00:00",
                    "#SBATCH --output=slurm-%j.out",
                    *(["#SBATCH --exclude=n0373"] if index == 12 else []),
                    "set -eo pipefail",
                    "module load openmpi/5.0",
                    'source "$HOME/project/soft/orca/env.sh"',
                    'cd "$SLURM_SUBMIT_DIR"',
                    '(set -o noclobber; "$ORCA_DIR/orca" job.inp > job.out 2>&1)',
                ]
            )
            + "\n"
        )
        (dest / "run.sbatch").write_bytes(script.encode())
        jobs.append(
            {
                "index": index,
                "inchikey": key,
                "name": entry["name"],
                "parent_job": f"{parent}_{index}",
                "previous_output_sha256": digest(folder / "job.out"),
                "source_geometry_sha256": digest(folder / "job.xyz"),
                "input_sha256": digest(dest / "job.inp"),
                "geometry_sha256": digest(dest / "geom.xyz"),
                "cores": cores,
                "wall_hours": hours,
                "geometry_settings": geom.strip(),
                "remote_dir": f"{REMOTE}/{key}",
            }
        )
    assert len(jobs) == 3
    (BATCH / "manifest.json").write_text(json.dumps(jobs, indent=2), encoding="utf8")
    return jobs


def submit(args, jobs):
    receipt = BATCH / "submission_record.json"
    if receipt.exists():
        raise RuntimeError("Existing submission record")
    with paramiko.SSHClient() as client:
        client.load_host_keys(args.known_hosts)
        client.connect("202.114.96.180", username="pengqihang", key_filename=args.key, timeout=15)

        def command(text):
            _, out, err = client.exec_command(text, timeout=30)
            result = out.read().decode().strip()
            error = err.read().decode().strip()
            if out.channel.recv_exit_status():
                raise RuntimeError(result + " " + error)
            return result

        queue = command("squeue -h -u pengqihang -o '%i %j %T %R'")
        if "b750_final_" in queue:
            raise RuntimeError(queue)
        command("mkdir " + shlex.quote(REMOTE))
        with client.open_sftp() as ftp:
            for job in jobs:
                remote = job["remote_dir"]
                ftp.mkdir(remote)
                for name in ("job.inp", "geom.xyz", "run.sbatch"):
                    ftp.put(str(BATCH / "jobs" / job["inchikey"] / name), remote + "/" + name)
        records = []
        for job in jobs:
            prefix = "cd " + shlex.quote(job["remote_dir"]) + " && "
            check = command(prefix + "sbatch --test-only run.sbatch")
            records.append({**job, "preflight": check})
        for record in records:
            prefix = "cd " + shlex.quote(record["remote_dir"]) + " && "
            record["job_id"] = command(prefix + "sbatch --parsable run.sbatch").split(";")[0]
            assert record["job_id"].isdigit()
            record["submitted_at"] = datetime.now(UTC).isoformat()
            temp = receipt.with_suffix(".tmp")
            temp.write_text(json.dumps(records, indent=2), encoding="utf8")
            temp.replace(receipt)
        print(json.dumps([(r["index"], r["job_id"], r["preflight"]) for r in records]))
        print(
            command(
                "date -Is; squeue -h -j "
                + ",".join(r["job_id"] for r in records)
                + " -o '%i %j %T %R'"
            )
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--key", required=True)
    parser.add_argument("--known-hosts", required=True)
    args = parser.parse_args()
    submit(args, prepare())
