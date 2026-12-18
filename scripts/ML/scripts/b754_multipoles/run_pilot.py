"""Prepare, submit and collect the 12-neutral ORCA quadrupole pilot."""

import argparse
import json
import re
import shlex
import sys
from pathlib import Path

import numpy as np
import paramiko

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b751_transfer"))
from run_full_cohort_transfer import ORIGINAL, merge_acceptance, read_json, sha

OUT = ROOT / "outputs/b754_multipoles"
REMOTE = "/project/pengqihang/b742/b754_quadrupole_v751"
SELECTED = {
    "WZLFPVPRZGTCKP-UHFFFAOYSA-N": "halogenated alkane",
    "YXFVVABEGXRONW-UHFFFAOYSA-N": "aromatic",
    "BTNXBLUGMAMSSH-UHFFFAOYSA-N": "nitrile",
    "AMQJEAYHLZJPGS-UHFFFAOYSA-N": "alcohol",
    "YEJRWHAVMIAJKC-UHFFFAOYSA-N": "cyclic ester",
    "IAZDPXIOMUYVGZ-UHFFFAOYSA-N": "sulfoxide",
    "HXJUTPCZVOIRIF-UHFFFAOYSA-N": "sulfone",
    "ZMXDDKWLCZADIW-UHFFFAOYSA-N": "amide",
    "UAEPNZWRGJTJPN-UHFFFAOYSA-N": "low-polarity alkane",
    "BGTOWKSIORTVQH-UHFFFAOYSA-N": "ketone",
    "LYCAIKOWRPUZTN-UHFFFAOYSA-N": "diol",
    "XTHFKEDIFFGKHM-UHFFFAOYSA-N": "ether",
}
ROTATION = np.asarray([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
SHIFT = np.asarray([1.2, -0.8, 2.3])
CONTROL = "IAZDPXIOMUYVGZ-UHFFFAOYSA-N"
ASSETS = ("job.inp", "geom.xyz")
SCRIPT = """#!/bin/bash
#SBATCH --job-name=b754_quad_v751
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --output=slurm-%A_%a.out
set -eo pipefail
module load openmpi/5.0
source "$HOME/project/soft/orca/env.sh"
key=$(sed -n "${SLURM_ARRAY_TASK_ID}p" joblist.txt)
test -n "$key"
cd "$key"
(set -o noclobber; "$ORCA_DIR/orca" job.inp > job.out 2>&1)
"""


def dump(path, contents):
    path.write_text(json.dumps(contents, indent=2), encoding="utf8")


def xyz(path):
    count, _, *atoms = path.read_text(encoding="utf8").splitlines()
    if len(atoms) != int(count):
        raise ValueError(f"Incomplete geometry: {path}")
    coords = np.asarray([line.split()[1:] for line in atoms], dtype=float)
    if coords.shape != (int(count), 3) or not np.isfinite(coords).all():
        raise ValueError(f"Invalid coordinates: {path}")
    return [line.split()[0] for line in atoms], coords


def prepare():
    receipt = OUT / "submission_record.json"
    if receipt.exists():
        raise RuntimeError("Existing submission receipt")
    all_rows = merge_acceptance()
    jobs = []
    for name, group in [
        *SELECTED.items(),
        (f"{CONTROL}_frame_check", "rotation/translation control"),
    ]:
        key = name.removesuffix("_frame_check")
        item = all_rows[key]
        if "." in item["smiles"]:
            raise ValueError(f"Salt in neutral pilot: {key}")
        source = (ROOT / item["source_output"]).with_suffix(".xyz")
        original = ORIGINAL.parent / "jobs" / key
        if source.exists():
            atoms, coordinates = xyz(source)
        else:
            source = ROOT / item["source_output"]
            text = source.read_text(encoding="utf8", errors="replace")
            section = text.rsplit("CARTESIAN COORDINATES (ANGSTROEM)", 1)[1]
            lines = section.splitlines()[2 : 2 + item["n_atoms"]]
            atoms = [line.split()[0] for line in lines]
            coordinates = np.asarray([line.split()[1:] for line in lines], dtype=float)
        if atoms != xyz(original / "geom.xyz")[0] or len(atoms) != item["n_atoms"]:
            raise ValueError(f"Atom order drift: {key}")
        text = (original / "job.inp").read_text(encoding="utf8")
        text = text.replace("! r2SCAN-3c Opt", "! r2SCAN-3c SP")
        text = text.replace(
            "  Polar 1", "  Dipole true\n  Quadrupole true\n  Polar 1\n  Origin CenterOfMass"
        )
        if not all(token in text for token in (" SP", "Quadrupole true", "xyzfile 0 1")):
            raise ValueError(f"Unexpected input setup: {key}")
        folder = OUT / "jobs" / name
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "job.inp").write_bytes(text.encode())
        if name != key:
            coordinates = coordinates @ ROTATION.T + SHIFT
        lines = [
            " ".join([atom, *(f"{v:.10f}" for v in coordinate)])
            for atom, coordinate in zip(atoms, coordinates, strict=True)
        ]
        (folder / "geom.xyz").write_bytes(
            ("\n".join([str(len(atoms)), name, *lines]) + "\n").encode()
        )
        jobs.append(
            {
                "job": name,
                "inchikey": key,
                "compound": item["name"],
                "group": group,
                "optimized_xyz": source.relative_to(ROOT).as_posix(),
                "source_xyz_sha256": sha(source),
                "source_output_sha256": item["output_sha256"],
                "inputs": {asset: sha(folder / asset) for asset in ASSETS},
            }
        )
    (OUT / "joblist.txt").write_bytes(("\n".join(r["job"] for r in jobs) + "\n").encode())
    (OUT / "run.sbatch").write_bytes(SCRIPT.encode())
    dump(
        OUT / "manifest.json",
        {
            "n_molecules": len(SELECTED),
            "jobs": jobs,
            "remote": REMOTE,
            "orca": "6.1.1",
            "method": "r2SCAN-3c",
            "origin": "center of mass",
            "frame_control_rotation": ROTATION.tolist(),
            "frame_control_shift_angstrom": SHIFT.tolist(),
            "manual": "https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/electric.html",
        },
    )
    return jobs


def command(client, text):
    _, out, err = client.exec_command(text, timeout=30)
    stdout = out.read().decode().strip()
    stderr = err.read().decode().strip()
    if out.channel.recv_exit_status():
        raise RuntimeError(f"{text}: {stdout} {stderr}")
    return stdout or stderr


def submit(client):
    jobs = prepare()
    queue = command(client, "squeue -h -u pengqihang -o '%i %j %T %R'")
    if "b754_quad_v751" in queue:
        raise RuntimeError("Duplicate pilot in queue")
    command(client, "mkdir " + shlex.quote(REMOTE))
    with client.open_sftp() as sftp:
        for asset in ("run.sbatch", "joblist.txt"):
            sftp.put(str(OUT / asset), f"{REMOTE}/{asset}")
        for job in jobs:
            name = job["job"]
            sftp.mkdir(f"{REMOTE}/{name}")
            for asset in ASSETS:
                sftp.put(str(OUT / "jobs" / name / asset), f"{REMOTE}/{name}/{asset}")
    prefix = f"cd {shlex.quote(REMOTE)} && sbatch "
    trial = command(client, prefix + f"--test-only --array=1-{len(jobs)}%4 run.sbatch")
    job_id = command(client, prefix + f"--parsable --array=1-{len(jobs)}%4 run.sbatch").split(";")[
        0
    ]
    if not job_id.isdecimal():
        raise RuntimeError(job_id)
    dump(
        OUT / "submission_record.json",
        {"job_id": job_id, "preflight": trial, "queue_before": queue},
    )
    print(job_id, flush=True)


def collect(client):
    receipt = read_json(OUT / "submission_record.json")
    job_id = receipt["job_id"]
    accounting = command(client, f"sacct -n -X -P -j {job_id} -o JobID,State,Elapsed,ExitCode")
    states = {line.split("|")[0]: line.split("|")[1] for line in accounting.splitlines()}
    outcomes = []
    with client.open_sftp() as sftp:
        for i, job in enumerate(read_json(OUT / "manifest.json")["jobs"], 1):
            state = states.get(f"{job_id}_{i}", "UNKNOWN")
            row = {"job": job["job"], "state": state, "files": {}}
            if re.match(r"COMPLETED|FAILED|TIMEOUT|CANCELLED|OUT_OF_MEMORY|NODE_FAIL", state):
                folder = OUT / "results" / job["job"]
                folder.mkdir(parents=True, exist_ok=True)
                for rel in (f"{job['job']}/job.out", f"slurm-{job_id}_{i}.out"):
                    dest = folder / rel.split("/")[-1]
                    try:
                        with sftp.open(f"{REMOTE}/{rel}", "rb") as stream:
                            data = stream.read()
                    except FileNotFoundError:
                        continue
                    if dest.exists() and dest.read_bytes() != data:
                        raise ValueError(f"Output changed: {dest}")
                    dest.write_bytes(data)
                    row["files"][dest.name] = sha(dest)
            outcomes.append(row)
    dump(OUT / "collection.json", outcomes)
    print(json.dumps(states))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("submit", "collect"))
    parser.add_argument("--key", required=True)
    parser.add_argument("--known-hosts", required=True)
    args = parser.parse_args()
    with paramiko.SSHClient() as client:
        client.load_host_keys(args.known_hosts)
        client.connect(
            "202.114.96.180",
            username="pengqihang",
            key_filename=args.key,
            timeout=15,
            look_for_keys=False,
            allow_agent=False,
        )
        {"submit": submit, "collect": collect}[args.operation](client)


if __name__ == "__main__":
    main()
