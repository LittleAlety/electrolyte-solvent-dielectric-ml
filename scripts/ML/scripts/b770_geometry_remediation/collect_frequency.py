"""Collect terminal v7.7 frequency jobs and retain numerical minimum-screen evidence."""

import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b770_geometry_remediation"
TERMINAL = {
    "COMPLETED",
    "FAILED",
    "CANCELLED",
    "TIMEOUT",
    "NODE_FAIL",
    "OUT_OF_MEMORY",
    "BOOT_FAIL",
    "PREEMPTED",
}


def parse_frequencies(text, n_atoms):
    if "ORCA TERMINATED NORMALLY" not in text:
        return {"status": "INCOMPLETE_OR_ABNORMAL_LOG"}
    if "VIBRATIONAL FREQUENCIES" not in text:
        return {"status": "MISSING_FREQUENCY_SECTION"}
    section = text.rsplit("VIBRATIONAL FREQUENCIES", 1)[1].split("NORMAL MODES", 1)[0]
    matches = re.findall(r"^\s*(\d+):\s+([-+0-9.]+)\s+cm", section, re.MULTILINE)
    if len(matches) != 3 * n_atoms or [int(i) for i, _ in matches] != list(range(3 * n_atoms)):
        return {"status": "INCOMPLETE_FREQUENCY_LIST", "modes_observed": len(matches)}
    frequencies = [float(value) for _, value in matches]
    # ORCA lists the six projected translations/rotations first for these nonlinear pairs.
    vibrational = frequencies[6:]
    imaginary = [value for value in vibrational if value < -20.0]
    soft_negative = [value for value in vibrational if -20.0 <= value < 0.0]
    status = "NUMERICAL_MINIMUM_SCREEN_PASS"
    if imaginary:
        status = "REJECTED_IMAGINARY_MODE"
    elif soft_negative:
        status = "REQUIRES_SOFT_MODE_REVIEW"
    return {
        "status": status,
        "n_modes": len(frequencies),
        "minimum_vibrational_cm_inverse": min(vibrational),
        "imaginary_below_minus_20_cm_inverse": imaginary,
        "soft_negative_cm_inverse": soft_negative,
    }


def array_states(accounting, job_id, count):
    """Expand Slurm's compressed pending ranges, preferring explicit task records."""
    pending = {}
    explicit = {}
    for line in accounting.splitlines():
        task, state, exit_code = line.split("|")[:3]
        prefix = f"{job_id}_"
        if not task.startswith(prefix):
            continue
        suffix = task[len(prefix):]
        if suffix.isdecimal():
            explicit[suffix] = [state, exit_code]
            continue
        group = re.fullmatch(r"\[([0-9,-]+)(?:%\d+)?\]", suffix)
        if state != "PENDING" or not group:
            continue
        for item in group[1].split(","):
            bounds = re.fullmatch(r"(\d+)(?:-(\d+))?", item)
            if bounds:
                first = int(bounds[1])
                last = int(bounds[2] or first)
                for index in range(max(1, first), min(count, last) + 1):
                    pending[str(index)] = [state, exit_code]
    return pending | explicit


def terminal_screen(numerical_status, scheduler_state, exit_code, inputs_match):
    if numerical_status != "NUMERICAL_MINIMUM_SCREEN_PASS":
        return numerical_status
    if scheduler_state != "COMPLETED" or exit_code != "0:0":
        return "REVIEW_SCHEDULER_EXIT"
    if not inputs_match:
        return "REVIEW_REMOTE_INPUT_IDENTITY"
    return numerical_status


def main():
    import paramiko

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--receipt", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    receipt = json.loads((args.receipt or BASE / "frequency_submission.json").read_bytes())
    inputs = args.inputs or BASE / "frequency_inputs"
    manifest_bytes = (inputs / "manifest.json").read_bytes()
    if hashlib.sha256(manifest_bytes).hexdigest() != receipt["manifest_sha256"]:
        raise ValueError("Receipt and frequency manifest differ")
    document = json.loads(manifest_bytes)
    jobs = document["jobs"]
    if receipt["array_index"] != {str(i): j["run"] for i, j in enumerate(jobs, 1)}:
        raise ValueError("Array map mismatch")
    raw = Path(f"E:/workspace/b77-frequency-return-{receipt['job_id']}")
    ssh_home = Path("C:/Users/Little Alety/.ssh")
    with paramiko.SSHClient() as client:
        client.load_host_keys(str(ssh_home / "known_hosts"))
        client.connect(
            "202.114.96.180",
            username="pengqihang",
            key_filename=str(ssh_home / "id_ed25519_whu"),
            timeout=15,
            look_for_keys=False,
            allow_agent=False,
        )

        def command(line):
            _, out, err = client.exec_command(line, timeout=30)
            result, error = out.read().decode().strip(), err.read().decode().strip()
            if out.channel.recv_exit_status():
                raise RuntimeError(error)
            return result

        job_id = receipt["job_id"]
        acct = command(f"sacct -nPX -j {job_id} -o JobID,State,ExitCode")
        states = array_states(acct, job_id, len(jobs))
        report = {
            "job_id": job_id,
            "checked_at": command("date -Is"),
            "accounting": acct,
            "queue": command(f"squeue -h -j {job_id} -o '%i|%T|%R'"),
            "negative_mode_screen_cm_inverse": -20.0,
            "input_scope": document.get("scope", "PILOT_ION_PAIR_FREQUENCIES"),
            "runs": [],
            "scope": "Numerical frequency screen. Electronic-state and chemical review remain required.",
        }
        with client.open_sftp() as sftp:
            sftp.get_channel().settimeout(30)
            for index, job in enumerate(jobs, 1):
                for file, field in [("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")]:
                    if (
                        hashlib.sha256((inputs / job["run"] / file).read_bytes()).hexdigest()
                        != job[field]
                    ):
                        raise ValueError("Input checksum mismatch")
                state = states.get(str(index), ["PENDING_OR_NOT_REPORTED", ""])
                row = {
                    "run": job["run"],
                    "inchikey": job["inchikey"],
                    "scheduler_state": state[0],
                    "exit_code": state[1],
                    "status": "AWAITING_TERMINAL_JOB",
                }
                if state[0].split()[0] in TERMINAL:
                    folder = raw / job["run"]
                    folder.mkdir(parents=True, exist_ok=True)
                    hashes = {}
                    for file in ("job.out", "job.hess", "job.inp", "geom.xyz"):
                        try:
                            sftp.stat(receipt["remote_directory"] + "/" + job["run"] + "/" + file)
                        except FileNotFoundError:
                            continue
                        partial = folder / (file + ".partial")
                        sftp.get(
                            receipt["remote_directory"] + "/" + job["run"] + "/" + file,
                            str(partial),
                            max_concurrent_prefetch_requests=8,
                        )
                        partial.replace(folder / file)
                        hashes[file] = hashlib.sha256((folder / file).read_bytes()).hexdigest()
                    row["output_sha256"] = hashes
                    row["remote_inputs_match_manifest"] = (
                        hashes.get("geom.xyz") == job["geometry_sha256"]
                        and hashes.get("job.inp") == job["input_sha256"]
                    )
                    if "job.out" in hashes:
                        n_atoms = int(
                            (inputs / job["run"] / "geom.xyz").read_text().splitlines()[0]
                        )
                        row.update(
                            parse_frequencies(
                                (folder / "job.out").read_text(errors="replace"), n_atoms
                            )
                        )
                        row["numerical_status"] = row["status"]
                        row["status"] = terminal_screen(
                            row["numerical_status"], state[0], state[1],
                            row["remote_inputs_match_manifest"],
                        )
                    else:
                        row["status"] = "MISSING_TERMINAL_OUTPUT"
                report["runs"].append(row)
    report["statuses"] = dict(Counter(row["status"] for row in report["runs"]))
    (args.output or BASE / "frequency_acceptance.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    print(json.dumps(report["statuses"]))


if __name__ == "__main__":
    main()
