"""Stage only the authorized two-sided LBHL mode-6 repair, without submission."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
sys.path.insert(0, str(ROOT / "scripts/b770_geometry_remediation"))
from collect_frequency import array_states, parse_frequencies
from collect_live_followup import immutable_store
from stage_saddle_remediation import MAX_ATOM_DISPLACEMENT_A, SPEC, displacement

BASE = ROOT / "outputs/b772_multiconformer_orca"
RECOVERY = BASE / "followup_20261206_recovery_1243"
OUT = BASE / "lbhl_saddle_20261206_inputs"
RUN = "LBHLGZNUPKUZJC-UHFFFAOYSA-N_2"


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def checked(path, expected):
    payload = path.read_bytes()
    if digest(payload) != expected:
        raise ValueError(f"Source hash mismatch: {path}")
    return payload


def stage(output=OUT, recovery=RECOVERY):
    report = load(recovery / "report.json")
    row = next(r for r in report["runs"] if r["run"] == RUN)
    if (report["job_id"] != "4910235" or row["array_index"] != 3
            or row["scheduler_state"] != "COMPLETED" or row["exit_code"] != "0:0"):
        raise ValueError("Frequency source scheduler must be 4910235_3 COMPLETED 0:0")
    receipt = load(recovery / "receipt.json")
    manifest_bytes = (recovery / "input_manifest.json").read_bytes()
    if (receipt != load(BASE / "followup_20261206_retry1_submission.json")
            or digest(manifest_bytes) != receipt["manifest_sha256"]
            or report["manifest_sha256"] != receipt["manifest_sha256"]
            or not report["remote_manifest_verified"]
            or receipt["array_index"].get("3") != RUN):
        raise ValueError("Recovery receipt/manifest identity mismatch")
    jobs = json.loads(manifest_bytes)["jobs"]
    if (receipt["job_id"] != "4910235" or receipt["count"] != 12 or len(jobs) != 12
            or report["denominator"] != 12 or jobs[2]["run"] != RUN
            or receipt["array_index"] != {str(i): j["run"] for i, j in enumerate(jobs, 1)}):
        raise ValueError("Recovery array denominator/map mismatch")
    source = jobs[2]
    parent_manifest = ROOT / "outputs/b770_geometry_remediation/preflight_nonimidazolium/manifest.json"
    parent_acceptance = load(BASE / "preflight/acceptance.json")
    parent = next(r for r in parent_acceptance["runs"] if r["run"] == RUN)
    parent_states = array_states(parent_acceptance["accounting"], "4818135", 3)
    if (source["parent_job_id"] != "4818135" or parent_acceptance["job_id"] != "4818135"
            or parent["scheduler_state"] != "COMPLETED"
            or parent_states.get(str(parent["slurm_array_task"])) != ["COMPLETED", "0:0"]
            or parent["status"] != "ACCEPTED_GEOMETRY_PROXY"):
        raise ValueError("Original optimization scheduler/proxy not accepted")
    parent_receipt = load(parent_manifest.parent / "submission_record.json")
    if parent_receipt["submission"]["job_id"] != "4818135":
        raise ValueError("Original preflight receipt identity mismatch")
    original_manifest = checked(parent_manifest, parent_acceptance["manifest_sha256"])
    original_job = next(j for j in json.loads(original_manifest)["jobs"] if j["run"] == RUN)
    if not (row["inchikey"] == source["inchikey"] == original_job["inchikey"] == parent["inchikey"]):
        raise ValueError("Original/frequency chemical identity key mismatch")
    original_folder = parent_manifest.parent / "jobs" / RUN
    original_xyz = checked(original_folder / "geom.xyz", original_job["geom_sha256"])
    original_inp = checked(original_folder / "job.inp", original_job["inp_sha256"])
    parent_raw = Path("E:/workspace/b772-preflight-return-4818135") / RUN
    parent_log = checked(parent_raw / "job.out", parent["output_sha256"]["job.out"])
    parent_xyz = checked(parent_raw / "job.xyz", parent["output_sha256"]["job.xyz"])
    if (digest(parent_log) != source["parent_log_sha256"]
            or digest(parent_xyz) != source["geometry_sha256"]
            or b"ORCA TERMINATED NORMALLY" not in parent_log
            or b"THE OPTIMIZATION HAS CONVERGED" not in parent_log):
        raise ValueError("Parent optimization log/geometry/protocol mismatch")
    raw = {}
    for name in ("job.out", "job.hess", "geom.xyz", "job.inp"):
        raw[name] = checked(recovery / "raw" / RUN / name, row["output_sha256"][name])
        if digest(raw[name]) != row["remote_sha256"][name]:
            raise ValueError("Recovered local/remote raw hash mismatch")
    if (digest(raw["geom.xyz"]) != source["geometry_sha256"] or raw["geom.xyz"] != parent_xyz
            or digest(raw["job.inp"]) != source["input_sha256"]
            or not row["remote_inputs_match_manifest"]):
        raise ValueError("Recovered frequency input hash/geometry mismatch")
    n_atoms = int(raw["geom.xyz"].splitlines()[0])
    numerical = parse_frequencies(raw["job.out"].decode("utf8", errors="replace"), n_atoms)
    if (numerical["status"] != "REJECTED_IMAGINARY_MODE"
            or len(numerical["imaginary_below_minus_20_cm_inverse"]) != 1
            or abs(numerical["minimum_vibrational_cm_inverse"] - row["minimum_vibrational_cm_inverse"]) > .01):
        raise ValueError("Source frequency screen does not match authorized single-mode saddle")
    symbols, original, mode, index, frequency = displacement(
        raw["job.hess"].decode("ascii"), raw["geom.xyz"].decode("ascii"),
        numerical["minimum_vibrational_cm_inverse"])
    reference_symbols = [r.split()[0] for r in original_xyz.decode("ascii").splitlines()[2:] if r.strip()]
    if index != 6 or abs(frequency + 117.48) > .01 or symbols != reference_symbols:
        raise ValueError("Authorized mode/frequency/atom order mismatch")
    original_reference = {"run": RUN, "inchikey": original_job["inchikey"],
                          "manifest_path": parent_manifest.relative_to(ROOT).as_posix(),
                          "manifest_sha256": digest(original_manifest),
                          "geometry_sha256": digest(original_xyz), "input_sha256": digest(original_inp),
                          "geometry_path": "original_reference/geom.xyz", "input_path": "original_reference/job.inp",
                          "scope": "Pre-optimization chemistry reference, never a displaced child input"}
    provenance = {"frequency_job_id": "4910235", "frequency_array_task": 3,
                  "frequency_scheduler_state": "COMPLETED", "frequency_exit_code": "0:0",
                  "recovery_report_sha256": digest((recovery / "report.json").read_bytes()),
                  "receipt_sha256": digest((recovery / "receipt.json").read_bytes()),
                  "manifest_sha256": digest(manifest_bytes),
                  "raw_file_sha256": {name: digest(payload) for name, payload in raw.items()},
                  "raw_remote_sha256": row["remote_sha256"],
                  "optimization_job_id": "4818135", "optimization_array_task": parent["slurm_array_task"],
                  "optimization_scheduler_state": "COMPLETED", "optimization_exit_code": "0:0",
                  "optimization_log_sha256": digest(parent_log),
                  "optimization_native_xyz_sha256": digest(parent_xyz),
                  "original_preflight_submission_sha256": digest((parent_manifest.parent / "submission_record.json").read_bytes())}
    staged = []
    for number, sign in [(1, -1), (2, 1)]:
        run = f"{RUN}_freq4910235_mode6_{number}"
        coordinates = original + sign * mode
        text = f"{len(symbols)}\n{RUN}, mode6, direction {sign:+d}\n" + "".join(
            f"{symbol:2s} {x:17.10f} {y:17.10f} {z:17.10f}\n"
            for symbol, (x, y, z) in zip(symbols, coordinates, strict=True))
        geometry = text.encode("ascii")
        immutable_store(output / run / "geom.xyz", geometry)
        immutable_store(output / run / "job.inp", SPEC)
        staged.append({"run": run, "inchikey": original_job["inchikey"], "parent_run": RUN,
                       "mode_index": index, "frequency_cm_inverse": frequency, "direction": sign,
                       "max_atom_displacement_A": MAX_ATOM_DISPLACEMENT_A,
                       "geometry_sha256": digest(geometry), "input_sha256": digest(SPEC),
                       "original_chemistry_reference": original_reference, "source_provenance": provenance})
    if not np.allclose((original - mode + original + mode) / 2, original, atol=1e-12, rtol=0):
        raise ValueError("Asymmetric displacement")
    result = {"scope": "AUTHORIZED_LBHL_SINGLE_MODE_TWO_DIRECTION_REPAIR", "jobs": staged,
              "scientific_admission": "NOT_EVALUATED", "prior_failures_retained": True}
    immutable_store(output / "original_reference/geom.xyz", original_xyz)
    immutable_store(output / "original_reference/job.inp", original_inp)
    immutable_store(output / "manifest.json", (json.dumps(result, indent=2) + "\n").encode("utf8"))
    immutable_store(output / "joblist", ("\n".join(j["run"] for j in staged) + "\n").encode("ascii"))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args()
    result = stage(output=args.output)
    print(json.dumps({"staged": len(result["jobs"]), "mode": 6, "directions": [-1, 1], "submitted": False}))


if __name__ == "__main__":
    main()
