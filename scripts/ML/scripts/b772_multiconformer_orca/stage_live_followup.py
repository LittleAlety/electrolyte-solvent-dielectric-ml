"""Stage frequency coverage and BF4 saddle remediation from hash-verified evidence."""

import json
import sys
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b770_geometry_remediation"))
from stage_saddle_remediation import SPEC, digest, displacement

BASE = ROOT / "outputs/b772_multiconformer_orca"
OUT = BASE / "followup_20261206_inputs"
LIVE = ROOT / "outputs/b779_multiscale_evaluation/final/live_check_20261206"
FREQUENCY = (b"! r2SCAN-3c NumFreq\n\n%pal nprocs 4 end\n%maxcore 2000\n"
             b"\n* xyzfile 0 1 geom.xyz\n")


def main():
    if (BASE / "followup_20261206_submission.json").exists():
        raise ValueError("Followup already submitted; do not restage immutable inputs")
    jobs = []

    def add(run, key, geometry, spec, provenance):
        folder = OUT / run
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "geom.xyz").write_bytes(geometry)
        (folder / "job.inp").write_bytes(spec)
        jobs.append({"run": run, "inchikey": key, "geometry_sha256": digest(geometry),
                     "input_sha256": digest(spec), **provenance})

    old = json.loads((BASE / "preflight/acceptance.json").read_bytes())
    for row in old["runs"]:
        if row["status"] != "ACCEPTED_GEOMETRY_PROXY":
            continue
        raw = Path(f"E:/workspace/b772-preflight-return-{old['job_id']}") / row["run"]
        for name in ("job.out", "job.xyz"):
            if digest((raw / name).read_bytes()) != row["output_sha256"][name]:
                raise ValueError("Archived parent evidence changed")
        add(row["run"], row["inchikey"], (raw / "job.xyz").read_bytes(), FREQUENCY,
            {"purpose": "NONIMIDAZOLIUM_FREQUENCY", "parent_job_id": old["job_id"],
             "parent_scheduler_state": row["scheduler_state"],
             "parent_per_start_status": row["status"],
             "parent_log_sha256": row["output_sha256"]["job.out"]})

    recovered = json.loads((BASE / "live_acceptance_20261206/acceptance.json").read_bytes())
    for row in recovered["runs"]:
        if row["status"] != "ACCEPTED_GEOMETRY_AWAITING_FREQUENCY":
            continue
        raw = LIVE / "raw" / row["job_id"] / row["run"]
        for name in ("job.out", "job.xyz"):
            if digest((raw / name).read_bytes()) != row["output_sha256"][name]:
                raise ValueError("Retry parent evidence changed")
        add(row["run"], row["inchikey"], (raw / "job.xyz").read_bytes(), FREQUENCY,
            {"purpose": "NONIMIDAZOLIUM_FREQUENCY", "parent_job_id": row["job_id"],
             "parent_per_start_status": row["status"],
             "parent_log_sha256": row["output_sha256"]["job.out"]})

    live = json.loads((LIVE / "verification.json").read_bytes())
    pilot = next(b for b in live["batches"] if b["batch"] == "pilot")
    source = ROOT / "outputs/b770_geometry_remediation/frequency_inputs"
    source_jobs = {j["run"]: j for j in json.loads((source / "manifest.json").read_bytes())["jobs"]}
    failed = next(r for r in pilot["runs"] if r["run"] == "EMIM_EtSO4_1")
    assert failed["scheduler_state"] == "FAILED" and failed["inputs_match"]
    parent = source_jobs[failed["run"]]
    for name, field in (("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")):
        if digest((source / parent["run"] / name).read_bytes()) != parent[field]:
            raise ValueError("Failed task original input changed")
    add(parent["run"], parent["inchikey"], (source / parent["run"] / "geom.xyz").read_bytes(),
        (source / parent["run"] / "job.inp").read_bytes(),
        {"purpose": "FREQUENCY_RETRY_ISOLATED_DIRECTORY", "parent_job_id": pilot["job_id"],
         "parent_status": failed["status"], "parent_exit_code": failed["exit_code"]})

    row = min((r for r in pilot["runs"] if r["run"].startswith("BMIM_BF4_")
               and r["status"] == "REJECTED_IMAGINARY_MODE"),
              key=lambda r: r["minimum_vibrational_cm_inverse"])
    parent = source_jobs[row["run"]]
    raw = LIVE / "raw" / pilot["job_id"] / row["run"]
    hessian = (raw / "job.hess").read_bytes()
    geometry = (source / row["run"] / "geom.xyz").read_bytes()
    assert digest(hessian) == row["download_sha256"]["job.hess"]
    assert digest(geometry) == parent["geometry_sha256"]
    symbols, original, mode, index, frequency = displacement(
        hessian.decode(), geometry.decode(), row["minimum_vibrational_cm_inverse"])
    for number, sign in ((1, -1), (2, 1)):
        coordinates = original + sign * mode
        lines = [f"{s:2s} {x:17.10f} {y:17.10f} {z:17.10f}"
                 for s, (x, y, z) in zip(symbols, coordinates, strict=True)]
        payload = (f"{len(lines)}\n{row['run']} mode {index}, direction {sign:+d}\n"
                   + "\n".join(lines) + "\n").encode()
        add(f"{row['run']}_mode{index}_{number}", parent["inchikey"], payload, SPEC,
            {"purpose": "BF4_SADDLE_REMEDIATION", "parent_run": row["run"],
             "parent_job_id": pilot["job_id"], "parent_hessian_sha256": digest(hessian),
             "parent_geometry_sha256": digest(geometry), "mode_index": index,
             "frequency_cm_inverse": frequency, "direction": sign,
             "max_atom_displacement_A": 0.15})
    assert len(jobs) == 12 and len({j["run"] for j in jobs}) == 12
    manifest = {"scope": "V77_FREQUENCY_COVERAGE_AND_BF4_REMEDIATION", "jobs": jobs}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf8")
    (OUT / "joblist").write_bytes(("\n".join(j["run"] for j in jobs) + "\n").encode("ascii"))
    print(json.dumps({"starts": len(jobs), "nonimidazolium_frequencies": 9,
                      "isolated_frequency_retries": 1, "bf4_remediation": 2}))


if __name__ == "__main__":
    main()
