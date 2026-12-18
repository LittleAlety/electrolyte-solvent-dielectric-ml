"""Stage frequency diagnostics for completed gas-phase proton-ownership candidates."""

import hashlib
import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b772_multiconformer_orca"
OUT = BASE / "proton_frequency_inputs"


def main():
    ledger = json.loads((BASE / "preflight/acceptance.json").read_bytes())
    jobs = []
    for row in ledger["runs"]:
        if row["status"] != "GAS_PHASE_PROTON_TRANSFER_CANDIDATE":
            continue
        if row["numerical_gate"]["status"] != "ACCEPTED":
            raise ValueError("Candidate lacks numerical convergence evidence")
        raw = Path(f"E:/workspace/b772-preflight-return-{ledger['job_id']}") / row["run"]
        native = (raw / "job.xyz").read_bytes()
        expected = row["output_sha256"]["job.xyz"]
        if hashlib.sha256(native).hexdigest() != expected:
            raise ValueError("Candidate native geometry checksum mismatch")
        payload = native.replace(b"\r\n", b"\n")
        spec = (b"! r2SCAN-3c NumFreq\n\n%pal nprocs 4 end\n%maxcore 2000\n"
                b"\n* xyzfile 0 1 geom.xyz\n")
        folder = OUT / row["run"]
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "geom.xyz").write_bytes(payload)
        (folder / "job.inp").write_bytes(spec)
        jobs.append({"run": row["run"], "inchikey": row["inchikey"],
                     "geometry_sha256": hashlib.sha256(payload).hexdigest(),
                     "input_sha256": hashlib.sha256(spec).hexdigest(),
                     "source_geometry_sha256": expected,
                     "source_output_sha256": row["output_sha256"]["job.out"]})
    if not jobs:
        raise ValueError("No completed proton-ownership candidates")
    manifest = {
        "method": "ORCA 6.1.1 r2SCAN-3c NumFreq",
        "scope": "GAS_PHASE_PROTON_TRANSFER_CANDIDATES_MINIMUM_DIAGNOSTIC",
        "jobs": jobs,
    }
    (OUT / "manifest.json").write_bytes((json.dumps(manifest, indent=2) + "\n").encode())
    print(json.dumps({"frequency_diagnostics_staged": len(jobs)}))


if __name__ == "__main__":
    main()
