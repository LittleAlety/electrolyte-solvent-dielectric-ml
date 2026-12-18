"""Cross-check the B772 dipole parser against nine checksum-verified ORCA outputs."""

import csv
import hashlib
import json
import math
from pathlib import Path

from postprocess_orca import parse_output

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/b772_multiconformer_orca"


def main():
    source = (
        ROOT / "outputs/b761_ionic_representation/m2_three_salt_pilot/conformer_descriptors.csv"
    )
    with source.open(encoding="utf8", newline="") as stream:
        references = list(csv.DictReader(stream))
    evidence = []
    for row in references:
        log = Path(f"E:/workspace/b761-return-{row['slurm_job_id']}") / row["run"] / "job.out"
        sha = hashlib.sha256(log.read_bytes()).hexdigest()
        if sha != row["log_sha256"]:
            raise ValueError("Reference log SHA mismatch")
        parsed = parse_output(log)
        if parsed["dipole_unit_consistent"] is not True:
            raise ValueError("Dipole magnitude and component units disagree")
        reference = float(row["dipole_D"])
        corrected = parsed["dipole_magnitude_D"]
        if not math.isclose(corrected, reference, abs_tol=1e-7, rel_tol=1e-7):
            raise ValueError("Canonical pilot dipole mismatch")
        legacy = math.sqrt(sum(value**2 for value in parsed["dipole_components_au"]))
        evidence.append(
            {
                "run": row["run"],
                "inchikey": row["inchikey"],
                "log_sha256": sha,
                "reference_dipole_D": reference,
                "parsed_dipole_D": corrected,
                "legacy_atomic_unit_norm": legacy,
                "debye_to_atomic_unit_ratio": corrected / legacy,
                "absolute_difference_D": abs(corrected - reference),
            }
        )
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "dipole_parser_unit_audit.csv").open("w", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(evidence[0]))
        writer.writeheader()
        writer.writerows(evidence)
    summary = {
        "logs_verified": len(evidence),
        "max_absolute_difference_D": max(r["absolute_difference_D"] for r in evidence),
        "scope": "The v7.6 canonical pilot already used printed Debye magnitudes. "
        "This corrects the newer B772 parser before new features are accepted.",
    }
    (OUT / "dipole_parser_unit_audit.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf8"
    )
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
