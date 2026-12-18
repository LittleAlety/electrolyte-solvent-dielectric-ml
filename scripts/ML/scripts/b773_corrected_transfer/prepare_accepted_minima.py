"""Prepare a deduplicated, frequency-admitted cohort without claiming model evaluation."""

import hashlib
import json
from pathlib import Path

from assemble_corrected_features import IDENT, LAB, assemble, load_csv, select_labels, write_csv
from prepare_transfer import tensor_values

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b772_multiconformer_orca/live_acceptance_20261206"
LIVE = ROOT / "outputs/b779_multiscale_evaluation/final/live_check_20261206"
OUT = ROOT / "outputs/b773_corrected_transfer/admitted_minima_20261206"


def main():
    audit = json.loads((BASE / "acceptance.json").read_bytes())
    conformers = load_csv(BASE / "accepted_conformers.csv")
    admitted = {r["run"]: r for r in audit["runs"]
                if r["status"] == "ACCEPTED_GAS_PHASE_MINIMUM"}
    by_salt = {}
    for row in conformers:
        if row["run"] in admitted:
            by_salt.setdefault(row["inchikey"], []).append(row)
    features, dispositions = [], []
    for key, rows in by_salt.items():
        # Each currently admitted salt has exactly one pair of repair directions.
        assert len(rows) == 2
        comparisons = [r for r in audit["symmetry_aware_comparisons"]
                       if {r["a"], r["b"]} == {v["run"] for v in rows}]
        assert len(comparisons) == 1 and comparisons[0]["heavy_atom_rmsd_A"] < 0.05
        chosen = min(rows, key=lambda r: float(r["energy_hartree"]))
        path = LIVE / "raw" / chosen["job_id"] / chosen["run"] / "job.out"
        payload = path.read_bytes()
        assert hashlib.sha256(payload).hexdigest() == chosen["log_sha256"]
        tensor = tensor_values(payload.decode(errors="replace"),
                               float(chosen["isotropic_polarizability_au"]))
        features.append({"inchikey": key, "n_accepted_starts": len(rows),
                         "n_unique_minima": 1, **assemble([chosen]), **tensor})
        dispositions.extend({"run": r["run"], "inchikey": key,
                             "representative": chosen["run"],
                             "disposition": "REPRESENTATIVE" if r is chosen else "NEAR_DUPLICATE",
                             "comparison": comparisons[0]} for r in rows)
    labels, label_audit = select_labels(load_csv(LAB), load_csv(IDENT), set(by_salt))
    OUT.mkdir(parents=True, exist_ok=True)
    write_csv(OUT / "features.csv", features, list(features[0]))
    write_csv(OUT / "labels.csv", labels, list(labels[0]) if labels else ["measurement_id"])
    result = {"accepted_starts": len(admitted), "unique_minima": len(features),
              "salt_count": len(by_salt), "matched_measurements": len(labels),
              "source_doi_count": len({r["doi"] for r in labels}),
              "feature_rows": features, "conformer_dispositions": dispositions,
              "label_admission": label_audit, "clustering_rmsd_A": 0.05,
              "clustering_sensitivity_A": [0.05, 0.1, 0.2],
              "A2": "PREPARED_PARTIAL_COHORT", "A3": "NOT_IDENTIFIABLE_ONE_UNIQUE_MINIMUM_PER_SALT",
              "A4": "TENSOR_PREPARED_PARTIAL_COHORT",
              "A5": "BLOCKED_COMMON_COHORT_COM_CONTACT_HBOND_GEOMETRY_NOT_ASSEMBLED",
              "A6": "BLOCKED_COMMON_COHORT_REQUIRES_A2_A4_A5",
              "A5_A6": "BLOCKED_INCOMPLETE_COMMON_COHORT_AND_GEOMETRY_FEATURES",
              "interaction_energy_scope": "E_int/E_def require matched monomers for H3; they are not preregistered A5 inputs.",
              "formal_evaluation": "NOT_RUN_INCOMPLETE_COMMON_COHORT",
              "scope": "Gas-phase closed-shell protocol evidence; no liquid populations or wavefunction stability proof."}
    (OUT / "admission.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    print(json.dumps({k: result[k] for k in ("accepted_starts", "unique_minima", "salt_count",
                                            "matched_measurements", "source_doi_count")}))


if __name__ == "__main__":
    main()
