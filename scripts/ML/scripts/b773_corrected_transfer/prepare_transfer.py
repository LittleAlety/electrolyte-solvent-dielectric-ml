"""Prepare A4 tensor evidence and target-independent B773 coverage diagnostics."""

import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
from assemble_corrected_features import load_csv, write_csv
from run_a0_a1 import IDENT, LABELS, LEDGER, REPO_ROOT, cohort

BASE = REPO_ROOT / "outputs"
PILOT = BASE / "b761_ionic_representation/m2_three_salt_pilot/conformer_descriptors.csv"
PREFLIGHT = BASE / "b772_multiconformer_orca/preflight"
FREQUENCIES = BASE / "b770_geometry_remediation/frequency_acceptance.json"
REGISTRY = BASE / "b770_geometry_remediation/ionic_identity_registry.csv"
OUT = BASE / "b773_corrected_transfer/preparation"
TENSOR_MARKER = "The raw cartesian tensor (atomic units):"


def tensor_values(log, reference):
    if not np.isfinite(reference):
        raise ValueError("Invalid isotropic reference")
    tail = log.rsplit("FINAL ENERGY EVALUATION AT THE STATIONARY POINT", 1)
    if len(tail) != 2 or "ORCA TERMINATED NORMALLY" not in tail[1]:
        raise ValueError("Missing completed stationary-point calculation")
    chunks = tail[1].split(TENSOR_MARKER)
    if len(chunks) != 2:
        raise ValueError("Expected one stationary-point polarizability tensor")
    lines = chunks[1].strip().splitlines()
    tensor = np.array([line.split() for line in lines[:3]], dtype=float)
    if tensor.shape != (3, 3) or not np.isfinite(tensor).all():
        raise ValueError("Invalid tensor components")
    if not np.allclose(tensor, tensor.T, rtol=0, atol=1e-7):
        raise ValueError("Asymmetric static polarizability tensor")
    if lines[3].strip() != "diagonalized tensor:":
        raise ValueError("Missing principal components")
    eigen = np.linalg.eigvalsh(tensor)
    native = np.sort(np.array(lines[4].split(), dtype=float))
    if native.shape != (3,) or not np.allclose(eigen, native, rtol=0, atol=1e-7):
        raise ValueError("Principal components disagree")
    iso = float(np.trace(tensor) / 3)
    printed = re.search(r"^Isotropic polarizability\s*:\s*(\S+)", chunks[1], re.MULTILINE)
    if (
        not printed
        or not np.isfinite(float(printed[1]))
        or max(abs(iso - float(printed[1])), abs(iso - reference)) > 5.1e-6
    ):
        raise ValueError("Isotropic reference mismatch")
    values = dict(zip(["alpha_1_au", "alpha_2_au", "alpha_3_au"], eigen, strict=True))
    return {
        **values,
        "alpha_iso_au": iso,
        "alpha_anisotropy_au": float(np.linalg.norm(eigen - np.roll(eigen, 1)) / np.sqrt(2)),
    }


def extract(workspace):
    ledger = json.loads((PREFLIGHT / "acceptance.json").read_bytes())
    screening = {r["run"]: r for r in json.loads(FREQUENCIES.read_bytes())["runs"]}
    rows = []
    for batch, data in [
        ("three_salt_pilot", load_csv(PILOT)),
        ("nonimidazolium_preflight", load_csv(PREFLIGHT / "accepted_conformers.csv")),
    ]:
        for row in data:
            if batch == "three_salt_pilot":
                directory = f"b761-return-{row['slurm_job_id']}"
                freq = screening[row["run"]]["status"]
            else:
                directory = f"b772-preflight-return-{ledger['job_id']}"
                freq = "NO_MATCHED_FREQUENCY_EVIDENCE"
            payload = (workspace / directory / row["run"] / "job.out").read_bytes()
            digest = hashlib.sha256(payload).hexdigest()
            if digest != row["log_sha256"]:
                raise ValueError(f"Original log checksum mismatch for {row['run']}")
            values = tensor_values(
                payload.decode(errors="replace"), float(row["isotropic_polarizability_au"])
            )
            rows.append(
                {
                    "batch": batch,
                    "inchikey": row["inchikey"],
                    "run": row["run"],
                    "log_sha256": digest,
                    "frequency_status": freq,
                    "scope": "TENSOR_EXTRACTION_ONLY",
                    **values,
                }
            )
    return rows


def plan_folds(rows):
    folds = []
    for field in ["inchikey", "source_cluster", "team_id", "cation_family", "anion_family"]:
        for group in sorted({row[field] for row in rows}):
            test = [r for r in rows if r[field] == group]
            keys = {r["inchikey"] for r in test}
            other = [r for r in rows if r[field] != group]
            train = [r for r in other if r["inchikey"] not in keys]
            train_keys = {r["inchikey"] for r in train}
            folds.append(
                {
                    "field": field,
                    "held_out": group,
                    "train_measurement_ids": [r["measurement_id"] for r in train],
                    "test_measurement_ids": [r["measurement_id"] for r in test],
                    "purged_same_salt_ids": [
                        r["measurement_id"] for r in other if r["inchikey"] in keys
                    ],
                    "train_salts": len(train_keys),
                    "test_salts": len(keys),
                    "inner_cv_feasible": len(train_keys) >= 2,
                }
            )
    return folds


def expansion_candidates(registry):
    """Find existing external labels on salts absent from the held-out team's series."""
    from rdkit import Chem

    identity_rows = load_csv(IDENT)
    frozen_keys = {r["inchikey"] for r in registry}
    frozen_aliases = frozen_keys | {
        r["salt_id"] for r in identity_rows if r["inchikey"] in frozen_keys and r["salt_id"]
    }
    labels = load_csv(LABELS)
    held_out = "bochum_weingaertner"
    held_aliases = {
        r[field]
        for r in labels
        if r["team_id"] == held_out
        for field in ["salt_id", "frozen_inchikey"]
        if r[field]
    }
    source_records = {}
    for source in ["nakamura_measurements", "primary_sources_measurements"]:
        for r in load_csv(BASE / f"b760_ionic_data/{source}.csv"):
            source_records[r["measurement_id"]] = r
    results = []
    for row in labels:
        key = row["salt_id"]
        if (
            row["team_id"] == held_out
            or key in held_aliases | frozen_aliases
            or row["frozen_inchikey"] in held_aliases | frozen_aliases
        ):
            continue
        if (
            row["endpoint_id"] != "EPS_RELAX_0"
            or row["admission"] != "ADMITTED"
            or row["phase"].lower() != "liquid"
            or row["system_type"] != "pure_ionic_liquid"
            or abs(float(row["T_K"]) - 298.15) > 5
            or not float(row["value"]) > 0
        ):
            continue
        original = source_records[row["measurement_id"]]
        if any(row[k] != original[k] for k in ["salt_id", "doi", "experiment_id"]):
            raise ValueError("External measurement provenance mismatch")
        cation, anion = (
            Chem.MolFromSmiles(original[field]) for field in ["cation_smiles", "anion_smiles"]
        )
        if cation is None or anion is None:
            raise ValueError("Missing ion structure")
        charges = Chem.GetFormalCharge(cation), Chem.GetFormalCharge(anion)
        if charges[0] <= 0 or charges[1] >= 0 or sum(charges) != 0:
            raise ValueError("Expected a charge-balanced 1:1 pair")
        graph_key = Chem.MolToInchiKey(Chem.CombineMols(cation, anion))
        if graph_key != key:
            raise ValueError(f"External graph mismatch for {key}")
        results.append(
            {
                k: row[k]
                for k in [
                    "salt_id",
                    "source_name",
                    "measurement_id",
                    "experiment_id",
                    "team_id",
                    "doi",
                    "T_K",
                    "original_locator",
                ]
            }
            | {
                k: original[k]
                for k in ["cation_smiles", "anion_smiles", "cation_family", "anion_family"]
            }
        )
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, default=Path("E:/workspace"))
    args = parser.parse_args()
    tensors = extract(args.workspace)
    labels, _ = cohort(load_csv(LABELS), load_csv(IDENT), load_csv(LEDGER))
    registry = load_csv(REGISTRY)
    cohort_ids = {r["inchikey"] for r in labels}
    tensor_ids = {r["inchikey"] for r in tensors}
    salts = []
    for row in registry:
        key = row["inchikey"]
        lab = [r for r in labels if r["inchikey"] == key]
        tens = [r for r in tensors if r["inchikey"] == key]
        salts.append(
            {
                "inchikey": key,
                "name": row["name"],
                "cation_family": row["cation_family"],
                "structural_encoding": row["structural_encoding"],
                "baseline_measurements": len(lab),
                "source_clusters": len({r["source_cluster"] for r in lab}),
                "teams": len({r["team_id"] for r in lab}),
                "tensor_logs": len(tens),
                "frequency_rejections_in_snapshot": sum(
                    r["frequency_status"] == "REJECTED_IMAGINARY_MODE" for r in tens
                ),
            }
        )
    scopes = {
        "historical_label_ceiling": labels,
        "labels_with_a_tensor_before_final_qc": [r for r in labels if r["inchikey"] in tensor_ids],
    }
    folds = {scope: plan_folds(rows) for scope, rows in scopes.items()}
    summary = {
        "status": "PREPARATION_ONLY",
        "registered_salts": len(registry),
        "historical_label_salts": len(cohort_ids),
        "tensor_logs": len(tensors),
        "tensor_salts": len(tensor_ids),
        "tensor_and_label_salts": len(tensor_ids & cohort_ids),
        "labels_on_tensor_salts": len(scopes["labels_with_a_tensor_before_final_qc"]),
        "source_clusters_on_tensor_salts": dict(
            Counter(r["source_cluster"] for r in scopes["labels_with_a_tensor_before_final_qc"])
        ),
        "frequency_snapshot_status": dict(Counter(r["frequency_status"] for r in tensors)),
        "fold_counts": {},
    }
    for scope, split in folds.items():
        summary["fold_counts"][scope] = {
            field: {
                "feasible": sum(f["inner_cv_feasible"] for f in split if f["field"] == field),
                "total": sum(f["field"] == field for f in split),
            }
            for field in sorted({f["field"] for f in split})
        }
    external = expansion_candidates(registry)
    external_keys = {row["salt_id"] for row in external}
    summary["external_expansion_candidates"] = {
        "measurements": len(external),
        "salts": len(external_keys),
        "teams": len({row["team_id"] for row in external}),
        "dois": len({row["doi"] for row in external}),
        "cross_team_salts": sorted(
            key
            for key in external_keys
            if len({row["team_id"] for row in external if row["salt_id"] == key}) > 1
        ),
    }
    OUT.mkdir(parents=True, exist_ok=True)
    write_csv(
        OUT / "external_candidate_measurements.csv",
        external,
        [
            "salt_id",
            "source_name",
            "measurement_id",
            "experiment_id",
            "team_id",
            "doi",
            "T_K",
            "original_locator",
            "cation_smiles",
            "anion_smiles",
            "cation_family",
            "anion_family",
        ],
    )
    write_csv(OUT / "a4_tensor_evidence.csv", tensors, list(tensors[0]))
    write_csv(OUT / "salt_coverage.csv", salts, list(salts[0]))
    for name, data in [("fold_membership", folds), ("readiness", summary)]:
        (OUT / f"{name}.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
