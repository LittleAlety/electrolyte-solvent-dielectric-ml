"""Verify frozen ORCA coverage and fit the four paired v7.5.1 transfer arms."""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist
from scipy.stats import kendalltau, pearsonr, spearmanr

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b740_expansion"))
import run_electronic_transfer as historical
import validate_new_orca_results as gate

BASE = ROOT / "outputs/b740_expansion"
DFT = BASE / "dft_expansion"
COMP = ROOT / "outputs/b750_completion"
OUT = ROOT / "outputs/b751_transfer"
ORIGINAL = DFT / "package_opt/manifest.json"
ORIGINAL_LEDGER = DFT / "results_opt/validation/validation_ledger.csv"
SCAN = BASE / "thermoml/thermoml_local_scan.csv"
COHORT = BASE / "molecule_expansion/cohort_ledger.csv"
STRUCTURES = BASE / "molecule_expansion/new_molecule_structures.csv"
CORE = ROOT / "outputs/b700/orca_r2scan3c_opt_model.csv"
B100 = ROOT / "outputs/b100/e2_xtb_vs_dft_b100.json"
RETRY = COMP / "retry_batch_20261128"
FINAL = COMP / "retry_final_20261129"
FLAGS = (
    "terminated_normally",
    "opt_converged",
    "scf_converged",
    "method_verified",
    "charge_multiplicity_verified",
)
ELECTRONIC = ("dipole_D", "polarizability_au")
X0 = tuple(historical.baseline.FEATURES)
ARMS = {"A": X0, "B": X0 + ELECTRONIC[:1], "C": X0 + ELECTRONIC[1:], "D": X0 + ELECTRONIC}
CONTRASTS = ("A:B", "A:C", "A:D", "C:D", "B:D")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_frozen_text(path, expected):
    """Accept the exact bytes or a Git EOL-normalized checkout of those bytes."""
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() == expected:
        return data
    lf = data.replace(b"\r\n", b"\n")
    for restored in (lf, lf.replace(b"\n", b"\r\n")):
        if hashlib.sha256(restored).hexdigest() == expected:
            return restored
    raise ValueError(f"Frozen text hash mismatch: {path}")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def accepted(row):
    return (
        row.get("status") == "ACCEPTED"
        and all(str(row.get(flag)).lower() == "true" for flag in FLAGS)
        and historical.electronic_values(row) is not None
    )


def merge_acceptance():
    manifest = historical.unique_by_identity(read_json(ORIGINAL)["jobs"], "manifest")
    baseline = historical.unique_by_identity(
        historical.baseline.load_csv(ORIGINAL_LEDGER), "baseline validation"
    )
    retry_manifest = historical.unique_by_identity(
        read_json(RETRY / "manifest.json")["jobs"], "retry"
    )
    early_snapshot = RETRY / "acceptance_snapshot_20261129.json"
    last_snapshot = FINAL / "acceptance_snapshot_20261129.json"
    batches = [
        ("original", baseline, DFT / "results_opt/jobs"),
        (
            "retry",
            historical.unique_by_identity(read_json(early_snapshot)["attempts"], "retry snapshot"),
            RETRY / "results",
        ),
        (
            "final",
            historical.unique_by_identity(read_json(last_snapshot)["attempts"], "final snapshot"),
            FINAL / "results",
        ),
    ]
    if len(manifest) != 67 or set(baseline) != set(manifest) or len(retry_manifest) != 29:
        raise ValueError("Frozen denominator mismatch")
    parser = gate.load_parser()
    rows = {}
    for batch, attempts, directory in batches:
        if set(attempts) - set(manifest):
            raise ValueError(f"Unknown identity in {batch}")
        for key, row in attempts.items():
            if not accepted(row):
                continue
            if key in rows:
                raise ValueError(f"Multiple accepted outputs for {key}")
            source = directory
            if batch == "original" and "results_opt_retry" in row["source_output"]:
                source = DFT / "results_opt_retry/jobs"
            output = source / key / "job.out"
            original_input = ORIGINAL.parent / "jobs" / key / "job.inp"
            digest = row.get("output_sha256") or row.get("sha256") or row["files"]["job.out"]
            verify_frozen_text(original_input, manifest[key]["inp_sha256"])
            if sha(output) != digest:
                raise ValueError(f"Hash mismatch for {key}")
            text = output.read_text(encoding="utf-8", errors="replace")
            validated = gate.parse_validated(text, parser(text))
            if not all(str(validated.get(flag)).lower() == "true" for flag in FLAGS[:-1]):
                raise ValueError(f"Revalidation failed for {key}: {validated}")
            for name in ELECTRONIC:
                if not np.isclose(float(validated[name]), float(row[name]), rtol=1e-8):
                    raise ValueError(f"{name} drift for {key}")
            rows[key] = {
                **{name: manifest[key][name] for name in ("inchikey", "name", "smiles", "n_atoms")},
                "batch": "first_retry" if source != directory else batch,
                "original_failure": retry_manifest.get(key, {}).get("diagnosis", ""),
                "status": "ACCEPTED",
                **{name: float(row[name]) for name in ELECTRONIC},
                **dict.fromkeys(FLAGS, True),
                "original_input_sha256": manifest[key]["inp_sha256"],
                "output_sha256": digest,
                "source_output": output.relative_to(ROOT).as_posix(),
            }
    if set(rows) != set(manifest) or {
        k for k, r in rows.items() if r["batch"] in {"retry", "final"}
    } != set(retry_manifest):
        raise ValueError(f"Incomplete 67/67 ORCA acceptance: {len(rows)}")
    return rows


def design(values, arm_features):
    allowed = set(X0 + ELECTRONIC)
    if set(arm_features) - allowed:
        raise ValueError("Unapproved feature")
    return np.asarray([[row[name] for name in arm_features] for row in values], dtype=float)


def score(y, prediction, training_mean):
    result = historical.score(y, prediction, training_mean)
    for name in (
        "pearson",
        "spearman",
        "kendall",
        "observed_on_predicted_slope",
        "prediction_on_observed_slope",
        "residual_vs_observed_pearson",
    ):
        result[name] = None
    if len(y) >= 2 and np.ptp(y) > 0:
        result["prediction_on_observed_slope"] = float(np.polyfit(y, prediction, 1)[0])
        residual = prediction - y
        if np.ptp(residual) > 0:
            result["residual_vs_observed_pearson"] = float(pearsonr(y, residual).statistic)
        if np.ptp(prediction) > 0:
            result.update(
                pearson=float(pearsonr(y, prediction).statistic),
                spearman=float(spearmanr(y, prediction).statistic),
                kendall=float(kendalltau(y, prediction).statistic),
                observed_on_predicted_slope=float(np.polyfit(prediction, y, 1)[0]),
            )
    return result


def applicability(train, test):
    scale = train.std(axis=0)
    scale[scale == 0] = 1
    reference = cdist(train / scale, train / scale)
    np.fill_diagonal(reference, np.inf)
    threshold = float(np.quantile(reference.min(axis=1), 0.95))
    distances = cdist(test / scale, train / scale).min(axis=1)
    return threshold, distances


def grouped_gain(gain, groups):
    unique = np.unique(groups)
    result = {
        "mean": float(gain.mean()) if len(gain) else None,
        "clusters": len(unique),
        "ci95": None,
        "leave_one_cluster_out": {},
    }
    if len(unique) >= 2:
        result["leave_one_cluster_out"] = {
            str(group): float(gain[groups != group].mean()) for group in unique
        }
    if len(unique) >= 3:
        samples = np.random.default_rng(751).integers(len(unique), size=(5000, len(unique)))
        grouped = [gain[groups == group] for group in unique]
        counts = np.asarray([len(block) for block in grouped])[samples].sum(axis=1)
        totals = np.asarray([block.sum() for block in grouped])[samples].sum(axis=1)
        result["ci95"] = np.quantile(totals / counts, [0.025, 0.975]).tolist()
    return result


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def chemical_family(smiles):
    """Group the frozen structures by functional class and salt cation scaffold."""
    from rdkit import Chem
    from rdkit.Chem import Lipinski

    molecule = Chem.MolFromSmiles(smiles)
    fragments = Chem.GetMolFrags(molecule, asMols=True)
    if len(fragments) > 1:
        cations = [f for f in fragments if Chem.GetFormalCharge(f) > 0]
        if not cations:
            return "other_multifragment"
        cation = cations[0]
        for name, smarts in (
            ("imidazolium", "[n+]1[c,n][c,n][c,n][c,n]1"),
            ("pyridinium", "[n+]1ccccc1"),
            ("cyclic_ammonium", "[N+;R]"),
            ("acyclic_ammonium", "[N+]"),
            ("phosphonium", "[P+]"),
            ("sulfonium", "[S+]"),
        ):
            if cation.HasSubstructMatch(Chem.MolFromSmarts(smarts)):
                return name
        return "other_cation"
    if molecule.GetNumHeavyAtoms() == 1:
        return "single_heavy_atom"
    for name, smarts in (
        ("sulfone", "[#6]S(=O)(=O)[#6]"),
        ("sulfoxide", "[#6]S(=O)[#6]"),
        ("amide", "[CX3](=[OX1])[NX3]"),
        ("nitrile", "[CX2]#[NX1]"),
        ("ester", "[#6][CX3](=[OX1])[OX2][#6]"),
        ("amino_alcohol", "[NX3].[OX2H]"),
        ("ketone", "[#6][CX3](=[OX1])[#6]"),
        ("alcohol_polyol", "[OX2H][CX4]"),
        ("ether_polyether", "[#6][OX2][#6]"),
        ("halocarbon", "[F,Cl,Br,I]"),
        ("aromatic_hydrocarbon", "[c]"),
    ):
        pattern = Chem.MolFromSmarts(smarts)
        if molecule.HasSubstructMatch(pattern):
            if name == "alcohol_polyol" and Lipinski.NumHDonors(molecule) > 1:
                return "polyol"
            return name
    return "other_neutral"


def run():
    rows = merge_acceptance()
    load = historical.baseline.load_csv
    core = historical.unique_by_identity(load(CORE), "CORE239")
    cohort = historical.unique_by_identity(
        [r for r in load(COHORT) if r["cohort"] == "NEW_MOLECULE_VALIDATED"], "cohort"
    )
    structures = historical.unique_by_identity(load(STRUCTURES), "structures")
    labels = historical.baseline.eps_near_298(
        [r for r in load(SCAN) if r["phase"].strip().casefold() == "liquid" and r["doi"].strip()]
    )
    if len(core) != 239 or set(core) & set(cohort) or set(cohort) != set(rows):
        raise ValueError("Frozen training or test cohort drift")

    train = []
    for key, row in core.items():
        features = historical.baseline.rdkit_features(row["smiles"])
        values = historical.electronic_values(row, core=True)
        if features is None or values is None or historical.finite(row["epsilon"]) is None:
            raise ValueError(f"CORE239 feature failure for {key}")
        train.append({**features, **dict(zip(ELECTRONIC, values, strict=True))})
    train_y = np.asarray([float(row["epsilon"]) for row in core.values()])
    test, predictions = [], []
    for key, row in rows.items():
        structure = structures[key]
        if (
            structure["identity_verified"].lower() != "true"
            or structure["inchikey_roundtrip"] != key
        ):
            raise ValueError(f"Unverified structure for {key}")
        features = historical.baseline.rdkit_features(structure["smiles"])
        if features is None:
            raise ValueError(f"Test structure feature failure for {key}")
        row["fragment_stratum"] = "salt" if features["n_fragments"] > 1 else "neutral"
        row["family"] = chemical_family(structure["smiles"])
        row["structural_encoding"] = (
            "neutral_fragment_pair"
            if row["family"] == "other_multifragment"
            else "explicit_ions"
            if row["fragment_stratum"] == "salt"
            else "single_fragment"
        )
        row["historical_family_hint"] = cohort[key]["family_hint"]
        label = labels.get(key)
        row["label_status"] = "ELIGIBLE" if label else "NO_NEAR_AMBIENT_PURE_LIQUID_LABEL"
        if label:
            _, epsilon, temperature, doi = label
            test.append({**features, **{k: row[k] for k in ELECTRONIC}})
            predictions.append(
                {
                    "inchikey": key,
                    "name": row["name"],
                    "family": row["family"],
                    "stratum": row["fragment_stratum"],
                    "structural_encoding": row["structural_encoding"],
                    "epsilon": epsilon,
                    "temperature_K": temperature,
                    "doi": doi,
                }
            )
    if sum(r["fragment_stratum"] == "neutral" for r in rows.values()) != 40:
        raise ValueError("Drift in the neutral/salt 40/27 split")
    y = np.asarray([row["epsilon"] for row in predictions])
    doi = np.asarray([row["doi"] for row in predictions])
    family = np.asarray([row["family"] for row in predictions])
    stratum = np.asarray([row["stratum"] for row in predictions])
    encoding = np.asarray([row["structural_encoding"] for row in predictions])
    fitted = {}
    thresholds = {}
    for arm, features in ARMS.items():
        xtr, xte = design(train, features), design(test, features)
        fitted[arm] = historical.baseline.fit_predict(xtr, train_y, xte)
        threshold, distances = applicability(xtr, xte)
        thresholds[arm] = threshold
        for row, prediction, distance in zip(predictions, fitted[arm], distances, strict=True):
            row[f"prediction_{arm}"] = float(prediction)
            row[f"ad_distance_{arm}"] = float(distance)
            row[f"in_ad_{arm}"] = bool(distance <= threshold)

    high_threshold = float(np.quantile(train_y, 0.75))
    masks = {
        "all": np.ones(len(y), dtype=bool),
        "neutral": stratum == "neutral",
        "salt": stratum == "salt",
        "high_epsilon": y >= high_threshold,
        "neutral_high_epsilon": (y >= high_threshold) & (stratum == "neutral"),
        "salt_high_epsilon": (y >= high_threshold) & (stratum == "salt"),
    }
    masks["salt_explicit_ions"] = encoding == "explicit_ions"
    masks["salt_neutral_fragment_pair"] = encoding == "neutral_fragment_pair"
    masks.update(
        {
            f"{group}:{name}": (family == name) & (stratum == group)
            for group, name in sorted(set(zip(stratum, family, strict=True)))
        }
    )
    results = {}
    for group, mask in masks.items():
        metrics = {a: score(y[mask], pred[mask], train_y.mean()) for a, pred in fitted.items()}
        gains = {}
        for contrast in CONTRASTS:
            before, after = contrast.split(":")
            gain = np.abs(fitted[before][mask] - y[mask]) - np.abs(fitted[after][mask] - y[mask])
            gains[contrast] = {
                "doi": grouped_gain(gain, doi[mask]),
                "family": grouped_gain(gain, family[mask]),
            }
        results[group] = {
            "metrics": metrics,
            "contrasts": gains,
            "in_ad": {
                a: sum(
                    bool(row[f"in_ad_{a}"])
                    for row, keep in zip(predictions, mask, strict=True)
                    if keep
                )
                for a in ARMS
            },
        }
    inputs = (
        ORIGINAL,
        ORIGINAL_LEDGER,
        RETRY / "manifest.json",
        RETRY / "acceptance_snapshot_20261129.json",
        FINAL / "acceptance_snapshot_20261129.json",
        CORE,
        SCAN,
        COHORT,
        STRUCTURES,
        B100,
    )
    summary = {
        "coverage": {
            "requested": len(rows),
            "accepted": len(rows),
            "pure_liquid_labels": sum(key in labels for key in rows),
            "complete_electronic_descriptors": len(rows),
            "paired": len(predictions),
            "training": len(core),
            "neutral_requested": 40,
            "salt_requested": 27,
        },
        "training_inchikeys": sorted(core),
        "features": ARMS,
        "protocol": "CORE239 opt ORCA; Ridge alpha 1; training-only scaling; frozen common test labels",
        "label_protocol": "Pure liquid static ThermoML with DOI, nearest to 298.15 K within 10 K",
        "high_epsilon_threshold_training_q75": high_threshold,
        "ad_training_leave_one_out_nn_q95": thresholds,
        "ad_note": "Standardized Euclidean nearest training sample; salt performance is extrapolative.",
        "results": results,
        "descriptor_spearman": {
            group: float(
                spearmanr(
                    [r["dipole_D"] for r, keep in zip(test, mask, strict=True) if keep],
                    [r["polarizability_au"] for r, keep in zip(test, mask, strict=True) if keep],
                ).statistic
            )
            for group, mask in masks.items()
            if group in {"all", "neutral", "salt"}
        },
        "b100_historical": {
            "method": "PySCF B3LYP/def2-SVP on GFN2-xTB geometries",
            "paired_comparison": read_json(B100)["paired_comparison"],
            "scope": "Within-domain cross-validation, dipole replacement, 235 pairs.",
        },
        "source_sha256": {p.relative_to(ROOT).as_posix(): sha(p) for p in inputs},
    }
    OUT.mkdir(parents=True, exist_ok=True)
    write_csv(OUT / "orca_acceptance_ledger.csv", list(rows.values()))
    write_csv(OUT / "paired_predictions.csv", predictions)
    (OUT / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )
    print(json.dumps(summary["coverage"]))


if __name__ == "__main__":
    run()
