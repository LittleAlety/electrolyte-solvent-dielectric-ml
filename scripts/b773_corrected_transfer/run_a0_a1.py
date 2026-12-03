"""Audited historical A0/A1 diagnostic with salt-grouped nested validation.

Historical electronic descriptors remain quarantined and are used only in this
diagnostic comparison. Results are written to a versioned directory.
"""

from __future__ import annotations

import csv
import json
import math
import sys
from collections import Counter, defaultdict
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
from sklearn.linear_model import Ridge
from sklearn.model_selection import GridSearchCV, GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts/b762_ionic_transfer"))
from evaluate import source_components

OUT = REPO_ROOT / "outputs/b773_corrected_transfer/a0_a1_audited"
LABELS = REPO_ROOT / "data/ionic_database/normalized/measurements.csv"
LEDGER = REPO_ROOT / "outputs/b751_transfer/orca_acceptance_ledger.csv"
IDENT = REPO_ROOT / "outputs/b761_ionic_representation/identity_audit.csv"
THRESHOLD = 1.0
L0_KEYS = [
    "heavy",
    "mw",
    "n_rings",
    "n_rot",
    "fsp3",
    "n_arom",
    "n_hetero",
    "n_halogen",
    "hbd",
    "hba",
    "tpsa",
]


def load_csv(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def fnum(value):
    try:
        number = float(value)
        return number if math.isfinite(number) else None
    except (ValueError, TypeError):
        return None


def whole_salt_feats(smiles):
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors

    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        return None
    return {
        "heavy": molecule.GetNumHeavyAtoms(),
        "mw": Descriptors.MolWt(molecule),
        "n_rings": rdMolDescriptors.CalcNumRings(molecule),
        "n_rot": rdMolDescriptors.CalcNumRotatableBonds(molecule),
        "fsp3": rdMolDescriptors.CalcFractionCSP3(molecule),
        "n_arom": sum(atom.GetIsAromatic() for atom in molecule.GetAtoms()),
        "n_hetero": sum(atom.GetSymbol() not in ("C", "H") for atom in molecule.GetAtoms()),
        "n_halogen": sum(
            atom.GetSymbol() in ("F", "Cl", "Br", "I") for atom in molecule.GetAtoms()
        ),
        "hbd": rdMolDescriptors.CalcNumHBD(molecule),
        "hba": rdMolDescriptors.CalcNumHBA(molecule),
        "tpsa": rdMolDescriptors.CalcTPSA(molecule),
    }


def ridge_fit_predict(Xtr, ytr, Xte, alphas=(0.1, 1.0, 10.0, 100.0), groups=None):
    groups = np.arange(len(ytr)) if groups is None else np.asarray(groups)
    if len(set(groups)) < 2:
        raise ValueError("At least two training salt groups are required for inner CV")
    model = make_pipeline(StandardScaler(), Ridge())
    search = GridSearchCV(
        model,
        {"ridge__alpha": list(alphas)},
        scoring="neg_mean_absolute_error",
        cv=GroupKFold(n_splits=min(4, len(set(groups)))),
    )
    search.fit(Xtr, ytr, groups=groups)
    return search.predict(Xte)


def loo_salt(salt_of, X, y):
    predictions = np.full(len(y), np.nan)
    for salt in dict.fromkeys(salt_of):
        test = np.array([value == salt for value in salt_of])
        train = ~test
        if len(set(np.asarray(salt_of)[train])) < 2:
            continue
        predictions[test] = ridge_fit_predict(
            X[train], y[train], X[test], groups=np.asarray(salt_of)[train]
        )
    return predictions


def cohort(labels, identities, ledger):
    aliases = {}
    for row in identities:
        for alias in (row["inchikey"], row.get("salt_id", "")):
            if alias:
                aliases[alias] = row
    ledger = {row["inchikey"]: row for row in ledger}
    selected, excluded = [], []
    for label in labels:
        matches = [
            aliases[alias]
            for alias in (label.get("frozen_inchikey", ""), label.get("salt_id", ""))
            if alias in aliases
        ]
        identity = matches[0] if matches else None
        reason = ""
        if len({row["inchikey"] for row in matches}) > 1:
            reason = "CONFLICTING_IDENTITY_ALIASES"
        elif label.get("endpoint_id") != "EPS_RELAX_0":
            reason = "WRONG_ENDPOINT"
        elif label.get("admission") != "ADMITTED":
            reason = "LABEL_NOT_ADMITTED"
        elif label.get("system_type") != "pure_ionic_liquid":
            reason = "WRONG_SYSTEM_TYPE"
        elif label.get("phase") != "liquid":
            reason = "LIQUID_PHASE_UNVERIFIED"
        elif identity is None:
            reason = "NO_FROZEN_IDENTITY"
        elif identity["structural_encoding"] != "explicit_ions":
            reason = "IDENTITY_NOT_EXPLICIT_IONS"
        elif "IDENTITY_CONFLICT" in identity["source_label_identity_status"]:
            reason = "LABEL_STRUCTURE_CONFLICT"
        elif fnum(label.get("T_K")) is None or abs(float(label["T_K"]) - 298.15) > 5:
            reason = "OUTSIDE_TEMPERATURE_WINDOW"
        elif fnum(label.get("value")) is None or float(label["value"]) <= 0:
            reason = "INVALID_TARGET"
        if not reason:
            key = identity["inchikey"]
            historical = ledger.get(key, {})
            dipole, alpha = (
                fnum(historical.get("dipole_D")),
                fnum(historical.get("polarizability_au")),
            )
            structure = whole_salt_feats(identity["frozen_smiles"])
            if dipole is None or dipole < 0 or alpha is None or alpha <= 0 or structure is None:
                reason = "MISSING_OR_INVALID_FEATURE"
        if reason:
            excluded.append(
                {
                    "measurement_id": label.get("measurement_id", ""),
                    "doi": label.get("doi", ""),
                    "reason": reason,
                }
            )
            continue
        selected.append(
            {
                **label,
                "inchikey": key,
                "identity_review_status": identity["source_label_identity_status"],
                "cation_family": identity["cation_family"],
                "anion_family": identity["anion_family"],
                "features": [structure[name] for name in L0_KEYS] + [dipole, alpha],
            }
        )
    for row, group in zip(selected, source_components(selected), strict=True):
        row["source_cluster"] = group
    return selected, excluded


def mean_by_group(values, groups):
    bins = defaultdict(list)
    for value, group in zip(values, groups, strict=True):
        bins[group].append(value)
    return {key: float(np.mean(data)) for key, data in bins.items()}


def describe(rows, p0, p1):
    target = np.array([float(row["value"]) for row in rows])
    keep = np.isfinite(p0) & np.isfinite(p1)
    paired = [row for row, valid in zip(rows, keep, strict=True) if valid]
    if not paired:
        return {"status": "NOT_TESTABLE", "n_rows": len(rows), "evaluated_rows": 0}
    error0, error1 = np.abs(p0[keep] - target[keep]), np.abs(p1[keep] - target[keep])
    delta = error1 - error0
    salts = [row["inchikey"] for row in paired]
    sources = [row["source_cluster"] for row in paired]
    rng = np.random.default_rng(773)
    intervals = {}
    for name, groups in [("salt", salts), ("source", sources)]:
        levels = sorted(set(groups))
        if len(levels) < 3:
            intervals[name] = None
            continue
        sums = np.array([delta[np.array(groups) == key].sum() for key in levels])
        counts = np.array([np.sum(np.array(groups) == key) for key in levels])
        draws = rng.integers(0, len(levels), size=(2000, len(levels)))
        boot = sums[draws].sum(axis=1) / counts[draws].sum(axis=1)
        intervals[name] = np.quantile(boot, [0.025, 0.975]).tolist()
    source_maes = []
    for errors in (error0, error1):
        salt_source = mean_by_group(errors, list(zip(sources, salts, strict=True)))
        source_maes.append(
            float(
                np.mean(
                    list(
                        mean_by_group(
                            list(salt_source.values()), [key[0] for key in salt_source]
                        ).values()
                    )
                )
            )
        )
    difference = float(delta.mean())
    return {
        "status": "EXPLORATORY_HISTORICAL_DESCRIPTOR_DIAGNOSTIC",
        "n_rows": len(rows),
        "evaluated_rows": len(paired),
        "n_salts": len(set(salts)),
        "n_source_clusters": len(set(sources)),
        "n_teams": len({row["team_id"] for row in paired}),
        "mae_A0": float(error0.mean()),
        "mae_A1": float(error1.mean()),
        "delta_mae_A1_minus_A0": difference,
        "salt_equal_MAE": [
            float(np.mean(list(mean_by_group(e, salts).values()))) for e in (error0, error1)
        ],
        "source_equal_salt_equal_MAE": source_maes,
        "paired_salt_bootstrap_ci95": intervals["salt"],
        "paired_source_bootstrap_ci95": intervals["source"],
        "threshold": THRESHOLD,
        "verdict": (
            "POINT_WEIGHTED_THRESHOLD_CROSSED_EXPLORATORY"
            if intervals["source"] is not None
            and intervals["source"][1] < 0
            and difference < -THRESHOLD
            else "NO_CONFIRMED_PRACTICAL_GAIN"
        ),
        "interval_scope": "Prediction-fixed whole-cluster resampling; parameter and fit uncertainty omitted",
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows, exclusions = cohort(load_csv(LABELS), load_csv(IDENT), load_csv(LEDGER))
    predictions, folds, summaries = [], [], {}
    if not rows:
        raise ValueError("No eligible common-cohort rows")
    X = np.array([row["features"] for row in rows])
    y = np.array([float(row["value"]) for row in rows])
    salts = np.array([row["inchikey"] for row in rows])
    for split, field in [
        ("LEAVE_SALT_OUT", "inchikey"),
        ("LEAVE_SOURCE_OUT", "source_cluster"),
        ("LEAVE_SOURCE_OUT_NOVEL_SALT", "source_cluster"),
        ("LEAVE_CATION_FAMILY_OUT", "cation_family"),
        ("LEAVE_ANION_FAMILY_OUT", "anion_family"),
    ]:
        groups = np.array([row[field] for row in rows])
        p0, p1 = np.full(len(rows), np.nan), np.full(len(rows), np.nan)
        for group in dict.fromkeys(groups):
            test, train = groups == group, groups != group
            if split == "LEAVE_SOURCE_OUT_NOVEL_SALT":
                train &= ~np.isin(salts, salts[test])
            train_salts = sorted(set(salts[train]))
            folds.append(
                {
                    "split": split,
                    "held_out": str(group),
                    "train_salts": train_salts,
                    "test_salts": sorted(set(salts[test])),
                    "status": "EVALUATED"
                    if len(train_salts) >= 2
                    else "NOT_TESTABLE_TRAINING_COVERAGE",
                    "train_measurements": [
                        rows[i]["measurement_id"] for i in np.flatnonzero(train)
                    ],
                    "test_measurements": [rows[i]["measurement_id"] for i in np.flatnonzero(test)],
                }
            )
            if len(train_salts) < 2:
                continue
            p0[test] = ridge_fit_predict(
                X[train, : len(L0_KEYS)], y[train], X[test, : len(L0_KEYS)], groups=salts[train]
            )
            p1[test] = ridge_fit_predict(X[train], y[train], X[test], groups=salts[train])
        summaries[split] = describe(rows, p0, p1)
        for i, row in enumerate(rows):
            predictions.append(
                {
                    key: row[key]
                    for key in [
                        "measurement_id",
                        "inchikey",
                        "doi",
                        "team_id",
                        "source_cluster",
                        "cation_family",
                        "anion_family",
                        "value",
                        "T_K",
                    ]
                }
            )
            predictions[-1].update(
                split=split,
                identity_review_status=row["identity_review_status"],
                pred_A0=float(p0[i]) if np.isfinite(p0[i]) else "",
                pred_A1=float(p1[i]) if np.isfinite(p1[i]) else "",
            )
    for name, data in [("predictions.csv", predictions), ("exclusions.csv", exclusions)]:
        with (OUT / name).open("w", encoding="utf8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(data[0]) if data else ["measurement_id", "doi", "reason"])
            writer.writeheader()
            writer.writerows(data)
    summary = {
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "schema": "b773.a0_a1_audited/v2",
        "input_measurements": len(load_csv(LABELS)),
        "excluded_by_reason": dict(Counter(row["reason"] for row in exclusions)),
        "inner_cv": "GroupKFold by salt; scaling fitted inside each inner train; alpha grid 0.1/1/10/100",
        "comparisons": summaries,
        "interpretation": "Historical descriptors are quarantined diagnostic inputs. "
        "This does not establish the effect of corrected geometries.",
    }
    (OUT / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    (OUT / "folds.json").write_text(json.dumps(folds, indent=2) + "\n", encoding="utf8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
