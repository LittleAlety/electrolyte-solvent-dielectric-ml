"""Audit an independent source and fit a four-cell hydrogen-bond analysis."""

import json
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b740_expansion"))
sys.path.insert(0, str(ROOT / "scripts/b751_transfer"))
from analyze_mixture_dielectric import cm_f, find_text, load_csv, loc
from reassess_mixture_clusters import cluster_bootstrap
from rebuild_mixture_rule_comparison import summarize
from run_full_cohort_transfer import sha, write_csv

OUT = ROOT / "outputs/b752_mixture"
XML = OUT / "raw/acs.jced.8b00755.xml"
LEGACY = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
BASE = ROOT / "outputs/b740_expansion"
DOI = "10.1021/acs.jced.8b00755"
SPECS = {"Relative permittivity at zero frequency": "epsilon", "Mass density, kg/m3": "density"}


def pair(row):
    return tuple(sorted((row["ik1"], row["ik2"])))


def inverse_cm(value):
    if not 0 <= value < 1:
        raise ValueError("CM coordinate outside the liquid domain")
    return (1 + 2 * value) / (1 - value)


def load_independent():
    root = ET.parse(XML).getroot()
    if find_text(root, "sDOI").lower() != DOI:
        raise ValueError("Unexpected DOI")
    compounds = {}
    for element in root:
        if loc(element.tag) != "Compound":
            continue
        key = find_text(element, "sStandardInChIKey")
        mol = Chem.MolFromInchi(find_text(element, "sStandardInChI"))
        if mol is None or Chem.MolToInchiKey(mol) != key:
            raise ValueError(f"Compound identity mismatch: {key}")
        compounds[find_text(element, "nOrgNum")] = (key, mol)
    points = {}
    for ds in root:
        if loc(ds.tag) != "PureOrMixtureData":
            continue
        ids = [find_text(c, "nOrgNum") for c in ds if loc(c.tag) == "Component"]
        constraints = {
            kind: float(find_text(c, "nConstraintValue"))
            for c in ds
            if loc(c.tag) == "Constraint"
            for kind in ("eTemperature", "ePressure")
            if find_text(c, kind)
        }
        props = {
            find_text(p, "nPropNumber"): SPECS[find_text(p, "ePropName")]
            for p in ds
            if loc(p.tag) == "Property"
            and find_text(p, "ePropName") in SPECS
            and find_text(p, "ePropPhase") == "Liquid"
        }
        if not props:
            continue
        conditions = {
            find_text(v, "nVarNumber"): kind
            for v in ds
            if loc(v.tag) == "Variable"
            for kind in ("eTemperature", "ePressure")
            if find_text(v, kind)
        }
        composition = {
            find_text(v, "nVarNumber"): find_text(v, "nOrgNum")
            for v in ds
            if loc(v.tag) == "Variable" and find_text(v, "eComponentComposition") == "Mole fraction"
        }
        for values in ds:
            if loc(values.tag) != "NumValues":
                continue
            state = {
                **constraints,
                **{
                    conditions[find_text(v, "nVarNumber")]: float(find_text(v, "nVarValue"))
                    for v in values
                    if loc(v.tag) == "VariableValue" and find_text(v, "nVarNumber") in conditions
                },
            }
            if abs(state["eTemperature"] - 298.15) > 0.01 or abs(state["ePressure"] - 101.3) > 0.01:
                continue
            xs = {
                composition[find_text(v, "nVarNumber")]: float(find_text(v, "nVarValue"))
                for v in values
                if loc(v.tag) == "VariableValue" and find_text(v, "nVarNumber") in composition
            }
            if len(ids) == 1:
                key = (ids[0], "", 1.0)
            elif len(ids) == 2 and len(xs) == 1 and next(iter(xs)) in ids:
                x = xs[ids[0]] if ids[0] in xs else 1 - xs[ids[1]]
                key = (*ids, round(x, 9))
            else:
                raise ValueError(f"Ambiguous composition: {ids}, {xs}")
            record = points.setdefault(key, {})
            for pv in values:
                pid = find_text(pv, "nPropNumber")
                if loc(pv.tag) == "PropertyValue" and pid in props:
                    value = float(find_text(pv, "nPropValue"))
                    record.setdefault(props[pid], []).append(value)

    points = {
        key: {prop: float(np.mean(values)) for prop, values in record.items()}
        for key, record in points.items()
    }
    rows, exclusions = [], []
    for (i, j, x), record in points.items():
        if not j or "epsilon" not in record:
            continue
        e1, e2 = [points[k, "", 1.0]["epsilon"] for k in (i, j)]
        if any("density" not in points[k, "", 1.0] for k in (i, j)):
            exclusions.append(
                {
                    "pair": [compounds[k][0] for k in (i, j)],
                    "x1": x,
                    "epsilon": record["epsilon"],
                    "reason": "MISSING_SAME_DOI_PURE_DENSITY",
                }
            )
            continue
        v1, v2 = [
            Descriptors.MolWt(compounds[k][1]) * 1000 / points[k, "", 1.0]["density"]
            for k in (i, j)
        ]
        phi = x * v1 / (x * v1 + (1 - x) * v2)
        molar_volume = (
            x * Descriptors.MolWt(compounds[i][1]) + (1 - x) * Descriptors.MolWt(compounds[j][1])
        ) * 1000
        rows.append(
            {
                "doi": DOI,
                "T_K": 298.15,
                "ik1": compounds[i][0],
                "ik2": compounds[j][0],
                "x1": x,
                "phi1": phi,
                "epsilon_meas": record["epsilon"],
                "epsilon_linear": phi * e1 + (1 - phi) * e2,
                "epsilon_lichtenecker": e1**phi * e2 ** (1 - phi),
                "epsilon_cm_corrected": inverse_cm(phi * cm_f(e1) + (1 - phi) * cm_f(e2)),
                "V_m_1_cm3_mol": v1,
                "V_m_2_cm3_mol": v2,
                "excess_V_cm3_mol": (
                    molar_volume / record["density"] - x * v1 - (1 - x) * v2
                    if "density" in record
                    else None
                ),
            }
        )
    return rows, dict(compounds.values()), exclusions


def annotate(rows, molecules):
    results = []
    missing = Counter()
    for row in rows:
        a, b = pair(row)
        if a not in molecules or b not in molecules:
            missing.update(k for k in (a, b) if k not in molecules)
            continue
        da, db = [Lipinski.NumHDonors(molecules[k]) > 0 for k in (a, b)]
        aa, ab = [Lipinski.NumHAcceptors(molecules[k]) > 0 for k in (a, b)]
        x = float(row["x1"])
        if not 0 < x < 1:
            continue
        donor, acceptor = int(da or db), int(aa or ab)
        results.append(
            {
                "doi": row["doi"],
                "pair": f"{a}|{b}",
                "cell": f"{donor}{acceptor}",
                "HBD_present": donor,
                "HBA_present": acceptor,
                "cross_HBD_HBA": bool((da and ab) or (db and aa)),
                "temperature_K": float(row["T_K"]),
                "composition_balance": 4 * x * (1 - x),
                "volume_mismatch": abs(
                    np.log(float(row["V_m_1_cm3_mol"]) / float(row["V_m_2_cm3_mol"]))
                ),
                "epsilon_residual_linear": float(row["epsilon_meas"])
                - float(row["epsilon_linear"]),
            }
        )
    return results, dict(missing)


def factorial(rows):
    cells = {cell: [r for r in rows if r["cell"] == cell] for cell in ("00", "01", "10", "11")}
    coverage = {
        cell: {
            "points": len(items),
            "dois": len({r["doi"] for r in items}),
            "pairs": len({r["pair"] for r in items}),
            "mean_residual": float(np.mean([r["epsilon_residual_linear"] for r in items]))
            if items
            else None,
        }
        for cell, items in cells.items()
    }
    X = np.asarray(
        [
            [
                1,
                r["HBD_present"],
                r["HBA_present"],
                r["HBD_present"] * r["HBA_present"],
                r["temperature_K"] - 298.15,
                r["composition_balance"],
                r["volume_mismatch"],
            ]
            for r in rows
        ]
    )
    y = np.asarray([r["epsilon_residual_linear"] for r in rows])

    def fit(idx):
        b, _, rank, _ = np.linalg.lstsq(X[idx], y[idx], rcond=None)
        return b if rank == X.shape[1] else None

    coefficients = fit(np.arange(len(rows)))
    result = {
        "cells": coverage,
        "rank": int(np.linalg.matrix_rank(X)),
        "parameters": X.shape[1],
        "coefficients": coefficients.tolist() if coefficients is not None else None,
        "cross_complementarity_points": sum(r["cross_HBD_HBA"] for r in rows),
        "clusters": {},
    }
    for unit in ("doi", "pair"):
        keys = np.asarray([r[unit] for r in rows])
        blocks = [np.flatnonzero(keys == key) for key in np.unique(keys)]
        leave = [fit(np.flatnonzero(keys != key)) for key in np.unique(keys)]
        rng = np.random.default_rng(752)
        draws = (
            [
                fit(np.concatenate([blocks[i] for i in indices]))
                for indices in rng.integers(len(blocks), size=(2000, len(blocks)))
            ]
            if coefficients is not None
            else []
        )
        good = [b for b in draws if b is not None]
        result["clusters"][unit] = {
            "n": len(blocks),
            "full_rank_draws": len(good),
            "interaction_ci95": np.quantile(np.asarray(good)[:, 3], [0.025, 0.975]).tolist()
            if len(good) >= 1900
            else None,
            "leave_one_interaction": {
                str(key): float(b[3]) if b is not None else None
                for key, b in zip(np.unique(keys), leave, strict=True)
            },
        }
    return result


def run():
    baseline = load_csv(LEGACY)
    new, molecules, excluded = load_independent()
    old_dois = {r["doi"].lower() for r in baseline}
    old_pairs = {pair(r) for r in baseline}
    if DOI in old_dois or not new or not {pair(r) for r in new} - old_pairs:
        raise ValueError("Independent source or pair was not added")
    for path in (
        ROOT / "outputs/b700/orca_r2scan3c_opt_model.csv",
        BASE / "molecule_expansion/new_molecule_structures.csv",
    ):
        for row in load_csv(path):
            key = row["inchikey"]
            if key in molecules:
                continue
            mol = Chem.MolFromSmiles(row["smiles"])
            if mol is not None and Chem.MolToInchiKey(mol) == key:
                molecules[key] = mol
    for row in new:
        row["new_pair"] = pair(row) not in old_pairs
        row["association_class"] = (
            "PROTIC_PRESENT"
            if any(Lipinski.NumHDonors(molecules[k]) for k in pair(row))
            else "APROTIC_PAIR"
        )
        row["resid_vs_lichtenecker"] = row["epsilon_meas"] - row["epsilon_lichtenecker"]
    old_annotated, old_missing = annotate(baseline, molecules)
    new_annotated, new_missing = annotate(new, molecules)
    write_csv(OUT / "independent_mixture_points.csv", new)
    write_csv(OUT / "hbd_hba_design.csv", old_annotated + new_annotated)
    summary = {
        "independent_doi": DOI,
        "source_url": f"https://trc.nist.gov/ThermoML/{DOI}.html",
        "excluded_independent_points": excluded,
        "source_sha256": sha(XML),
        "legacy_sha256": sha(LEGACY),
        "original_counts": [len(baseline), len(old_pairs), len(old_dois)],
        "extended_counts": [
            len(baseline) + len(new),
            len(old_pairs | {pair(r) for r in new}),
            len(old_dois) + 1,
        ],
        "independent_source_metrics": summarize(new),
        "extended_metrics": summarize(baseline + new),
        "extended_hbd": {unit: cluster_bootstrap(baseline + new, unit) for unit in ("doi", "pair")},
        "baseline_factorial": factorial(old_annotated),
        "extended_factorial": factorial(old_annotated + new_annotated),
        "missing_structure_point_counts": {"baseline": old_missing, "new": new_missing},
        "excess_volume_n": sum(row["excess_V_cm3_mol"] is not None for row in new),
        "excess_enthalpy_n": 0,
        "factor_definition": "HBD/HBA presence on either component; cross-complementarity flagged separately.",
    }
    (OUT / "factorial_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
    print(summary["extended_counts"])


if __name__ == "__main__":
    run()
