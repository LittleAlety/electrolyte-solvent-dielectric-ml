"""Pre-result fixed current-cohort L1 experiment; evaluation needs external review.

Preparation reads frozen volumes only. No volume embedding or model fit occurs.
This partial-cohort exploratory experiment cannot establish project completion.
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
import scipy
import sklearn
from rdkit import Chem, rdBase

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = Path("outputs/b773_corrected_transfer/common_cohort_20261214_attempts")
OUT = Path("outputs/b779_multiscale_evaluation/l1_current_20261216_v1")
HELPER = Path("scripts/b773_corrected_transfer/run_common_cohort.py")
HELPER_SHA = "115eceec36b3c46ed7d879f2f05de284f574708fb295724836036a695f4f831e"
BASELINE_REVIEW_SHA = "c5f7088f2466e174decfbbef5a9a90c9d02b5929a67b907d97c861d3a71177c8"
PRIMARY = ["size_asymmetry_AV", "charge_density_cat", "charge_density_an"]
SECONDARY = ["cat_vol_vdw_A3", "an_vol_vdw_A3", "size_asymmetry_AV",
             "charge_density_cat", "charge_density_an", "cat_hbd", "an_hbd",
             "cat_hba", "an_hba", "cat_tpsa", "an_tpsa", "cat_rot", "an_rot"]
SEEDS = list(range(7730, 7735))
ATOL, RTOL = 1e-10, 1e-12


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def canonical(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def load(path):
    return json.loads(Path(path).read_bytes())


def dump(path, value):
    with Path(path).open("x", encoding="utf8", newline="\n") as stream:
        stream.write(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def runtime():
    return {"python": sys.version, "executable": str(Path(sys.executable).resolve()),
            "executable_sha256": sha(sys.executable), "numpy": np.__version__,
            "scipy": scipy.__version__, "sklearn": sklearn.__version__,
            "rdkit": rdBase.rdkitVersion}


def helpers(root=ROOT):
    """Import the reviewed module unchanged, retaining its exact function objects."""
    path = Path(root) / HELPER
    require(sha(path) == HELPER_SHA, "Frozen helper source drift")
    folder = str(path.parent)
    if folder not in sys.path:
        sys.path.insert(0, folder)
    spec = importlib.util.spec_from_file_location("b779_frozen_common_20261216", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def unique(rows, key):
    result = {}
    for row in rows:
        require(row[key] and row[key] not in result, f"Ambiguous or empty {key}")
        result[row[key]] = row
    return result


def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def noise(salt, seed, dimensions):
    require(seed in SEEDS and dimensions in (3, 13), "Unexpected noise definition")
    key = int.from_bytes(hashlib.sha256(
        f"b779-l1-noise-v1|{dimensions}|{seed}|{salt}".encode()).digest()[:8], "little")
    return np.random.default_rng(key).normal(size=dimensions).tolist()


def joined_rows(rows, descriptors, identities):
    """Exact identity join; graph validation never calls a volume routine."""
    desc, ident = unique(descriptors, "inchikey"), unique(identities, "inchikey")
    unique(rows, "measurement_id")
    result, graph_audit = [], {}
    for row in rows:
        key = row["inchikey"]
        require(key in desc and key in ident, "Missing exact-key L1/graph join")
        d, graph = desc[key], ident[key]
        require(graph["structural_encoding"] == "explicit_ions", "Graph is not explicit ions")
        mol = Chem.MolFromSmiles(graph["frozen_smiles"])
        require(mol is not None and Chem.MolToInchiKey(mol) == key
                and graph["reconstructed_inchikey"] == key, "Graph key mismatch")
        fragments = Chem.GetMolFrags(mol, asMols=True)
        require(len(fragments) == 2 and sorted(Chem.GetFormalCharge(f) for f in fragments) == [-1, 1]
                and Chem.GetFormalCharge(mol) == 0, "Single-ion/neutrality graph failure")
        for side, charge in (("cations", 1), ("anions", -1)):
            ions = json.loads(graph[side])
            require(len(ions) == 1 and ions[0]["count"] == 1 and ions[0]["charge"] == charge,
                    "Ion multiplicity/charge failure")
            ion = Chem.MolFromSmiles(ions[0]["smiles"])
            fragment = next(f for f in fragments if Chem.GetFormalCharge(f) == charge)
            require(ion is not None and Chem.GetFormalCharge(ion) == charge
                    and Chem.MolToInchiKey(ion) == ions[0]["key"] == Chem.MolToInchiKey(fragment),
                    "Ion graph identity mismatch")
            family = "cation_family" if charge == 1 else "anion_family"
            require(row[family] == graph[family] == d[family] == ions[0]["family"], "Family mismatch")
        vals = {c: float(d[c]) for c in SECONDARY}
        require(all(math.isfinite(v) for v in vals.values()), "Nonfinite L1 descriptor")
        vc, va = vals["cat_vol_vdw_A3"], vals["an_vol_vdw_A3"]
        require(vc > 0 and va > 0 and vc == round(vc, 2) and va == round(va, 2),
                "Frozen volumes must be positive two-decimal values")
        require(vals[PRIMARY[0]] == round(abs(vc-va)/(vc+va), 4)
                and vals[PRIMARY[1]] == round(1/vc, 5)
                and vals[PRIMARY[2]] == round(1/va, 5), "Frozen-volume formula mismatch")
        numeric = {k: v for k, v in row["numeric"].items() if k.startswith("X0_")}
        require(all(math.isfinite(float(v)) for v in numeric.values()), "Nonfinite L0")
        numeric.update(vals)
        for dim in (3, 13):
            for seed in SEEDS:
                numeric.update({f"noise_{dim}_{seed}_{i}": v
                                for i, v in enumerate(noise(key, seed, dim))})
        result.append({**copy.deepcopy(row), "numeric": numeric})
        graph_audit[key] = {"inchikey": key, "frozen_smiles": graph["frozen_smiles"],
                            "neutrality": 0, "charges": [1, -1], "counts": [1, 1],
                            "cation_family": graph["cation_family"], "anion_family": graph["anion_family"],
                            "formula_check": "ROUND_AV4_1_OVER_V5_FROM_FROZEN_VOLUME2_PASS"}
    return result, graph_audit


def fold_plan(rows, module):
    plans = []
    for split, group, train, test in module.fold_definitions(rows):
        salts = sorted({rows[i]["inchikey"] for i in train})
        test_salts = sorted({rows[i]["inchikey"] for i in test})
        require(not ({rows[i]["experiment_id"] for i in train}
                     & {rows[i]["experiment_id"] for i in test}), "Experiment purge failure")
        if "NOVEL_SALT" in split or split == "LEAVE_SALT_OUT":
            require(not set(salts) & set(test_salts), "Novel salt purge failure")
        plans.append({"split": split, "held_out": group, "train_indices": train, "test_indices": test,
                      "train_measurement_ids": [rows[i]["measurement_id"] for i in train],
                      "test_measurement_ids": [rows[i]["measurement_id"] for i in test],
                      "train_salts": salts, "test_salts": test_salts,
                      "status": "EVALUATED" if len(salts) >= 2 else "NOT_TESTABLE_TRAIN_LT2_SALTS"})
    return plans


def prepare(output, root=ROOT):
    root, output = Path(root).resolve(), Path(output)
    require(not output.exists(), "Immutable preparation output already exists")
    sources = {}

    def pin(path, expected=None):
        path = Path(path).resolve()
        digest = sha(path)
        require(expected is None or digest == expected, f"Source drift: {path}")
        require(str(path) not in sources or sources[str(path)] == digest, "Conflicting source pin")
        sources[str(path)] = digest
        return path

    review = load(pin(root / BASE / "independent_review.json", BASELINE_REVIEW_SHA))
    require(review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS", "Baseline review missing")
    for relative, digest in review["package_hashes"].items():
        pin(root / BASE / relative, digest)
    for relative, digest in review["code_hashes"].items():
        pin(root / relative, digest)
    old_protocol = load(root / BASE / "prepared_v1/protocol.json")
    require(all(runtime()[k] == v for k, v in old_protocol["versions"].items()),
            "Runtime differs from frozen A0 baseline")
    old_data = load(pin(root / BASE / "prepared_v1/prepared.json", old_protocol["prepared_sha256"]))
    for path, digest in old_data["source_hashes"].items():
        pin(path, digest)
    pin(root / HELPER, HELPER_SHA)
    pin(__file__)
    for relative in ("scripts/b774_ionic_descriptors/build_ionic_descriptors.py",
                     "scripts/b761_ionic_representation/build_representation.py"):
        pin(root / relative)
    desc = pin(root / "outputs/b774_ionic_descriptors/ionic_multiscale_descriptors_v77.csv")
    ident = pin(root / "outputs/b761_ionic_representation/identity_audit.csv")
    rows, audit = joined_rows(old_data["rows"], read_csv(desc), read_csv(ident))
    require(len(rows) == 19 and len(audit) == 14, "Current frozen cohort differs")
    module = helpers(root)
    base = old_data["columns"]["A0"]
    require(all(set(base) == {k for k in row["numeric"] if k.startswith("X0_")} for row in rows),
            "L0 columns drift")
    columns = {"L0": base, "L0_L1_PRIMARY": base + PRIMARY, "L0_L1_SECONDARY": base + SECONDARY}
    for dim in (3, 13):
        for seed in SEEDS:
            columns[f"L0_NOISE_{dim}_{seed}"] = base + [f"noise_{dim}_{seed}_{i}" for i in range(dim)]
    plans = fold_plan(rows, module)
    baseline_folds = load(root / BASE / "results_v1/folds.json")
    require(len(plans) == len(baseline_folds) == 39 and len({p["split"] for p in plans}) == 7
            and sum(p["status"] == "EVALUATED" for p in plans) == 36, "Frozen fold counts changed")
    for plan, prior in zip(plans, baseline_folds, strict=True):
        require(all(plan[k] == prior[k] for k in plan if k not in ("train_indices", "test_indices")),
                "Baseline fold membership differs")
    order = load(root / BASE / "results_v1/measurement_order.json")
    require(all(all(row[k] == old[k] for k in old) for row, old in zip(rows, order, strict=True)),
            "Frozen measurement order changed")
    data = {"schema": "b779.l1.prepared/20261216", "rows": rows, "columns": columns,
            "folds": plans, "graph_audit": audit, "source_hashes": sources,
            "baseline_directory": str(root / BASE), "original_rows_sha256": canonical(old_data["rows"])}
    protocol = {"schema": "b779.l1.protocol/20261216", "status": "PREPARED_PENDING_INDEPENDENT_IMPLEMENTATION_REVIEW",
                "scope": "EXPLORATORY_CURRENT14_PARTIAL_COHORT_NO_COMPLETION_CLAIM",
                "rows": 19, "salts": 14, "arms": columns, "primary": PRIMARY, "secondary": SECONDARY,
                "physical_selection": "Three pre-result physical role features, no response/residual/direction selection; all13 fixed secondary regardless direction.",
                "noise": {"seeds": SEEDS, "dimensions": [3, 13], "salt_shared": True,
                          "definition": "b779-l1-noise-v1|dimensions|seed|canonical-salt SHA256 first8 little-endian seeds numpy.default_rng normal",
                          "report_all": True, "role": "diagnostic controls; no positive completion gate or best-seed choice"},
                "alpha_grid": list(module.ALPHAS), "scaling": "StandardScaler inside inner GroupKFold Pipeline",
                "inner_splits": "min(4, number training salts); no row CV", "fold_count": 39,
                "evaluated_folds": 36, "not_testable_folds": 3, "split_count": 7,
                "estimands": ["row_weighted", "salt_equal", "source_equal_within_salt_equal"],
                "intervals": "Frozen contrast: prediction-fixed whole-cluster2000 resamples seed773; absent below3clusters",
                "contrasts": "Primary and secondary vs L0; each vs all five matching-dimension controls. All contrasts reported, no model selection.",
                "baseline_replay": {"atol": ATOL, "rtol": RTOL, "alpha": "exact", "inner_folds": "exact",
                                    "checks": ["measurement_order", "fold_membership", "prediction_mask", "all_A0_predictions", "all_A0_inner_scores"]},
                "constant_columns": {arm: [c for c in cols if np.ptp([r["numeric"][c] for r in rows]) == 0]
                                     for arm, cols in columns.items()},
                "runtime": runtime(), "helper_sha256": HELPER_SHA,
                "source_hashes_sha256": canonical(sources),
                "review_policy": "External exact review file SHA from caller; review binds generator/protocol/prepared/runtime/source hashes before same-process fit. Program cannot self-approve."}
    require(all(sha(p) == digest for p, digest in sources.items()), "Source drift during preparation")
    output.mkdir(parents=True)
    dump(output / "prepared.json", data)
    protocol["prepared_sha256"] = sha(output / "prepared.json")
    dump(output / "protocol.json", protocol)
    return protocol


def validate(prepared, protocol_sha):
    prepared = Path(prepared)
    require(protocol_sha and sha(prepared / "protocol.json") == protocol_sha, "External protocol hash mismatch")
    protocol = load(prepared / "protocol.json")
    require(sha(prepared / "prepared.json") == protocol["prepared_sha256"], "Prepared drift")
    data = load(prepared / "prepared.json")
    require(canonical(data["source_hashes"]) == protocol["source_hashes_sha256"], "Source map drift")
    require(all(sha(p) == digest for p, digest in data["source_hashes"].items()), "Runtime source drift")
    require(runtime() == protocol["runtime"], "Runtime version drift")
    require(data["columns"] == protocol["arms"], "Arm drift")
    require(fold_plan(data["rows"], helpers()) == data["folds"], "Fold drift")
    return data, protocol


def compare_baseline(predictions, folds, data):
    baseline = Path(data["baseline_directory"]) / "results_v1"
    prior_predictions, prior_folds = load(baseline / "predictions.json"), load(baseline / "folds.json")
    require(set(predictions) == set(prior_predictions), "Baseline split drift")
    for split, arms in predictions.items():
        actual = np.array([np.nan if x is None else x for x in arms["L0"]])
        prior = np.array([np.nan if x is None else x for x in prior_predictions[split]["A0"]])
        require(np.array_equal(np.isfinite(actual), np.isfinite(prior)) and
                np.allclose(actual, prior, atol=ATOL, rtol=RTOL, equal_nan=True), "Baseline prediction drift")
    require(len(folds) == len(prior_folds), "Baseline fold count drift")
    for actual, prior in zip(folds, prior_folds, strict=True):
        for key in ("split", "held_out", "train_measurement_ids", "test_measurement_ids", "status"):
            require(actual[key] == prior[key], f"Baseline fold drift: {key}")
        if actual["status"] == "EVALUATED":
            a, b = actual["fits"]["L0"], prior["fits"]["A0"]
            require(a["alpha"] == b["alpha"] and a["inner_folds"] == b["inner_folds"]
                    and np.allclose(a["candidate_inner_mae"], b["candidate_inner_mae"], atol=ATOL, rtol=RTOL),
                    "Baseline tuning drift")


def evaluate(prepared, output, review_path=None, review_sha=None):
    """Dormant until an independently issued exact implementation review is supplied."""
    require(review_path is not None and review_sha, "External implementation review required before fits")
    require(sha(review_path) == review_sha, "External review hash mismatch")
    review = load(review_path)
    require(review.get("verdict") == "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            and review.get("authorize_evaluation") is True, "External implementation approval absent")
    data, protocol = validate(prepared, review.get("protocol_sha256"))
    require(review.get("generator_sha256") == sha(__file__)
            and review.get("prepared_sha256") == protocol["prepared_sha256"]
            and review.get("runtime_sha256") == canonical(runtime())
            and review.get("source_hashes_sha256") == canonical(data["source_hashes"]), "External review binding mismatch")
    output = Path(output)
    require(not output.exists(), "Immutable evaluation output already exists")
    module = helpers()
    rows, columns = data["rows"], data["columns"]
    predictions = {p["split"]: {arm: [None]*len(rows) for arm in columns} for p in data["folds"]}
    folds = copy.deepcopy(data["folds"])
    for arm, cols in columns.items():
        x = np.array([[r["numeric"][c] for c in cols] for r in rows])
        y = np.array([float(r["value"]) for r in rows])
        for fold in folds:
            if fold["status"] != "EVALUATED":
                continue
            train, test = fold["train_indices"], fold["test_indices"]
            pred, fit = module.fit_nested(x[train], y[train], x[test], [rows[i]["inchikey"] for i in train])
            fold.setdefault("fits", {})[arm] = fit
            for i, value in zip(test, pred, strict=True):
                predictions[fold["split"]][arm][i] = float(value)
        if arm == "L0":
            compare_baseline(predictions, folds, data)
    contrasts = {}
    pairs = [("L0", arm) for arm in ("L0_L1_PRIMARY", "L0_L1_SECONDARY")]
    pairs += [(f"L0_NOISE_{dim}_{seed}", arm) for dim, arm in ((3, "L0_L1_PRIMARY"), (13, "L0_L1_SECONDARY")) for seed in SEEDS]
    for split, arms in predictions.items():
        arrays = {a: np.array([np.nan if v is None else v for v in values]) for a, values in arms.items()}
        contrasts[split] = {f"{candidate}_VS_{ref}": module.contrast(rows, arrays[ref], arrays[candidate]) for ref, candidate in pairs}
    validate(prepared, review["protocol_sha256"])
    output.mkdir(parents=True)
    dump(output / "predictions.json", predictions)
    dump(output / "folds.json", folds)
    dump(output / "contrasts.json", {"status": "EXPLORATORY_PARTIAL_NO_COMPLETION_CLAIM", "contrasts": contrasts,
                                     "review_sha256": review_sha, "protocol_sha256": review["protocol_sha256"]})
    return contrasts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("prepare", "validate", "evaluate"), default="prepare")
    parser.add_argument("--output", type=Path, default=ROOT / OUT / "prepared_v1")
    parser.add_argument("--prepared", type=Path)
    parser.add_argument("--protocol-sha256")
    parser.add_argument("--review", type=Path)
    parser.add_argument("--review-sha256")
    args = parser.parse_args()
    if args.mode == "prepare":
        print(json.dumps(prepare(args.output)))
    elif args.mode == "validate":
        require(args.prepared is not None, "--prepared required")
        validate(args.prepared, args.protocol_sha256)
        print("VALIDATED_NO_FITS")
    else:
        require(args.prepared is not None, "--prepared required")
        evaluate(args.prepared, args.output, args.review, args.review_sha256)
