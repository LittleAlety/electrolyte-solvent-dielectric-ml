"""Map current registered layer coverage, without fitting or changing admissions."""

import argparse
import csv
import hashlib
import importlib.util
import json
import math
from datetime import UTC, datetime
from pathlib import Path

from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = Path("outputs/b779_multiscale_evaluation/layer_coverage_20261215_v1")
ADMIT = Path("outputs/b772_multiconformer_orca/historical_attempt_acceptance_20261215_v1/candidate_v1/acceptance.json")
PREPARED = Path("outputs/b773_corrected_transfer/common_cohort_20261214_attempts/prepared_v1/prepared.json")
PROTOCOL = PREPARED.with_name("protocol.json")
PROTOCOL_SHA = "0da9f1dc0dc60ea7088fea5345d1799f439cd8ec552fa14867a5d7504ca03ed9"
VIEWS_SCRIPT = Path("scripts/b771_independent_data/register_ionic_views_20261215.py")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_csv(raw):
    import io

    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline="")))


def registered_l5_inventory(folder):
    """A new unregistered artifact requires review instead of an implicit zero."""
    folder = Path(folder)
    paths = sorted(path for path in folder.rglob("*") if path.is_file())
    expected = {"md_status.json", "md_capability_audit.json"}
    if {path.relative_to(folder).as_posix() for path in paths} != expected:
        raise ValueError("Unregistered or missing L5 artifacts require a new qualification review")
    status = json.loads((folder / "md_status.json").read_bytes())
    if status["status"] != "BLOCKED" or not status["results"].startswith("none;"):
        raise ValueError("Registered L5 status changed; do not assume no qualified records")
    return {"files": {path.name: sha(path) for path in paths},
            "qualified_records_in_registered_corpus": 0,
            "scope": "Current registered B778 repository corpus; not all external MD work",
            "historical_report_generated_at": status["generated_at_utc"],
            "current_live_software_installation_audited": False,
            "endpoint_requirement": status["method_requirement_if_unblocked"]}


def identity_keys(rows):
    keys = set()
    for row in rows:
        mol = Chem.MolFromSmiles(row["cation_smiles"] + "." + row["anion_smiles"])
        if (mol is None or sum(atom.GetFormalCharge() for atom in mol.GetAtoms()) != 0
                or Chem.MolToInchiKey(mol) != row["salt_id"]):
            raise ValueError("Source ion graph identity/electroneutrality mismatch")
        keys.add(row["salt_id"])
    return keys


def build(root, output):
    root, output = Path(root), Path(output)
    if output.exists():
        raise ValueError("Immutable layer map already exists")
    sources = {}

    def read(relative):
        path = root / relative
        raw = path.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if str(path.resolve()) in sources and sources[str(path.resolve())] != digest:
            raise ValueError("Source changed during layer mapping")
        sources[str(path.resolve())] = digest
        return raw

    def load(relative):
        return json.loads(read(relative))

    admission = load(ADMIT)
    previous = load("outputs/b772_multiconformer_orca/historical_attempt_acceptance_20261214_refresh_v1/candidate_v1/acceptance.json")
    assert admission["feature_rows"] == previous["feature_rows"]
    assert admission["formal_labels"] == previous["formal_labels"]
    raw_protocol = read(PROTOCOL)
    if hashlib.sha256(raw_protocol).hexdigest() != PROTOCOL_SHA:
        raise ValueError("Protocol hash mismatch")
    protocol = json.loads(raw_protocol)
    raw_prepared = read(PREPARED)
    if hashlib.sha256(raw_prepared).hexdigest() != protocol["prepared_sha256"]:
        raise ValueError("Prepared hash mismatch")
    prepared = json.loads(raw_prepared)
    minimum_train_salts = protocol["minimum_outer_training_salts"]
    assert minimum_train_salts == 2
    rows = prepared["rows"]
    formal = {row["inchikey"] for row in rows}
    features = {row["inchikey"]: row for row in admission["feature_rows"]}
    assert (len(rows), len(formal), len(features)) == (19, 14, 16)
    assert formal <= set(features)
    historical_layers = load("outputs/b779_multiscale_evaluation/layer_readiness.json")
    legacy = load("outputs/b779_multiscale_evaluation/b779_increment_summary.json")
    l1_columns = legacy["L1_added_features"]
    structural = {row["inchikey"]: row for row in
                  load_csv(read("outputs/b774_ionic_descriptors/ionic_multiscale_descriptors_v77.csv"))}
    assert len(structural) == 22
    l1_available = {key for key, row in structural.items()
                    if all(row.get(col) and math.isfinite(float(row[col])) for col in l1_columns)}
    assert formal <= l1_available
    spec = importlib.util.spec_from_file_location("coverage_ionic_views", root / VIEWS_SCRIPT)
    views = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(views)
    read(VIEWS_SCRIPT)
    for path in (root / views.BASE / views.CANDIDATE).iterdir():
        if path.is_file():
            read(path.relative_to(root))
    tables, bindings = views._sources(root)
    for binding in bindings.values():
        read(binding["path"])
    source_identities = identity_keys(tables["naka_context"]) | identity_keys(tables["primary_context"])
    liquid = views.load_view(root, "IONIC_LIQUID_PROPERTIES_V77")
    if any(row["source_row"]["salt_id"] not in source_identities for row in liquid):
        raise ValueError("Liquid source row lacks graph-verified identity")
    candidate_endpoints = {"DENSITY", "VISCOSITY", "REFRACTIVE_INDEX_SQUARED"}
    panels = {}
    for row in liquid:
        if (row["source_id"] != "naka_observables" or row["endpoint_id"] not in candidate_endpoints
                or "Separate instrument" not in row["source_row"]["independence_scope"]):
            continue
        key = (row["source_row"]["salt_id"], row["temperature_K"])
        panels.setdefault(key, []).append(row)
    panels = {key: records for key, records in panels.items()
              if {row["endpoint_id"] for row in records} == candidate_endpoints}
    matched = [row for row in rows if (row["inchikey"], row["T_K"]) in panels]
    matched_keys = sorted({row["inchikey"] for row in matched})
    matched_properties = [record for key, records in panels.items() if key[0] in matched_keys
                          for record in records]
    source_dois = sorted({record["doi"] for record in matched_properties})
    l5 = registered_l5_inventory(root / "outputs/b778_md_preflight")
    for name, digest in l5["files"].items():
        assert hashlib.sha256(read(f"outputs/b778_md_preflight/{name}")).hexdigest() == digest
    certificates = load("outputs/b779_multiscale_evaluation/final/closure_20261214_partial/candidate_v1/NOT_TESTABLE_CERTIFICATES.json")
    h3 = next(row for row in certificates if row["id"] == "H3_MATCHED_TERMS")
    assert h3["status"] == "NOT_TESTABLE" and len(h3["missing"]) == 3
    l3_available = {key for key in formal if features[key]["n_unique_minima"] >= 2}
    assert len(l3_available) == 14
    layers = {
        "L0": {"formal_salts_with_data": len(formal), "status": "FROZEN_A0_EVALUATED"},
        "L1": {"formal_salts_with_data": len(formal & l1_available), "source_table_salts": len(structural),
               "status": "STRUCTURAL_ROLE_FEATURES_AVAILABLE_NOT_REFIT_ON_CURRENT14",
               "columns": l1_columns, "limit": "vdW structure and formal-charge/volume proxies; not measured liquid volumes or partial charges"},
        "L2": {"formal_salts_with_data": len(formal), "gas_salts": len(features),
               "status": "FROZEN_PAIR_ELECTRONICS_ARMS_EVALUATED"},
        "L3": {"conformer_statistics_salts": len(l3_available), "matched_monomer_terms_salts": 0,
               "status": "PARTIAL_CONFORMER_AND_GEOMETRY_PROXIES_ONLY", "missing_monomer_terms": h3["missing"],
               "geometry_proxy_is_not_interaction_energy": True,
               "limit": "Sampled gas minima statistics are not liquid populations; no matched E_int/E_def/delta-alpha supplied by accepted ledger"},
        "L4": {"identity_temperature_overlap_salts": matched_keys,
               "overlap_formal_measurement_ids": [row["measurement_id"] for row in matched],
               "candidate_property_endpoints": sorted(candidate_endpoints),
               "feature_source_dois": source_dois, "coverage_scope": "Exact source graph identity and reported Kelvin value, no name-prefix matching or interpolation",
               "prospective_leave_salt_out": [{"held_out": key, "outer_train_salts": len(matched_keys) - 1,
                   "frozen_minimum_train_salts": minimum_train_salts, "status": "NOT_TESTABLE_TRAIN_LT2_SALTS"
                   if len(matched_keys) - 1 < minimum_train_salts else "COVERAGE_ONLY_NOT_FIT"} for key in matched_keys],
               "full_water_pressure_sample_condition_match_proven": False,
               "predictive_fit_performed": False, "status": "TWO_SALT_SINGLE_FEATURE_SOURCE_COVERAGE_ONLY",
               "excluded_from_candidate_panel": ["conductivity independence not established for all rows", "joint dielectric-fit parameters", "NMR rotational time is not translational diffusion"],
               "limit": "Separate instruments do not create an independent source/team. Water upper-limit statements and unmatched sample/pressure details remain limitations."},
        "L5": l5,
    }
    roles = {"A0": "WHOLE_SALT_STRUCTURE", "A1": "HISTORICAL_ELECTRONICS_CONTROL",
             "A2": "PAIR_DIPOLE", "A3": "GAS_CONFORMER_STATISTICS", "A4": "PAIR_POLARIZABILITY_TENSOR",
             "A5": "GEOMETRY_PROXIES", "A6": "FROZEN_COMBINED_PAIR_FEATURES"}
    arms = {key: {"columns": prepared["columns"][key], "role": role} for key, role in roles.items()}
    arms["A6"]["does_not_include"] = ["L1_role_increment", "L4", "L5", "matched_monomer_terms"]
    report = {"schema": "v77.layer_coverage/20261215-v1", "status": "LOCAL_COVERAGE_PENDING_INDEPENDENT_REVIEW",
        "generated_at": datetime.now(UTC).isoformat(), "formal_rows": len(rows), "formal_salts": len(formal),
        "gas_salts": len(features), "layers": layers, "arms": arms, "A0_A6_equal_L0_L5": False,
        "frozen_protocol_sha256": PROTOCOL_SHA,
        "full_six_layer_joint_salts": [], "predictive_fit_performed": False,
        "legacy_L0_L1": {"n_salts": legacy["n_salts"], "n_rows": legacy["n_rows"],
            "current_fourteen_salt_refit": False, "status": "HISTORICAL_EXPLORATORY_UNCONFIRMED"},
        "historical_layer_snapshot": {"generated_at": historical_layers["generated_at_utc"],
            "superseded_coverage_counts_only": True, "original_file_modified": False},
        "source_hashes": sources, "goal_complete": False}
    certificate = {"schema": "v77.six_layer_certificate/20261215-v1",
        "status": "NOT_TESTABLE_NO_QUALIFIED_MATCHED_L5_RECORDS", "scope": "Current registered repository corpus only",
        "registered_L5_records": 0, "joint_L0_L5_salts": [], "joint_L0_L5_measurements": 0,
        "direct_reason": "The registered B778 corpus has no qualified L5 records; no matched six-layer design matrix can be formed.",
        "additional_limits": ["L3 matched monomer terms absent from accepted pair feature registry", "L4 exact identity/temperature overlap only2salts/6labels; all prospective LOSO trains have1salt below frozen2salt minimum"],
        "current_live_software_installation_audited": False,
        "historical_environment_gaps_are_not_current_installation_claims": True,
        "does_not_waive_remaining_review": True, "does_not_prove_layers_have_no_effect": True,
        "unblock": ["Register independently reviewed L5 records with validated ionic force fields/charges, convergence and endpoint-compatible current/polarization correlation analysis",
                    "Match source graph identity, temperature, sample/phase/water conditions and provenance without target leakage",
                    "Freeze evaluable common rows and model protocol before fitting; preserve all original failures and missing-layer denominators"],
        "registered_inventory": l5}
    read(Path(__file__).resolve().relative_to(root))
    report["source_hashes"] = dict(sources)
    if any(sha(Path(name)) != digest for name, digest in sources.items()):
        raise ValueError("Source drift before layer map write")
    output.mkdir(parents=True)
    for name, data in (("LAYER_COVERAGE.json", report), ("SIX_LAYER_CERTIFICATE.json", certificate)):
        with (output / name).open("x", encoding="utf8", newline="\n") as stream:
            stream.write(json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    fields = ["measurement_id", "inchikey", "L0", "L1", "L2", "L3_conformer", "L3_matched_monomers",
              "L4_identity_temperature_only", "L4_full_condition_match_proven", "L5_qualified", "all_six_layers"]
    with (output / "MEASUREMENT_LAYER_AVAILABILITY.csv").open("x", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(dict(zip(fields, [row["measurement_id"], row["inchikey"], True, True, True,
                row["inchikey"] in l3_available, False, row in matched, False, False, False], strict=True)))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / BASE / "candidate_v2")
    args = parser.parse_args()
    result = build(ROOT, args.output)
    print(json.dumps({"status": result["status"], "formal_salts": result["formal_salts"],
                      "L4_overlap": result["layers"]["L4"]["identity_temperature_overlap_salts"],
                      "six_layer_joint": result["full_six_layer_joint_salts"]}))
