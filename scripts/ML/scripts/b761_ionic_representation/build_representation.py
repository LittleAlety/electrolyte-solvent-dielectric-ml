"""Audit frozen B751 structures and build label-free B761 ionic representations."""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
from collections import Counter
from dataclasses import dataclass
from functools import cache
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors, rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
LEDGER = ROOT / "outputs/b751_transfer/orca_acceptance_ledger.csv"
OUT = ROOT / "outputs/b761_ionic_representation"
BASELINE = ROOT / "scripts/b740_expansion/run_new_molecule_transfer.py"
B751_COMMIT = "deade79abcc7daada5d7ffe2f0e33f8328d0713d"
THERMOML = "https://trc.nist.gov/ThermoML/10.1021/je101184s.html"
THESIS = "https://d-nb.info/122317185X/34"
LACTATE_NMR = "https://doi.org/10.1021/acs.jced.4c00024"
LACTATE_NMR_LOCATOR = "Table 2 ionicity; Table 3 and section 3.1.3 DSC and thermal history"
IDENTITY_CONFLICTS = {
    "JYPJLAPMBJKRDG-UHFFFAOYSA-M": "PRIMARY_LABEL_IDENTITY_CONFLICT_BUTYLSULFATE_VS_BUTYLSULFONATE",
    "GRYUVYIMDGRRLN-UHFFFAOYSA-N": "PRIMARY_TEXT_LOCANTS_RECONCILED_TO_EXPERIMENTAL_SECTION",
}
# These are nominal proton-transferred structures for provenance and sensitivity only.
# Each retains the elemental formula of the frozen structure. No state population is assumed.
HYPOTHESES = {
    "NEQXUPRFDXNNTA-UHFFFAOYSA-N": (
        "OCC[NH3+].CC(O)C(=O)[O-]",
        THESIS,
        "Section 5.4.1, Scheme 5.4.1 and synthesis description",
        "Synthesis supports the nominal lactate formula; no quantitative liquid speciation for the frozen sample.",
    ),
    "RJQQOKKINHMXIM-UHFFFAOYSA-N": (
        "[NH+](CCO)(CCO)CCO.CC(O)C(=O)[O-]",
        LACTATE_NMR,
        LACTATE_NMR_LOCATOR,
        (
            "Independent preparation gave an estimated 23% ionicity and first-cycle melting onset of 336 K. "
            "Do not impute either quantity or phase to the frozen sample."
        ),
    ),
    "STCBHSHARMAIOM-UHFFFAOYSA-N": (
        "Cn1cc[nH+]c1.[Cl-]",
        THERMOML,
        "Compound 1 and corresponding Liquid dataset",
        "Name and formula support nominal hydrochloride stoichiometry; no independent, sample-matched speciation.",
    ),
    "UPCXAARSWVHVLY-UHFFFAOYSA-N": (
        "[NH+](CCO)(CCO)CCO.CC(=O)[O-]",
        THESIS,
        "Section 5.4.1, Scheme 5.4.1 and synthesis description",
        "Synthesized nominal acetate in the same research lineage; frozen liquid speciation remains unquantified.",
    ),
    "VVLAIYIMMFWRFW-UHFFFAOYSA-N": (
        "OCC[NH3+].CC(=O)[O-]",
        THESIS,
        "Section 5.4.1, Scheme 5.4.1 and synthesis description",
        "Synthesized nominal acetate in the same research lineage; frozen liquid speciation remains unquantified.",
    ),
}
M1_DESCRIPTORS = (
    "heavy_atom_count",
    "hbd",
    "hba",
    "tpsa_A2",
    "n_rings",
    "n_rotatable",
    "fraction_csp3",
    "n_aromatic_atoms",
    "n_hetero",
    "n_halogen",
    "mw",
)


@dataclass(frozen=True)
class Ion:
    key: str
    smiles: str
    charge: int
    count: int
    family: str


@dataclass(frozen=True)
class SaltIdentity:
    salt_id: str
    cations: tuple[Ion, ...]
    anions: tuple[Ion, ...]

    @property
    def ions(self):
        return self.cations + self.anions


@cache
def matches(smiles, smarts):
    pattern = Chem.MolFromSmarts(smarts)
    if pattern is None:
        raise ValueError(f"Invalid SMARTS: {smarts}")
    return Chem.MolFromSmiles(smiles).HasSubstructMatch(pattern)


@cache
def ion_family(smiles, charge):
    mol = Chem.MolFromSmiles(smiles)
    symbols = {atom.GetSymbol() for atom in mol.GetAtoms()}
    if charge > 0:
        if mol.GetNumAtoms() == 1:
            return "monatomic_cation"
        if matches(smiles, "[P+]"):
            return "phosphonium"
        if matches(smiles, "[S+]"):
            return "sulfonium"
        for name, pattern in (
            ("imidazolium", "[n+]1~[c]~[n]~[c]~[c]1"),
            ("imidazolium", "[n+]1~[c]~[c]~[n]~[c]1"),
            ("pyridinium", "[n+]1ccccc1"),
            ("pyrrolidinium", "[N+]1CCCC1"),
            ("piperidinium", "[N+]1CCCCC1"),
            ("cyclic_ammonium", "[N+;R]"),
            ("acyclic_ammonium", "[N+;!R]"),
        ):
            if matches(smiles, pattern):
                return name
        return "other_cation"
    if mol.GetNumAtoms() == 1:
        return "halide" if symbols <= {"F", "Cl", "Br", "I"} else "monatomic_anion"
    if symbols == {"F", "P"} and matches(smiles, "[P-](F)(F)(F)(F)(F)F"):
        return "hexafluorophosphate"
    if symbols == {"F", "B"} and matches(smiles, "[B-](F)(F)(F)F"):
        return "tetrafluoroborate"
    if symbols == {"C", "N", "S"} and mol.GetNumAtoms() == 3:
        return "thiocyanate" if matches(smiles, "[S]~[C]~[N]") else "other_anion"
    if symbols == {"C", "N"} and mol.GetNumAtoms() == 5:
        return "dicyanamide" if matches(smiles, "N~C~N~C~N") else "other_anion"
    for name, pattern in (
        ("nitrate", "[N+](=[O])([O-])[O-]"),
        ("sulfonylimide", "S(=O)(=O)[N-]S(=O)=O"),
        ("sulfonate", "[#6]S(=O)(=O)[O-]"),
        ("sulfate", "[#8]S(=O)(=O)[O-]"),
        ("phosphate", "P(=O)[O-]"),
        ("carboxylate", "[CX3](=O)[O-]"),
    ):
        if matches(smiles, pattern):
            return name
    return "other_anion"


def _mol(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() == 0:
        raise ValueError("Invalid or empty SMILES")
    return mol


def identify_salt(smiles: str) -> SaltIdentity:
    """Resolve signed charged roles and minimal formula unit from a disconnected graph."""
    counts = Counter()
    representatives = {}
    for fragment in Chem.GetMolFrags(_mol(smiles), asMols=True):
        charge = Chem.GetFormalCharge(fragment)
        key = Chem.MolToInchiKey(fragment)
        if not key or not charge:
            raise ValueError("Fragment lacks a charged role or standard InChIKey")
        graph = Chem.MolToSmiles(fragment, canonical=True, isomericSmiles=True)
        if key in representatives and representatives[key][1] != charge:
            raise ValueError("Ion key has conflicting charge states")
        if key not in representatives or graph < representatives[key][0]:
            representatives[key] = (graph, charge)
        counts[key] += 1
    if sum(count * representatives[key][1] for key, count in counts.items()):
        raise ValueError("Formula unit is not electroneutral")
    scale = math.gcd(*counts.values())
    ions = (
        Ion(key, graph, charge, counts[key] // scale, ion_family(graph, charge))
        for key, (graph, charge) in sorted(representatives.items())
    )
    cations = []
    anions = []
    for ion in ions:
        (cations if ion.charge > 0 else anions).append(ion)
    if not cations or not anions:
        raise ValueError("Formula unit lacks at least one charged species in each role")
    c_token = ",".join(f"{ion.key}*{ion.count}" for ion in cations)
    a_token = ",".join(f"{ion.key}*{ion.count}" for ion in anions)
    return SaltIdentity(f"c:{c_token}|a:{a_token}", tuple(cations), tuple(anions))


def _families(ions):
    return "+".join(sorted({ion.family for ion in ions}))


def _ions_json(ions):
    return json.dumps([ion.__dict__ for ion in ions], ensure_ascii=False, separators=(",", ":"))


@cache
def historical_module():
    spec = importlib.util.spec_from_file_location("b761_historical_x0", BASELINE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def x0_features(smiles):
    historical = historical_module()
    values = historical.rdkit_features(smiles)
    if values is None:
        raise ValueError("B751 X0 geometry/descriptor calculation failed")
    return {f"m0_{key}": values[key] for key in historical.FEATURES}


@cache
def _graph_features(smiles):
    mol = _mol(smiles)
    atoms = mol.GetAtoms()
    return {
        "heavy_atom_count": mol.GetNumHeavyAtoms(),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "tpsa_A2": rdMolDescriptors.CalcTPSA(mol),
        "n_rings": rdMolDescriptors.CalcNumRings(mol),
        "n_rotatable": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "fraction_csp3": rdMolDescriptors.CalcFractionCSP3(mol),
        "n_aromatic_atoms": sum(a.GetIsAromatic() for a in atoms),
        "n_hetero": sum(a.GetAtomicNum() not in (1, 6) for a in atoms),
        "n_halogen": sum(a.GetSymbol() in {"F", "Cl", "Br", "I"} for a in atoms),
        "mw": Descriptors.MolWt(mol),
    }


def m1_features(identity):
    features = {}
    for role, ions in (("cat", identity.cations), ("an", identity.anions)):
        total = sum(ion.count for ion in ions)
        bulk = [_graph_features(ion.smiles) for ion in ions]
        for key in M1_DESCRIPTORS:
            features[f"m1_{role}_{key}"] = (
                sum(ion.count * row[key] for ion, row in zip(ions, bulk, strict=True)) / total
            )
        features[f"m1_{role}_count"] = total
        features[f"m1_{role}_formal_charge"] = sum(ion.charge * ion.count for ion in ions) / total
    return features


def pooled_additive_features(identity):
    """Role-blind ionic descriptors for the equal-input availability control."""
    ions = identity.ions
    total = sum(ion.count for ion in ions)
    bulk = [_graph_features(ion.smiles) for ion in ions]
    values = {
        f"add_{key}": sum(ion.count * row[key] for ion, row in zip(ions, bulk, strict=True)) / total
        for key in M1_DESCRIPTORS
    }
    values["add_ion_count"] = total
    values["add_mean_absolute_charge"] = sum(ion.count * abs(ion.charge) for ion in ions) / total
    return values


def graph_controls(smiles):
    return {f"m0_graph_{key}": value for key, value in _graph_features(smiles).items()}


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows, columns=None):
    if columns is None:
        columns = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def build_features(smiles, identity=None):
    features = x0_features(smiles)
    controls = graph_controls(smiles)
    if identity is not None:
        features.update(m1_features(identity))
        controls.update(pooled_additive_features(identity))
    return features, controls


def audit_record(row):
    key, smiles = row["inchikey"], row["smiles"]
    mol = _mol(smiles)
    reconstructed_key = Chem.MolToInchiKey(mol)
    fragments = Chem.GetMolFrags(mol, asMols=True)
    charges = tuple(Chem.GetFormalCharge(fragment) for fragment in fragments)
    is_salt = row["fragment_stratum"] == "salt"
    if reconstructed_key != key or abs(sum(charges)) > 0 or is_salt != (len(fragments) > 1):
        raise ValueError(f"Frozen structure disagrees with identity or charge roster: {key}")

    identity = None
    if not is_salt:
        encoding = "single_fragment"
        m1_status = "NOT_APPLICABLE_NEUTRAL_CONTROL"
    elif all(charge == 0 for charge in charges):
        encoding = "neutral_fragment_pair"
        m1_status = "NOT_TESTABLE_LIQUID_SPECIATION"
    else:
        identity = identify_salt(smiles)
        encoding = "explicit_ions"
        m1_status = "READY"
    if encoding != row["structural_encoding"]:
        raise ValueError(f"Frozen structural encoding disagrees with RDKit: {key}")

    names = {
        "inchikey": key,
        "salt_id": identity.salt_id if identity else "",
        "name": row["name"],
        "fragment_stratum": row["fragment_stratum"],
        "structural_encoding": encoding,
        "m1_status": m1_status,
        "cation_family": _families(identity.cations) if identity else "",
        "anion_family": _families(identity.anions) if identity else "",
    }
    is_protic_graph = bool(
        identity
        and any(
            any(
                atom.GetAtomicNum() == 7 and atom.GetTotalNumHs() > 0
                for atom in _mol(ion.smiles).GetAtoms()
            )
            for ion in identity.cations
        )
    )
    if key in IDENTITY_CONFLICTS:
        source_status = IDENTITY_CONFLICTS[key]
    elif is_salt and (not identity or is_protic_graph):
        source_status = "PROTIC_SAMPLE_STATE_REVIEW_REQUIRED"
    elif is_salt:
        source_status = "SOURCE_ENDPOINT_ADMISSION_SEPARATE"
    else:
        source_status = "NOT_APPLICABLE_NEUTRAL_CONTROL"

    audit = {
        **names,
        "frozen_smiles": smiles,
        "reconstructed_inchikey": reconstructed_key,
        "frozen_family": row["family"],
        "n_fragments": len(fragments),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "fragment_formal_charges": ";".join(str(x) for x in charges),
        "cations": _ions_json(identity.cations) if identity else "",
        "anions": _ions_json(identity.anions) if identity else "",
        "source_label_identity_status": source_status,
        "historical_label_status": row["label_status"],
    }
    features, controls = build_features(smiles, identity)
    return audit, {**names, **features}, {**names, **controls}


def nominal_hypothesis(audit):
    key = audit["inchikey"]
    smiles, url, locator, note = HYPOTHESES[key]
    ion_formula = rdMolDescriptors.CalcMolFormula(_mol(smiles))
    if ion_formula != audit["formula"]:
        raise ValueError(f"Nominal ionic hypothesis changes formula: {key}")
    identity = identify_salt(smiles)
    return {
        "inchikey": key,
        "name": audit["name"],
        "frozen_smiles": audit["frozen_smiles"],
        "hypothesis_ionic_smiles": smiles,
        "hypothesis_salt_id": identity.salt_id,
        "formula": ion_formula,
        "evidence_url": url,
        "evidence_locator": locator,
        "evidence_scope": note,
        "status": "HYPOTHESIS_ONLY",
    }


def build_frozen(ledger=LEDGER, out=OUT):
    rows = read_csv(ledger)
    keys = {row["inchikey"] for row in rows}
    if len(rows) != 67 or len(keys) != 67:
        raise ValueError("Expected 67 distinct frozen B751 structures")
    audits, features, controls = map(list, zip(*(audit_record(row) for row in rows), strict=True))
    salt_rows = [row for row in audits if row["fragment_stratum"] == "salt"]
    ready = [row for row in salt_rows if row["m1_status"] == "READY"]
    unresolved = [row for row in salt_rows if row["m1_status"] != "READY"]
    if (len(salt_rows), len(ready), len(unresolved)) != (27, 22, 5):
        raise ValueError("Frozen B751 salt/encoding counts changed")
    if set(HYPOTHESES) != {row["inchikey"] for row in unresolved}:
        raise ValueError("Unresolved identity and hypothesis rosters disagree")
    if len({row["salt_id"] for row in ready}) != len(ready):
        raise ValueError("Distinct frozen labels yield duplicate ionic formula identities")
    hypotheses = [nominal_hypothesis(row) for row in unresolved]

    out.mkdir(parents=True, exist_ok=True)
    outputs = {
        "identity_audit.csv": audits,
        "features.csv": features,
        "feature_controls.csv": controls,
        "protic_hypotheses.csv": hypotheses,
    }
    for filename, items in outputs.items():
        write_csv(out / filename, items)

    counts = {
        "frozen_identities": len(rows),
        "neutral_controls": len(rows) - len(salt_rows),
        "salt_identities": len(salt_rows),
        "explicit_m1_structural_graphs": len(ready),
        "unresolved_neutral_fragment_pairs": len(unresolved),
        "explicit_ionic_graph_protic_state_review": sum(
            row["source_label_identity_status"] == "PROTIC_SAMPLE_STATE_REVIEW_REQUIRED"
            for row in ready
        ),
        "label_identity_alerts": {
            key: reason for key, reason in IDENTITY_CONFLICTS.items() if key in keys
        },
        "cation_families": dict(sorted(Counter(row["cation_family"] for row in ready).items())),
        "anion_families": dict(sorted(Counter(row["anion_family"] for row in ready).items())),
    }
    feature_names = {
        "M0_historical": [f"m0_{key}" for key in historical_module().FEATURES],
        "M1_ionic": list(m1_features(identify_salt(ready[0]["frozen_smiles"]))),
        "M0_graph_only_control": list(graph_controls(audits[0]["frozen_smiles"])),
        "pooled_ion_control": list(
            pooled_additive_features(identify_salt(ready[0]["frozen_smiles"]))
        ),
    }
    metadata = {
        "schema": "b761-ionic-representation/v1",
        "baseline_commit": B751_COMMIT,
        "input": {
            "path": str(ledger.relative_to(ROOT)) if ledger.is_relative_to(ROOT) else str(ledger),
            "sha256": hashlib.sha256(ledger.read_bytes()).hexdigest(),
        },
        "rdkit_version": rdBase.rdkitVersion,
        "counts": counts,
        "feature_columns": feature_names,
        "feature_eligibility": "READY only means the frozen explicit graph can be decomposed; "
        "experimental endpoint, phase and label identity admission are separate.",
        "entries_sha256": {
            filename: hashlib.sha256((out / filename).read_bytes()).hexdigest()
            for filename in outputs
        },
    }
    (out / "manifest.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    return metadata


def _external_smiles(row):
    if row.get("smiles", "").strip():
        return row["smiles"].strip()
    role_strings = []
    for role, sign in (("cation", 1), ("anion", -1)):
        graph = row.get(f"{role}_smiles", "").strip()
        count = int((row.get(f"{role}_count") or row.get(f"{role}_stoichiometry") or "1").strip())
        if not 1 <= count <= 16:
            raise ValueError(f"Unsupported {role} stoichiometry")
        mol = _mol(graph)
        charges = [Chem.GetFormalCharge(f) for f in Chem.GetMolFrags(mol, asMols=True)]
        if any(sign * q <= 0 for q in charges):
            raise ValueError(f"Invalid charge on {role} fragment")
        role_strings.extend([graph] * count)
    return ".".join(role_strings)


def _normalized_graph(identity):
    return ".".join(ion.smiles for ion in identity.ions for _ in range(ion.count))


def build_external(inputs, out, frozen_audits):
    """Normalize source aliases without reading any dielectric labels."""
    known = {row["salt_id"]: row for row in frozen_audits if row["salt_id"]}
    feature_rows = {}
    control_rows = {}
    aliases = []
    for source in inputs:
        source_digest = hashlib.sha256(source.read_bytes()).hexdigest()
        for index, row in enumerate(read_csv(source), start=2):
            name = row.get("salt_name") or row.get("source_name") or row.get("name") or ""
            record = {
                "input_file": source.name,
                "input_file_sha256": source_digest,
                "input_csv_line": index,
                "source_name": name,
                "source_salt_id": row.get("salt_id") or row.get("inchikey") or "",
                "doi": row.get("doi", ""),
                "salt_id": "",
                "inchikey": "",
                "frozen_inchikey": "",
                "status": "",
                "reason": "",
            }
            try:
                identity = identify_salt(_external_smiles(row))
                intersection = known.get(identity.salt_id)
                smiles = (
                    intersection["frozen_smiles"] if intersection else _normalized_graph(identity)
                )
                inchi = Chem.MolToInchiKey(_mol(smiles))
                if not inchi:
                    raise ValueError("No standard InChIKey for formula unit")
                if identity.salt_id not in feature_rows:
                    features, controls = build_features(smiles, identity)
                    names = {
                        "salt_id": identity.salt_id,
                        "inchikey": inchi,
                        "name": name,
                        "fragment_stratum": "salt",
                        "structural_encoding": "explicit_ions",
                        "m1_status": "READY",
                        "cation_family": _families(identity.cations),
                        "anion_family": _families(identity.anions),
                    }
                    feature_rows[identity.salt_id] = {**names, **features}
                    control_rows[identity.salt_id] = {**names, **controls}
                record.update(
                    salt_id=identity.salt_id,
                    inchikey=inchi,
                    status="MAPPED",
                    frozen_inchikey=intersection["inchikey"] if intersection else "",
                )
            except (RuntimeError, ValueError) as error:
                record.update(status="REJECTED_IDENTITY_OR_FEATURE", reason=str(error))
            aliases.append(record)
    for filename, rows, columns in (
        (
            "external_salt_aliases.csv",
            aliases,
            [
                "input_file",
                "input_file_sha256",
                "input_csv_line",
                "source_name",
                "source_salt_id",
                "doi",
                "salt_id",
                "inchikey",
                "frozen_inchikey",
                "status",
                "reason",
            ],
        ),
        ("external_features.csv", list(feature_rows.values()), None),
        ("external_feature_controls.csv", list(control_rows.values()), None),
    ):
        write_csv(out / filename, rows, columns)
    metadata = {
        "source_records": len(aliases),
        "mapped": sum(r["status"] == "MAPPED" for r in aliases),
        "distinct_salts": len(feature_rows),
        "overlap_with_frozen_ionic_graphs": len(set(feature_rows) & set(known)),
        "files_sha256": {
            name: hashlib.sha256((out / name).read_bytes()).hexdigest()
            for name in (
                "external_salt_aliases.csv",
                "external_features.csv",
                "external_feature_controls.csv",
            )
        },
    }
    (out / "external_manifest.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ledger", type=Path, default=LEDGER)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument(
        "--external",
        type=Path,
        action="append",
        default=[],
        help="CSV with explicit salt SMILES or cation/anions SMILES and optional stoichiometry.",
    )
    args = parser.parse_args()
    metadata = build_frozen(args.ledger, args.output)
    print(json.dumps(metadata["counts"], indent=2))
    if args.external:
        counts = build_external(
            args.external, args.output, read_csv(args.output / "identity_audit.csv")
        )
        print(json.dumps({"external": counts}, indent=2))


if __name__ == "__main__":
    main()
