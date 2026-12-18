"""Audit all historical Stage-B starts and stage a target-independent batch."""
import argparse
import hashlib
import json
import math
import sqlite3
import sys
from pathlib import Path

import audit_live_recovery as geometry
import numpy as np
from audit_pair_geometries import charged_fragments, normalize_historical_hash, topology_diagnostics

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b773_corrected_transfer"))
sys.path.insert(0, str(ROOT / "scripts/b770_geometry_remediation"))
from run_a0_a1 import IDENT, LABELS, LEDGER, cohort, load_csv
from stage_pair_remediation import separated
from stage_saddle_remediation import SPEC

HISTORICAL = Path("outputs/b770_geometry_remediation/optimization_inputs")
PREFLIGHT = Path("outputs/b770_geometry_remediation/preflight_nonimidazolium/manifest.json")
CATALOG = Path("outputs/repository_data_catalog_20261207_final")
PREPARED = Path("outputs/b773_corrected_transfer/common_cohort_20261210/prepared_v1")
PRIOR_KEYS = {"ALYCOCULEAWWJO-UHFFFAOYSA-N", "LBHLGZNUPKUZJC-UHFFFAOYSA-N",
              "LZJIBRSVPKKOSI-UHFFFAOYSA-O", "UODQEMVTULZGKO-UHFFFAOYSA-N"}


def require(value, message):
    if not value:
        raise ValueError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def stage(root, output, batch=1):
    root, output = Path(root), Path(output)
    require(not output.exists(), "Output must be a new immutable stage")
    require(batch in (1, 2, 3, 4), "Batch must be 1..4")
    sources = {}

    def read(path, expected=None):
        path = Path(path).resolve()
        raw = path.read_bytes()
        require(expected is None or digest(raw) == expected, f"Source hash mismatch: {path}")
        sources[str(path)] = digest(raw)
        return raw

    review = json.loads(read(root / PREPARED.parent / "independent_review.json"))
    require(review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS", "Common cohort review missing")
    protocol_path = root / PREPARED / "protocol.json"
    review_pins = {Path(k).as_posix(): v for k, v in review["reviewed_hashes"].items()}
    protocol = json.loads(read(protocol_path, review_pins[(PREPARED / "protocol.json").as_posix()]))
    prepared = json.loads(read(root / PREPARED / "prepared.json", protocol["prepared_sha256"]))
    # The selection reads provenance/identity availability, never prediction outputs.
    for path in (LABELS, IDENT, LEDGER, root / geometry.PACKAGE / "manifest.json"):
        read(path, prepared["source_hashes"][str(path.resolve())])
    original_jobs = {j["inchikey"]: j for j in json.loads(read(root / geometry.PACKAGE / "manifest.json"))["jobs"]}
    catalog = json.loads(read(root / CATALOG / "ARTIFACT_SHA256.json"))
    sqlite_path = root / CATALOG / "files.sqlite"
    sqlite_sha = next(r["sha256"] for r in catalog["files"] if r["path"] == "files.sqlite")
    read(sqlite_path, sqlite_sha)
    # SQLite is opened read-only; the catalogue remains a frozen historical snapshot.
    with sqlite3.connect(sqlite_path.resolve().as_uri() + "?mode=ro", uri=True) as connection:
        def historic(path):
            records = connection.execute("SELECT sha256 FROM files WHERE path=?", (path.as_posix(),)).fetchall()
            require(len(records) == 1, "Historical catalogue pin missing or ambiguous")
            return read(root / path, records[0][0])

        historical_raw = historic(HISTORICAL / "manifest.json")
        preflight_raw = historic(PREFLIGHT)
    connection.close()
    manifest = json.loads(historical_raw)
    prior = json.loads(preflight_raw)
    require({j["inchikey"] for j in prior["jobs"]} == PRIOR_KEYS and len(prior["jobs"]) == 12,
            "Prior preflight denominator differs")
    jobs = manifest["jobs"]
    require(len(jobs) == len({j["run"] for j in jobs}) == 54
            and len({j["inchikey"] for j in jobs}) == 18, "Historical denominator differs")
    eligible, _ = cohort(load_csv(LABELS), load_csv(IDENT), load_csv(LEDGER))
    eligible_keys = {r["inchikey"] for r in eligible}
    existing_keys = {r["inchikey"] for r in prepared["rows"]}
    identities = {r["inchikey"]: r for r in load_csv(IDENT)}
    candidates = sorted({j["inchikey"] for j in jobs} - PRIOR_KEYS)
    require(len(candidates) == 14 and not set(candidates) & existing_keys
            and set(candidates) <= eligible_keys, "StageB eligible salt coverage differs")
    selected = candidates[(batch - 1) * 4:batch * 4]
    require(selected, "Empty batch")
    audits, original_references, payloads = [], {}, {}
    for key in sorted({j["inchikey"] for j in jobs}):
        group = sorted((j for j in jobs if j["inchikey"] == key), key=lambda j: j["orientation"])
        require([j["orientation"] for j in group] == [1, 2, 3], "Missing historical orientation")
        member = original_jobs[key]
        identity = identities[key]
        require(identity["frozen_smiles"] == member["smiles"]
                and identity["structural_encoding"] == "explicit_ions"
                and "IDENTITY_CONFLICT" not in identity["source_label_identity_status"], "Source identity differs")
        mol = geometry.Chem.AddHs(geometry.Chem.MolFromSmiles(member["smiles"]))
        require(geometry.Chem.MolToInchiKey(geometry.Chem.RemoveHs(mol)) == key
                and geometry.Chem.GetFormalCharge(mol) == 0, "Source graph identity differs")
        fragments = charged_fragments(mol)
        original_path = root / geometry.PACKAGE / "jobs" / key / "geom.xyz"
        original_raw = read(original_path)
        normalize_historical_hash(original_raw, member["geom_sha256"])
        original_input = read(original_path.with_name("job.inp"))
        normalize_historical_hash(original_input, member["inp_sha256"])
        original = geometry.read_xyz(original_raw.decode())
        require(original.symbols == tuple(a.GetSymbol() for a in mol.GetAtoms()), "Original atom order differs")
        _, bad, _ = topology_diagnostics(mol, original.points, original.points, fragments)
        require(not bad, "Original intrafragment bonds fail")
        original_references[key] = (original_raw, {"source_path": str(original_path.resolve()),
            "geometry_sha256": digest(original_raw), "historical_geometry_sha256": member["geom_sha256"],
            "local_copy": f"original_reference/{key}/geom.xyz", "smiles": member["smiles"]})
        for job in group:
            require(job["run"] == f"{key}_{job['orientation']}"
                    and job["source_geometry_sha256"] == member["geom_sha256"], "Original run binding differs")
            old = root / HISTORICAL / job["run"]
            xyz = read(old / "geom.xyz", job["geometry_sha256"])
            old_input = read(old / "job.inp", job["input_sha256"])
            require(b"! r2SCAN-3c Opt" in old_input and b"xyzfile 0 1 geom.xyz" in old_input,
                    "Historical electronic protocol differs")
            disposition = "ALREADY_PREFLIGHTED" if key in PRIOR_KEYS else "SELECTED" if key in selected else "DEFERRED_LATER_BATCH"
            row = {"run": job["run"], "inchikey": key, "orientation": job["orientation"], "disposition": disposition,
                   "source_geometry_sha256": digest(xyz), "source_input_sha256": digest(old_input),
                   "cation_family": identity["cation_family"], "anion_family": identity["anion_family"]}
            if key not in PRIOR_KEYS:
                initial = geometry.read_xyz(xyz.decode())
                expected = separated(original.points, *fragments, job["orientation"] - 1)
                require(initial.symbols == original.symbols and len(initial.symbols) == job["n_atoms"]
                        and np.isfinite(initial.points).all()
                        and np.allclose(initial.points, expected, rtol=0, atol=2e-9), "Staged orientation does not reproduce")
                distances, changed, ratio = topology_diagnostics(mol, original.points, initial.points, fragments)
                contact = float(distances[np.ix_(*fragments)].min())
                protons = geometry.classify_proton_ownership(mol, original.points, initial.points)
                require(not changed and ratio >= 1. and math.isclose(contact, 2.4, abs_tol=1e-8)
                        and not protons, "Staged geometry/chemical ownership screen failed")
                row.update(geometry_screen="PASS", min_interionic_A=contact, min_interionic_radius_ratio=ratio,
                           proton_ownership_candidates=protons)
            audits.append(row)
            if key in selected:
                payloads[job["run"]] = xyz
    staged = []
    for key in selected:
        for orientation in (1, 2, 3):
            run = f"{key}_{orientation}"
            old = next(j for j in jobs if j["run"] == run)
            staged.append({"run": run, "inchikey": key, "orientation": orientation,
                           "geometry_sha256": digest(payloads[run]), "input_sha256": digest(SPEC),
                           "original_chemistry_reference": original_references[key][1],
                           "source_historical_geometry_sha256": old["geometry_sha256"],
                           "source_historical_input_sha256": old["input_sha256"],
                           "scientific_admission": "NOT_EVALUATED"})
    result = {"schema": "b772.historical_expansion_stage/v1", "batch": batch, "jobs": staged,
              "historical_starts": 54, "historical_salts": 18, "prior_preflight_starts": 12,
              "eligible_stageB_salts": candidates, "eligible_stageB_starts": 42, "audited_stageB_starts": 42,
              "selected_salts": selected, "deferred_salts": [k for k in candidates if k not in selected],
              "selection": "Exclude four previously preflighted salts; require historical eligible canonical labels and complete source identity; order remaining14keys lexicographically, take successive4salt blocks. No current predictions, residuals or label magnitude used.",
              "protocol": "ORCA6.1.1 r2SCAN-3c TightOpt NumFreq, MaxIter300, Polar1, charge0 singlet, 4cores. Existing historical separated geometry bytes unchanged; new input differs from old Opt-only recipe.",
              "dispositions": audits, "source_hashes": sources,
              "scope": "Staged starts only; future scheduler/raw hash/protocol/identity/frequency/Hessian audit and symmetry deduplication required; gas-phase chemical change is retained as an outcome, not presumed input error."}
    require(all(digest(Path(p).read_bytes()) == sha for p, sha in sources.items()), "Source drift during stage")
    output.mkdir(parents=True)
    for job in staged:
        folder = output / job["run"]; folder.mkdir()
        (folder / "geom.xyz").write_bytes(payloads[job["run"]])
        (folder / "job.inp").write_bytes(SPEC)
    for key in selected:
        original_raw, ref = original_references[key]
        path = output / ref["local_copy"]; path.parent.mkdir(parents=True); path.write_bytes(original_raw)
    (output / "manifest.json").write_bytes((json.dumps(result, indent=2, allow_nan=False) + "\n").encode())
    (output / "joblist").write_bytes(("\n".join(j["run"] for j in staged) + "\n").encode())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--batch", type=int, default=1)
    args = parser.parse_args()
    result = stage(ROOT, args.output, args.batch)
    print(json.dumps({"staged": len(result["jobs"]), "audited": result["audited_stageB_starts"],
                      "selected_salts": result["selected_salts"], "submitted": False}))
