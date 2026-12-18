#!/usr/bin/env python
"""Internal QA: raw-table checks plus explicitly labelled summary-backed checks.

Walden and concordance checks inspect summaries; they do not recompute raw data.
This verifies artefact consistency, not scientific closure. Use verify_closure_v77.py
for mandatory scientific gates. Manifests include nested work-package evidence.
"""

from __future__ import annotations

import hashlib
import json
import statistics
import sys
from datetime import UTC, datetime
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(REPO_ROOT / "src"))

from electrolyte_ml.exporting import sha256_file as sha
from electrolyte_ml.numerics import parse_float as fnum
from electrolyte_ml.tabular import read_optional_delimited_rows as load_csv

B = REPO_ROOT / "outputs"
FINAL = B / "b779_multiscale_evaluation" / "final"
GEN = "verify_v77/1.0.0"


def load_json(p: Path):
    if not p.exists():
        return None
    return json.loads(p.read_bytes().decode("utf-8-sig"))


def artifact_digest(path):
    mode = "utf8_lf" if path.suffix.lower() in {".csv", ".json", ".md", ".txt"} else "raw"
    payload = path.read_bytes()
    if mode == "utf8_lf":
        payload = payload.replace(b"\r\n", b"\n")
    return mode, hashlib.sha256(payload).hexdigest()


def main() -> int:
    FINAL.mkdir(parents=True, exist_ok=True)
    checks = []

    def check(name, ok, detail=""):
        checks.append({"check": name, "pass": bool(ok), "detail": detail,
                       "basis": "summary_backed" if name.startswith(("B776_", "B779_")) else "raw_table_or_source_check"})

    # --- B770 bond scope ---
    integ = load_csv(B / "b770_geometry_remediation" / "chemical_integrity_audit.csv")
    intra = sum(int(r["intra_fragment_breaks"]) for r in integ)
    proton = sum(int(r["inter_fragment_proton_changes"]) for r in integ)
    check("B770_intra_breaks_eq_213", intra == 213, f"intra={intra}")
    check("B770_zero_proton_transfer", proton == 0, f"proton={proton}")
    check("B770_27_salts", len(integ) == 27, f"n={len(integ)}")

    # --- B773 dipole ratio ---
    shift = load_csv(B / "b773_corrected_transfer" / "descriptor_shift.csv")
    ratios = [fnum(r["dipole_ratio_corr_over_hist"]) for r in shift
              if fnum(r["dipole_ratio_corr_over_hist"]) is not None]
    med = statistics.median(ratios) if ratios else None
    check("B773_dipole_ratio_median_2.446", med is not None and abs(med - 2.446) < 0.01,
          f"median={med}")

    # --- B775 Nakamura deficit monotone ---
    rel = load_csv(B / "b775_dielectric_spectra" / "nakamura_relaxation.csv")
    by_nc = {}
    for r in rel:
        nc = r.get("n_alkyl_carbons", "")
        fr = fnum(r.get("deficit_fraction"))
        if nc and fr is not None:
            by_nc.setdefault(int(nc), []).append(fr)
    trend = [statistics.mean(by_nc[k]) for k in sorted(by_nc)]
    check("B775_deficit_monotone_increasing",
          len(trend) >= 3 and all(trend[i] <= trend[i + 1] + 1e-9 for i in range(len(trend) - 1)),
          f"trend={[round(x,3) for x in trend]}")
    check("B775_c2_deficit_zero", abs(trend[0]) < 1e-9 if trend else False,
          f"c2={trend[0] if trend else None}")

    # --- B776 fractional Walden ---
    w = load_json(B / "b776_liquid_properties" / "b776_extension_summary.json")
    fw = w["fractional_walden"] if w else {}
    check("B776_walden_slope_negative", (fw.get("fitted_slope") or 0) < 0,
          f"slope={fw.get('fitted_slope')}")
    check("B776_walden_r2_high", (fw.get("r2") or 0) > 0.8, f"r2={fw.get('r2')}")

    # --- B779 concordance ---
    c = load_json(B / "b779_multiscale_evaluation" / "b779_concordance_summary.json")
    check("B779_concordance_max_3.9",
          c is not None and abs((c["pair_abs_diff"]["max"] or 0) - 3.9) < 0.01,
          f"max={c['pair_abs_diff']['max'] if c else None}")
    check("B779_concordance_n_exceed_4",
          c is not None and c["pair_abs_diff"]["n_exceed_1p0"] == 4,
          f"n_exceed={c['pair_abs_diff']['n_exceed_1p0'] if c else None}")

    # --- B774 A_V in [0,1) ---
    desc = load_csv(B / "b774_ionic_descriptors" / "ionic_multiscale_descriptors_v77.csv")
    av = [fnum(r["size_asymmetry_AV"]) for r in desc if fnum(r["size_asymmetry_AV"]) is not None]
    check("B774_AV_in_range", av and all(0 <= x < 1 for x in av), f"n={len(av)}")

    # Verify the recovered source carrier, duplication mapping, and independent-cluster count.
    e = load_json(B / "b771_independent_data" / "oa_extraction_summary.json")
    recovered = load_json(B / "b771_independent_data" / "sonnleitner_table_recovery_summary.json")
    registry = load_json(B / "b771_independent_data" / "verified_table_registry.json")
    pdf = B / "b771_independent_data/pdf_cache/10_5283_epub_29499.pdf"
    check("B771_verified_source_tables",
          e is not None and e["n_true_numeric_tables_after_manual_check"] == 2
          and registry is not None and len(registry["records"]) == 3
          and pdf.is_file() and sha(pdf) == recovered["source_pdf_sha256"],
          "Two dielectric tables and one physical-property table, source PDF SHA verified")
    duplicates = load_csv(B / "b771_independent_data/sonnleitner_carrier_deduplication.csv")
    static_rows = [r for r in duplicates if r["kind"] == "EPS_RELAX_0"
                   and r["scope"] == "PRIMARY_SOURCE_LAYER"]
    check("B771_static_carrier_duplicates",
          len(static_rows) == 14 and all(r["already_present"] == "True"
                                        and r["values_agree"] == "True" for r in static_rows),
          f"source-layer duplicates={len(static_rows)}")
    check("B771_no_new_independent_static_clusters",
          recovered["n_new_static_observations_in_repository"] == 0
          and recovered["n_new_primary_window_observations"] == 0
          and recovered["n_new_original_dois"] == 0 and recovered["n_new_teams"] == 0,
          "Earlier carrier retains the original experiment DOI and team")

    n_pass = sum(1 for x in checks if x["pass"])

    # --- SHA256 manifest over key artefacts ---
    artefacts = []
    directories = [p for p in B.iterdir() if p.is_dir() and any(
        p.name.startswith(f"b{n}_") for n in range(770, 780))]
    paths = {p for directory in directories for p in directory.rglob("*") if p.is_file()
             and "archive" not in p.parts and p.name not in {
                 "CHECKPOINT_SHA256.json", "SHA256_MANIFEST.json", "VERIFICATION.json",
                 "evidence_manifest.json"}
             and p not in {FINAL / "closure_20261206" / name for name in (
                 "readiness.json", "full_pytest.log", "collected_tests.log")}}
    paths.add(REPO_ROOT / "docs/plan_b_v7/V77_GOAL_STATUS.json")
    for p in sorted(paths):
        mode, digest = artifact_digest(p)
        artefacts.append({"work_package": p.relative_to(REPO_ROOT).parts[1][:4],
                          "path": p.relative_to(REPO_ROOT).as_posix(),
                          "sha256": digest, "encoding": mode, "bytes": p.stat().st_size})

    manifest = {
        "schema": "b779.sha256_manifest/v1",
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "generator": GEN,
        "n_files": len(artefacts),
        "files": artefacts,
    }
    (FINAL / "SHA256_MANIFEST.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")

    ver = {
        "schema": "b779.verification/v1",
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "generator": GEN,
        "n_checks": len(checks),
        "n_pass": n_pass,
        "all_pass": n_pass == len(checks),
        "checks": checks,
        "what_this_is": "Mixed raw-table/source checks and labelled summary-backed checks; not all values are raw recomputations.",
        "what_this_is_NOT": "Not external validation or scientific closure; inspect closure mandatory gates separately.",
    }
    (FINAL / "VERIFICATION.json").write_text(
        json.dumps(ver, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"verification: {n_pass}/{len(checks)} checks pass")
    for ck in checks:
        print(f"  [{'PASS' if ck['pass'] else 'FAIL'}] {ck['check']} {ck['detail']}")
    print(f"manifest: {len(artefacts)} files hashed")

    return 0 if ver["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
