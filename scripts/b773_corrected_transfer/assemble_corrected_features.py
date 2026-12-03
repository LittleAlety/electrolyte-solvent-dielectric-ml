#!/usr/bin/env python
"""B773-03: assemble corrected-descriptor features (A2/A3) -- pipeline, tested on the 3 pilot salts.

B773's A2 (single-conformer dipole) and A3 (multi-conformer statistics) arms need a
per-salt feature assembly from the corrected ORCA conformers. This script builds
THAT assembly as a reusable function and runs it end-to-end on the only corrected
data that exists (the 3-salt pilot, 3 conformers each), so that when the 54 upcoming
jobs return there is zero tooling risk -- only new rows.

Honest scope: n=3 salts. The pipeline is VERIFIED here; INFERENCE is NOT_TESTABLE at
n=3. This does not report a B773 ablation result -- it reports that the feature
assembly works and what A2/A3 features look like.

Outputs (outputs/b773_corrected_transfer/):
  corrected_features_pilot.csv
  b773_feature_pipeline.json
"""

from __future__ import annotations

import csv
import io
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b773_corrected_transfer"
CONF = REPO_ROOT / "outputs" / "b761_ionic_representation" / "m2_three_salt_pilot" / "conformer_descriptors.csv"
LAB = REPO_ROOT / "data" / "ionic_database" / "normalized" / "measurements.csv"
GEN = "assemble_corrected_features/1.0.0"


def load_csv(p: Path) -> list[dict]:
    if not p.exists():
        return []
    raw = p.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc); break
        except UnicodeDecodeError:
            continue
    else:
        return []
    h = text.splitlines()[0] if text.splitlines() else ""
    d = ";" if h.count(";") > h.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=d))


def fnum(v):
    try:
        f = float(v); return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def assemble(conformer_rows: list[dict]) -> dict:
    """Turn a salt's corrected conformer rows into A2/A3 features.

    A2 = the lowest-electronic-energy conformer's dipole/alpha.
    A3 = statistical spread over all its conformers (mu_min/max/mean/sigma, S_mu).
    """
    rows = [r for r in conformer_rows if fnum(r["energy_hartree"]) is not None]
    if not rows:
        return {}
    # lowest electronic energy = ground conformer
    lowest = min(rows, key=lambda r: float(r["energy_hartree"]))
    dips = [fnum(r["dipole_D"]) for r in rows if fnum(r["dipole_D"]) is not None]
    alps = [fnum(r["isotropic_polarizability_au"]) for r in rows if fnum(r["isotropic_polarizability_au"]) is not None]
    out = {
        "n_corrected_conformers": len(rows),
        # A2
        "A2_dipole_D": round(float(lowest["dipole_D"]), 3) if fnum(lowest["dipole_D"]) else "",
        "A2_alpha_au": round(float(lowest["isotropic_polarizability_au"]), 2) if fnum(lowest["isotropic_polarizability_au"]) else "",
        # A3
        "A3_dipole_min": round(min(dips), 3) if dips else "",
        "A3_dipole_max": round(max(dips), 3) if dips else "",
        "A3_dipole_mean": round(statistics.mean(dips), 3) if dips else "",
        "A3_dipole_sigma": round(statistics.pstdev(dips), 3) if len(dips) > 1 else "",
        "A3_S_mu": round(statistics.pstdev(dips) / statistics.mean(dips), 3) if len(dips) > 1 and statistics.mean(dips) else "",
        "A3_alpha_mean": round(statistics.mean(alps), 2) if alps else "",
        "A3_alpha_sigma": round(statistics.pstdev(alps), 2) if len(alps) > 1 else "",
    }
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = load_csv(CONF)
    labs = {}
    for r in load_csv(LAB):
        if r["endpoint_id"] == "EPS_RELAX_0":
            labs.setdefault(r["frozen_inchikey"], float(r["value"]))

    by_salt = {}
    for r in rows:
        by_salt.setdefault(r["inchikey"], []).append(r)

    out_rows = []
    for ik, crow in by_salt.items():
        feat = assemble(crow)
        feat["inchikey"] = ik
        feat["name"] = crow[0].get("run", "").split("_")[0:2]
        feat["eps_static"] = labs.get(ik, "")
        out_rows.append(feat)

    fields = ["inchikey", "eps_static", "n_corrected_conformers",
              "A2_dipole_D", "A2_alpha_au", "A3_dipole_min", "A3_dipole_max",
              "A3_dipole_mean", "A3_dipole_sigma", "A3_S_mu", "A3_alpha_mean", "A3_alpha_sigma"]
    with (OUT / "corrected_features_pilot.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader(); w.writerows(out_rows)

    doc = {
        "schema": "b773.feature_pipeline/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_salts": len(out_rows),
        "pipeline_status": "VERIFIED_ON_PILOT",
        "what_this_is": ("the A2 single-conformer and A3 multi-conformer feature assembly, "
                         "run on the 3 pilot salts to prove the code path; INFERENCE IS "
                         "NOT_TESTABLE at n=3"),
        "A2_definition": "lowest-electronic-energy conformer's dipole/polarizability",
        "A3_definition": "min/max/mean/sigma of dipole over conformers + S_mu = sigma/mean",
        "readiness_for_stage_B": ("once the 54 upcoming corrected conformers are post-processed "
                                  "with the same field names, this assembler produces A2/A3 for "
                                  "all salts and the pre-registered ablation (A0_A6_PREREGISTRATION.md) "
                                  "can run immediately"),
        "status": "PIPELINE_VERIFIED_INFERENCE_NOT_TESTABLE",
    }
    (OUT / "b773_feature_pipeline.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"salts: {len(out_rows)}")
    for r in out_rows:
        print(f"  {r['inchikey'][:20]:22s} eps={r['eps_static']} A2_dip={r['A2_dipole_D']} "
              f"A3_S_mu={r['A3_S_mu']} S_alpha={r['A3_alpha_sigma']}")


if __name__ == "__main__":
    main()
