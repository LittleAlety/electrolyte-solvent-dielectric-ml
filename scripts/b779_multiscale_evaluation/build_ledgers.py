#!/usr/bin/env python
"""B779-01: multiscale evaluation scaffolding + honest ledgers (v7.7 round 1).

The plan puts B779 last, after the layers exist. At this point the layers are
PARTIAL: L0 and L1 exist, L2/L3 corrected descriptors exist for only 3 pilot
salts (B772 Stage B is queued), L4 has an 11-salt single-team panel, and L5 (MD)
stays BLOCKED. A multi-layer model comparison on that is not fittable, so this
script builds the infrastructure and states exactly what is and is not testable,
rather than fitting a model to 3 salts and calling it an ablation.

Outputs (outputs/b779_multiscale_evaluation/):
  COMPUTATION_LEDGER.csv
  DATA_PROVENANCE.csv
  CLAIM_LEDGER.md
  layer_readiness.json
"""

from __future__ import annotations

import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
GEN = "build_multiscale_ledgers/1.0.0"


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def exists(rel: str) -> bool:
    return (REPO_ROOT / rel).exists()


COMPUTATION = [
    {"id": "C1", "work_package": "B772", "what": "non-imidazolium preflight optimisations",
     "n_jobs": 12, "slurm_job": "4818135", "state": "SUBMITTED_PENDING_QOS",
     "results_collected": "no", "artifact": "outputs/b770_geometry_remediation/preflight_nonimidazolium"},
    {"id": "C2", "work_package": "B772", "what": "reuse v7.6 pilot conformers (3 salts)",
     "n_jobs": 9, "slurm_job": "4714143,4728229,4753492", "state": "COMPLETED_ACCEPTED",
     "results_collected": "yes", "artifact": "outputs/b761_ionic_representation/m2_three_salt_pilot"},
    {"id": "C3", "work_package": "B772", "what": "remaining 14 imidazolium salts, 3 orientations",
     "n_jobs": 42, "slurm_job": "", "state": "STAGED_NOT_SUBMITTED",
     "results_collected": "no", "artifact": "outputs/b770_geometry_remediation/optimization_inputs"},
    {"id": "C4", "work_package": "B772", "what": "vibrational frequency checks on representative conformers",
     "n_jobs": 9, "slurm_job": "", "state": "STAGED_NOT_SUBMITTED",
     "results_collected": "no", "artifact": "outputs/b770_geometry_remediation/frequency_inputs"},
    {"id": "C5", "work_package": "B778", "what": "polarizable liquid MD",
     "n_jobs": 0, "slurm_job": "", "state": "BLOCKED_NO_POLARIZABLE_FF",
     "results_collected": "no", "artifact": "outputs/b755_polarizable_md"},
]

DATA = [
    {"id": "D1", "what": "local ThermoML corpus", "n_records": 25612,
     "doi": "multiple (242 docs)", "licence": "ThermoML terms",
     "artifact": "outputs/b740_expansion/thermoml/thermoml_local_scan.csv"},
    {"id": "D2", "what": "v7.6 ionic static epsilon (main endpoint)", "n_records": 48,
     "doi": "6 DOIs / 3 teams", "licence": "per-source",
     "artifact": "data/ionic_database/normalized/measurements.csv"},
    {"id": "D3", "what": "Bennett 2019 finite-frequency real permittivity", "n_records": 1216,
     "doi": "10.1016/j.molliq.2019.111571", "licence": "CC BY 4.0",
     "artifact": "outputs/b760_ionic_data/bennett2019_table_2_to_6.csv"},
    {"id": "D4", "what": "Nakamura full-relaxation + transport panel", "n_records": 11,
     "doi": "per-source (nakamura)", "licence": "per-source",
     "artifact": "outputs/b760_ionic_data/nakamura_measurements.csv"},
    {"id": "D5", "what": "PubChem structures (b740)", "n_records": 144,
     "doi": "PubChem PUG REST", "licence": "public",
     "artifact": "data/external_raw/pubchem_b740/PROVENANCE.json"},
]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    # computation ledger
    with (OUT / "COMPUTATION_LEDGER.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(COMPUTATION[0].keys()))
        w.writeheader()
        w.writerows(COMPUTATION)

    # data provenance (add sha if artifact is a single file)
    prov_rows = []
    for d in DATA:
        rec = dict(d)
        p = REPO_ROOT / d["artifact"]
        if p.is_file():
            rec["sha256"] = sha256(p)
        else:
            rec["sha256"] = ""
        prov_rows.append(rec)
    with (OUT / "DATA_PROVENANCE.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prov_rows[0].keys()))
        w.writeheader()
        w.writerows(prov_rows)

    # layer readiness
    layers = {
        "L0_whole_salt_structure": {
            "ready": True, "source": "v7.4 X0 RDKit + B774 ion-level",
            "n_salts_with_features": 22, "note": "structure only, no label needed"},
        "L1_ion_roles": {
            "ready": True, "source": "B774 ionic_multiscale_descriptors_v77.csv",
            "n_salts_with_features": 22, "note": "cation/anion volume, charge density, HBD/HBA"},
        "L2_ion_pair_electronic": {
            "ready": False,
            "source": "corrected DFT, B772 Stage B",
            "n_salts_with_features": 3,
            "note": "only 3 pilot salts have corrected multi-conformer dipole/alpha; 12 pending, 42 staged"},
        "L3_conformer_interaction": {
            "ready": False, "source": "B772 multi-conformer",
            "n_salts_with_features": 3,
            "note": "S_mu computed for 3 salts; E_int/E_def/delta-alpha NOT_TESTABLE without monomer runs"},
        "L4_liquid_environment": {
            "ready": "PARTIAL",
            "source": "Nakamura 11-salt panel + Bennett 64 salts + v7.6 static 48",
            "n_salts_with_features": 11,
            "note": "single temperature, partly single team"},
        "L5_collective": {
            "ready": False, "source": "MD",
            "n_salts_with_features": 0,
            "note": "BLOCKED_NO_POLARIZABLE_FF"},
    }
    doc = {
        "schema": "b779.layer_readiness/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "stage": "PHASE_1_SCAFFOLDING",
        "n_layers_ready": sum(1 for v in layers.values() if v["ready"] is True),
        "n_layers_partial_or_pending": sum(1 for v in layers.values() if v["ready"] is not True),
        "layers": layers,
        "multi_layer_model_status": {
            "status": "NOT_TESTABLE_THIS_ROUND",
            "why": ("a six-layer information-gain ablation needs matched labels and "
                    "features across layers; L2/L3 corrected descriptors exist for only "
                    "3 salts (8 labels), so any fitted multi-layer model would be a "
                    "3-point overfit, not an ablation. B772 Stage B must return first."),
        },
        "what_IS_testable_now": [
            "L0 vs L1 ion-role increment (b762 M0 vs M1) — already reported EXPLORATORY, "
            "MAE 8.212 vs 8.190, DOI-cluster CI [-1.098, 1.329]",
            "L4 spectral/transport descriptive structure (B775/B776) — EXPLORATORY, "
            "single temperature/team",
        ],
        "deferred_models": ["Ridge/ElasticNet multi-layer ablation", "graph vs additive",
                            "per-layer information gain", "GNN (out of scope at n=40)"],
    }
    (OUT / "layer_readiness.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    # claim ledger (markdown)
    md = """# B779 CLAIM LEDGER — v7.7 round 1

Grades: `CONFIRMED` / `SUPPORTED` / `EXPLORATORY` / `UNRESOLVED` / `NOT_TESTABLE`

| # | Claim | Grade | Evidence |
|---|---|---|---|
| 1 | 22/22 explicit-ion historical geometries had interpenetrating inputs | CONFIRMED | `b770/chemical_integrity_audit.csv` (initial ratio 0.13–0.57) |
| 2 | All 213 source-graph bond changes are intra-fragment; 0 proton transfers | CONFIRMED | `b770/integrity_summary.json` bond_scope_totals |
| 3 | v7.5.1 dipole-arm MAE 18.106 is retracted (broken input) | CONFIRMED | `b773/b773_summary.json` |
| 4 | Historical dipole is 2–3× smaller than corrected (median 2.45×) | SUPPORTED (n=3 salts) | `b773/descriptor_shift.csv` |
| 5 | emim ethylsulfate dipole is ~5× more conformer-sensitive than BF4/PF6 | EXPLORATORY (n=3) | `b774` dipole_sensitivity_S_mu |
| 6 | Static epsilon is NOT the sum of resolved relaxations for longer chains (deficit 0→54%, C2→C8) | EXPLORATORY (n=11, 1 T, 1 team) | `b775/nakamura_relaxation.csv` |
| 7 | Fast relaxation tau1 ≈ 21 ps, near-universal across 11 salts | EXPLORATORY | `b775/b775_relaxation_summary.json` |
| 8 | Slow relaxation tau2 tracks viscosity (r=0.824) | EXPLORATORY (n=11) | `b776/b776_summary.json` |
| 9 | Bennett 1–18 GHz window does not cover a full relaxation (Δε, τ NOT identifiable) | CONFIRMED | `b775/b775_summary.json` coverage |
| 10 | Nernst-Einstein H_sigma | NOT_TESTABLE | no self-diffusion in the panel |
| 11 | Interaction energy / deformation / non-additive polarizability | NOT_TESTABLE | no monomer calculations yet |
| 12 | Multi-layer information gain (L0–L5 ablation) | NOT_TESTABLE | only 3 salts have L2/L3 corrected features |
| 13 | Polarizable MD dielectric | BLOCKED | no polarizable force field installed |

**Rule enforced**: no claim above is upgraded by merging layers; each is scored on its
own matched sample. Nothing here is a final v7.7 acceptance.
"""
    (OUT / "CLAIM_LEDGER.md").write_text(md, encoding="utf-8")

    print("wrote COMPUTATION_LEDGER.csv, DATA_PROVENANCE.csv, CLAIM_LEDGER.md, layer_readiness.json")
    print("layers ready:", doc["n_layers_ready"], "pending/partial:",
          doc["n_layers_partial_or_pending"])
    print("multi-layer model:", doc["multi_layer_model_status"]["status"])


if __name__ == "__main__":
    main()
