#!/usr/bin/env python3
"""OPEN RESEARCH 2.2: assemble WP4/5/6/8/9 summaries and new prediction register."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
BASE21 = REPO / "outputs/physics_completion/open_research_2_1"
OUT22 = REPO / "outputs/physics_completion/open_research_2_2"


def _j(p):
    return json.loads(p.read_text(encoding="utf-8"))


def main() -> int:
    wp4 = _j(BASE21 / "wp4_20261217/wp4_summary.json")
    wp7 = _j(BASE21 / "wp7_20261217/wp7_summary.json")
    wp6 = _j(BASE21 / "wp6_20261217/wp6_summary.json")
    wp5 = _j(BASE21 / "wp5_20261217/wp5_summary.json")

    # WP4 summary
    d4 = OUT22 / "wp4_20261217"; d4.mkdir(parents=True, exist_ok=True)
    s4 = {
        "schema": "open_research_2_2.wp4.conformation_sufficiency/v1",
        "date": "2026-12-17",
        "zero_new_calculation": True,
        "data": "Repo A STRICT-48 (12 molecules x 4 states); 2.1 WP4 recomputation",
        "levels": {
            "C0_primary": "historical primary conformer",
            "C1_min": "lowest g_single among registered members",
            "C2_ensemble": "Boltzmann ensemble over registered pool",
            "C3_extended": "additional independent search (NOT EXECUTED)",
        },
        "key_numbers": {
            "n_molecules": wp4["n_molecules"], "n_states": wp4["n_states"],
            "reference_dominates": wp4["reference_vs_statistical"]["n_reference_dominates"],
            "statistical_dominates": wp4["reference_vs_statistical"]["n_statistical_dominates"],
            "historical_abs_D_ens_exceeds_stat": wp4["reference_vs_statistical"]["n_historical_D_ens_magnitude_exceeds_statistical"],
            "top6_jaccard_primary_vs_ensemble": wp4["ranking"]["top6_jaccard"]["primary_vs_ensemble"],
            "flip_primary_to_ensemble": wp4["ranking"]["flip_primary_to_ensemble"],
            "flip_min_to_ensemble": wp4["ranking"]["flip_min_to_ensemble"],
            "pool_limited": wp4["state_level"]["pool_limited_counts"],
        },
        "conclusion": ("C0 primary has reference-conformer bias; within the registered pool C1 gives the same "
                       "Top-6 as C2 but 3/66 pair flips remain; C3 not executed; pool_limited unresolved."),
    }
    (d4 / "wp4_summary.json").write_text(json.dumps(s4, indent=2), encoding="utf-8")

    # WP5 summary
    d5 = OUT22 / "wp5_20261217"; d5.mkdir(parents=True, exist_ok=True)
    s5 = {
        "schema": "open_research_2_2.wp5.reduction_diagnostics/v1",
        "date": "2026-12-17",
        "zero_new_calculation": True,
        "historical_verdict": "reliable reduction axis NOT established",
        "gfn2_legal": [int(r["legal"]) for r in _j(BASE21 / "wp6_20261217/wp6_summary.json")["gfn2"]],
        "orca_full": {"gas": 0, "smd_acetonitrile": 4},
        "paired_kappa": 0.0, "paired_ea_sign_agreement": 0.318,
        "missing_evidence": ["diffuse basis sensitivity", "wavefunction stability", "adiabatic EA",
                             "explicit-solvent EA", "spin contamination", "charge/spin localization",
                             "reaction/dissociation"],
        "status": "DIAGNOSTIC_DESIGN_ONLY_NO_NEW_QUANTUM_CALCULATION",
    }
    (d5 / "wp5_summary.json").write_text(json.dumps(s5, indent=2), encoding="utf-8")

    # WP6 summary
    d6 = OUT22 / "wp6_20261217"; d6.mkdir(parents=True, exist_ok=True)
    s6 = {
        "schema": "open_research_2_2.wp6.many_body/v1",
        "date": "2026-12-17",
        "zero_new_calculation": True,
        "c2_status": "PROVISIONAL; DEC LiMR+ MISSING_STATE",
        "c2_delta_ev": {r["molecule"]: r.get("delta_explicit_minus_implicit_ev") for r in wp7["explicit_c2"]["rows"]},
        "s2_s4_h_method_ev": {r["molecule"]: r["h_method_ev"] for r in wp7["method_audit"]["per_molecule"]},
        "nonadditivity": "NOT_IDENTIFIABLE (no A/B/AB same-reference series; C1->C2 is one increment)",
        "status": "AUDIT_ONLY",
    }
    (d6 / "wp6_summary.json").write_text(json.dumps(s6, indent=2), encoding="utf-8")

    # WP8 handoff summary
    d8 = OUT22 / "wp8_20261217"; d8.mkdir(parents=True, exist_ok=True)
    s8 = {
        "schema": "open_research_2_2.wp8.handoff/v1",
        "date": "2026-12-17",
        "layers": ["L0 static electronic", "L1 environment response", "L2 local coordination",
                   "L3 conformational statistics", "L4 state validity/method uncertainty"],
        "identity_union_n": 360, "n_core": 239, "n_w21": 246, "n_overlap": 125,
        "flags": {"salt_or_ion_pair": 27, "neutral_metal_complex": 1, "invalid_li_states": 62,
                  "name_synonym": 4, "tautomer": 1},
        "target_leakage_policy": "target_* columns excluded from features",
        "safe_subset": ["L0 ORCA/GFN2 static descriptors", "L1 environment amplitudes", "L2 D_orb/D_IP rank only"],
        "not_ready": ["L4 legality as reliable label", "L3 for 360 (only 12 molecules)", "2.2 6-molecule pilot not for 360 training"],
    }
    (d8 / "wp8_summary.json").write_text(json.dumps(s8, indent=2), encoding="utf-8")

    # WP9 open questions summary
    d9 = OUT22 / "wp9_20261217"; d9.mkdir(parents=True, exist_ok=True)
    q = [
        {"id": "Q2.2-1", "question": "Does a point charge inside the same SMD cavity still differ from Li+?", "priority": "P0"},
        {"id": "Q2.2-2", "question": "Does a higher-level functional (wB97X-D4/def2-TZVPD) reproduce the core-shift/common-potential decomposition?", "priority": "P0"},
        {"id": "Q2.2-3", "question": "Can Li-specific electronic/charge-transfer contribution be isolated with Na/Li and cavity-matched controls?", "priority": "P0"},
        {"id": "Q2.2-4", "question": "Does DEC LiMR+ complete, and does the S2/S4 method sensitivity persist under full AnFreq?", "priority": "P1"},
        {"id": "Q2.2-5", "question": "Does diffuse/STAB/adiabatic EA change reduction-state legality labels?", "priority": "P1"},
        {"id": "Q2.2-6", "question": "Does C3 extended conformer search lower the free energy beyond the registered pool?", "priority": "P1"},
        {"id": "Q2.2-7", "question": "Which physical variable predicts response error eta without circularity?", "priority": "P1"},
    ]
    _write = None
    with (d9 / "wp9_open_questions.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["id", "question", "priority"], lineterminator="\n")
        w.writeheader(); w.writerows(q)
    s9 = {"schema": "open_research_2_2.wp9.open/v1", "date": "2026-12-17",
          "n_questions": len(q), "status": "OPEN_EXPLORATION_ONGOING"}
    (d9 / "wp9_summary.json").write_text(json.dumps(s9, indent=2), encoding="utf-8")

    # New 2.2 predictions
    preds = [
        {"prediction_id": "P2.2-1", "source_hypothesis": "H2.2-2", "prediction": ("Point charge placed inside the same SMD cavity (matched radius/geometry) will produce a HOMO shift within 1.0 eV of real Li+ in water."),
         "threshold": "|delta| < 1.0 eV", "failure_condition": "|delta| >= 2.0 eV", "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": "2026-12-17"},
        {"prediction_id": "P2.2-2", "source_hypothesis": "H2.2-1", "prediction": ("At wB97X-D4/def2-TZVPD the core-median common shift will still account for >80% of the Li+ HOMO shift in water."),
         "threshold": "core_shift/HOMO_shift > 0.80", "failure_condition": "< 0.60", "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": "2026-12-17"},
        {"prediction_id": "P2.2-3", "source_hypothesis": "H2.2-8", "prediction": ("Adding diffuse basis + STAB + adiabatic EA on 22 paired molecules will change >=5/22 EA-sign or legality labels."),
         "threshold": ">=5/22", "failure_condition": "<3/22", "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": "2026-12-17"},
        {"prediction_id": "P2.2-4", "source_hypothesis": "H2.2-9", "prediction": ("Full AnFreq method audit of DEC|SL C2 will still show |D(S4)-D(S2)| > 0.2 eV."),
         "threshold": ">0.2 eV", "failure_condition": "<0.05 eV", "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": "2026-12-17"},
        {"prediction_id": "P2.2-5", "source_hypothesis": "H2.2-7", "prediction": ("C3 extended conformer search will lower G_min by >0.05 eV for at least 2 of 4-6 tested systems."),
         "threshold": ">=2/6 systems lowered >0.05 eV", "failure_condition": "0/6", "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": "2026-12-17"},
        {"prediction_id": "P2.2-6", "source_hypothesis": "WP3", "prediction": ("Independent GFN2/ALPB pairs with |SNR|<1 and |r_delta|<0.3 will show static |rho|>0.8 but response |rho|<0.5 (repeat of P2.1A)."),
         "threshold": "static>0.8, response<0.5", "failure_condition": "response>=0.7 or static<0.8", "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": "2026-12-17"},
    ]
    with (REPO / "INDEPENDENT_PREDICTION_REGISTER_2_2.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(preds[0].keys()), lineterminator="\n")
        w.writeheader(); w.writerows(preds)
    print("summaries OK", len(q), "questions,", len(preds), "new predictions")
    return 0


if __name__ == "__main__":
    sys.exit(main())
