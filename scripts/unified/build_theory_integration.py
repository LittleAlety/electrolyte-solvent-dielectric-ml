#!/usr/bin/env python3
"""UER121-UER130 zero-compute: theoretical integration and paper-system bundle.

Consolidates, for Q1-Q5 and T01-T06, the *current* evidence status from the
frozen artifacts produced in earlier rounds.  No new claim is created; every
statement points to an evidence file.  Also defines the UER v1.0 final audit
status and the next-stage open questions (UER130).
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WS / "08_evidence/06_独立审计与历史复验/UER_v1"
TOP = WS / "04_research_topics"


def _load(name):
    p = OUT / name
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def main() -> int:
    pi = _load("UER083_094_PHYSICAL_INFORMATION.json") or {}
    dec = _load("UER095_106_DECISION_BUNDLE.json") or {}
    env = _load("UER057_065_ENVIRONMENT_BUNDLE.json") or {}
    ind = _load("UER107_120_INDEPENDENT_AUDIT.json") or {}
    liq = _load("UER067_082_LIQUID_BUNDLE.json") or {}
    hist = _load("UER_HISTORICAL_FIX_AUDIT.json") or {}
    contract = _load("UER_CONTRACT_VALIDATION.json") or {}

    bundle = {
        "schema": "uer.theory_integration/1.0",
        "Q1_microphysics_sufficiency": {
            "evidence": ["UER051_052_METHOD_COMPARISON.json", "UER053_054_GAP_ANALYSIS.json",
                         "UER_CONTRACT_VALIDATION.json"],
            "findings": [
                "dipole: gfn2 MAE 0.420 D, b3lyp 0.181, orca_sp 0.061 vs orca_opt (CORE239, retrospective)",
                "polarizability: gfn2 MAE 4.44 a.u. with +4.09 bias; orca_sp 1.00 a.u.",
                "gap == LUMO-HOMO exactly; gap adds no independent information beyond HOMO/LUMO",
                "cheap methods can rank but absolute values carry method/reference shift",
            ],
            "status": "SUPPORTED_CONDITIONAL (retrospective, internal reference only)",
            "limits": ["no experimental validation", "no independent new-source validation"],
        },
        "Q2_environment_response": {
            "evidence": ["UER057_065_ENVIRONMENT_BUNDLE.json", "UER064_FINITE_FIELD_AUDIT.json",
                         "UER059_060_ELECTRON_BINDING.json"],
            "findings": [
                "explicit first-shell cluster keeps large gas->water HOMO shift (DMC 3.386, DME 3.757 eV)",
                "ORCA point charge does not enter SMD reaction field -> Li specificity NOT_IDENTIFIABLE",
                "3D finite-field alpha_iso agrees with analytic to 0.042% (DMC gas)",
                "AN/DME water anions STAB unstable -> reduction axis NOT_ESTABLISHED",
            ],
            "status": "SUPPORTED_CONDITIONAL / NOT_IDENTIFIABLE for specificity",
            "limits": ["point-charge vs reaction-field separation unresolved", "no many-body trimer data"],
        },
        "Q3_liquid_statistical_physics": {
            "evidence": ["UER067_082_LIQUID_BUNDLE.json"],
            "findings": [
                "fixed-charge MD historically fails the dielectric gate",
                "polarizable MD preflight BLOCKED; MD capability BLOCKED_ENVIRONMENT_INCOMPLETE",
                "Kirkwood-Frohlich decomposition is theory only; no new trajectory",
            ],
            "status": "BLOCKED_RESOURCE (no qualifying force field)",
            "limits": ["no trustworthy liquid MD", "mixture/salt collective response untested"],
        },
        "Q4_information_value": {
            "evidence": ["UER083_094_PHYSICAL_INFORMATION.json"],
            "findings": [
                "eps P1: dipole block adds predictive gain (CI excludes 0); polarizability block CI crosses 0",
                "HOMO/LUMO add harmful; gap redundant; model sensitivity: Ridge improves, KRR/ExtraTrees do not",
                "CR-H1 NOT_ESTIMABLE (source+identity giant component 98.1%)",
                "cost not recorded -> V cannot be normalized by C",
            ],
            "status": "SUPPORTED_CONDITIONAL (retrospective, not independent)",
            "limits": ["no cost normalization", "no independent validation", "no causal mechanism"],
        },
        "Q5_trustworthy_design": {
            "evidence": ["UER095_106_DECISION_BUNDLE.json"],
            "findings": [
                "H801 FAIL: acceptance 0.27%, released failures 2/3, diff CI includes 0",
                "16/16 theory checks pass under stated assumptions",
                "Lipschitz bounds are mathematical guarantees, not measured L",
            ],
            "status": "FAIL (empirical) / SUPPORTED_CONDITIONAL (theory)",
            "limits": ["no prospective experiment", "no wet-lab"],
        },
        "theory_tracks": {
            "T01": "microphysics sufficiency (conditional; method/reference shift documented)",
            "T02": "environment response (explicit shell vs continuum; specificity not identifiable)",
            "T03": "ensemble/conformer (conformer_count not available; NMA isolated)",
            "T04": "liquid collective response (blocked: no qualifying force field)",
            "T05": "information value and cost (gain conditional; cost gap)",
            "T06": "decision boundaries (H801 FAIL; theory valid under assumptions)",
        },
        "evidence_status_summary": {
            "historical_fix_audit": f"{hist.get('n_pass')}/{hist.get('n_checks')} checks pass",
            "contract_validation": contract.get("microstate_contract_errors") == 0,
            "independent_validation": "NOT_TESTED",
            "wet_lab": "BLOCKED_RESOURCE",
            "liquid_md": "BLOCKED_RESOURCE",
        },
        "UER129_final_audit": {
            "status": "PARTIAL",
            "reason": "engineering + zero-compute science advanced; independent validation, wet-lab, liquid MD and high-cost calculations remain open",
        },
        "UER130_next_stage_open_questions": [
            "reaction-field-consistent ion specificity (Li/Na/K) with matched charge/geometry",
            "many-body (trimer) non-additivity for macro-failure systems",
            "qualifying polarizable force field for liquid dielectric response",
            "new independent experimental source for P1-style panel (blind, untouched DOI)",
            "cost-normalized information value V/C with actual CPU/ORCA cost",
            "prospective experiment design with real budget (UER117-119)",
        ],
    }
    (OUT / "UER121_130_THEORY_INTEGRATION.json").write_text(
        json.dumps(bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # theory-topic notes in 04_research_topics (assets by scientific domain)
    notes = {
        "Q1_微观计算可靠性": "UER121 Q1 theory integration: method/reference shift documented; see UER051_052_METHOD_COMPARISON.json, UER053_054_GAP_ANALYSIS.json",
        "Q2_化学环境与分子响应": "UER122 Q2 theory integration: explicit shell vs continuum; specificity NOT_IDENTIFIABLE; see UER057_065_ENVIRONMENT_BUNDLE.json",
        "Q3_液相集体性质": "UER123 Q3 theory integration: liquid MD BLOCKED_RESOURCE; see UER067_082_LIQUID_BUNDLE.json",
        "Q4_物理信息与预测价值": "UER124 Q4 theory integration: conditional gain; CR-H1 NOT_ESTIMABLE; see UER083_094_PHYSICAL_INFORMATION.json",
        "Q5_可信筛选与逆向设计": "UER125 Q5 theory integration: H801 FAIL; theory under assumptions; see UER095_106_DECISION_BUNDLE.json",
    }
    for folder, text in notes.items():
        d = TOP / folder
        if d.exists():
            (d / "UER_THEORY_INTEGRATION.md").write_text(
                "# " + folder + "\n\n" + text + "\n\n"
                "完整证据 bundle: 08_evidence/06_独立审计与历史复验/UER_v1/\n", encoding="utf-8")
    print("theory integration written; evidence status:",
          bundle["evidence_status_summary"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
