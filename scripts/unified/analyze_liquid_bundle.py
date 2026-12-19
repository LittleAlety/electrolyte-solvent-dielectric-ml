#!/usr/bin/env python3
"""UER067-UER082 zero-compute bundle: liquid-state statistical physics and
transport status from frozen evidence (OPEN RESEARCH / B7xx outputs).

Records what the frozen evidence actually shows:
* fixed-charge MD failed the dielectric gate (B740: 11/12 low);
* polarizable MD preflight is BLOCKED (OpenMM CHARMM Drude not qualifying);
* MD capability audit BLOCKED_ENVIRONMENT_INCOMPLETE (openff gaps);
* Kirkwood-Frohlich definitions are theory; no new trajectory is run here.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

WS = Path(os.environ.get("UER_WORKSPACE_ROOT", Path(__file__).resolve().parents[4])).resolve()
ML = WS / "08_evidence/06_独立审计与历史复验/ML/outputs"
OUT = WS / "08_evidence/06_独立审计与历史复验/UER_v1"


def _load(p: Path):
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None


def main() -> int:
    facts = {"schema": "uer.liquid_physics/1.0"}
    pre = _load(ML / "b755_polarizable_md/preflight_gate.json")
    if pre:
        facts["polarizable_md_preflight"] = {
            "status": pre.get("status"),
            "temperature_K": pre.get("temperature_K"),
            "pressure_bar": pre.get("pressure_bar"),
            "systems": {k: {"forcefield": v.get("forcefield"),
                            "qualifying_forcefield": v.get("qualifying_forcefield")}
                        for k, v in (pre.get("systems") or {}).items()},
        }
    cap = _load(ML / "b778_md_preflight/md_capability_audit.json")
    if cap:
        facts["md_capability"] = {
            "status": cap.get("verdict", {}).get("status"),
            "gaps": cap.get("verdict", {}).get("what_would_unblock"),
        }
    liq = _load(ML / "b753_liquid/strict_panel_ablation.json")
    if liq:
        facts["strict_panel_ablation_keys"] = list(liq)[:10]
    facts["theories"] = {
        "UER067": "static/frequency/electronic contributions must be separated (definition)",
        "UER068": "Kirkwood-Frohlich: Var(M)=sum Var(mu_i)+2 sum Cov(mu_i,mu_j); valid under stated ensemble/BC; not for conducting salt systems",
        "UER069": "dipole fluctuation self/cross decomposition",
        "UER070": "effective liquid dipole vs single-molecule polarizability",
        "UER071": "fixed-charge MD historical review: failed dielectric gate (B740)",
        "UER072": "polarizable force field capability: not qualifying",
        "UER073-078": "pure liquid MD / RDF / density / viscosity / diffusion: blocked without a qualifying force field",
        "UER079-081": "mixture non-ideality / salt collective response: requires MD or experimental data not present",
    }
    facts["status_summary"] = {
        "new_MD_runs": 0,
        "blocked_reason": "no qualifying force field / polarizable FF in environment; fixed-charge MD historically fails dielectric gate",
        "what_can_be_done_now": "theory/definition audits and historical re-analysis only",
    }
    (OUT / "UER067_082_LIQUID_BUNDLE.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: (v if not isinstance(v, dict) else list(v)[:5]) for k, v in facts.items()}, indent=1)[:1200])
    return 0


if __name__ == "__main__":
    sys.exit(main())
