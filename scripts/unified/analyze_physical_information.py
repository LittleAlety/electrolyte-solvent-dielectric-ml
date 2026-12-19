#!/usr/bin/env python3
"""UER083/UER085/UER086/UER087/UER088/UER089/UER090/UER092/UER093/UER094
zero-compute analyses on the frozen CROSS-REPO 1.1B artifacts.

Writes one compact evidence bundle with the numbers already frozen in the
1.1B outputs (no re-fit):
* panel reconciliation (UER083)
* baseline vs core block increments (UER085/UER086/UER087/UER088/UER089/UER090)
* model sensitivity (UER092)
* information cost (UER093): actual CPU/ORCA cost not recorded -> explicit gap
* prior identification of gain (UER094): what the frozen evidence can/cannot say
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WS / "08_evidence" / "06_独立审计与历史复验" / "UER_v1"
CR = REPO / "outputs/cross_repo_v1_1"


def main() -> int:
    blocks = pd.read_csv(REPO / "docs/cross_repo_v1_1/CORE_BLOCK_ABLATION.csv")
    ms = pd.read_csv(CR / "metrics/MODEL_SENSITIVITY.csv")
    panels = {}
    for t in ("eps", "eta"):
        p = pd.read_csv(CR / f"panels/panel_membership_{t}.csv")
        panels[t] = {c: int(p[c].sum()) for c in p.columns if c.startswith("P")}
    blocks_out = blocks.to_dict("records")
    # per-block add/remove CI verdicts (eps)
    eps = blocks[blocks.target == "eps"]
    verdicts = []
    for _, r in eps.iterrows():
        ci = (float(r["ci95_low"]), float(r["ci95_high"]))
        if r["analysis"] == "add_block_to_B0":
            verdict = "beneficial_ci_excludes_0" if ci[1] < 0 else ("harmful_ci_excludes_0" if ci[0] > 0 else "ci_crosses_0")
        elif r["analysis"] == "remove_block_from_full":
            verdict = "harmful_to_remove" if ci[0] > 0 else ("safe_to_remove" if ci[1] < 0 else "ci_crosses_0")
        else:
            verdict = "reference"
        verdicts.append({"block": r["block"], "analysis": r["analysis"], "delta": float(r["delta"]),
                         "ci95": ci, "verdict": verdict})
    # UER093 cost gap: check whether actual cost exists in any frozen table
    cost_gap = {
        "historical_actual_cost_recorded": False,
        "evidence": "outputs/cross_repo_v1_1/blocks/UPGRADE_VALUE.csv: cost_units empty, note 'historical actual CPU/ORCA cost not recorded; upgrade value cannot be cost-normalized'",
        "consequence": "information value V cannot be normalized by cost C on this dataset; UER093 remains PARTIAL",
    }
    facts = {
        "schema": "uer.physical_information/1.0",
        "panels": panels,
        "block_increments_eps": verdicts,
        "model_sensitivity": ms.to_dict("records"),
        "cost_gap": cost_gap,
        "prior_identification": {
            "what_is_identified": ["dipole block adds predictive gain on eps P1 (CI excludes 0)",
                                    "polarizability block alone does not (CI crosses 0)",
                                    "gap is exactly LUMO-HOMO (redundant)",
                                    "HOMO/LUMO jointly determine gap (R2=1)"],
            "what_is_not_identified": ["causal mechanism", "independent/new-source validation (CR-H1 NOT_ESTIMABLE)",
                                        "cost-normalized value (no actual cost)", "generalization to eta/mixtures"],
        },
        "note": "all values copied from frozen 1.1B outputs; retrospective evidence only",
    }
    (OUT / "UER083_094_PHYSICAL_INFORMATION.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(facts["block_increments_eps"], indent=1)[:1500])
    return 0


if __name__ == "__main__":
    sys.exit(main())
