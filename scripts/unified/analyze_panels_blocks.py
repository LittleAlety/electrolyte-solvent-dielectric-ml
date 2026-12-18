#!/usr/bin/env python3
"""UER zero-compute analysis: panel reconciliation and physical-information
block increments (WP UER083 / UER086 / UER087 / UER088).

Reads existing frozen outputs only; writes a compact evidence summary.
No new quantum chemistry, MD, or model fitting is performed.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
WORKSPACE = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WORKSPACE / "08_evidence" / "06_独立审计与历史复验" / "UER_v1"
OUT.mkdir(parents=True, exist_ok=True)

PANEL_COLS = ["P0_all_legal_neutral", "P1_core17_complete_legal",
              "P2_w21neutral_complete", "P3_legalLi_complete",
              "P4_legacy_A6_available"]


def panel_facts(target: str) -> dict:
    p = pd.read_csv(REPO / "outputs/cross_repo_v1_1/panels" /
                    f"panel_membership_{target}.csv")
    counts = {c: int(p[c].sum()) for c in PANEL_COLS}
    subset = {c: bool((p[c] <= p["P0_all_legal_neutral"]).all()) for c in PANEL_COLS}
    return {"target": target, "n_rows": int(len(p)), "counts": counts,
            "subset_of_P0": subset,
            "P1_and_P4": int((p["P1_core17_complete_legal"] &
                              p["P4_legacy_A6_available"]).sum()),
            "P2_equals_P0": bool((p["P2_w21neutral_complete"] ==
                                  p["P0_all_legal_neutral"]).all())}


def block_facts() -> list:
    d = pd.read_csv(REPO / "docs/cross_repo_v1_1/CORE_BLOCK_ABLATION.csv")
    rows = []
    for _, r in d.iterrows():
        rows.append({
            "target": r["target"], "analysis": r["analysis"], "block": r["block"],
            "n": int(r["n"]), "n_features": int(r["n_features"]),
            "MAE_B0": float(r["MAE_B0"]), "MAE_model": float(r["MAE_model"]),
            "delta": float(r["delta"]),
            "ci95_low": float(r["ci95_low"]), "ci95_high": float(r["ci95_high"]),
            "ci_excludes_zero": bool(float(r["ci95_low"]) > 0 or
                                     float(r["ci95_high"]) < 0),
        })
    return rows


def main() -> int:
    facts = {"schema": "uer.zero_compute_panel_blocks/1.0",
             "panels": [panel_facts("eps"), panel_facts("eta")],
             "blocks": block_facts(),
             "source": "outputs/cross_repo_v1_1/panels/*.csv; docs/cross_repo_v1_1/CORE_BLOCK_ABLATION.csv",
             "note": ("Retrospective frozen evidence only; not independent/new-source validation; "
                      "CR-H1 remains NOT_ESTIMABLE (giant component 98.1% of P1, eps)")}
    (OUT / "UER_PANEL_BLOCK_FACTS.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    # compact csv of the block table
    pd.DataFrame(facts["blocks"]).to_csv(OUT / "UER_BLOCK_INCREMENT_FACTS.csv", index=False)
    pd.DataFrame([{**p["counts"], "target": p["target"],
                   "n_rows": p["n_rows"], "P1_and_P4": p["P1_and_P4"]}
                  for p in facts["panels"]]).to_csv(
        OUT / "UER_PANEL_COUNTS.csv", index=False)
    print("wrote", OUT / "UER_PANEL_BLOCK_FACTS.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
