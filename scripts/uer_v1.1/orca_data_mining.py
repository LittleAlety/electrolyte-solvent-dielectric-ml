#!/usr/bin/env python3
"""U11-C02: Mine existing ORCA data for electronic state insights.

Since we cannot run new quantum calculations, extract maximum
scientific value from the 178 historical ORCA calculations.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

WS = Path(__file__).resolve().parents[4]
OUT = WS / "08_evidence/06_独立审计与历史复验/UER_v1"


def analyze_orca_data() -> dict:
    """Analyze historical ORCA calculation state data."""
    orca_path = WS / "07_runs/00_作业索引/CALCULATION_STATE_ORCA.csv"
    if not orca_path.exists():
        return {"status": "NO_DATA", "message": "ORCA calculation state not found"}

    df = pd.read_csv(orca_path)
    print(f"Loaded {len(df)} ORCA calculations")
    print(f"Columns: {list(df.columns)}")
    print(df.head())
    print(df.dtypes)
    
    # Basic statistics
    stats = {
        "total_calculations": int(len(df)),
        "normal_termination": int(df["normal_termination"].sum()),
        "scf_converged": int(df["scf_converged"].sum()),
        "qc_pass": int((df["scientific_qc_status"] == "qc_pass").sum()),
        "qc_fail": int((df["scientific_qc_status"] == "qc_fail").sum()),
        "wavefunction_stable": int((df["wavefunction_stability"] == "stable").sum()),
        "wavefunction_unstable": int((df["wavefunction_stability"] == "unstable").sum()),
    }
    
    print("\nBasic Statistics:")
    for k, v in stats.items():
        print(f"  {k}: {v}")
    
    # Method analysis
    if "method" in df.columns:
        print("\nMethod distribution:")
        print(df["method"].value_counts())
    
    # Basis set analysis
    if "basis_set" in df.columns:
        print("\nBasis set distribution:")
        print(df["basis_set"].value_counts())
    
    return {
        "wp_id": "U11-C02",
        "status": "ANALYSIS_COMPLETE",
        "statistics": stats,
        "columns": list(df.columns),
        "sample": df.head(10).to_dict("records"),
    }


def main() -> int:
    print("U11-C02: ORCA Data Mining for Electronic State Insights")
    print("=" * 60)
    
    findings = analyze_orca_data()
    
    out_path = OUT / "U11-C02_ORCA_DATA_MINING.json"
    out_path.write_text(json.dumps(findings, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nFindings written to {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
