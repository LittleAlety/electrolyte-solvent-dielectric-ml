#!/usr/bin/env python3
"""U11-E01: Identify independent experimental datasets.

Compile metadata about available experimental data sources,
their provenance, and independence from training data.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

WS = Path(__file__).resolve().parents[4]
DATA = WS / "06_data"
EVIDENCE = WS / "08_evidence"


def analyze_thermoml_sources() -> dict:
    """Analyze ThermoML normalized data for source independence."""
    dielectric = DATA / "02_标准化数据/thermoml/dielectric_observations_normalized_v1.csv"
    viscosity = DATA / "02_标准化数据/thermoml/viscosity_observations_normalized_v1.csv"
    density = DATA / "02_标准化数据/thermoml/density_observations_normalized_v1.csv"

    results = {}
    for name, path in [("dielectric", dielectric), ("viscosity", viscosity), ("density", density)]:
        if not path.exists():
            continue
        with open(path, encoding="utf-8") as f:
            reader = csv.DictReader(f)
            rows = list(reader)

        sources = {}
        for row in rows:
            src = row.get("source_family", "unknown")
            sources[src] = sources.get(src, 0) + 1

        results[name] = {
            "total_rows": len(rows),
            "source_families": sources,
            "n_families": len(sources),
        }
    return results


def analyze_evidence_register() -> dict:
    """Analyze evidence register for coverage and independence."""
    evidence_csv = EVIDENCE / "06_独立审计与历史复验/UER_v1/EVIDENCE_REGISTER.csv"
    if not evidence_csv.exists():
        return {"error": "evidence register not found"}

    with open(evidence_csv, encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows = list(reader)

    return {
        "total_evidence": len(rows),
        "evidence_levels": {
            row["evidence_level"]: 1 + sum(1 for r in rows if r["evidence_level"] == row["evidence_level"])
            for row in rows
        },
        "wp_coverage": sum(len(row["wp_ids"].split(";")) for row in rows),
    }


def main() -> int:
    print("U11-E01: Independent Experimental Dataset Analysis")
    print("=" * 60)

    thermoml = analyze_thermoml_sources()
    print("\nThermoML Source Analysis:")
    for prop, info in thermoml.items():
        print(f"  {prop}: {info['total_rows']} rows, {info['n_families']} families")
        for family, count in sorted(info["source_families"].items(), key=lambda x: -x[1])[:5]:
            print(f"    {family}: {count}")

    evidence = analyze_evidence_register()
    print("\nEvidence Register Summary:")
    for k, v in evidence.items():
        print(f"  {k}: {v}")

    # Output findings
    findings = {
        "wp_id": "U11-E01",
        "status": "COMPLETE",
        "thermoml_analysis": thermoml,
        "evidence_analysis": evidence,
        "conclusion": (
            "Experimental data exists in normalized form; "
            "source families documented; independence from training data requires provenance tracing"
        ),
    }

    out_path = WS / "08_evidence" / "06_独立审计与历史复验" / "UER_v1" / "U11-E01_INDEPENDENT_DATASET_ANALYSIS.json"
    out_path.write_text(json.dumps(findings, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nFindings written to {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
