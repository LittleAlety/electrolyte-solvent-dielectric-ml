#!/usr/bin/env python3
"""WP-A3: experimental-interface classification table (zero new calculations).

Reads the frozen anchor tables and classifies every experimental oxidation /
reduction entry by its physical definition, so irreversible onsets are never
used as equilibrium potentials.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
ANCH = REPO / "data" / "anchors"
OUT = REPO / "outputs" / "physics_completion" / "open_research" / "wp_a3_20261217"


def _read(p):
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main() -> int:
    rows = []

    def add(**kw):
        rows.append(kw)

    for r in _read(ANCH / "gas_phase_anchors.csv"):
        add(category="gas_phase_IE", species=r["species"], property=r["property"],
            value=r["value_eV"], unit="eV", reference="gas phase",
            method=r["method"], conditions="", source_type=r["source_type"],
            doi=r["doi"], note=r["source_note"][:120],
            comparable_to="P1v/P1a (isolated molecule)",
            caveat="near-vertical PE value; adiabatic IE may differ")
    for r in _read(ANCH / "solution_redox_anchors.csv"):
        add(category="solution_redox_estimate", species=r["species"],
            property=r["property"], value=r["value_V"], unit="V",
            reference=r["reference_electrode"], method=r["method"],
            conditions=r["electrolyte_note"][:100],
            source_type="estimate" if r["method"] == "est" else r["method"],
            doi=r["doi"], note=r["source_note"][:120],
            comparable_to="solution redox estimate (NOT an equilibrium potential)",
            caveat="ESTIMATE / salt+concentration dependent")
    for r in _read(ANCH / "within_series_ordering.csv"):
        add(category="within_series_oxidation_onset", species=r["species"],
            property=r["property"], value=r["value_V"], unit="V",
            reference=r["reference_electrode"],
            method="LSV onset (same series)", conditions=r["provenance"][:120],
            source_type="measured (transcription only)", doi=r["source_doi"],
            note="", comparable_to="series trend only (irreversible onset)",
            caveat="irreversible decomposition onset; not an equilibrium potential")
    for r in _read(ANCH / "doe_apr2016_reduction_secondary.csv"):
        add(category="secondary_compilation_reduction", species=r["solvent"],
            property="reduction", value=r["potential_V_vs_Li"], unit="V",
            reference=r["electrode"], method=r["method"],
            conditions=(r.get("supporting_electrolyte", "") or "")[:100],
            source_type="secondary", doi="", note="DOE APR2016 secondary",
            comparable_to="reduction side (secondary)",
            caveat="secondary source")
    for r in _read(ANCH / "ue1994_okoshi2015_oxidation.csv"):
        add(category="ue1994_okoshi2015_oxidation", species=r["solvent"],
            property="oxidation", value=r["potential_V_vs_Li"], unit="V",
            reference=r["electrode"], method=r["method"],
            conditions=(r["supporting_electrolyte"] + " " + r["criterion"]
                        + " scan " + r["scan_rate_mV_s"])[:120],
            source_type="measured (Ue 1994 via Okoshi 2015)",
            doi="10.1149/1.2059270", note="",
            comparable_to="series trend (onset, same condition)",
            caveat="onset; salt/criterion/scan dependent")
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "experimental_interface_table.csv").open("w", encoding="utf-8",
                                                         newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", OUT / "experimental_interface_table.csv", len(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
