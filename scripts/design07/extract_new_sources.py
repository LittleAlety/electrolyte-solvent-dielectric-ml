#!/usr/bin/env python
"""Extract new source data (user-authorized): Barthel et al. 2000 PC+DME Table 1 (J. Chem. Eng. Data).

The PDF was downloaded via the scihub_pdf tool by explicit user permission; this script only
digitizes Table 1 values and records provenance/attempts.  The DOI is NOT in the DESIGN-06
37-DOI dataset and NOT in the local ThermoML archive checked during D05/D06.  Because the
source was seen only after D07 preregistration, it is used as a post-hoc external source
evaluation, NOT as a pre-registered blind test (D7-G9 remains NOT_TESTED).
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/design07/new_sources"; OUT.mkdir(parents=True, exist_ok=True)
PDF = ROOT.parent / "scihub" / "(2000) Density, Relative Permittivity, and Viscosity of Propylene Carbonate + Dimethoxyethane Mixtures from 25 °C to 125 °C.pdf"

# Table 1 of Barthel, Neueder, Roch, J. Chem. Eng. Data 2000, 45, 1007-1011, DOI 10.1021/je000098x.
# Three properties were measured on different composition sets (x1 = mole fraction propylene carbonate).
X_D = [0.0, 0.2769, 0.3383, 0.5492, 0.6813, 1.0]
X_E = [0.0, 0.1472, 0.4064, 0.6012, 0.6944, 1.0]
X_V = [0.0, 0.2217, 0.3749, 0.5841, 0.7836, 1.0]
ROWS = {
    298.15: ([861.09, 949.68, 969.59, 1039.50, 1084.56, 1199.93], [7.03, 14.37, 28.40, 39.56, 45.31, 64.96], [0.4089, 0.5911, 0.7628, 1.0990, 1.5940, 2.5120]),
    308.15: ([850.01, 939.21, 959.13, 1029.01, 1075.01, 1189.16], [6.71, 13.69, 27.16, 38.05, 43.49, 62.63], [0.3659, 0.5265, 0.6716, 0.9453, 1.3560, 2.0860]),
    318.15: ([838.85, 928.52, 948.69, 1018.84, 1064.50, 1178.71], [6.41, 13.04, 25.99, 36.51, 41.76, 60.24], [0.3302, 0.4711, 0.5956, 0.8342, 1.1680, 1.7500]),
    328.15: ([827.54, 917.63, 937.99, 1008.15, 1053.53, 1168.16], [6.13, 12.43, 24.84, 35.02, 40.13, 58.04], [0.2994, 0.4227, 0.5323, 0.7372, 1.0180, 1.4980]),
    338.15: ([815.83, 906.64, 926.86, 997.28, 1042.69, 1157.53], [5.86, 11.85, 23.77, 33.59, 38.55, 55.91], [0.2724, 0.3821, 0.4795, 0.6587, 0.8990, 1.3010]),
    348.15: ([804.15, 895.57, 915.86, 986.57, 1032.12, 1146.96], [5.62, 11.30, 22.73, 32.24, 37.04, 53.94], [0.2492, 0.3475, 0.4348, 0.5926, 0.8017, 1.1440]),
}


def main():
    rows = []
    for T, (dens, eps, eta) in ROWS.items():
        for x, v in zip(X_D, dens):
            rows.append({"source_doi": "10.1021/je000098x", "source_table": "Table 1", "T_K": T, "x_PC": x, "property": "density", "value": v, "unit": "kg m-3", "uncertainty": "~2e-5 g cm-3 near RT, ~3e-5 g cm-3 high T"})
        for x, v in zip(X_E, eps):
            rows.append({"source_doi": "10.1021/je000098x", "source_table": "Table 1", "T_K": T, "x_PC": x, "property": "relative_permittivity", "value": v, "unit": "1", "uncertainty": "0.2%"})
        for x, v in zip(X_V, eta):
            rows.append({"source_doi": "10.1021/je000098x", "source_table": "Table 1", "T_K": T, "x_PC": x, "property": "viscosity", "value": v * 1e-3, "unit": "Pa s", "uncertainty": "0.2%"})
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "barthel2000_table1.csv", index=False)
    # pure molar volumes from pure density and formula weights
    comps = pd.DataFrame([
        {"component": "propylene carbonate", "abbrev": "PC", "inchikey": "RUOJZAUFBMNUDX-UHFFFAOYSA-N", "formula": "C4H6O3", "M_g_mol": 102.09, "role": "component A (x1)"},
        {"component": "1,2-dimethoxyethane", "abbrev": "DME", "inchikey": "XTHFKEDIFFGKHM-UHFFFAOYSA-N", "formula": "C4H10O2", "M_g_mol": 90.12, "role": "component B (x2)"},
    ])
    comps.to_csv(OUT / "barthel2000_components.csv", index=False)
    # attempt/source audit (all candidates searched/extracted)
    attempts = [
        {"doi": "10.1021/je000098x", "title": "Density, Relative Permittivity, and Viscosity of Propylene Carbonate + Dimethoxyethane Mixtures from 25 °C to 125 °C", "year": 2000, "venue": "J. Chem. Eng. Data 45, 1007-1011", "status": "EXTRACTED_NEW_SOURCE", "in_D06_37_dois": False, "in_local_thermoml_archive": False, "rows": len(df), "note": "User-authorized Sci-Hub PDF; Table 1 digitized; 6 temperatures with both pure endpoints and 4 mixture permittivity points (298.15-348.15 K); higher-T rows lack x=0 pure endpoint and were not used; viscosity included for provenance"},
        {"doi": "10.1021/acs.jpcc.6b10896", "title": "Dielectric Properties of Organic Solvents in an Electric Field", "year": 2017, "venue": "J. Phys. Chem. C 121, 1025", "status": "PARTIAL_PURE_ENDPOINTS_ONLY", "in_D06_37_dois": False, "in_local_thermoml_archive": False, "rows": 0, "note": "User-authorized Sci-Hub PDF obtained; article Table 2 gives pure EC 90.03 at 313 K, DMC 3.20 at 298 K, DMC 3.10-3.19 at 313 K; mixture experimental Table S1/S2 in SI blocked by ACS Cloudflare HTTP 403; no mixture table in article; NOT used for mixture evaluation; candidate if SI becomes accessible"},
        {"doi": "10.1021/acs.jced.3c00765", "title": "Assessment of Approaches towards the Relative Permittivity of Mixtures", "year": 2024, "venue": "J. Chem. Eng. Data 69, 3265", "status": "REJECTED_NOT_EXPERIMENTAL_SOLVENTS", "in_D06_37_dois": False, "in_local_thermoml_archive": False, "rows": 0, "note": "MD model fluids (Stockmayer/LJ), not neutral real-solvent experimental mixture; NIST XML 404; SI not used"},
        {"doi": "10.1021/acs.jced.8b00755", "title": "Comparative Dielectric Study ... Cyclohexanone + 1-Alkanols ...", "year": 2018, "venue": "J. Chem. Eng. Data 63, 4703", "status": "SEEN_LOCAL_ARCHIVE_NOT_NEW", "in_D06_37_dois": False, "in_local_thermoml_archive": True, "rows": 0, "note": "Present in local ThermoML archive _work/xml (165 files viewed in D05); not a new unseen source; not used as blind"},
        {"doi": "10.1016/j.jct.2007.05.006", "title": "On permittivity and density of the systems (tetraglyme + dimethyl or diethyl carbonate)", "year": 2007, "venue": "J. Chem. Thermodyn. 39, 1546", "status": "SEEN_LOCAL_ARCHIVE_NOT_NEW", "in_D06_37_dois": False, "in_local_thermoml_archive": True, "rows": 0, "note": "Present in local 165 XML archive viewed in D05; not a new unseen source"},
        {"doi": "10.1016/j.jct.2008.02.015", "title": "On permittivity and density of the systems {triglyme + (dimethyl or diethyl carbonate)}", "year": 2008, "venue": "J. Chem. Thermodyn. 40, 1120", "status": "IN_D06_37_DOIS", "in_D06_37_dois": True, "in_local_thermoml_archive": True, "rows": 0, "note": "Already D06 main data (10 curves, 2 pairs); not new"},
        {"doi": "10.1016/j.jct.2012.02.011", "title": "Nitrobenzene + alkoxyethanol relative permittivity", "year": 2012, "venue": "J. Chem. Thermodyn. 50, 37", "status": "IN_D06_37_DOIS", "in_D06_37_dois": True, "in_local_thermoml_archive": True, "rows": 0, "note": "Already D06 main data (20 curves, 4 pairs); not new"},
        {"doi": "10.1016/j.jct.2015.03.001", "title": "Refractive indices and static permittivities of n-hexane/heptane + isomeric chlorobutanes", "year": 2015, "venue": "J. Chem. Thermodyn. 86, 162", "status": "IN_D06_37_DOIS", "in_D06_37_dois": True, "in_local_thermoml_archive": True, "rows": 0, "note": "Already D06 main data (24 curves, 8 pairs); not new"},
        {"doi": "10.1016/j.jct.2003.11.007", "title": "Permittivity and density of {dimethyl or diethyl carbonate} + n-dodecane", "year": 2004, "venue": "J. Chem. Thermodyn. 36, 183", "status": "NIST_XML_DENSITY_ONLY", "in_D06_37_dois": False, "in_local_thermoml_archive": True, "rows": 0, "note": "NIST XML contains mass density only, no relative permittivity; not usable from XML without publisher PDF"},
    ]
    pd.DataFrame(attempts).to_csv(OUT / "source_attempts.csv", index=False)
    pdf_sha = hashlib.sha256(PDF.read_bytes()).hexdigest() if PDF.exists() else None
    manifest = {"schema": "design07.new_source_extraction/v1", "user_authorization": "User explicitly allowed extraction and resubmission ('允许提取，然后重新提交') on 2026-12-18", "primary_new_source": {"doi": "10.1021/je000098x", "in_D06_37_dois": False, "in_local_thermoml_archive": False, "pdf_sha256": pdf_sha, "pdf_path": str(PDF), "rows": len(df), "temperatures_used": sorted(ROWS), "temperatures_excluded": "358.15-398.15 K rows lack x_DME=0 pure permittivity endpoint or have incomplete composition coverage", "extraction_method": "Table 1 digitized from the published PDF; Table 1 reports density, relative permittivity, viscosity on three different composition sets; uncertainty 0.2% permittivity"},
                "role": "post-hoc external source not used in D01-D06 fitting/selection; not a pre-registered blind test (D7-G9 remains NOT_TESTED); no tuned parameters; frozen M09/lambda=1 decision rule applied unchanged"}
    (OUT / "extraction_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print("extracted rows", len(df), "temperatures", len(ROWS), "pdf_sha", (pdf_sha or "")[:12])


if __name__ == "__main__":
    main()
