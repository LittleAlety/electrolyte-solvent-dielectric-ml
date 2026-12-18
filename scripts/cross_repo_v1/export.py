#!/usr/bin/env python3
"""CROSS-REPO 1.0 (A side) formal export builder.

Usage:
    python -X utf8 scripts/cross_repo_v1/export.py --out outputs/cross_repo_v1/export
    python -X utf8 scripts/cross_repo_v1/export.py --out <tmp> --w21-source <csv>

Builds the read-only A export package required by contract v1.0.0:
  MOLECULE_IDENTITY_MASTER.csv, MICROSTATES.csv, SOURCE_MAP.csv,
  COMPUTATIONAL_OBSERVATIONS.csv, FEATURE_CATALOG.csv, FEATURE_VALUES.csv,
  CONFLICTS.csv, QC_COUNTS.csv, CROSS_REPO_CONTRACT_v1.md, PACKAGE_STATUS.txt,
  manifest.json.
The build is deterministic: no timestamps are generated.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402
import validate  # noqa: E402

DATE = "2026-12-18"
STRICT_MOL = {
    "C01": "IEJIGPNLZYLLBP-UHFFFAOYSA-N",
    "C02": "JBTWLSYIZRCDFO-UHFFFAOYSA-N",
    "C03": "OIFBSDVPJOWBCH-UHFFFAOYSA-N",
    "C04": "KMTRUDSVKNLOMY-UHFFFAOYSA-N",
    "C05": "RUOJZAUFBMNUDX-UHFFFAOYSA-N",
    "C08": "XTHFKEDIFFGKHM-UHFFFAOYSA-N",
    "C09": "WNXJIVFYUVYPPR-UHFFFAOYSA-N",
    "C13": "YEJRWHAVMIAJKC-UHFFFAOYSA-N",
    "C14": "HXJUTPCZVOIRIF-UHFFFAOYSA-N",
    "C15": "IAZDPXIOMUYVGZ-UHFFFAOYSA-N",
    "C16": "WEVYAHXRMPXWCK-UHFFFAOYSA-N",
    "C17": "WVLBCYQITXONBZ-UHFFFAOYSA-N",
}
STRICT_STATES = ("M", "M_plus", "LiM_plus", "LiM_2plus")
STRICT_STATE_SUFFIX = {"M": "", "M_plus": "-M_plus", "LiM_plus": "-LiM_plus", "LiM_2plus": "-LiM_2plus"}
STRICT_CHARGE = {"M": 0, "M_plus": 1, "LiM_plus": 1, "LiM_2plus": 2}
STRICT_MULT = {"M": 1, "M_plus": 2, "LiM_plus": 1, "LiM_2plus": 2}

QC_A, QC_B, QC_C, QC_D = "QC-A", "QC-B", "QC-C", "QC-D"

CORE_FEATS = [
    ("core.gfn2_dipole_D", "gfn2_dipole_D", "D", "CTX-CORE-GFN2", "CALC-CORE-GFN2",
     "GFN2-xTB gas-phase dipole at the GFN2 geometry"),
    ("core.gfn2_polarizability_au", "gfn2_polarizability_au", "a.u.", "CTX-CORE-GFN2", "CALC-CORE-GFN2",
     "GFN2-xTB gas-phase static polarizability at the GFN2 geometry"),
    ("core.gfn2_homo_ev", "gfn2_homo_ev", "eV", "CTX-CORE-GFN2", "CALC-CORE-GFN2",
     "GFN2-xTB gas-phase HOMO orbital energy (absolute orbital energy; reference-dependent across methods/states)"),
    ("core.gfn2_lumo_ev", "gfn2_lumo_ev", "eV", "CTX-CORE-GFN2", "CALC-CORE-GFN2",
     "GFN2-xTB gas-phase LUMO orbital energy"),
    ("core.gfn2_gap_ev", "gfn2_gap_ev", "eV", "CTX-CORE-GFN2", "CALC-CORE-GFN2",
     "GFN2-xTB gas-phase HOMO-LUMO gap (same-Hamiltonian orbital difference)"),
    ("core.b3lyp_dipole_D", "b3lyp_dipole_D", "D", "CTX-CORE-B3LYP", "CALC-CORE-B3LYP",
     "B3LYP/def2-SVP gas-phase dipole at the GFN2 geometry"),
    ("core.b3lyp_gap_ev", "b3lyp_gap_ev", "eV", "CTX-CORE-B3LYP", "CALC-CORE-B3LYP",
     "B3LYP/def2-SVP gas-phase HOMO-LUMO gap"),
    ("core.orca_sp_dipole_D", "orca_sp_dipole_D", "D", "CTX-CORE-ORCA-SP", "CALC-CORE-ORCA-SP",
     "ORCA r2SCAN-3c/def2-mTZVPP gas-phase dipole at the GFN2 geometry"),
    ("core.orca_sp_polarizability_au", "orca_sp_polarizability_au", "a.u.", "CTX-CORE-ORCA-SP", "CALC-CORE-ORCA-SP",
     "ORCA r2SCAN-3c/def2-mTZVPP gas-phase static polarizability at the GFN2 geometry"),
    ("core.orca_sp_homo_ev", "orca_sp_homo_ev", "eV", "CTX-CORE-ORCA-SP", "CALC-CORE-ORCA-SP",
     "ORCA r2SCAN-3c/def2-mTZVPP gas-phase HOMO (reparsed job.out)"),
    ("core.orca_sp_lumo_ev", "orca_sp_lumo_ev", "eV", "CTX-CORE-ORCA-SP", "CALC-CORE-ORCA-SP",
     "ORCA r2SCAN-3c/def2-mTZVPP gas-phase LUMO"),
    ("core.orca_sp_gap_ev", "orca_sp_gap_ev", "eV", "CTX-CORE-ORCA-SP", "CALC-CORE-ORCA-SP",
     "ORCA r2SCAN-3c/def2-mTZVPP gas-phase HOMO-LUMO gap"),
    ("core.orca_opt_dipole_D", "orca_opt_dipole_D", "D", "CTX-CORE-ORCA-OPT", "CALC-CORE-ORCA-OPT",
     "ORCA r2SCAN-3c/def2-mTZVPP gas-phase dipole at the ORCA-opt geometry"),
    ("core.orca_opt_polarizability_au", "orca_opt_polarizability_au", "a.u.", "CTX-CORE-ORCA-OPT", "CALC-CORE-ORCA-OPT",
     "ORCA r2SCAN-3c/def2-mTZVPP gas-phase static polarizability at the ORCA-opt geometry"),
    ("core.orca_opt_homo_ev", "orca_opt_homo_ev", "eV", "CTX-CORE-ORCA-OPT", "CALC-CORE-ORCA-OPT",
     "ORCA r2SCAN-3c/def2-mTZVPP gas-phase HOMO at the ORCA-opt geometry"),
    ("core.orca_opt_lumo_ev", "orca_opt_lumo_ev", "eV", "CTX-CORE-ORCA-OPT", "CALC-CORE-ORCA-OPT",
     "ORCA r2SCAN-3c/def2-mTZVPP gas-phase LUMO at the ORCA-opt geometry"),
    ("core.orca_opt_gap_ev", "orca_opt_gap_ev", "eV", "CTX-CORE-ORCA-OPT", "CALC-CORE-ORCA-OPT",
     "ORCA r2SCAN-3c/def2-mTZVPP gas-phase HOMO-LUMO gap at the ORCA-opt geometry"),
]

# (feature_id, legacy column, unit, calc_id, context_id, environment, source, class, depends_on, definition)
W21_FEATS = [
    ("w21.gfn2_homo_free_gas_ev", "gfn2_homo_free_gas_ev", "eV", "CALC-W21-FREE-GAS", "CTX-W21-GFN2-ALPB", "gas", "w21", "free", [],
     "GFN2-xTB/ALPB gas-phase HOMO of the free molecule"),
    ("w21.gfn2_lumo_free_gas_ev", "gfn2_lumo_free_gas_ev", "eV", "CALC-W21-FREE-GAS", "CTX-W21-GFN2-ALPB", "gas", "w21", "free", [],
     "GFN2-xTB/ALPB gas-phase LUMO of the free molecule"),
    ("w21.gfn2_gap_free_gas_ev", "gfn2_gap_free_gas_ev", "eV", "CALC-W21-FREE-GAS", "CTX-W21-GFN2-ALPB", "gas", "w21", "free", [],
     "GFN2-xTB/ALPB gas-phase HOMO-LUMO gap of the free molecule"),
    ("w21.gfn2_homo_free_water_ev", "gfn2_homo_free_water_ev", "eV", "CALC-W21-FREE-WATER", "CTX-W21-GFN2-ALPB", "water (ALPB eps=80.4)", "w21", "free", [],
     "GFN2-xTB/ALPB water-environment HOMO of the free molecule (ALPB model parameter 80.4, not the experimental epsilon of the molecule)"),
    ("w21.gfn2_homo_free_thf_ev", "free_thf_homo_eV", "eV", "CALC-W21-FREE-THF", "CTX-W21-GFN2-ALPB", "thf (ALPB eps=7.58)", "w23", "free", [],
     "GFN2-xTB/ALPB THF-environment HOMO of the free molecule (ALPB model parameter 7.58)"),
    ("w21.gfn2_homo_free_benzaldehyde_ev", "free_benzaldehyde_homo_eV", "eV", "CALC-W21-FREE-BENZ", "CTX-W21-GFN2-ALPB", "benzaldehyde (ALPB eps=18.0)", "w23", "free", [],
     "GFN2-xTB/ALPB benzaldehyde-environment HOMO of the free molecule (ALPB model parameter 18.0)"),
    ("w21.gfn2_environment_amp_free_ev", "gfn2_environment_amp_free_ev", "eV", "CALC-W21-ENVAMP-FREE", "CTX-W21-GFN2-ALPB", "mean over thf/benzaldehyde/water vs gas", "w21", "free",
     ["w21.gfn2_homo_free_gas_ev", "w21.gfn2_homo_free_thf_ev", "w21.gfn2_homo_free_benzaldehyde_ev", "w21.gfn2_homo_free_water_ev"],
     "mean |HOMO_free(medium)-HOMO_free(gas)| over THF/benzaldehyde/water (GFN2/ALPB); a precomputed environment amplitude"),
    ("w21.gfn2_homo_li_gas_ev", "gfn2_homo_li_gas_ev", "eV", "CALC-W21-LI-GAS", "CTX-W21-GFN2-ALPB", "gas (Li-coordinated complex)", "w21", "li", [],
     "GFN2-xTB/ALPB gas-phase HOMO of the Li-coordinated complex (Li response proxy; NOT a free energy)"),
    ("w21.gfn2_lumo_li_gas_ev", "gfn2_lumo_li_gas_ev", "eV", "CALC-W21-LI-GAS", "CTX-W21-GFN2-ALPB", "gas (Li-coordinated complex)", "w21", "li", [],
     "GFN2-xTB/ALPB gas-phase LUMO of the Li-coordinated complex"),
    ("w21.gfn2_gap_li_gas_ev", "gfn2_gap_li_gas_ev", "eV", "CALC-W21-LI-GAS", "CTX-W21-GFN2-ALPB", "gas (Li-coordinated complex)", "w21", "li", [],
     "GFN2-xTB/ALPB gas-phase HOMO-LUMO gap of the Li-coordinated complex"),
    ("w21.gfn2_homo_li_water_ev", "gfn2_homo_li_water_ev", "eV", "CALC-W21-LI-WATER", "CTX-W21-GFN2-ALPB", "water (ALPB eps=80.4; Li-coordinated complex)", "w21", "li", [],
     "GFN2-xTB/ALPB water-environment HOMO of the Li-coordinated complex"),
    ("w21.gfn2_homo_li_thf_ev", "li_thf_homo_eV", "eV", "CALC-W21-LI-THF", "CTX-W21-GFN2-ALPB", "thf (ALPB eps=7.58; Li-coordinated complex)", "w23", "li", [],
     "GFN2-xTB/ALPB THF-environment HOMO of the Li-coordinated complex"),
    ("w21.gfn2_homo_li_benzaldehyde_ev", "li_benzaldehyde_homo_eV", "eV", "CALC-W21-LI-BENZ", "CTX-W21-GFN2-ALPB", "benzaldehyde (ALPB eps=18.0; Li-coordinated complex)", "w23", "li", [],
     "GFN2-xTB/ALPB benzaldehyde-environment HOMO of the Li-coordinated complex"),
    ("w21.gfn2_D_orb_gas_ev", "gfn2_D_orb_gas_ev", "eV", "CALC-W21-DERIVED-GAS", "CTX-W21-GFN2-ALPB", "gas", "w21", "li",
     ["w21.gfn2_homo_free_gas_ev", "w21.gfn2_homo_li_gas_ev"],
     "D_orb(gas) = HOMO_free(gas) - HOMO_Li(gas); Li-coordination orbital shift proxy, NOT an energy"),
    ("w21.gfn2_D_orb_water_ev", "gfn2_D_orb_water_ev", "eV", "CALC-W21-DERIVED-WATER", "CTX-W21-GFN2-ALPB", "water (ALPB eps=80.4)", "w21", "li",
     ["w21.gfn2_homo_free_water_ev", "w21.gfn2_homo_li_water_ev"],
     "D_orb(water) = HOMO_free(water) - HOMO_Li(water); Li-coordination orbital shift proxy"),
    ("w21.gfn2_environment_amp_li_ev", "gfn2_environment_amp_li_ev", "eV", "CALC-W21-ENVAMP-LI", "CTX-W21-GFN2-ALPB", "mean over thf/benzaldehyde/water vs gas (Li complex)", "w21", "li",
     ["w21.gfn2_homo_li_gas_ev", "w21.gfn2_homo_li_thf_ev", "w21.gfn2_homo_li_benzaldehyde_ev", "w21.gfn2_homo_li_water_ev"],
     "mean |HOMO_Li(medium)-HOMO_Li(gas)| over THF/benzaldehyde/water (GFN2/ALPB)"),
    ("w21.gfn2_IP_free_gas_ev", "gfn2_IP_free_gas_ev", "eV", "CALC-W21-REDOX-FREE-GAS", "CTX-W21-REDOX", "gas", "w21", "redox", [],
     "vertical dSCF IP of the free molecule (gas; cross-charge-state neutral->cation; not a free energy)"),
    ("w21.gfn2_IP_free_water_ev", "gfn2_IP_free_water_ev", "eV", "CALC-W21-REDOX-FREE-WATER", "CTX-W21-REDOX", "water (ALPB eps=80.4)", "w21", "redox", [],
     "vertical dSCF IP of the free molecule (water; cross-charge-state; not a free energy)"),
    ("w21.gfn2_EA_free_gas_ev", "gfn2_EA_free_gas_ev", "eV", "CALC-W21-REDOX-FREE-GAS", "CTX-W21-REDOX", "gas", "w21", "redox", [],
     "vertical dSCF EA of the free molecule (gas; no diffuse basis; reduction axis NOT_ESTABLISHED; audit only)"),
    ("w21.gfn2_EA_free_water_ev", "gfn2_EA_free_water_ev", "eV", "CALC-W21-REDOX-FREE-WATER", "CTX-W21-REDOX", "water (ALPB eps=80.4)", "w21", "redox", [],
     "vertical dSCF EA of the free molecule (water; no diffuse basis; reduction axis NOT_ESTABLISHED; audit only)"),
    ("w21.gfn2_IP_C1_gas_ev", "gfn2_IP_C1_gas_ev", "eV", "CALC-W21-REDOX-C1-GAS", "CTX-W21-REDOX", "gas (C1=[LiM]+ complex)", "w21", "redox_li", [],
     "vertical dSCF IP of the C1=[LiM]+ complex (gas; cross-charge-state; requires a valid Li complex)"),
    ("w21.gfn2_IP_C1_water_ev", "gfn2_IP_C1_water_ev", "eV", "CALC-W21-REDOX-C1-WATER", "CTX-W21-REDOX", "water (ALPB eps=80.4; C1=[LiM]+ complex)", "w21", "redox_li", [],
     "vertical dSCF IP of the C1=[LiM]+ complex (water; cross-charge-state)"),
    ("w21.gfn2_EA_C1_gas_ev", "gfn2_EA_C1_gas_ev", "eV", "CALC-W21-REDOX-C1-GAS", "CTX-W21-REDOX", "gas (C1=[LiM]+ complex)", "w21", "redox_li", [],
     "vertical dSCF EA of the C1=[LiM]+ complex (gas; no diffuse basis; audit only)"),
    ("w21.gfn2_EA_C1_water_ev", "gfn2_EA_C1_water_ev", "eV", "CALC-W21-REDOX-C1-WATER", "CTX-W21-REDOX", "water (ALPB eps=80.4; C1=[LiM]+ complex)", "w21", "redox_li", [],
     "vertical dSCF EA of the C1=[LiM]+ complex (water; no diffuse basis; audit only)"),
    ("w21.gfn2_D_IP_gas_ev", "gfn2_D_IP_gas_ev", "eV", "CALC-W21-REDOX-C1-GAS", "CTX-W21-REDOX", "gas", "w21", "redox_li",
     ["w21.gfn2_IP_C1_gas_ev", "w21.gfn2_IP_free_gas_ev"],
     "D_IP(gas) = IP_C1(gas) - IP_free(gas); Li-coordination IP shift proxy"),
    ("w21.gfn2_D_IP_water_ev", "gfn2_D_IP_water_ev", "eV", "CALC-W21-REDOX-C1-WATER", "CTX-W21-REDOX", "water (ALPB eps=80.4)", "w21", "redox_li",
     ["w21.gfn2_IP_C1_water_ev", "w21.gfn2_IP_free_water_ev"],
     "D_IP(water) = IP_C1(water) - IP_free(water); Li-coordination IP shift proxy"),
    ("w21.gfn2_state_legal_gas", "gfn2_state_legal_gas", "0/1", "CALC-W21-LEGAL-GAS", "CTX-W21-LEGAL", "gas", "w21", "legal", [],
     "GFN2 state legality flag (geom_ok & anion HOMO bound & EA>0); method-limited audit flag, NOT a reliable reduction label"),
    ("w21.gfn2_homo_bound_gas", "gfn2_homo_bound_gas", "0/1", "CALC-W21-LEGAL-GAS", "CTX-W21-LEGAL", "gas", "w21", "legal", [],
     "GFN2 anion HOMO bound flag (gas)"),
    ("w21.gfn2_ea_positive_gas", "gfn2_ea_positive_gas", "0/1", "CALC-W21-LEGAL-GAS", "CTX-W21-LEGAL", "gas", "w21", "legal", [],
     "GFN2 EA>0 flag (gas)"),
]

CALC_META = {
    "CALC-CORE-GFN2": dict(method="GFN2-xTB", basis="GFN2", software_version="xtb 6.7.1pre (B100)", environment="gas", geometry_source="GFN2 opt"),
    "CALC-CORE-B3LYP": dict(method="B3LYP/def2-SVP", basis="def2-SVP", software_version="PySCF (B100)", environment="gas", geometry_source="GFN2 opt"),
    "CALC-CORE-ORCA-SP": dict(method="r2SCAN-3c", basis="def2-mTZVPP (r2SCAN-3c composite)", software_version="ORCA 6.1.1", environment="gas", geometry_source="GFN2 opt"),
    "CALC-CORE-ORCA-OPT": dict(method="r2SCAN-3c", basis="def2-mTZVPP (r2SCAN-3c composite)", software_version="ORCA 6.1.1", environment="gas", geometry_source="ORCA opt"),
    "CALC-W21-FREE-GAS": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="gas", geometry_source="GFN2 opt"),
    "CALC-W21-FREE-WATER": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="water (ALPB eps=80.4)", geometry_source="GFN2 opt"),
    "CALC-W21-FREE-THF": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="thf (ALPB eps=7.58)", geometry_source="GFN2 opt"),
    "CALC-W21-FREE-BENZ": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="benzaldehyde (ALPB eps=18.0)", geometry_source="GFN2 opt"),
    "CALC-W21-LI-GAS": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="gas", geometry_source="GFN2 opt"),
    "CALC-W21-LI-WATER": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="water (ALPB eps=80.4)", geometry_source="GFN2 opt"),
    "CALC-W21-LI-THF": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="thf (ALPB eps=7.58)", geometry_source="GFN2 opt"),
    "CALC-W21-LI-BENZ": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="benzaldehyde (ALPB eps=18.0)", geometry_source="GFN2 opt"),
    "CALC-W21-ENVAMP-FREE": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="thf/benzaldehyde/water vs gas", geometry_source="GFN2 opt"),
    "CALC-W21-ENVAMP-LI": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="thf/benzaldehyde/water vs gas", geometry_source="GFN2 opt"),
    "CALC-W21-REDOX-FREE-GAS": dict(method="GFN2-xTB/ALPB vertical dSCF", basis="GFN2", software_version="xtb 6.7.1pre (B W23 redox probe)", environment="gas", geometry_source="GFN2 opt"),
    "CALC-W21-REDOX-FREE-WATER": dict(method="GFN2-xTB/ALPB vertical dSCF", basis="GFN2", software_version="xtb 6.7.1pre (B W23 redox probe)", environment="water (ALPB eps=80.4)", geometry_source="GFN2 opt"),
    "CALC-W21-REDOX-C1-GAS": dict(method="GFN2-xTB/ALPB vertical dSCF", basis="GFN2", software_version="xtb 6.7.1pre (B W24 probe)", environment="gas", geometry_source="GFN2 opt"),
    "CALC-W21-REDOX-C1-WATER": dict(method="GFN2-xTB/ALPB vertical dSCF", basis="GFN2", software_version="xtb 6.7.1pre (B W24 probe)", environment="water (ALPB eps=80.4)", geometry_source="GFN2 opt"),
    "CALC-W21-LEGAL-GAS": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W34 legality registry)", environment="gas", geometry_source="GFN2 opt"),
    "CALC-A23-MAIN": dict(method="wB97X-D4", basis="def2-TZVPD", software_version="ORCA 6.1.1", environment="SMD(acetonitrile); 298.15 K", geometry_source="AnFreq qRRHO, main ensemble (12)"),
    "CALC-A23-EXT": dict(method="wB97X-D4", basis="def2-TZVPD", software_version="ORCA 6.1.1", environment="SMD(acetonitrile); 298.15 K", geometry_source="AnFreq qRRHO, extension single-conformer (11)"),
    "CALC-STRICT48": dict(method="wB97X-D4", basis="def2-TZVPD", software_version="ORCA 6.1.1", environment="SMD(acetonitrile); 298.15 K", geometry_source="protocol 1.3 ensemble"),
    "CALC-W21-DERIVED-GAS": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="gas", geometry_source="GFN2 opt"),
    "CALC-W21-DERIVED-WATER": dict(method="GFN2-xTB/ALPB", basis="GFN2", software_version="xtb 6.7.1pre (B W23 probe)", environment="water (ALPB eps=80.4)", geometry_source="GFN2 opt"),
}

A23_FEATS = [
    ("a23.S_f_ev", "S_f_ev", "eV", False, False, [],
     "S_f = G(M_plus)-G(M), adiabatic Gibbs-like oxidation score at the A23 protocol (298.15 K); protocol-specific, exploratory"),
    ("a23.S_Li_ev", "S_Li_ev", "eV", True, True, [],
     "S_Li = G(LiM_2plus)-G(LiM_plus), adiabatic Gibbs-like oxidation score for the Li-coordinated states"),
    ("a23.D_coord_ev", "D_coord_ev", "eV", True, True, ["a23.S_Li_ev", "a23.S_f_ev"],
     "D_coord = S_Li - S_f (Li-coordination oxidation shift); main 12 ensemble only"),
    ("a23.D_coord_single_ev", "D_coord_single_ev", "eV", True, False, ["a23.D_electronic_ev", "a23.D_thermal_ev"],
     "primary->min single-conformer coordination shift = D_electronic + D_thermal"),
    ("a23.D_electronic_ev", "D_electronic_ev", "eV", True, False, [],
     "electronic part of D_coord (G replaced by E_el)"),
    ("a23.D_thermal_ev", "D_thermal_ev", "eV", True, False, [],
     "thermal (qRRHO 298.15 K) part = D_coord_single - D_electronic"),
    ("a23.D_ens_ev", "D_ens_ev", "eV", True, True, ["a23.D_coord_single_ev"],
     "min->ensemble correction = D_coord_single - D_coord; real only for the 12 main molecules; extension 11 carry a constructed 0"),
    ("a23.D_coord_positive", "D_coord_positive", "0/1", True, True, ["a23.D_coord_ev"],
     "D_coord > 0 flag (0/1)"),
]

STRICT_FEATS = [
    ("g_min_kcal", "kcal/mol", "minimum Gibbs energy of the accepted ensemble"),
    ("g_ensemble_kcal", "kcal/mol", "ensemble Gibbs energy of the accepted state"),
    ("lowering_kcal", "kcal/mol", "G_min - G_ensemble (ensemble lowering)"),
    ("weight_sum", "dimensionless", "Boltzmann weight sum of the accepted state (should be 1)"),
]


def _get(row, col):
    return common.fnum(row.get(col))


def _sval(row, col):
    s = (row.get(col) or "").strip()
    return s if s != "" else None


def _read_source(path_or_key):
    return common.read_csv(common.src_path(path_or_key))


def _source_rel(key):
    """Source path label used in observations: A/<rel> or B/<rel>."""
    return key if key.startswith(("A/", "B/")) else ("A/" + key)


def build(out_dir: Path, w21_override: Path | None = None, verbose: bool = True):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    A = common.REPO

    union = _read_source("A/" + common.SRC_UNION)
    core = _read_source("A/" + common.SRC_CORE)
    w21 = common.read_csv(Path(w21_override)) if w21_override else _read_source("A/" + common.SRC_W21)
    conflicts_in = _read_source("A/" + common.SRC_CONFLICTS)
    a23 = _read_source("A/" + common.SRC_A23)
    strict_labels = _read_source("A/" + common.SRC_STRICT_LABELS)
    strict_struct = _read_source("A/" + common.SRC_STRICT_STRUCT)
    w23 = _read_source("B/" + common.B_W23)
    w24 = _read_source("B/" + common.B_W24)
    legal = _read_source("B/" + common.B_LEGAL)
    b_li = _read_source("B/" + common.B_LI)

    union_by = {r["inchikey"]: r for r in union}
    core_by = {r["inchikey"]: r for r in core}
    w21_by = {r["inchikey"]: r for r in w21}
    w23_by = {r["inchikey"]: r for r in w23}
    w24_by = {r["inchikey"]: r for r in w24}
    legal_by = {r["inchikey"]: r for r in legal if r.get("level") == "gfn2" and r.get("medium") == "gas"}
    bli_by = {r["inchikey"]: r for r in b_li}
    a23_by = {r["inchikey"]: r for r in a23}

    # source hashes (always the committed A/B files; an override only changes values)
    sha_core = common.src_sha("A/" + common.SRC_CORE)
    sha_w21 = common.src_sha("A/" + common.SRC_W21)
    sha_a23 = common.src_sha("A/" + common.SRC_A23)
    sha_strict_l = common.src_sha("A/" + common.SRC_STRICT_LABELS)
    sha_strict_s = common.src_sha("A/" + common.SRC_STRICT_STRUCT)
    sha_w23 = common.src_sha("B/" + common.B_W23)
    sha_w24 = common.src_sha("B/" + common.B_W24)
    sha_legal = common.src_sha("B/" + common.B_LEGAL)
    sha_bli = common.src_sha("B/" + common.B_LI)

    src_labels = {
        "core": _source_rel(common.SRC_CORE), "w21": _source_rel(common.SRC_W21),
        "a23": _source_rel(common.SRC_A23), "strict_l": _source_rel(common.SRC_STRICT_LABELS),
        "strict_s": _source_rel(common.SRC_STRICT_STRUCT), "w23": _source_rel(common.B_W23),
        "w24": _source_rel(common.B_W24), "legal": _source_rel(common.B_LEGAL), "bli": _source_rel(common.B_LI),
    }

    # =====================================================================
    # 1. identity master / microstates
    # =====================================================================
    a23_only = [ik for ik in a23_by if ik not in union_by]
    master_rows = []
    for ik in sorted(union_by):
        r = union_by[ik]
        c = core_by.get(ik)
        w = w21_by.get(ik)
        family = (c.get("family") if c else None) or (w.get("family") if w else None) or None
        if ik == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N":
            parent = r.get("smiles_core239") or r.get("canonical_smiles")
            istatus = "tautomer_conflict"
        else:
            parent = r.get("canonical_smiles")
            if r.get("identity_class") == "salt_or_ion_pair":
                istatus = "resolved_salt"
            elif r.get("identity_class") == "neutral_complex_disconnected":
                istatus = "resolved_complex"
            elif "name_synonym" in (r.get("conflict_types") or ""):
                istatus = "resolved_alias"
            else:
                istatus = "resolved"
        etype = {"neutral": "neutral_single", "salt_or_ion_pair": "salt_or_ion_pair",
                 "neutral_complex_disconnected": "neutral_metal_complex"}.get(r.get("identity_class"), "unresolved_structure")
        master_rows.append({
            "molecule_id": "MOL-" + ik, "standard_inchikey": ik, "parent_smiles": parent,
            "family": family, "entity_type": etype, "identity_status": istatus,
        })
    for ik in sorted(a23_only):
        ar = a23_by[ik]
        master_rows.append({
            "molecule_id": "MOL-" + ik, "standard_inchikey": ik, "parent_smiles": None,
            "family": ar.get("family"), "entity_type": "unresolved_structure",
            "identity_status": "unresolved_structure",
        })
    master_by = {r["molecule_id"]: r for r in master_rows}

    micro_rows = []
    # base microstates for the 360 union records
    for ik in sorted(union_by):
        r = union_by[ik]
        mid = "MOL-" + ik
        if ik == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N":
            micro_rows.append({
                "microstate_id": "MS-" + ik + "-01", "molecule_id": mid,
                "explicit_smiles": r.get("smiles_core239"), "tautomer_id": "T0",
                "formal_charge": 0, "multiplicity": 1, "stereo_status": "unspecified",
                "identity_status": "tautomer_conflict_unresolved",
            })
            micro_rows.append({
                "microstate_id": "MS-" + ik + "-02", "molecule_id": mid,
                "explicit_smiles": r.get("smiles_w21_246"), "tautomer_id": "T1",
                "formal_charge": 0, "multiplicity": 1, "stereo_status": "unspecified",
                "identity_status": "tautomer_conflict_unresolved",
            })
        else:
            micro_rows.append({
                "microstate_id": "MS-" + ik, "molecule_id": mid,
                "explicit_smiles": r.get("canonical_smiles"), "tautomer_id": "T0",
                "formal_charge": 0, "multiplicity": 1,
                "stereo_status": "defined" if str(r.get("has_stereo")).lower() == "true" else "unspecified",
                "identity_status": "resolved",
            })
    for ik in sorted(a23_only):
        micro_rows.append({
            "microstate_id": "MS-" + ik, "molecule_id": "MOL-" + ik,
            "explicit_smiles": None, "tautomer_id": None, "formal_charge": None,
            "multiplicity": None, "stereo_status": None, "identity_status": "unresolved_structure",
        })
    # STRICT-48 extra electronic/coordination states
    for code, ik in STRICT_MOL.items():
        base_smiles = union_by[ik].get("canonical_smiles")
        for st in ("M_plus", "LiM_plus", "LiM_2plus"):
            if st == "M_plus":
                smi = base_smiles
            else:
                smi = "[Li+]." + (base_smiles or "")
            micro_rows.append({
                "microstate_id": "MS-" + ik + STRICT_STATE_SUFFIX[st],
                "molecule_id": "MOL-" + ik, "explicit_smiles": smi,
                "tautomer_id": "T0", "formal_charge": STRICT_CHARGE[st],
                "multiplicity": STRICT_MULT[st], "stereo_status": "unspecified",
                "identity_status": "resolved_electronic_state",
            })
    micro_by = {r["microstate_id"]: r for r in micro_rows}

    common.write_csv(out / "MOLECULE_IDENTITY_MASTER.csv", master_rows,
                     ["molecule_id", "standard_inchikey", "parent_smiles", "family", "entity_type", "identity_status"])
    common.write_csv(out / "MICROSTATES.csv", micro_rows,
                     ["microstate_id", "molecule_id", "explicit_smiles", "tautomer_id", "formal_charge",
                      "multiplicity", "stereo_status", "identity_status"])

    # =====================================================================
    # 2. source map
    # =====================================================================
    source_rows = []
    sha_union = common.src_sha("A/" + common.SRC_UNION)
    for ik in sorted(core_by):
        mid = "MOL-" + ik
        ms = "MS-" + ik + "-01" if ik == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N" else "MS-" + ik
        source_rows.append({
            "source_dataset": "CORE239", "source_record_id": ik, "molecule_id": mid,
            "microstate_id": ms, "match_rule": "inchikey exact (identity_verified=1)",
            "review_status": "resolved_tautomer_microstate_01" if ik == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N" else "resolved",
            "source_sha256": sha_core,
        })
    for ik in sorted(w21_by):
        mid = "MOL-" + ik
        ms = "MS-" + ik + "-02" if ik == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N" else "MS-" + ik
        rc = w21_by[ik].get("identity_class")
        review = "resolved_tautomer_microstate_02" if ik == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N" else (
            "resolved_salt" if rc == "salt_or_ion_pair" else ("resolved_complex" if rc == "neutral_complex_disconnected" else "resolved"))
        source_rows.append({
            "source_dataset": "W21-246", "source_record_id": ik, "molecule_id": mid,
            "microstate_id": ms, "match_rule": "inchikey exact (identity_verified=1)",
            "review_status": review, "source_sha256": sha_w21,
        })
    for ik in sorted(a23_by):
        mid = "MOL-" + ik
        ms = "MS-" + ik
        source_rows.append({
            "source_dataset": "A23", "source_record_id": ik, "molecule_id": mid,
            "microstate_id": ms,
            "match_rule": "inchikey exact to union" if ik in union_by else "a23-only; no structure in A tables",
            "review_status": "mapped" if ik in union_by else "a23_only_unresolved_structure",
            "source_sha256": sha_a23,
        })
    for r in strict_labels:
        code = r["mol_id"]
        state = r["state"]
        ik = STRICT_MOL[code]
        ms = "MS-" + ik + STRICT_STATE_SUFFIX[state]
        source_rows.append({
            "source_dataset": "STRICT-48", "source_record_id": f"{code}|{state}",
            "molecule_id": "MOL-" + ik, "microstate_id": ms,
            "match_rule": "mol_id/name -> inchikey; state label -> electronic-state microstate",
            "review_status": "mapped", "source_sha256": sha_strict_l,
        })
    common.write_csv(out / "SOURCE_MAP.csv", source_rows,
                     ["source_dataset", "source_record_id", "molecule_id", "microstate_id",
                      "match_rule", "review_status", "source_sha256"])

    # =====================================================================
    # 3. conflicts
    # =====================================================================
    conflict_rows = []

    def add_conflict(kind, affected, evidence, disposition, owner="A"):
        conflict_rows.append({
            "conflict_id": f"CONF-{len(conflict_rows)+1:04d}", "affected_ids": json.dumps(affected, ensure_ascii=False),
            "kind": kind, "evidence": evidence, "disposition": disposition, "owner": owner,
        })

    for c in conflicts_in:
        ik = c["inchikey"]
        kind = c["conflict_type"]
        mid = "MOL-" + ik
        if kind == "salt_or_ion_pair":
            add_conflict("salt_or_ion_pair", [mid], c.get("resolution", ""),
                         "kept as separate entity_type=salt_or_ion_pair; not eligible for neutral-single main features (QC-C)")
        elif kind == "neutral_complex_disconnected":
            add_conflict("neutral_metal_complex", [mid], c.get("resolution", ""),
                         "kept as separate entity_type=neutral_metal_complex; not eligible for neutral-single main features (QC-C)")
        elif kind == "name_synonym":
            add_conflict("name_synonym", [mid],
                         f"names differ: {c.get('value_core239')!r} vs {c.get('value_w21_246')!r}; same InChIKey/SMILES",
                         "identity resolved by InChIKey; names recorded as aliases")
        elif kind == "tautomer_or_smiles_representation":
            add_conflict("tautomer_conflict", [mid, "MS-" + ik + "-01", "MS-" + ik + "-02"],
                         f"CORE239 {c.get('value_core239')!r} vs W21 {c.get('value_w21_246')!r}; same standard InChIKey",
                         "experimental parent retained; both microstates isolated; all electronic-state features not eligible")
    for ik in sorted(a23_only):
        add_conflict("unresolved_structure", ["MOL-" + ik, "MS-" + ik],
                     "A23-only molecule; no SMILES/structure in A's committed tables",
                     "isolated; all features not eligible until structure is resolved")

    # invalid Li states (62 zero-donor rows in W21)
    zero_donor = [r for r in w21 if str(r.get("donor_atoms", "")).strip() in ("0", "0.0")]
    neg_li = [r for r in zero_donor if r.get("inchikey") in ("NEZRFXZYPAIZAD-UHFFFAOYSA-N", "VLKZOEOYAKHREP-UHFFFAOYSA-N")]
    for r in zero_donor:
        ik = r["inchikey"]
        ev = "donor_atoms=0 (no donor site for a Li+ coordination complex)"
        if ik in ("NEZRFXZYPAIZAD-UHFFFAOYSA-N", "VLKZOEOYAKHREP-UHFFFAOYSA-N"):
            b = bli_by.get(ik, {})
            ev += f"; B W21-Li layer: li_mulliken_q={b.get('li_mulliken_q')}, li_min_dist_A={b.get('li_min_dist_A')}, nearest={b.get('li_nearest_atom')}, qc_status={b.get('qc_status')}"
        add_conflict("invalid_li_state", ["MOL-" + ik], ev,
                     "all Li-dependent features are null and not eligible; raw Li values not carried into feature values")
    # value conflicts flagged by the external audit (DEC / EA dipoles)
    add_conflict("value_conflict_unresolved",
                 ["MOL-OIFBSDVPJOWBCH-UHFFFAOYSA-N", "MOL-XEKOWRVHYACXOJ-UHFFFAOYSA-N"],
                 "audit cites DEC dipole 0.852/0.506 D and EA 2.557/2.254 D; A GFN2 values are 0.506 and 2.254 D; 0.852/2.557 origin not found in A current tables or D04/D05 snapshots",
                 "both records preserved; not averaged; A GFN2 values exported; 0.852/2.557 marked unresolved")
    common.write_csv(out / "CONFLICTS.csv", conflict_rows,
                     ["conflict_id", "affected_ids", "kind", "evidence", "disposition", "owner"])

    # =====================================================================
    # 4. feature catalog
    # =====================================================================
    cat_rows = []

    def add_feat(fid, definition, unit, scope, requires_li, requires_ensemble, allowed_domain,
                 depends_on, available_before_decision=True, uses_target=False,
                 source_dataset="", legacy_column="", legacy_evidence_grade="", legacy_limitation=""):
        cat_rows.append({
            "feature_id": fid, "definition": definition, "unit": unit, "scope": scope,
            "requires_li": requires_li, "requires_ensemble": requires_ensemble,
            "allowed_domain": allowed_domain, "depends_on": json.dumps(depends_on, ensure_ascii=False),
            "available_before_decision": available_before_decision, "uses_target": uses_target,
            "source_dataset": source_dataset, "legacy_column": legacy_column,
            "legacy_evidence_grade": legacy_evidence_grade, "legacy_limitation": legacy_limitation,
        })

    core_domain = ("neutral single-molecule gas-phase electronic descriptors (CORE239); "
                   "rank/trend and ML feature candidates; not a liquid/redox free energy; "
                   "do not mix GFN2/B3LYP/ORCA layers without context")
    for fid, col, unit, ctx, calc, defn in CORE_FEATS:
        add_feat(fid, defn, unit, "molecule", False, False, core_domain, [],
                 source_dataset="CORE239", legacy_column=col, legacy_evidence_grade="B",
                 legacy_limitation="gas phase; method ordering B; absolute values differ across methods")
    w21_domain = ("GFN2-xTB/ALPB W21-246 descriptors; neutral single-molecule subset is the target; "
                  "ALPB media are fixed model parameters (not the molecule's experimental epsilon); "
                  "Li features are ranking/trend proxies, NOT free energies; Li-specificity NOT_IDENTIFIABLE")
    for fid, col, unit, calc, ctx, env, source, cls, deps, defn in W21_FEATS:
        req_li = cls in ("li", "redox_li")
        if cls in ("redox", "redox_li", "legal"):
            dom = ("cross-charge-state vertical dSCF IP/EA or legality flag; reduction axis NOT_ESTABLISHED; "
                   "audit/negative-control only; not for the main epsilon model")
            grade, lim = "D/C", "no diffuse/STAB/adiabatic; reduction axis NOT_ESTABLISHED"
        elif cls in ("li",):
            dom = ("Li-coordinated GFN2/ALPB complex; ranking/trend proxy; Li-specificity NOT_IDENTIFIABLE; "
                   "valid only for neutral single molecules with donor_atoms>0; not for salts/complexes")
            grade, lim = "B", "Li ranking unstable; GFN2 absolute offsets; not a free energy"
        else:
            dom = ("GFN2-xTB/ALPB neutral-molecule orbital/environment descriptor; ALPB medium is a model parameter; "
                   "ordering/trend proxy; not an absolute free energy")
            grade, lim = "B", "GFN2 absolute offsets vs ORCA; ordering only; no explicit solvent"
        add_feat(fid, defn, unit, "molecule", req_li, False, dom, deps,
                 source_dataset="W21-246", legacy_column=col, legacy_evidence_grade=grade, legacy_limitation=lim)
    a23_domain = ("A23 protocol (wB97X-D4/def2-TZVPD SMD(MeCN)+AnFreq qRRHO 298.15 K); "
                  "12 main ensemble + 11 extension single; exploratory (OR-P5 not confirmed; Gate1 NOT_PASSED); "
                  "not a neutral-solvent epsilon feature; do not use to predict itself")
    for fid, col, unit, req_li, req_ens, deps, defn in A23_FEATS:
        add_feat(fid, defn, unit, "molecule", req_li, req_ens, a23_domain, deps,
                 source_dataset="A23", legacy_column=col, legacy_evidence_grade="C/B",
                 legacy_limitation="OR-P5 exploratory; Gate1 NOT_PASSED; extension lacks ensemble")
    ens_domain = ("STRICT-48 ensemble Gibbs (protocol 1.3, wB97X-D4/def2-TZVPD SMD(MeCN), 298.15 K); "
                  "state-specific; M neutral is the target state; M_plus/LiM states are non-target electronic states "
                  "(QC-C negative control); 48 states = 12 molecules x 4 states, NOT 48 molecules; pool_limited caveat")
    for st in STRICT_STATES:
        for col, unit, defn in STRICT_FEATS:
            fid = f"ens.{st}.{col}"
            add_feat(fid, defn, unit, "state", st != "M", True, ens_domain, [],
                     source_dataset="STRICT-48", legacy_column=f"{st}:{col}",
                     legacy_evidence_grade="B", legacy_limitation="12 molecules only; protocol 1.3; pool_limited")
    common.write_csv(out / "FEATURE_CATALOG.csv", cat_rows,
                     ["feature_id", "definition", "unit", "scope", "requires_li", "requires_ensemble",
                      "allowed_domain", "depends_on", "available_before_decision", "uses_target",
                      "source_dataset", "legacy_column", "legacy_evidence_grade", "legacy_limitation"])

    # =====================================================================
    # 5. observations + feature values
    # =====================================================================
    observations = []
    feature_values = []
    obs_counter = [0]
    fv_counter = [0]

    def add_obs_and_fv(ms, fid, ctx, calc, mmeta, s_meta, value, unit, origin, qc, reason,
                       eligible, missing_reason, source_path, source_sha, raw_source_path="",
                       raw_source_sha="", geometry_sha="", conformer="primary", extra=None):
        obs_counter[0] += 1
        oid = f"OBS-{obs_counter[0]:06d}"
        obs = {
            "observation_id": oid, "calc_id": calc, "microstate_id": ms, "conformer_id": conformer,
            "geometry_sha256": geometry_sha or None, "method": mmeta["method"],
            "basis": mmeta["basis"], "software_version": mmeta["software_version"],
            "environment": mmeta["environment"], "property": fid, "value": value, "unit": unit,
            "value_origin": origin, "qc_grade": qc, "reason": reason,
            "source_path": source_path, "source_sha256": source_sha,
            "raw_source_path": raw_source_path or None, "raw_source_sha256": raw_source_sha or None,
            "context_id": ctx,
        }
        if extra:
            obs.update(extra)
        observations.append(obs)
        fv_counter[0] += 1
        fvid = f"FV-{fv_counter[0]:06d}"
        mid = micro_by[ms]["molecule_id"]
        feature_values.append({
            "feature_value_id": fvid, "molecule_id": mid, "microstate_id": ms, "feature_id": fid,
            "context_id": ctx, "value": value if eligible else (value if (not missing_reason and qc in ("QC-B", "QC-C") and not _constructed(origin)) else None),
            "unit": unit, "qc_grade": qc, "eligible": eligible,
            "missing_reason": missing_reason,
            "source_observation_ids": json.dumps([oid], ensure_ascii=False),
        })
        return oid

    def _constructed(origin):
        return origin == "constructed"

    # ---- core239 features
    for ik in sorted(core_by):
        r = core_by[ik]
        ms = "MS-" + ik + "-01" if ik == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N" else "MS-" + ik
        conflict = "OHLUUHNLEMFGTQ-UHFFFAOYSA-N" == ik
        for fid, col, unit, ctx, calc, defn in CORE_FEATS:
            val = _get(r, col)
            present = val is not None
            if conflict:
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, val if present else None, unit,
                               "computed" if present else "missing", QC_B if present else QC_D,
                               "tautomer conflict unresolved; electronic-state feature isolated", False,
                               "tautomer_conflict_unresolved" if present else "missing_value",
                               src_labels["core"], sha_core)
                continue
            if present:
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, val, unit, "computed", QC_A,
                               "ok", True, "", src_labels["core"], sha_core)
            else:
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, None, unit, "missing", QC_D,
                               "value not computed/present in source table", False,
                               f"missing_in_source:{col}", src_labels["core"], sha_core)

    # ---- w21 features
    zero_donor_iks = {r["inchikey"] for r in zero_donor}
    for ik in sorted(w21_by):
        r = w21_by[ik]
        ms = "MS-" + ik + "-02" if ik == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N" else "MS-" + ik
        conflict = ik == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N"
        neutral_single = str(r.get("eligible_neutral_single", "")).strip() == "1"
        is_zero_donor = ik in zero_donor_iks
        b_w23 = w23_by.get(ik, {})
        b_w24 = w24_by.get(ik, {})
        for fid, col, unit, calc, ctx, env, source, cls, deps, defn in W21_FEATS:
            if source == "w23":
                val = _get(b_w23, col)
                sp, ssh = src_labels["w23"], sha_w23
                rawp, raws = src_labels["w21"], sha_w21
            else:
                val = _get(r, col)
                sp, ssh = src_labels["w21"], sha_w21
                rawp, raws = (src_labels["w23"], sha_w23) if cls in ("free", "li") else ("", "")
            present = val is not None
            req_li = cls in ("li", "redox_li")
            origin = "derived" if fid in (
                "w21.gfn2_D_orb_gas_ev", "w21.gfn2_D_orb_water_ev", "w21.gfn2_D_IP_gas_ev",
                "w21.gfn2_D_IP_water_ev", "w21.gfn2_environment_amp_free_ev", "w21.gfn2_environment_amp_li_ev") else "computed"

            if conflict:
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, val if present else None, unit,
                               origin if present else "missing", QC_B if present else QC_D,
                               "tautomer conflict unresolved; electronic-state feature isolated", False,
                               "tautomer_conflict_unresolved" if present else "missing_value", sp, ssh, rawp, raws)
                continue
            if is_zero_donor and req_li:
                # never carry the raw invalid Li value into the export
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, None, unit, "missing", QC_D,
                               "invalid Li state: donor_atoms=0; raw value not carried into export", False,
                               "illegal_li_state_no_donor_atoms", sp, ssh, rawp, raws)
                continue
            if not neutral_single:
                qc = QC_C if present else QC_D
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, val if present else None, unit,
                               origin if present else "missing", qc,
                               "non-target entity (salt/ion pair or neutral metal complex); negative control only" if present else "value missing",
                               False, "" if present else f"missing_in_source:{col}", sp, ssh, rawp, raws)
                continue
            if cls in ("redox", "redox_li", "legal"):
                qc = QC_C if present else QC_D
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, val if present else None, unit,
                               origin if present else "missing", qc,
                               "cross-charge-state/legality feature; reduction axis NOT_ESTABLISHED; audit/negative-control only" if present else "value missing",
                               False, "" if present else f"missing_in_source:{col}", sp, ssh, rawp, raws)
                continue
            # neutral single, free or valid Li
            if present:
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, val, unit, origin, QC_A,
                               "ok", True, "", sp, ssh, rawp, raws)
            else:
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, None, unit, "missing", QC_D,
                               "value missing in source", False, f"missing_in_source:{col}", sp, ssh, rawp, raws)

    # ---- A23 features
    main_iks = {r["inchikey"] for r in a23 if str(r.get("ensemble_labeled", "")).strip().lower() == "yes"}
    for ik in sorted(a23_by):
        r = a23_by[ik]
        ms = "MS-" + ik
        in_union = ik in union_by
        is_main = ik in main_iks
        ctx = "CTX-A23-MAIN-ENSEMBLE" if is_main else "CTX-A23-EXT-SINGLE"
        calc = "CALC-A23-MAIN" if is_main else "CALC-A23-EXT"
        base = src_labels["a23"]
        for fid, col, unit, req_li, req_ens, deps, defn in A23_FEATS:
            raw = r.get(col)
            val = common.fnum(raw) if col != "D_coord_positive" else (int(float(raw)) if str(raw).strip() not in ("", "None") else None)
            present = val is not None
            if not in_union:
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, val if present else None, unit,
                               "computed" if present else "missing", QC_B if present else QC_D,
                               "A23-only molecule; structure unresolved; feature isolated", False,
                               "identity_unresolved_structure", base, sha_a23)
                continue
            # constructed-zero / derived-from-constructed rules for extension
            if not is_main and fid in ("a23.D_ens_ev", "a23.D_coord_ev", "a23.D_coord_positive"):
                origin = "constructed"
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, val if present else 0.0, unit,
                               origin, QC_B,
                               "extension single-conformer: D_ens is a constructed 0, not a measured ensemble correction",
                               False, "constructed_ensemble_zero_not_measured", base, sha_a23)
                continue
            if not is_main and fid == "a23.D_coord_single_ev":
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, val if present else None, unit,
                               "derived" if present else "missing", QC_B if present else QC_D,
                               "primary->min single-conformer; real for extension molecules", False,
                               "" if present else "missing_value", base, sha_a23)
                continue
            origin = "derived" if fid in ("a23.D_coord_ev", "a23.D_coord_single_ev", "a23.D_thermal_ev",
                                          "a23.D_ens_ev", "a23.D_coord_positive") else "computed"
            if present:
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, val, unit, origin, QC_B,
                               "A23 protocol-specific exploratory descriptor (OR-P5 not confirmed); sensitivity only",
                               False, "", base, sha_a23)
            else:
                add_obs_and_fv(ms, fid, ctx, calc, CALC_META[calc], None, None, unit, "missing", QC_D,
                               "value missing in A23 source", False, "missing_in_source", base, sha_a23)

    # ---- STRICT-48 ensemble features
    struct_by = {}
    for s in strict_struct:
        key = (s.get("mol_id"), s.get("slot"))
        # prefer an accepted/ready primary member
        if key not in struct_by or s.get("member_role") == "primary":
            struct_by[key] = s
    for r in strict_labels:
        code, st = r["mol_id"], r["state"]
        ik = STRICT_MOL[code]
        ms = "MS-" + ik + STRICT_STATE_SUFFIX[st]
        struct = struct_by.get((code, st), {})
        geom_sha = struct.get("final_geometry_sha256") or None
        ctx = f"CTX-STRICT48-{st}"
        for col, unit, defn in STRICT_FEATS:
            fid = f"ens.{st}.{col}"
            val = common.fnum(r.get(col))
            if val is None:
                add_obs_and_fv(ms, fid, ctx, "CALC-STRICT48", CALC_META["CALC-STRICT48"], None, None, unit,
                               "missing", QC_D, "value missing in STRICT-48 labels", False, "missing_value",
                               src_labels["strict_l"], sha_strict_l, src_labels["strict_s"], sha_strict_s,
                               geom_sha, "ensemble")
                continue
            if st == "M":
                add_obs_and_fv(ms, fid, ctx, "CALC-STRICT48", CALC_META["CALC-STRICT48"], None, val, unit,
                               "computed", QC_A, "ok (neutral target state; accepted STRICT-48 state)", True, "",
                               src_labels["strict_l"], sha_strict_l, src_labels["strict_s"], sha_strict_s,
                               geom_sha, "ensemble")
            else:
                add_obs_and_fv(ms, fid, ctx, "CALC-STRICT48", CALC_META["CALC-STRICT48"], None, val, unit,
                               "computed", QC_C,
                               "non-target electronic/coordination state; negative-control only", False, "",
                               src_labels["strict_l"], sha_strict_l, src_labels["strict_s"], sha_strict_s,
                               geom_sha, "ensemble")

    # =====================================================================
    # 6. write observation / feature value tables
    # =====================================================================
    obs_fields = ["observation_id", "calc_id", "microstate_id", "conformer_id", "geometry_sha256",
                  "method", "basis", "software_version", "environment", "property", "value", "unit",
                  "value_origin", "qc_grade", "reason", "source_path", "source_sha256",
                  "raw_source_path", "raw_source_sha256", "context_id"]
    common.write_csv(out / "COMPUTATIONAL_OBSERVATIONS.csv", observations, obs_fields)
    fv_fields = ["feature_value_id", "molecule_id", "microstate_id", "feature_id", "context_id",
                 "value", "unit", "qc_grade", "eligible", "missing_reason", "source_observation_ids"]
    common.write_csv(out / "FEATURE_VALUES.csv", feature_values, fv_fields)

    # =====================================================================
    # 7. QC counts
    # =====================================================================
    qc_rows = []

    def add_qc(step_id, scope, unit, total, passed, excluded, reason, note=""):
        qc_rows.append({"step_id": step_id, "scope": scope, "unit": unit, "total": total,
                        "passed": passed, "excluded": excluded, "reason": reason, "note": note})

    n_union = len(union)
    n_core = len(core)
    n_w21 = len(w21)
    n_overlap = len(set(core_by) & set(w21_by))
    add_qc("ID.CORE239", "CORE239 records", "molecule", n_core, n_core, 0, "none", "identity_verified=1")
    add_qc("ID.W21_246", "W21-246 records", "molecule", n_w21, n_w21, 0, "none", "includes salts/complex")
    add_qc("ID.OVERLAP", "CORE239 ∩ W21-246", "molecule", n_overlap, n_overlap, 0, "none", "125 overlap")
    add_qc("ID.UNION", "identity union", "molecule", n_union, n_union, 0, "none", "239+246-125=360")
    add_qc("ID.SALT_ION_PAIR", "identity_class=salt_or_ion_pair", "molecule", 27, 0, 27, "multi-component salt/ion pair", "negative control")
    add_qc("ID.METAL_COMPLEX", "identity_class=neutral_complex_disconnected", "molecule", 1, 0, 1, "disconnected neutral metal complex", "negative control")
    add_qc("ID.NAME_ALIAS", "name synonyms", "molecule", 4, 4, 0, "same InChIKey/SMILES; names differ", "identity resolved by InChIKey")
    add_qc("ID.TAUTOMER_CONFLICT", "tautomer/SMILES conflict", "molecule", 1, 0, 1, "different explicit SMILES under one standard InChIKey", "N-methylacetamide; two microstates isolated")
    add_qc("ID.A23_ONLY", "A23 records outside the 360 union", "molecule", len(a23_only), 0, len(a23_only), "no structure in A committed tables", "isolated")
    add_qc("LI.TOTAL", "W21-246 Li-calculation rows", "molecule", n_w21, sum(1 for r in w21 if _sval(r, "gfn2_homo_li_gas_ev") is not None), n_w21 - sum(1 for r in w21 if _sval(r, "gfn2_homo_li_gas_ev") is not None), "Li value missing in 7 rows", "239 present; 7 missing")
    add_qc("LI.DONOR_ZERO", "donor_atoms=0", "molecule", len(zero_donor), 0, len(zero_donor), "no donor site for Li+ complex", "60 have Li values; 2 have none")
    add_qc("LI.ZERO_DONOR_WITH_VALUES", "donor_atoms=0 with Li numerical values", "molecule", 60, 0, 60, "invalid Li state", "raw values not carried into export")
    add_qc("LI.ZERO_DONOR_NO_VALUES", "donor_atoms=0 without Li values", "molecule", 2, 0, 2, "Li calculation missing/failed", "2-Fluoro-2-methylbutane; 2-Methylbutane")
    add_qc("LI.NEGATIVE_MULLIKEN", "Li Mulliken ~ -8 / dissociated", "molecule", 2, 0, 2, "Li Mulliken charge -8.1342/-7.7309; dissociated", "n-Hexane; Ethylcyclobutane")
    add_qc("LI.VALID_NEUTRAL_DONOR", "eligible neutral single with donor_atoms>0", "molecule", 156, 156, 0, "none", "218 neutral single - 62 zero donor = 156")
    add_qc("LI.ELIGIBLE_AFTER_ISOLATION", "valid neutral donor molecules with Li features eligible", "molecule", 156, 155, 1, "N-methylacetamide tautomer conflict isolated", "155 eligible; 1 isolated")
    n_gfn2_pol_missing = sum(1 for r in core if _sval(r, "gfn2_polarizability_au") is None)
    n_orca_sp_pol_missing = sum(1 for r in core if _sval(r, "orca_sp_polarizability_au") is None)
    n_orca_opt_pol_missing = sum(1 for r in core if _sval(r, "orca_opt_polarizability_au") is None)
    add_qc("POLAR.GFN2_MISSING", "GFN2 polarizability missing", "molecule", n_core, n_core - n_gfn2_pol_missing, n_gfn2_pol_missing, "GFN2 polarizability not computed", "26/239")
    add_qc("POLAR.ORCA_SP_MISSING", "ORCA SP polarizability missing", "molecule", n_core, n_core - n_orca_sp_pol_missing, n_orca_sp_pol_missing, "ORCA SP polarizability not missing", "0/239")
    add_qc("POLAR.ORCA_OPT_MISSING", "ORCA Opt polarizability missing", "molecule", n_core, n_core - n_orca_opt_pol_missing, n_orca_opt_pol_missing, "ORCA Opt polarizability not missing", "0/239")
    n_a23 = len(a23)
    n_a23_main = sum(1 for r in a23 if str(r.get("ensemble_labeled", "")).strip().lower() == "yes")
    n_a23_ext = n_a23 - n_a23_main
    add_qc("A23.TOTAL", "A23 records", "molecule", n_a23, n_a23, 0, "none", "12 main + 11 extension")
    add_qc("A23.MAIN", "A23 ensemble_labeled=yes", "molecule", n_a23_main, n_a23_main, 0, "none", "real ensemble")
    add_qc("A23.EXTENSION", "A23 ensemble_labeled=no", "molecule", n_a23_ext, n_a23_ext, 0, "none", "single-conformer; D_ens constructed 0")
    add_qc("A23.EXT_D_ENS_CONSTRUCTED", "extension D_ens constructed zero", "molecule", n_a23_ext, 0, n_a23_ext, "constructed zero, not a measured ensemble correction", "D_ens/D_coord not eligible")
    add_qc("A23.UNRESOLVED", "A23 outside union (unresolved structure)", "molecule", len(a23_only), 0, len(a23_only), "no structure", "PS, SN, THTO, ES")
    add_qc("A23.MAPPED_TO_UNION", "A23 mapped to 360 union", "molecule", n_a23 - len(a23_only), n_a23 - len(a23_only), 0, "none", "19/23")
    n_states = len(strict_labels)
    add_qc("STRICT48.STATES", "STRICT-48 state rows", "state", n_states, n_states, 0, "none", "48 states = 12 molecules x 4 states (not 48 molecules)")
    add_qc("STRICT48.MOLECULES", "STRICT-48 unique molecules", "molecule", len({r["mol_id"] for r in strict_labels}), len({r["mol_id"] for r in strict_labels}), 0, "none", "12 molecules")
    n_conf_by_kind = {}
    for c in conflict_rows:
        n_conf_by_kind[c["kind"]] = n_conf_by_kind.get(c["kind"], 0) + 1
    for k, v in sorted(n_conf_by_kind.items()):
        add_qc(f"CONFLICT.{k.upper()}", f"conflict rows kind={k}", "row", v, v, 0, "recorded", "")
    n_fv = len(feature_values)
    n_fv_elig = sum(1 for r in feature_values if r["eligible"] is True)
    n_fv_null = sum(1 for r in feature_values if r["value"] is None)
    add_qc("FEATURE_VALUES.TOTAL", "feature values", "row", n_fv, n_fv, 0, "none", "")
    add_qc("FEATURE_VALUES.ELIGIBLE", "feature values eligible=true", "row", n_fv, n_fv_elig, n_fv - n_fv_elig, "not eligible (QC-B/C/D, missing or constructed)", "main-model eligible")
    add_qc("FEATURE_VALUES.NULL", "feature values null", "row", n_fv, n_fv - n_fv_null, n_fv_null, "missing or masked", "")
    for g in (QC_A, QC_B, QC_C, QC_D):
        add_qc(f"FEATURE_VALUES.{g}", f"feature values qc_grade={g}", "row", n_fv,
               sum(1 for r in feature_values if r["qc_grade"] == g), 0, "grade count", "")
    n_obs = len(observations)
    add_qc("OBSERVATIONS.TOTAL", "computational observations", "row", n_obs, n_obs, 0, "none", "")
    add_qc("OBSERVATIONS.CONSTRUCTED", "observations value_origin=constructed", "row", n_obs,
           sum(1 for r in observations if r["value_origin"] == "constructed"), 0, "constructed zeros", "not measured")
    add_qc("OBSERVATIONS.MISSING", "observations value_origin=missing", "row", n_obs,
           sum(1 for r in observations if r["value_origin"] == "missing"), 0, "missing values", "")
    add_qc("MICROSTATES.TOTAL", "microstates", "row", len(micro_rows), len(micro_rows), 0, "none", "360 base + 1 tautomer split + 4 A23-only + 36 STRICT electronic states")
    add_qc("MOLECULES.TOTAL", "parent molecules", "row", len(master_rows), len(master_rows), 0, "none", "360 union + 4 A23-only")
    add_qc("SOURCE_MAP.TOTAL", "source map rows", "row", len(source_rows), len(source_rows), 0, "none", "239+246+23+48=556")
    common.write_csv(out / "QC_COUNTS.csv", qc_rows,
                     ["step_id", "scope", "unit", "total", "passed", "excluded", "reason", "note"])

    # =====================================================================
    # 8. contract copy, package status, manifest
    # =====================================================================
    (out / "CROSS_REPO_CONTRACT_v1.md").write_bytes(common.CONTRACT_PATH.read_bytes())
    common.write_text(out / "PACKAGE_STATUS.txt", "FORMAL\nCROSS-REPO 1.0 A export (contract v1.0.0)\n")
    schema = common.load_schema()
    manifest_files = []
    for fname, spec in schema["files"].items():
        p = out / fname
        with p.open(encoding="utf-8", newline="") as fh:
            nrows = sum(1 for _ in fh) - 1
        manifest_files.append({
            "path": fname, "bytes": p.stat().st_size, "rows": nrows,
            "primary_key": spec["primary_key"], "sha256": common.sha256_file(p),
        })
    manifest = {
        "manifest_schema": "cross_repo_v1.manifest/1.0.0",
        "contract_version": schema["contract_version"],
        "contract_sha256": common.contract_sha(),
        "package_status": "FORMAL",
        "date": DATE,
        "source_commit": "e245f91cb6e9ba9f8deef6dda48ecfcd68d9a9a5",
        "repo_b_anchor": "6b13726cf9faa270be48edbec02a8454380bd963",
        "repo_b_design_anchors": ["f0fde1d", "cdf8f7e", "2521272", "be8bee9"],
        "generation_code_commit": _git_head(),
        "environment": {"python": sys.version.split()[0], "rdkit": _rdkit_version()},
        "generation_command": "python -X utf8 scripts/cross_repo_v1/export.py --out outputs/cross_repo_v1/export",
        "files": manifest_files,
    }
    common.write_text(out / "manifest.json", json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")

    if verbose:
        print(f"export OK: molecules={len(master_rows)} microstates={len(micro_rows)} "
              f"source_map={len(source_rows)} observations={len(observations)} "
              f"features={len(cat_rows)} feature_values={len(feature_values)} "
              f"conflicts={len(conflict_rows)} qc={len(qc_rows)}")
    return out


def _git_head():
    try:
        import subprocess
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=str(common.REPO), text=True).strip()
    except Exception:
        return ""


def _rdkit_version():
    try:
        import rdkit
        return getattr(rdkit, "__version__", "")
    except Exception:
        return ""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(common.OUT / "export"))
    ap.add_argument("--w21-source", default=None)
    ap.add_argument("--no-validate", action="store_true")
    args = ap.parse_args()
    out = build(Path(args.out), Path(args.w21_source) if args.w21_source else None)
    if not args.no_validate:
        ok, issues, warnings, info = validate.validate_package(out)
        print(f"validate: {'OK' if ok else 'FAILED'} issues={len(issues)} warnings={len(warnings)}")
        for x in issues[:50]:
            print("  ERROR:", x)
        return 0 if ok else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
