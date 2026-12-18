#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP6: microphysics handoff interface to Repo B.

Builds (zero new calculations):
  - descriptor_catalog.csv: definition/units/protocol/domain/cost/failure/
    leakage/validation/evidence for every handed-over descriptor
  - microphysics_handoff_246.csv: W21-246 molecule-level molecular descriptors
    (no target epsilon value; target columns are left to Repo B)
  - microphysics_handoff_A23.csv: Repo A 23-molecule response table
  - handoff_manifest.json
  - CROSS_REPO_HANDOFF_2_0.md
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO_A = _paths.REPO_ROOT
REPO_B = Path(os.environ.get("REPO_B", r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML"))
BASE = REPO_A / "outputs/physics_completion/open_research_2_0"
OUT = BASE / "wp6_20261217"
DATE_LABEL = "2026-12-17"
MEDIA = (("thf", 7.58), ("benzaldehyde", 18.0), ("water", 80.4))


def _read(path: Path) -> list:
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _s(v) -> str:
    return "" if v is None else str(v).strip()


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main() -> int:
    paths = {
        "w21": REPO_B / "data/processed/w21_chemical_space_metadata.csv",
        "w23m": REPO_B / "data/processed/w23_orbital_medium_layer.csv",
        "w23r": REPO_B / "data/processed/w23_redox_dscf_layer.csv",
        "w24c": REPO_B / "data/processed/w24_condition_redox_layer.csv",
        "legal": REPO_B / "data/processed/redox_state_legality_registry.csv",
        "xtb239": REPO_B / "outputs/b100/deliverables/xtb_descriptors_b100.csv",
        "b3lyp": REPO_B / "outputs/b100/deliverables/dft_descriptors_b100.csv",
        "orca": REPO_B / "outputs/b700/orca_r2scan3c_descriptors.csv",
        "wp2a": BASE / "wp2a_20261217/descriptor_levels_239.csv",
        "universe": BASE / "wp1_20261217/molecule_universe.csv",
        "a_export": REPO_A / "outputs/physics_completion/open_research/wp_a1_20261217/cross_repo_export.csv",
        "a_unified": REPO_A / "outputs/physics_completion/open_research/wp_a1_20261217/unified_physical_response.csv",
    }
    for p in paths.values():
        if not p.exists():
            raise SystemExit("missing input: %s" % p)

    w21 = {_s(r["molecule_id"]): r for r in _read(paths["w21"])}
    w23m = {_s(r["inchikey"]): r for r in _read(paths["w23m"])}
    w23r = {_s(r["inchikey"]): r for r in _read(paths["w23r"])}
    w24c = {_s(r["inchikey"]): r for r in _read(paths["w24c"])}
    legal = {}
    for r in _read(paths["legal"]):
        if r["level"] == "gfn2" and r["medium"] == "gas":
            legal[_s(r["inchikey"])] = r
    xtb239 = {_s(r["inchikey"]): r for r in _read(paths["xtb239"])}
    b3 = {_s(r["inchikey"]): r for r in _read(paths["b3lyp"])}
    orca = {_s(r["inchikey"]): r for r in _read(paths["orca"])}
    wp2a = {_s(r["inchikey"]): r for r in _read(paths["wp2a"])}
    univ = {_s(r["inchikey"]): r for r in _read(paths["universe"])}
    a_export_rows = _read(paths["a_export"])
    a_exp = {_s(r["inchikey"]): r for r in a_export_rows}
    a_uni = {_s(r["molecule"]): r for r in _read(paths["a_unified"])}
    a_by_ik = a_exp

    # ------------------------------------------------- descriptor catalog ----
    catalog = [
        {
            "descriptor_id": "A_S_f", "name": "S_f (oxidation free energy, free molecule)",
            "physical_definition": "G(M_plus)-G(M), adiabatic Gibbs at 298.15 K",
            "units": "eV", "protocol": "wB97X-D4/def2-TZVPD/SMD(MeCN)+AnFreq qRRHO (Repo A)",
            "applicable_domain": "Repo A 23 molecules (12 main ensemble, 11 extension single) and same protocol",
            "computational_cost": "high (ORCA Opt+AnFreq)",
            "known_failure_modes": "not an experimental onset; not a real electrolyte window; no explicit solvent; not validated by Gate 1",
            "target_leakage_risk": "high if used to predict itself/computed labels; do not use as predictor of S_f",
            "independent_validation_status": "not externally validated; Gate 1 NOT_PASSED",
            "source_dataset": "wp_a1 unified_physical_response.csv", "evidence_grade": "C",
            "notes": "Use only with protocol and definition attached.",
        },
        {
            "descriptor_id": "A_S_Li", "name": "S_Li (oxidation free energy, Li-coordinated)",
            "physical_definition": "G(LiM_2plus)-G(LiM_plus), adiabatic Gibbs at 298.15 K",
            "units": "eV", "protocol": "wB97X-D4/def2-TZVPD/SMD(MeCN)+AnFreq qRRHO (Repo A)",
            "applicable_domain": "Repo A 23 molecules; main ensemble, extension single",
            "computational_cost": "high (ORCA Opt+AnFreq)",
            "known_failure_modes": "Li-state identity limited; not a redox window; no explicit second shell; extension lacks ensemble",
            "target_leakage_risk": "high if used to predict itself or D_coord",
            "independent_validation_status": "not externally validated; OR-P5 still EXPLORATORY",
            "source_dataset": "wp_a1 unified_physical_response.csv", "evidence_grade": "C",
            "notes": "D_coord = S_Li - S_f is an identity.",
        },
        {
            "descriptor_id": "A_D_coord", "name": "D_coord (Li-coordination oxidation shift)",
            "physical_definition": "S_Li - S_f = dG_attach(cation)-dG_attach(neutral)",
            "units": "eV", "protocol": "wB97X-D4/def2-TZVPD/SMD(MeCN)+AnFreq qRRHO",
            "applicable_domain": "Repo A 23; main 12 ensemble",
            "computational_cost": "high",
            "known_failure_modes": "identity/derived; OR-P5 free-energy vs orbital not confirmed; D_ens not comparable to D_elec for most",
            "target_leakage_risk": "identity risk if treated as independent predictor",
            "independent_validation_status": "not externally validated",
            "source_dataset": "wp_a1 unified_physical_response.csv", "evidence_grade": "C",
            "notes": "D_coord = D_elec + D_thermal - D_ens (main).",
        },
        {
            "descriptor_id": "A_D_elec", "name": "D_elec (electronic part)",
            "physical_definition": "D_coord with G replaced by E_el",
            "units": "eV", "protocol": "wB97X-D4/def2-TZVPD/SMD(MeCN)",
            "applicable_domain": "Repo A 23",
            "computational_cost": "high (same ORCA runs)",
            "known_failure_modes": "electronic-only misses thermal/ensemble; OR-P6 shows D_elec alone is not the full D_coord",
            "target_leakage_risk": "identity/derived",
            "independent_validation_status": "not externally validated",
            "source_dataset": "wp_a1 unified_physical_response.csv", "evidence_grade": "C",
            "notes": "Use with D_thermal and D_ens.",
        },
        {
            "descriptor_id": "A_D_thermal", "name": "D_thermal (thermal part)",
            "physical_definition": "D_coord - D_elec (qRRHO, 298.15 K)",
            "units": "eV", "protocol": "wB97X-D4/def2-TZVPD/SMD(MeCN)+AnFreq",
            "applicable_domain": "Repo A 23",
            "computational_cost": "high",
            "known_failure_modes": "single-conformer thermal step; not ensemble-corrected in main",
            "target_leakage_risk": "identity/derived",
            "independent_validation_status": "not externally validated",
            "source_dataset": "wp_a1 unified_physical_response.csv", "evidence_grade": "C",
            "notes": "D_thermal is usually negative (cancels part of D_elec).",
        },
        {
            "descriptor_id": "A_D_ens", "name": "D_ens (conformer ensemble correction)",
            "physical_definition": "D_coord_single - D_coord_ensemble",
            "units": "eV", "protocol": "wB97X-D4/def2-TZVPD/SMD(MeCN)+AnFreq (main ensemble)",
            "applicable_domain": "Repo A main 12 only (extension has no ensemble labels)",
            "computational_cost": "high (multiple conformers x 4 states)",
            "known_failure_modes": "small for most (median share 3.2%); can flip top-6 (TMP/SL); primary conformer may not be global min",
            "target_leakage_risk": "identity/derived",
            "independent_validation_status": "not externally validated",
            "source_dataset": "wp_a1 unified_physical_response.csv", "evidence_grade": "B",
            "notes": "OR-P6 total verdict FAIL; do not call it comparable to D_elec.",
        },
        {
            "descriptor_id": "B_GFN2_HOMO", "name": "GFN2-xTB HOMO (free/Li, gas/water)",
            "physical_definition": "orbital energy from GFN2-xTB/ALPB",
            "units": "eV", "protocol": "GFN2-xTB 6.7.1pre / ALPB; 4 media",
            "applicable_domain": "W21-246 (242 gas-free valid; per-media valid 240/236)",
            "computational_cost": "low (xTB)",
            "known_failure_modes": "absolute HOMO differs from ORCA by ~4.6 eV median; only ordering transfers; not a Gibbs quantity",
            "target_leakage_risk": "low for experimental ε; medium for computed redox labels",
            "independent_validation_status": "ordering transfer B; external orbital->IP chain A (not Li)",
            "source_dataset": "w23_orbital_medium_layer.csv", "evidence_grade": "B",
            "notes": "Use rank/trend only; do not treat as absolute ionization energy.",
        },
        {
            "descriptor_id": "B_GFN2_LUMO", "name": "GFN2-xTB LUMO",
            "physical_definition": "orbital energy from GFN2-xTB/ALPB",
            "units": "eV", "protocol": "GFN2-xTB/ALPB; 4 media",
            "applicable_domain": "W21-246",
            "computational_cost": "low",
            "known_failure_modes": "absolute LUMO differs by ~5.2 eV median from ORCA; ordering transfers; not EA",
            "target_leakage_risk": "low for ε; medium for redox labels",
            "independent_validation_status": "ordering B; absolute no",
            "source_dataset": "w23_orbital_medium_layer.csv", "evidence_grade": "B",
            "notes": "Do not use as absolute EA.",
        },
        {
            "descriptor_id": "B_GFN2_GAP", "name": "GFN2-xTB HOMO-LUMO gap",
            "physical_definition": "LUMO-HOMO gap",
            "units": "eV", "protocol": "GFN2-xTB/ALPB",
            "applicable_domain": "W21-246",
            "computational_cost": "low",
            "known_failure_modes": "absolute MdAPE 0.164 vs ORCA; ordering ρ=0.971",
            "target_leakage_risk": "low",
            "independent_validation_status": "ordering B",
            "source_dataset": "w23_orbital_medium_layer.csv", "evidence_grade": "B",
            "notes": "",
        },
        {
            "descriptor_id": "B_GFN2_D_ORB", "name": "D_orb (Li-coordination HOMO shift)",
            "physical_definition": "HOMO_free - HOMO_Li",
            "units": "eV", "protocol": "GFN2-xTB/ALPB",
            "applicable_domain": "W21-246 (gas/water)",
            "computational_cost": "low",
            "known_failure_modes": "same-level orbital vs dSCF IP agrees; not a Gibbs shift; OR-P5 free-energy relation not confirmed",
            "target_leakage_risk": "medium if used to predict Li free energy (related quantity)",
            "independent_validation_status": "B (227 independent same-platform)",
            "source_dataset": "w23_orbital_medium_layer.csv", "evidence_grade": "B",
            "notes": "Rank/trend proxy only.",
        },
        {
            "descriptor_id": "B_GFN2_D_IP", "name": "D_IP (Li-coordination vertical dSCF IP shift)",
            "physical_definition": "IP_C1 - IP_free (vertical dSCF at fixed geometry)",
            "units": "eV", "protocol": "GFN2-xTB/ALPB; C1=[LiM]+",
            "applicable_domain": "W21-246 (gas/water)",
            "computational_cost": "low (xTB)",
            "known_failure_modes": "vertical dSCF, no ZPE/thermal, not Gibbs; C2 not included; sign conflicts near zero in water",
            "target_leakage_risk": "medium if used to predict D_coord/Gibbs",
            "independent_validation_status": "B (WP3B 227 same-level)",
            "source_dataset": "w23_redox_dscf_layer.csv + w24_condition_redox_layer.csv",
            "evidence_grade": "B", "notes": "Same-level orbital≈IP; not free energy.",
        },
        {
            "descriptor_id": "B_GFN2_EA", "name": "GFN2 vertical dSCF EA (free/C1)",
            "physical_definition": "E(neutral)-E(anion) at neutral geometry (vertical dSCF)",
            "units": "eV", "protocol": "GFN2-xTB/ALPB; 4 media",
            "applicable_domain": "W21-246 (per media valid), but state legality is not reliable",
            "computational_cost": "low",
            "known_failure_modes": "GFN2 EA sign conflicts with ORCA (19 vs 1 positive in 27; only 9 same sign); EA/HOMO/legal not consistent; not diffuse basis; not Gibbs",
            "target_leakage_risk": "medium/high for reduction labels",
            "independent_validation_status": "no reliable validation; WP2C reduction axis undecidable",
            "source_dataset": "w23_redox_dscf_layer.csv", "evidence_grade": "D",
            "notes": "Do not use as reliable reduction-stability label.",
        },
        {
            "descriptor_id": "B_GFN2_STATE_LEGAL", "name": "state legality flag (GFN2 gas)",
            "physical_definition": "geom_ok AND unbound=no AND EA>0 (W33/W34 gate)",
            "units": "0/1", "protocol": "GFN2-xTB/ALPB gas",
            "applicable_domain": "W21-246",
            "computational_cost": "low",
            "known_failure_modes": "level-dependent: ORCA gas legal 0/28; GFN2 vs ORCA legal agreement kappa=0; EA sign consistency 0.877 overall / 0.588 gas",
            "target_leakage_risk": "high if used for reduction labels; derived from EA/HOMO",
            "independent_validation_status": "NOT reliable; WP2C says undecidable",
            "source_dataset": "redox_state_legality_registry.csv", "evidence_grade": "D",
            "notes": "Do not use as a reliable label; provide as flag with warning.",
        },
        {
            "descriptor_id": "B_ORCA_DIPOLE", "name": "ORCA r2SCAN-3c dipole",
            "physical_definition": "gas-phase dipole at GFN2 geometry (L2) and ORCA-opt geometry (L3)",
            "units": "D", "protocol": "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP gas",
            "applicable_domain": "CORE239 (239); B3LYP/def2-SVP 235",
            "computational_cost": "medium",
            "known_failure_modes": "gas-phase, no solvent; absolute vs GFN2 differs; geometry source fixed",
            "target_leakage_risk": "low for ε (independent electronic descriptor); medium if target is computed dipole",
            "independent_validation_status": "method ordering B",
            "source_dataset": "orca_r2scan3c_descriptors.csv + opt table", "evidence_grade": "B",
            "notes": "No target ε used.",
        },
        {
            "descriptor_id": "B_ORCA_POLAR", "name": "ORCA r2SCAN-3c polarizability",
            "physical_definition": "static polarizability (response) at GFN2/ORCA geometry",
            "units": "a.u.", "protocol": "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP gas",
            "applicable_domain": "CORE239 (213 non-null polarizability rows in processed table)",
            "computational_cost": "medium",
            "known_failure_modes": "gas-phase; 26/239 missing polarizability; response method label not fully proven for D4/gCP",
            "target_leakage_risk": "low for ε; derived from same electronic structure",
            "independent_validation_status": "method ordering B",
            "source_dataset": "orca_r2scan3c_descriptors.csv", "evidence_grade": "B",
            "notes": "",
        },
        {
            "descriptor_id": "B_ORCA_ORBITALS", "name": "ORCA HOMO/LUMO/gap (reparsed)",
            "physical_definition": "ORCA r2SCAN-3c gas HOMO/LUMO/gap from committed job.out",
            "units": "eV", "protocol": "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP gas at GFN2 geometry",
            "applicable_domain": "CORE239 (239)",
            "computational_cost": "medium",
            "known_failure_modes": "processed table's homo_lumo_gap_ev_v7 is a GFN2 gap (data-quality fix); gas only; not redox free energy",
            "target_leakage_risk": "low for ε",
            "independent_validation_status": "B; absolute vs GFN2 differs, ordering good",
            "source_dataset": "WP2A descriptor_levels_239.csv (reparsed job.out)", "evidence_grade": "B",
            "notes": "Use the reparsed values, not the old *_v7 gap column.",
        },
        {
            "descriptor_id": "B_B3LYP_DIPOLE_GAP", "name": "B3LYP/def2-SVP dipole and gap",
            "physical_definition": "PySCF B3LYP/def2-SVP gas dipole / HOMO-LUMO gap",
            "units": "D / eV", "protocol": "PySCF B3LYP/def2-SVP, GFN2 geometry",
            "applicable_domain": "CORE239 (235)",
            "computational_cost": "low-medium",
            "known_failure_modes": "historical method layer; different program/basis from ORCA; not interchangeable",
            "target_leakage_risk": "low for ε",
            "independent_validation_status": "historical method layer; B",
            "source_dataset": "dft_descriptors_b100.csv", "evidence_grade": "B",
            "notes": "Keep as historical comparison only.",
        },
        {
            "descriptor_id": "B_ENV_AMP_FREE", "name": "free-state orbital environmental response amplitude",
            "physical_definition": "mean over thf/benzaldehyde/water of |HOMO(m)-HOMO(gas)|",
            "units": "eV", "protocol": "GFN2-xTB/ALPB",
            "applicable_domain": "W21-246 free state (gas+3 media valid)",
            "computational_cost": "low",
            "known_failure_modes": "absolute amplitude tiny for free states; not experimental ε; not Gibbs",
            "target_leakage_risk": "low for ε; medium for computed redox",
            "independent_validation_status": "B",
            "source_dataset": "w23_orbital_medium_layer.csv", "evidence_grade": "B",
            "notes": "Li-state amplitude separately; free ranking stable gas->water, Li not.",
        },
        {
            "descriptor_id": "B_ENV_AMP_LI", "name": "Li-state orbital environmental response amplitude",
            "physical_definition": "mean over thf/benzaldehyde/water of |HOMO_li(m)-HOMO_li(gas)|",
            "units": "eV", "protocol": "GFN2-xTB/ALPB",
            "applicable_domain": "W21-246 Li state",
            "computational_cost": "low",
            "known_failure_modes": "Li-state ranking unstable; amplitude 1-2 orders larger than free; not Gibbs",
            "target_leakage_risk": "medium for computed redox",
            "independent_validation_status": "B",
            "source_dataset": "w23_orbital_medium_layer.csv", "evidence_grade": "B",
            "notes": "",
        },
        {
            "descriptor_id": "B_CONFORMER_COUNT", "name": "conformer count / rotatable bonds",
            "physical_definition": "molecular descriptors from RDKit/GFN2 protocol",
            "units": "count", "protocol": "W21 metadata",
            "applicable_domain": "W21-246",
            "computational_cost": "low",
            "known_failure_modes": "conformer count not a measure of free-energy ensembles; dipole conformer sensitivity is molecule-dependent",
            "target_leakage_risk": "low",
            "independent_validation_status": "structural descriptor; no physical validation",
            "source_dataset": "w21_chemical_space_metadata.csv", "evidence_grade": "C",
            "notes": "",
        },
        {
            "descriptor_id": "B_EXPLICIT_S_LIR", "name": "S_LiR (explicit DME first shell)",
            "physical_definition": "G_ens(LiMR_2plus)-G_ens(LiMR_plus), R=DME",
            "units": "eV", "protocol": "wB97X-D4/def2-TZVPD/SMD(MeCN)+AnFreq; explicit DME",
            "applicable_domain": "Repo A DME/DOL/SL (3 molecules); DEC MISSING",
            "computational_cost": "very high",
            "known_failure_modes": "PROVISIONAL (no method audit); composition differs (extra DME); only 3 molecules; not solvation free energy",
            "target_leakage_risk": "high if used as general predictor",
            "independent_validation_status": "not validated; PROVISIONAL",
            "source_dataset": "liMR_ensemble/s_lir_ens_table.csv", "evidence_grade": "C",
            "notes": "Do not use as a general feature.",
        },
        {
            "descriptor_id": "B_TARGET_EPS", "name": "experimental static dielectric constant",
            "physical_definition": "static relative permittivity (pure liquid)",
            "units": "dimensionless", "protocol": "Repo B experimental compilation",
            "applicable_domain": "Repo B dielectric dataset",
            "computational_cost": "experimental",
            "known_failure_modes": "macroscopic; mixture ≠ pure component; measurement uncertainty; not an electronic descriptor",
            "target_leakage_risk": "YES for ε prediction (target/label) — never use as an input feature",
            "independent_validation_status": "target label",
            "source_dataset": "data/dielectric_v04.csv", "evidence_grade": "A (target)",
            "notes": "Kept outside microphysics_handoff_246 to avoid leakage.",
        },
    ]
    _write_csv(OUT / "descriptor_catalog.csv", catalog, list(catalog[0].keys()))

    # -------------------------------------------- W21-246 molecule table -----
    handoff_rows = []
    for ik in sorted(w21):
        m = w21[ik]
        o = w23m.get(ik, {})
        r = w23r.get(ik, {})
        c = w24c.get(ik, {})
        lg = legal.get(ik, {})
        x = xtb239.get(ik, {})
        b = b3.get(ik, {})
        orr = orca.get(ik, {})
        w2 = wp2a.get(ik, {})
        u = univ.get(ik, {})
        a = a_by_ik.get(ik, {})
        ident = _s(u.get("identity_class"))

        def gv(d, key):
            return _f(d.get(key)) if d else None

        gas_hf, gas_hl = gv(o, "gas_free_homo_eV"), gv(o, "gas_li_homo_eV")
        w_hf, w_hl = gv(o, "free_water_homo_eV"), gv(o, "li_water_homo_eV")
        gas_ipf, gas_ipc = gv(r, "ip_gas_eV"), gv(c, "c1_gas_ip_eV")
        w_ipf, w_ipc = gv(r, "ip_water_eV"), gv(c, "c1_water_ip_eV")
        gas_eaf, gas_eac = gv(r, "ea_gas_eV"), gv(c, "c1_gas_ea_eV")
        w_eaf, w_eac = gv(r, "ea_water_eV"), gv(c, "c1_water_ea_eV")
        # free/li environment amplitude
        def amp(state):
            base = gv(o, f"gas_{state}_homo_eV")
            vals = []
            for medium, _ in MEDIA:
                v = gv(o, f"{state}_{medium}_homo_eV")
                if v is not None and base is not None:
                    vals.append(abs(v - base))
            return float(sum(vals) / len(vals)) if vals else None
        rec = {
            "inchikey": ik, "name": _s(m.get("name")),
            "family": _s(m.get("structural_family")),
            "formal_charge": _s(m.get("formal_charge")),
            "identity_class": ident,
            "in_A23": int(ik in a_by_ik),
            "in_CORE239": int(ik in wp2a),
            "donor_atoms": _s(m.get("donor_atoms")),
            "rotatable_bonds": _s(m.get("rotatable_bonds")),
            "conformer_count": _s(m.get("conformer_count")),
            "gfn2_homo_free_gas_ev": gas_hf,
            "gfn2_lumo_free_gas_ev": gv(o, "gas_free_lumo_eV"),
            "gfn2_gap_free_gas_ev": gv(o, "gas_free_gap_eV"),
            "gfn2_homo_li_gas_ev": gas_hl,
            "gfn2_lumo_li_gas_ev": gv(o, "gas_li_lumo_eV"),
            "gfn2_gap_li_gas_ev": gv(o, "gas_li_gap_eV"),
            "gfn2_D_orb_gas_ev": (gas_hf - gas_hl) if (gas_hf is not None and gas_hl is not None) else None,
            "gfn2_HOMO_free_water_ev": w_hf,
            "gfn2_HOMO_li_water_ev": w_hl,
            "gfn2_D_orb_water_ev": (w_hf - w_hl) if (w_hf is not None and w_hl is not None) else None,
            "gfn2_IP_free_gas_ev": gas_ipf,
            "gfn2_IP_C1_gas_ev": gas_ipc,
            "gfn2_D_IP_gas_ev": (gas_ipc - gas_ipf) if (gas_ipc is not None and gas_ipf is not None) else None,
            "gfn2_D_IP_water_ev": (w_ipc - w_ipf) if (w_ipc is not None and w_ipf is not None) else None,
            "gfn2_EA_free_gas_ev": gas_eaf,
            "gfn2_EA_free_water_ev": w_eaf,
            "gfn2_EA_C1_gas_ev": gas_eac,
            "gfn2_EA_C1_water_ev": w_eac,
            "gfn2_state_legal_gas": _s(lg.get("legal")),
            "gfn2_homo_bound_gas": _s(lg.get("homo_bound")),
            "gfn2_ea_positive_gas": _s(lg.get("ea_positive")),
            "gfn2_environment_amp_free_ev": amp("free"),
            "gfn2_environment_amp_li_ev": amp("li"),
            "gfn2_dipole_D": gv(x, "dipole_D"),
            "gfn2_polarizability_au": gv(x, "polarizability_au"),
            "gfn2_gap_b100_ev": gv(x, "homo_lumo_gap_ev_v7") or gv(x, "homo_lumo_gap_ev"),
            "orca_dipole_D": gv(orr, "dipole_D_v7"),
            "orca_polarizability_au": gv(orr, "polarizability_au_v7"),
            "orca_homo_sp_ev": gv(w2, "homo_orca_sp_ev"),
            "orca_lumo_sp_ev": gv(w2, "lumo_orca_sp_ev"),
            "orca_gap_sp_ev": gv(w2, "gap_orca_sp_ev"),
            "b3lyp_dipole_D": gv(b, "dft_dipole_D"),
            "b3lyp_gap_ev": gv(b, "dft_homo_lumo_gap_ev"),
            "repo_a_S_f_ev": gv(a, "S_f_ev"),
            "repo_a_S_Li_ev": gv(a, "S_Li_ev"),
            "repo_a_D_coord_ev": gv(a, "D_coord_ev"),
        }
        handoff_rows.append(rec)
    _write_csv(OUT / "microphysics_handoff_246.csv", handoff_rows,
               list(handoff_rows[0].keys()))

    # ------------------------------------------------ Repo A 23 table --------
    a_rows = []
    for ik, r in sorted(a_by_ik.items()):
        nm = _s(r.get("molecule"))
        u = a_uni.get(nm, {})
        a_rows.append({
            "inchikey": ik, "molecule": nm, "family": _s(r.get("family")),
            "cohort": _s(r.get("cohort")),
            "method": _s(r.get("method")),
            "protocol_version": _s(r.get("protocol_version")),
            "ensemble_labeled": _s(r.get("ensemble_labeled")),
            "S_f_ev": _f(r.get("S_f_ev")), "S_Li_ev": _f(r.get("S_Li_ev")),
            "D_coord_ev": _f(r.get("D_coord_ev")),
            "D_coord_single_ev": _f(u.get("D_coord_single_ev")),
            "D_electronic_ev": _f(u.get("D_electronic_ev")),
            "D_thermal_ev": _f(u.get("D_thermal_ev")),
            "D_ens_ev": _f(u.get("D_ens_ev")),
            "D_coord_positive": int((_f(r.get("D_coord_ev")) or 0) > 0),
        })
    _write_csv(OUT / "microphysics_handoff_A23.csv", a_rows,
               list(a_rows[0].keys()))

    manifest = {
        "schema": "open_research_2_0.wp6.handoff_manifest/v1",
        "date": DATE_LABEL,
        "repo_b_anchor": "617be6c",
        "files": {
            "descriptor_catalog.csv": {"sha256": _sha256(OUT / "descriptor_catalog.csv"),
                                       "rows": len(catalog)},
            "microphysics_handoff_246.csv": {
                "sha256": _sha256(OUT / "microphysics_handoff_246.csv"),
                "rows": len(handoff_rows)},
            "microphysics_handoff_A23.csv": {
                "sha256": _sha256(OUT / "microphysics_handoff_A23.csv"),
                "rows": len(a_rows)},
        },
        "target_policy": ("Experimental epsilon is NOT included as a handoff feature; "
                          "microphysics_handoff_246 contains only molecular descriptors. "
                          "Repo B should join its own labels."),
        "validation_policy": ("No descriptor is claimed to predict liquid-phase macroscopic "
                              "properties; descriptors carry evidence grades and domains."),
    }
    (OUT / "handoff_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    rep = []
    rep.append("# CROSS-REPO HANDOFF 2.0 — 向 Repo B 的微观物理接口\n")
    rep.append(f"- 日期：{DATE_LABEL}；Repo B 锚点：`617be6c`；零新计算")
    rep.append("- 接口清单：`descriptor_catalog.csv`（22 个描述符/目标）、"
               "`microphysics_handoff_246.csv`（246 分子）、"
               "`microphysics_handoff_A23.csv`（23 分子）、`handoff_manifest.json`。\n")
    rep.append("## 1. 最重要边界\n")
    rep.append("1. **不宣称这些描述符能预测液相宏观性质**；液相/宏观验证属于 Repo B。")
    rep.append("2. **不包含实验 ε 作为特征**；`microphysics_handoff_246.csv` 只有分子描述符，"
               "Repo B 自行 join 标签，避免目标泄漏。")
    rep.append("3. 所有描述符都带：物理定义、单位、协议、适用域、成本、失效条件、目标泄漏风险、"
               "独立验证状态、证据等级。")
    rep.append("4. A 级证据只有外部排序链（H4-1/2/3），且不是 Li 配位；OR-P5 仍 EXPLORATORY。")
    rep.append("5. 还原轴/态合法性为 D，不得作为可靠标签；GFN2 EA 绝对符号不可用。\n")
    rep.append("## 2. 描述符分组（详见 catalog）\n")
    rep.append("| 组 | 描述符 | 证据等级 | 适用域 |")
    rep.append("|---|---|---|---|")
    rep.append("| Repo A 响应 | A_S_f, A_S_Li, A_D_coord, A_D_elec, A_D_thermal, A_D_ens | C/B | Repo A 23 |")
    rep.append("| Repo B 轨道/方法 | B_GFN2_HOMO/LUMO/GAP, B_ORCA_DIPOLE/POLAR/ORBITALS, B_B3LYP | B | W21-246 / CORE239 |")
    rep.append("| Li 配位 | B_GFN2_D_ORB, B_GFN2_D_IP | B | W21-246 |")
    rep.append("| 环境响应 | B_ENV_AMP_FREE, B_ENV_AMP_LI | B | W21-246 |")
    rep.append("| 态合法性/还原 | B_GFN2_EA, B_GFN2_STATE_LEGAL | D | W21-246（不可靠） |")
    rep.append("| 显式壳层 | B_EXPLICIT_S_LIR | C (PROVISIONAL) | 3 分子 |")
    rep.append("| 目标（不入特征） | B_TARGET_EPS | 目标 | Repo B |")
    rep.append("")
    rep.append("## 3. 使用建议（Repo B）\n")
    rep.append("- 用 `D_orb`、`D_IP` 做**排序/趋势**代理，不做绝对自由能或窗口。")
    rep.append("- 用 `ORCA` 描述符（偶极/极化率/轨道）时，确认几何来源（GFN2 geometry vs ORCA opt）与层级。")
    rep.append("- 把 `state_legality`/`EA` 只作为**带警告标志**，不进入可靠还原稳定性回归。")
    rep.append("- 若做 ε 预测，不要把 `B_TARGET_EPS` 或任何由 ε 派生的量当特征；"
               "`microphysics_handoff_246` 已排除 ε。")
    rep.append("- 读取后按 InChIKey join；merge 前检查 `identity_class`（含盐/离子对）。")
    rep.append("")
    rep.append("## 4. 已知失效条件（必读）\n")
    rep.append("- GFN2 绝对 HOMO/LUMO 与 ORCA 差数 eV；IP 差 ~4.8 eV（WP2A）。")
    rep.append("- GFN2 EA 与 ORCA 符号冲突（27 中仅 9 同号）；EA/HOMO/legal 不自洽（WP2C）。")
    rep.append("- OR-P5 的“自由能 vs 轨道”未确认；外部链只到 IP/自由能排序。")
    rep.append("- A23 不代表 W21-246/CORE239；不要把 A23 规律外推。")
    rep.append("- `S_LiR` 只有 3 分子且 PROVISIONAL，不是溶剂化自由能。\n")
    (OUT / "CROSS_REPO_HANDOFF_2_0.md").write_text("\n".join(rep) + "\n",
                                                    encoding="utf-8", newline="\n")

    print(f"WP6 OK  catalog={len(catalog)}  rows246={len(handoff_rows)}  rowsA23={len(a_rows)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
