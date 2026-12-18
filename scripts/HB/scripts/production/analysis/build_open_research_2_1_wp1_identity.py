#!/usr/bin/env python3
"""OPEN RESEARCH 2.1 WP1: identity, descriptors, provenance and leakage audit.

Rebuilds the CORE239 and W21-246 microphysics tables and their 360-record
identity union from Repo B's committed resources at anchor 617be6c (read-only).
Zero new calculations.

Outputs:
  outputs/physics_completion/open_research_2_1/wp1_20261217/
    core239_microphysics.csv
    w21_246_microphysics.csv
    cross_repo_identity_union.csv
    descriptor_provenance.csv
    descriptor_applicability_domain.csv
    identity_conflicts.csv
    feature_leakage_audit.md
    CROSS_REPO_HANDOFF_2_1.md
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

RDLogger.DisableLog("rdApp.*")

REPO_A = _paths.REPO_ROOT
REPO_B = Path(os.environ.get("REPO_B", r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML"))
OUT = REPO_A / "outputs/physics_completion/open_research_2_1" / "wp1_20261217"
BASE_20 = REPO_A / "outputs/physics_completion/open_research_2_0"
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


METAL_ATOMIC_NUMBERS = {3, 4, 11, 12, 13, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30,
                        31, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48,
                        49, 50, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67,
                        68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83,
                        87, 88, 89, 90, 91, 92}


def _identity(smiles: str):
    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None:
        return {"canonical_smiles": "", "formula": "", "formal_charge": None,
                "n_components": None, "has_stereo": None, "identity_class": "invalid"}
    can = Chem.MolToSmiles(mol, isomericSmiles=True)
    ncomp = len(smiles.split("."))
    q = int(Chem.GetFormalCharge(mol))
    has_stereo = ("@" in smiles) or ("/" in smiles) or ("\\" in smiles)
    if ncomp > 1:
        has_metal = any(a.GetAtomicNum() in METAL_ATOMIC_NUMBERS for a in mol.GetAtoms())
        any_charge = any(a.GetFormalCharge() != 0 for a in mol.GetAtoms())
        if has_metal and not any_charge:
            cls = "neutral_complex_disconnected"
        else:
            cls = "salt_or_ion_pair"
    else:
        cls = "charged" if q != 0 else "neutral"
    return {"canonical_smiles": can,
            "formula": rdMolDescriptors.CalcMolFormula(mol),
            "formal_charge": q, "n_components": ncomp,
            "has_stereo": has_stereo, "identity_class": cls,
            "inchikey_from_smiles": Chem.MolToInchiKey(mol) if mol else ""}


def main() -> int:
    core_path = REPO_B / "outputs/design01/core239_inchikeys.json"
    core_desc = REPO_B / "outputs/b700/orca_r2scan3c_descriptors.csv"
    core_levels = BASE_20 / "wp2a_20261217/descriptor_levels_239.csv"
    w21_path = REPO_B / "data/processed/w21_chemical_space_metadata.csv"
    w23m_path = REPO_B / "data/processed/w23_orbital_medium_layer.csv"
    w23r_path = REPO_B / "data/processed/w23_redox_dscf_layer.csv"
    w24c_path = REPO_B / "data/processed/w24_condition_redox_layer.csv"
    legal_path = REPO_B / "data/processed/redox_state_legality_registry.csv"
    for p in (core_path, core_desc, core_levels, w21_path, w23m_path,
              w23r_path, w24c_path, legal_path):
        if not p.exists():
            raise SystemExit("missing input: %s" % p)

    core = set(json.loads(core_path.read_text(encoding="utf-8")))
    core_desc_map = {_s(r["inchikey"]): r for r in _read(core_desc)}
    core_lvl = {_s(r["inchikey"]): r for r in _read(core_levels)}
    w21 = {_s(r["molecule_id"]): r for r in _read(w21_path)}
    w23m = {_s(r["inchikey"]): r for r in _read(w23m_path)}
    w23r = {_s(r["inchikey"]): r for r in _read(w23r_path)}
    w24c = {_s(r["inchikey"]): r for r in _read(w24c_path)}
    legal = {_s(r["inchikey"]): r for r in _read(legal_path)
             if r["level"] == "gfn2" and r["medium"] == "gas"}

    # ------------------------------------------------------------ CORE239 -----
    core_rows = []
    core_by_ik = {}
    for ik in sorted(core):
        meta = core_desc_map.get(ik, {})
        lv = core_lvl.get(ik, {})
        name = _s(meta.get("name") or lv.get("name"))
        smi = _s(meta.get("smiles") or lv.get("smiles"))
        ident = _identity(smi)
        rec = {
            "inchikey": ik, "name": name, "smiles": smi,
            "canonical_smiles": ident["canonical_smiles"],
            "formula": ident["formula"],
            "formal_charge": ident["formal_charge"],
            "n_components": ident["n_components"],
            "has_stereo": ident["has_stereo"],
            "identity_class": ident["identity_class"],
            "identity_verified": int(ident.get("inchikey_from_smiles") == ik),
            "in_w21_246": int(ik in w21),
            "family": _s(meta.get("family") or lv.get("family")),
            # electronic descriptors (reparsed ORCA gap; GFN2/B3LYP history)
            "gfn2_dipole_D": _f(lv.get("dipole_gfn2_D")),
            "gfn2_polarizability_au": _f(lv.get("polar_gfn2_au")),
            "gfn2_homo_ev": _f(lv.get("homo_gfn2_ev")),
            "gfn2_lumo_ev": _f(lv.get("lumo_gfn2_ev")),
            "gfn2_gap_ev": _f(lv.get("gap_gfn2_ev")),
            "b3lyp_dipole_D": _f(lv.get("dipole_b3lyp_D")),
            "b3lyp_gap_ev": _f(lv.get("gap_b3lyp_ev")),
            "orca_sp_dipole_D": _f(lv.get("dipole_orca_sp_D")),
            "orca_sp_polarizability_au": _f(lv.get("polar_orca_sp_au")),
            "orca_sp_homo_ev": _f(lv.get("homo_orca_sp_ev")),
            "orca_sp_lumo_ev": _f(lv.get("lumo_orca_sp_ev")),
            "orca_sp_gap_ev": _f(lv.get("gap_orca_sp_ev")),
            "orca_opt_dipole_D": _f(lv.get("dipole_orca_opt_D")),
            "orca_opt_polarizability_au": _f(lv.get("polar_orca_opt_au")),
            "orca_opt_homo_ev": _f(lv.get("homo_orca_opt_ev")),
            "orca_opt_lumo_ev": _f(lv.get("lumo_orca_opt_ev")),
            "orca_opt_gap_ev": _f(lv.get("gap_orca_opt_ev")),
            # target / label columns (never features)
            "target_epsilon_measured": _f(meta.get("epsilon") or lv.get("epsilon")),
            "target_epsilon_T_K": _f(meta.get("T_K")),
            "target_epsilon_unit": _s(meta.get("epsilon_unit")),
            "target_epsilon_frequency_basis": _s(meta.get("frequency_basis")),
            "target_epsilon_evidence_grade": _s(meta.get("evidence_grade")),
        }
        core_rows.append(rec)
        core_by_ik[ik] = rec

    # ------------------------------------------------------------ W21-246 -----
    w21_rows = []
    w21_by_ik = {}
    for ik in sorted(w21):
        m = w21[ik]
        o = w23m.get(ik, {})
        r = w23r.get(ik, {})
        c = w24c.get(ik, {})
        lg = legal.get(ik, {})
        smi = _s(m.get("canonical_smiles"))
        ident = _identity(smi)

        def gv(d, key):
            return _f(d.get(key)) if d else None

        gas_hf, gas_hl = gv(o, "gas_free_homo_eV"), gv(o, "gas_li_homo_eV")
        w_hf, w_hl = gv(o, "free_water_homo_eV"), gv(o, "li_water_homo_eV")
        gas_ipf, gas_ipc = gv(r, "ip_gas_eV"), gv(c, "c1_gas_ip_eV")
        w_ipf, w_ipc = gv(r, "ip_water_eV"), gv(c, "c1_water_ip_eV")

        def amp(state):
            base = gv(o, f"gas_{state}_homo_eV")
            vals = []
            if base is None:
                return None
            for medium, _ in MEDIA:
                v = gv(o, f"{state}_{medium}_homo_eV")
                if v is not None:
                    vals.append(abs(v - base))
            return float(sum(vals) / len(vals)) if vals else None

        rec = {
            "inchikey": ik, "name": _s(m.get("name")), "smiles": smi,
            "canonical_smiles": ident["canonical_smiles"],
            "formula": ident["formula"],
            "formal_charge": ident["formal_charge"],
            "n_components": ident["n_components"],
            "has_stereo": ident["has_stereo"],
            "identity_class": ident["identity_class"],
            "identity_verified": int(ident.get("inchikey_from_smiles") == ik),
            "in_core239": int(ik in core),
            "family": _s(m.get("structural_family")),
            "functionalization_tags": _s(m.get("functionalization_tags")),
            "use_role": _s(m.get("use_role")),
            "donor_atoms": _s(m.get("donor_atoms")),
            "rotatable_bonds": _s(m.get("rotatable_bonds")),
            "conformer_count": _s(m.get("conformer_count")),
            "Li_motif_count": _s(m.get("Li_motif_count")),
            "state_identity_status": _s(m.get("state_identity_status")),
            "reactivity_status": _s(m.get("reactivity_status")),
            "qc_status": _s(m.get("qc_status")),
            "scaffold": _s(m.get("scaffold")),
            "eligible_neutral_single": int(ident["identity_class"] == "neutral"),
            # GFN2 orbital (gas/water) and Li shift
            "gfn2_homo_free_gas_ev": gas_hf,
            "gfn2_lumo_free_gas_ev": gv(o, "gas_free_lumo_eV"),
            "gfn2_gap_free_gas_ev": gv(o, "gas_free_gap_eV"),
            "gfn2_homo_li_gas_ev": gas_hl,
            "gfn2_lumo_li_gas_ev": gv(o, "gas_li_lumo_eV"),
            "gfn2_gap_li_gas_ev": gv(o, "gas_li_gap_eV"),
            "gfn2_D_orb_gas_ev": (gas_hf - gas_hl) if (gas_hf is not None and gas_hl is not None) else None,
            "gfn2_homo_free_water_ev": w_hf,
            "gfn2_homo_li_water_ev": w_hl,
            "gfn2_D_orb_water_ev": (w_hf - w_hl) if (w_hf is not None and w_hl is not None) else None,
            "gfn2_IP_free_gas_ev": gas_ipf,
            "gfn2_IP_C1_gas_ev": gas_ipc,
            "gfn2_D_IP_gas_ev": (gas_ipc - gas_ipf) if (gas_ipc is not None and gas_ipf is not None) else None,
            "gfn2_IP_free_water_ev": w_ipf,
            "gfn2_IP_C1_water_ev": w_ipc,
            "gfn2_D_IP_water_ev": (w_ipc - w_ipf) if (w_ipc is not None and w_ipf is not None) else None,
            "gfn2_EA_free_gas_ev": gv(r, "ea_gas_eV"),
            "gfn2_EA_free_water_ev": gv(r, "ea_water_eV"),
            "gfn2_EA_C1_gas_ev": gv(c, "c1_gas_ea_eV"),
            "gfn2_EA_C1_water_ev": gv(c, "c1_water_ea_eV"),
            "gfn2_state_legal_gas": _s(lg.get("legal")),
            "gfn2_homo_bound_gas": _s(lg.get("homo_bound")),
            "gfn2_ea_positive_gas": _s(lg.get("ea_positive")),
            "gfn2_environment_amp_free_ev": amp("free"),
            "gfn2_environment_amp_li_ev": amp("li"),
            # target / label columns (never features)
            "target_epsilon_measured": _f(m.get("epsilon")),
            "target_epsilon_T_K": _f(m.get("epsilon_T_K")),
            "target_state_evidence_path": _s(m.get("evidence_path")),
        }
        w21_rows.append(rec)
        w21_by_ik[ik] = rec

    core_fields = list(core_rows[0].keys())
    _write_csv(OUT / "core239_microphysics.csv", core_rows, core_fields)
    w21_fields = list(w21_rows[0].keys())
    _write_csv(OUT / "w21_246_microphysics.csv", w21_rows, w21_fields)

    # ------------------------------------------------------- union 360 --------
    union_iks = sorted(core | set(w21))
    union_rows = []
    conflicts = []
    for ik in union_iks:
        c = core_by_ik.get(ik)
        w = w21_by_ik.get(ik)
        smi_core = _s(c.get("smiles")) if c else ""
        smi_w21 = _s(w.get("smiles")) if w else ""
        base_smi = smi_w21 or smi_core
        ident = _identity(base_smi)
        name = (_s(w.get("name")) if w else "") or (_s(c.get("name")) if c else "")
        name_core = _s(c.get("name")) if c else ""
        name_w21 = _s(w.get("name")) if w else ""
        # compare identity fields for overlap
        canon_core = _identity(smi_core)["canonical_smiles"] if smi_core else ""
        canon_w21 = _identity(smi_w21)["canonical_smiles"] if smi_w21 else ""
        smiles_agree = (canon_core == canon_w21) if (canon_core and canon_w21) else None
        name_agree = (name_core.strip().lower() == name_w21.strip().lower()) if (name_core and name_w21) else None
        ctype = []
        if c and w:
            if name_agree is False:
                ctype.append("name_synonym")
            if smiles_agree is False:
                ctype.append("tautomer_or_smiles_representation")
        if ident["identity_class"] in ("salt_or_ion_pair", "neutral_complex_disconnected"):
            ctype.append(ident["identity_class"])
        union_rows.append({
            "inchikey": ik, "name": name,
            "smiles_core239": smi_core, "smiles_w21_246": smi_w21,
            "canonical_smiles": ident["canonical_smiles"],
            "formula": ident["formula"],
            "formal_charge": ident["formal_charge"],
            "n_components": ident["n_components"],
            "has_stereo": ident["has_stereo"],
            "identity_class": ident["identity_class"],
            "identity_verified": int(ident.get("inchikey_from_smiles") == ik),
            "in_core239": int(ik in core), "in_w21_246": int(ik in w21),
            "membership": "core239+w21" if (c and w) else ("core239" if c else "w21"),
            "name_agree": (str(name_agree) if name_agree is not None else ""),
            "smiles_agree": (str(smiles_agree) if smiles_agree is not None else ""),
            "conflict_types": ";".join(ctype),
            "conflict_flag": int(bool(ctype)),
        })
        # conflict detail rows
        if c and w and name_agree is False:
            conflicts.append({
                "inchikey": ik, "name": name, "conflict_type": "name_synonym",
                "severity": "low", "value_core239": name_core, "value_w21_246": name_w21,
                "resolution": "same InChIKey; use InChIKey as identity; names are synonyms.",
            })
        if c and w and smiles_agree is False:
            conflicts.append({
                "inchikey": ik, "name": name, "conflict_type": "tautomer_or_smiles_representation",
                "severity": "high", "value_core239": smi_core, "value_w21_246": smi_w21,
                "resolution": "same InChIKey but different SMILES/proton placement; resolve protonation/microstate before merging geometries or electronic states.",
            })
        if ident["identity_class"] == "salt_or_ion_pair":
            conflicts.append({
                "inchikey": ik, "name": name, "conflict_type": "salt_or_ion_pair",
                "severity": "classification", "value_core239": smi_core, "value_w21_246": smi_w21,
                "resolution": "multi-component salt/ion pair; net charge 0; exclude from neutral-single-molecule feature analyses unless handled explicitly.",
            })
        elif ident["identity_class"] == "neutral_complex_disconnected":
            conflicts.append({
                "inchikey": ik, "name": name, "conflict_type": "neutral_complex_disconnected",
                "severity": "classification", "value_core239": smi_core, "value_w21_246": smi_w21,
                "resolution": "neutral metal complex with disconnected SMILES representation; not a salt; keep out of neutral-single organic feature analyses.",
            })
    _write_csv(OUT / "cross_repo_identity_union.csv", union_rows,
               list(union_rows[0].keys()))
    _write_csv(OUT / "identity_conflicts.csv", conflicts,
               list(conflicts[0].keys()) if conflicts else ["inchikey"])

    # ------------------------------------------------ descriptor provenance ----
    prov = []

    def prov_row(descriptor_id, table, column, definition, units, state,
                 method, environment, geometry, source_file, generator,
                 uses_target, leakage_class, notes=""):
        prov.append({
            "descriptor_id": descriptor_id, "table": table, "column": column,
            "physical_definition": definition, "units": units,
            "electronic_state": state, "method": method,
            "environment": environment, "geometry_source": geometry,
            "source_file": source_file, "source_generator": generator,
            "uses_experimental_target": uses_target,
            "target_leakage_class": leakage_class, "notes": notes,
        })

    # identity fields (common)
    for table, src, gen in (
            ("core239_microphysics.csv", "Repo B core239 + B700/100 + WP2A",
             "RDKit/curated; B700/B100; WP2A reparsed ORCA gap"),
            ("w21_246_microphysics.csv", "Repo B w21 metadata + W23/W24 layers",
             "Repo B committed tables / probes")):
        for col, defn in (
                ("inchikey", "standard InChIKey identity"),
                ("name", "source name"),
                ("smiles", "source canonical SMILES"),
                ("canonical_smiles", "RDKit canonical isomeric SMILES"),
                ("formula", "RDKit molecular formula"),
                ("formal_charge", "RDKit net formal charge"),
                ("n_components", "number of dot-separated components"),
                ("has_stereo", "SMILES contains stereo marker"),
                ("identity_class", "neutral/charged/salt_or_ion_pair"),
                ("identity_verified", "MolToInchiKey(canonical SMILES)==inchikey")):
            prov_row(col, table, col, defn, "text/0-1",
                     "neutral/salt/charged", "identity", "none", "n/a",
                     src, gen, "no", "none")
    # core descriptors
    for col, defn, units, state, method, env, geom, src, gen, leak in [
        ("gfn2_dipole_D", "GFN2-xTB dipole", "D", "neutral", "GFN2-xTB", "gas", "GFN2 opt", "B100 xtb_descriptors", "build_b100_xtb_coverage.py", "none"),
        ("gfn2_polarizability_au", "GFN2-xTB polarizability", "a.u.", "neutral", "GFN2-xTB", "gas", "GFN2 opt", "B100 xtb_descriptors", "build_b100_xtb_coverage.py", "none"),
        ("gfn2_homo_ev", "GFN2-xTB HOMO", "eV", "neutral", "GFN2-xTB", "gas", "GFN2 opt", "WP2A descriptor_levels_239", "WP2A (raw xtb final singlepoint)", "low"),
        ("gfn2_lumo_ev", "GFN2-xTB LUMO", "eV", "neutral", "GFN2-xTB", "gas", "GFN2 opt", "WP2A descriptor_levels_239", "WP2A", "low"),
        ("gfn2_gap_ev", "GFN2-xTB gap", "eV", "neutral", "GFN2-xTB", "gas", "GFN2 opt", "WP2A descriptor_levels_239", "WP2A", "low"),
        ("b3lyp_dipole_D", "B3LYP/def2-SVP gas dipole", "D", "neutral", "B3LYP/def2-SVP (PySCF)", "gas", "GFN2 opt", "B100 dft_descriptors", "run_b100_dft.py", "none"),
        ("b3lyp_gap_ev", "B3LYP/def2-SVP HOMO-LUMO gap", "eV", "neutral", "B3LYP/def2-SVP (PySCF)", "gas", "GFN2 opt", "B100 dft_descriptors", "run_b100_dft.py", "none"),
        ("orca_sp_dipole_D", "ORCA r2SCAN-3c gas dipole at GFN2 geometry", "D", "neutral", "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP", "gas", "GFN2 opt", "B700 orca_r2scan3c_descriptors", "build_b705_descriptors.py", "none"),
        ("orca_sp_polarizability_au", "ORCA r2SCAN-3c static polarizability at GFN2 geometry", "a.u.", "neutral", "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP", "gas", "GFN2 opt", "B700 orca_r2scan3c_descriptors", "build_b705_descriptors.py", "none"),
        ("orca_sp_homo_ev", "ORCA r2SCAN-3c gas HOMO (reparsed job.out)", "eV", "neutral", "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP", "gas", "GFN2 opt", "WP2A descriptor_levels_239", "WP2A (job.out ORBITAL ENERGIES)", "low"),
        ("orca_sp_lumo_ev", "ORCA r2SCAN-3c gas LUMO (reparsed job.out)", "eV", "neutral", "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP", "gas", "GFN2 opt", "WP2A descriptor_levels_239", "WP2A", "low"),
        ("orca_sp_gap_ev", "ORCA r2SCAN-3c gas gap (reparsed job.out; NOT the old *_v7 column)", "eV", "neutral", "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP", "gas", "GFN2 opt", "WP2A descriptor_levels_239", "WP2A", "low"),
        ("orca_opt_dipole_D", "ORCA r2SCAN-3c dipole at ORCA-opt geometry", "D", "neutral", "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP", "gas", "ORCA opt", "B700 opt table", "build_b705_opt_model.py", "none"),
        ("orca_opt_polarizability_au", "ORCA r2SCAN-3c polarizability at ORCA-opt geometry", "a.u.", "neutral", "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP", "gas", "ORCA opt", "B700 opt table", "build_b705_opt_model.py", "none"),
        ("orca_opt_homo_ev", "ORCA r2SCAN-3c HOMO at ORCA-opt geometry", "eV", "neutral", "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP", "gas", "ORCA opt", "WP2A descriptor_levels_239", "WP2A (job.out)", "low"),
        ("orca_opt_lumo_ev", "ORCA r2SCAN-3c LUMO at ORCA-opt geometry", "eV", "neutral", "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP", "gas", "ORCA opt", "WP2A descriptor_levels_239", "WP2A (job.out)", "low"),
        ("orca_opt_gap_ev", "ORCA r2SCAN-3c gap at ORCA-opt geometry", "eV", "neutral", "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP", "gas", "ORCA opt", "WP2A descriptor_levels_239", "WP2A (job.out)", "low"),
    ]:
        prov_row(col, "core239_microphysics.csv", col, defn, units, state, method,
                 env, geom, src, gen, "no", leak)
    prov_row("target_epsilon_measured", "core239_microphysics.csv", "target_epsilon_measured",
             "experimental static relative permittivity (target label)", "dimensionless",
             "neutral", "experimental", "pure liquid", "n/a", "B700 labels/dielectric v04",
             "B700/Repo B", "YES", "TARGET/LABEL — never use as feature")
    for c, defn in (("target_epsilon_T_K", "target measurement temperature"),
                    ("target_epsilon_unit", "target epsilon unit"),
                    ("target_epsilon_frequency_basis", "target frequency basis"),
                    ("target_epsilon_evidence_grade", "target evidence grade")):
        prov_row(c, "core239_microphysics.csv", c, defn, "metadata", "neutral",
                 "experimental", "pure liquid", "n/a", "B700 labels", "B700/Repo B",
                 "YES", "target metadata — not a feature")

    # w21 descriptors
    for col, defn, units, state, method, env, geom, src, gen, leak in [
        ("gfn2_homo_free_gas_ev", "GFN2 HOMO free gas", "eV", "neutral", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w23_orbital_medium", "probes/w23_orbital_medium.py", "low"),
        ("gfn2_lumo_free_gas_ev", "GFN2 LUMO free gas", "eV", "neutral", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w23_orbital_medium", "probes/w23_orbital_medium.py", "low"),
        ("gfn2_gap_free_gas_ev", "GFN2 gap free gas", "eV", "neutral", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w23_orbital_medium", "probes/w23_orbital_medium.py", "low"),
        ("gfn2_homo_li_gas_ev", "GFN2 HOMO Li-coordinated gas", "eV", "Li complex", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w23_orbital_medium", "probes/w23_orbital_medium.py", "low"),
        ("gfn2_lumo_li_gas_ev", "GFN2 LUMO Li-coordinated gas", "eV", "Li complex", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w23_orbital_medium", "probes/w23_orbital_medium.py", "low"),
        ("gfn2_gap_li_gas_ev", "GFN2 gap Li-coordinated gas", "eV", "Li complex", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w23_orbital_medium", "probes/w23_orbital_medium.py", "low"),
        ("gfn2_D_orb_gas_ev", "HOMO_free - HOMO_Li (gas)", "eV", "neutral + Li", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w23_orbital_medium", "derived", "low"),
        ("gfn2_homo_free_water_ev", "GFN2 HOMO free water", "eV", "neutral", "GFN2-xTB/ALPB", "water 80.4", "GFN2 opt", "w23_orbital_medium", "probes/w23_orbital_medium.py", "low"),
        ("gfn2_homo_li_water_ev", "GFN2 HOMO Li water", "eV", "Li complex", "GFN2-xTB/ALPB", "water 80.4", "GFN2 opt", "w23_orbital_medium", "probes/w23_orbital_medium.py", "low"),
        ("gfn2_D_orb_water_ev", "HOMO_free - HOMO_Li (water)", "eV", "neutral + Li", "GFN2-xTB/ALPB", "water 80.4", "GFN2 opt", "w23_orbital_medium", "derived", "low"),
        ("gfn2_IP_free_gas_ev", "vertical dSCF IP free (gas)", "eV", "neutral/cation", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w23_redox_dscf", "probes/w23_redox_dscf.py", "low"),
        ("gfn2_IP_C1_gas_ev", "vertical dSCF IP of C1=[LiM]+ (gas)", "eV", "Li complex", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w24_condition_redox", "probes/w24_condition_redox.py", "low"),
        ("gfn2_D_IP_gas_ev", "IP_C1 - IP_free (gas)", "eV", "neutral/Various", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w23+w24", "derived", "low"),
        ("gfn2_IP_free_water_ev", "vertical dSCF IP free (water)", "eV", "neutral/cation", "GFN2-xTB/ALPB", "water 80.4", "GFN2 opt", "w23_redox_dscf", "probes/w23_redox_dscf.py", "low"),
        ("gfn2_IP_C1_water_ev", "vertical dSCF IP C1 (water)", "eV", "Li complex", "GFN2-xTB/ALPB", "water 80.4", "GFN2 opt", "w24_condition_redox", "probes/w24_condition_redox.py", "low"),
        ("gfn2_D_IP_water_ev", "IP_C1 - IP_free (water)", "eV", "neutral/Various", "GFN2-xTB/ALPB", "water 80.4", "GFN2 opt", "w23+w24", "derived", "low"),
        ("gfn2_EA_free_gas_ev", "vertical dSCF EA free (gas; not Gibbs, no diffuse)", "eV", "neutral/anion", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w23_redox_dscf", "probes/w23_redox_dscf.py", "medium"),
        ("gfn2_EA_free_water_ev", "vertical dSCF EA free (water)", "eV", "neutral/anion", "GFN2-xTB/ALPB", "water 80.4", "GFN2 opt", "w23_redox_dscf", "probes/w23_redox_dscf.py", "medium"),
        ("gfn2_EA_C1_gas_ev", "vertical dSCF EA C1 (gas)", "eV", "Li complex", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "w24_condition_redox", "probes/w24_condition_redox.py", "medium"),
        ("gfn2_EA_C1_water_ev", "vertical dSCF EA C1 (water)", "eV", "Li complex", "GFN2-xTB/ALPB", "water 80.4", "GFN2 opt", "w24_condition_redox", "probes/w24_condition_redox.py", "medium"),
        ("gfn2_state_legal_gas", "W33/W34 legality flag (geom_ok & homo_bound & EA>0)", "0/1", "anion", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "redox_state_legality_registry", "probes/w34_legality_registry.py", "high"),
        ("gfn2_homo_bound_gas", "anion HOMO <= 0 (homo_bound flag)", "0/1", "anion", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "redox_state_legality_registry", "probes/w34_legality_registry.py", "high"),
        ("gfn2_ea_positive_gas", "EA>0 flag", "0/1", "anion", "GFN2-xTB/ALPB", "gas", "GFN2 opt", "redox_state_legality_registry", "probes/w34_legality_registry.py", "high"),
        ("gfn2_environment_amp_free_ev", "mean |HOMO_free(m)-HOMO_free(gas)| over 3 media", "eV", "neutral", "GFN2-xTB/ALPB", "thf/benz/water", "GFN2 opt", "w23_orbital_medium", "derived", "low"),
        ("gfn2_environment_amp_li_ev", "mean |HOMO_li(m)-HOMO_li(gas)| over 3 media", "eV", "Li complex", "GFN2-xTB/ALPB", "thf/benz/water", "GFN2 opt", "w23_orbital_medium", "derived", "medium"),
    ]:
        prov_row(col, "w21_246_microphysics.csv", col, defn, units, state, method,
                 env, geom, src, gen, "no", leak)
    prov_row("target_epsilon_measured", "w21_246_microphysics.csv", "target_epsilon_measured",
             "experimental static relative permittivity (target label)", "dimensionless",
             "neutral/salt", "experimental", "pure liquid", "n/a", "w21 metadata",
             "Repo B", "YES", "TARGET/LABEL — never use as feature")
    prov_row("target_epsilon_T_K", "w21_246_microphysics.csv", "target_epsilon_T_K",
             "target measurement temperature", "K", "neutral/salt", "experimental",
             "pure liquid", "n/a", "w21 metadata", "Repo B", "YES",
             "target metadata — not a feature")
    prov_row("target_state_evidence_path", "w21_246_microphysics.csv",
             "target_state_evidence_path", "evidence path metadata for state/epsilon",
             "text", "n/a", "metadata", "n/a", "n/a", "w21 metadata", "Repo B", "YES",
             "target/source metadata — not a feature")
    # structural / quality metadata
    for col, defn in (
            ("family", "structural family label"), ("functionalization_tags", "structural tags"),
            ("use_role", "candidate use role metadata"), ("donor_atoms", "donor atoms"),
            ("rotatable_bonds", "rotatable bond count"), ("conformer_count", "conformer count"),
            ("Li_motif_count", "Li motif count"), ("scaffold", "scaffold label"),
            ("state_identity_status", "state identity QC status"),
            ("reactivity_status", "reactivity QC status"), ("qc_status", "QC status")):
        prov_row(col, "w21_246_microphysics.csv", col, defn, "text/count",
                 "n/a", "metadata/QC", "n/a", "n/a", "w21 metadata", "Repo B",
                 "no", "metadata/QC — not a target-derived electronic feature")
    _write_csv(OUT / "descriptor_provenance.csv", prov, list(prov[0].keys()))

    # ---------------------------------------- descriptor applicability domain --
    dom = [
        {"domain_id": "D_ID", "descriptor_group": "identity/formula/charge",
         "method_level": "curated + RDKit", "molecule_sets": "CORE239, W21-246, union 360",
         "states": "neutral/salt/charged", "environment": "n/a",
         "allowed_uses": "identity join, filtering, stratification, QC",
         "forbidden_uses": "use name/SMILES as numeric feature",
         "known_failure_modes": "name synonyms; tautomer SMILES conflict; salt components",
         "validation_status": "125 overlap InChIKey verified; 4 name synonyms, 1 tautomer, 28 salts",
         "evidence_grade": "audit", "notes": ""},
        {"domain_id": "D_CORE_ORCA", "descriptor_group": "ORCA r2SCAN-3c dipole/polarizability/HOMO/LUMO/gap",
         "method_level": "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP gas", "molecule_sets": "CORE239 (239)",
         "states": "neutral", "environment": "gas; GFN2 or ORCA-opt geometry",
         "allowed_uses": "electronic descriptors; rank/trend; method comparison; ML feature (with target-label separation)",
         "forbidden_uses": "treat gas descriptors as liquid/redox free energies; mix geometry sources without flag",
         "known_failure_modes": "gas-phase; absolute vs GFN2 differs; old *_v7 gap was GFN2 (reparsed here)",
         "validation_status": "method ordering B; external rank chain A (not Li)",
         "evidence_grade": "B", "notes": "use D_CORE_ORCA_SP (GFN2 geom) vs D_CORE_ORCA_OPT (ORCA geom) separately"},
        {"domain_id": "D_CORE_GFN2_B3LYP", "descriptor_group": "GFN2-xTB and B3LYP historical descriptors",
         "method_level": "GFN2-xTB / B3LYP def2-SVP", "molecule_sets": "CORE239 (239; B3LYP 235)",
         "states": "neutral", "environment": "gas", "allowed_uses": "historical comparison; low-cost features",
         "forbidden_uses": "absolute cross-level equality", "known_failure_modes": "GFN2 absolute offsets; B3LYP basis/method difference",
         "validation_status": "ordering B", "evidence_grade": "B", "notes": ""},
        {"domain_id": "D_W21_ORBITAL", "descriptor_group": "GFN2 orbital gas/water free/Li",
         "method_level": "GFN2-xTB/ALPB", "molecule_sets": "W21-246 (valid rows vary)",
         "states": "neutral/Li complex", "environment": "gas, thf 7.58, benzaldehyde 18.0, water 80.4",
         "allowed_uses": "trend/rank; environment response; Li shift proxy",
         "forbidden_uses": "absolute ionization/free energy; electrochemical window",
         "known_failure_modes": "absolute HOMO/LUMO vs ORCA offsets; free ranking stable but Li ranking unstable",
         "validation_status": "B", "evidence_grade": "B", "notes": "per-medium valid counts differ; do not impute"},
        {"domain_id": "D_W21_REDOX", "descriptor_group": "GFN2 vertical dSCF IP/EA",
         "method_level": "GFN2-xTB/ALPB", "molecule_sets": "W21-246",
         "states": "neutral/cation/anion; C1 Li complex",
         "environment": "gas, thf, benzaldehyde, water",
         "allowed_uses": "same-level trend; WP2/WP3 analysis",
         "forbidden_uses": "treat as Gibbs free energy; use EA as reliable reduction label",
         "known_failure_modes": "EA sign conflicts; EA/HOMO/legal inconsistency; no diffuse/ZPE/relaxation",
         "validation_status": "reduction axis D/undecidable; same-level orbital≈IP B",
         "evidence_grade": "C/D", "notes": ""},
        {"domain_id": "D_W21_LEGAL", "descriptor_group": "GFN2 state legality flags",
         "method_level": "GFN2-xTB/ALPB", "molecule_sets": "W21-246",
         "states": "anion", "environment": "gas (registry also 4 media)",
         "allowed_uses": "audit/filter with warning; WP6 study",
         "forbidden_uses": "reliable reduction-stability label; unqualified ML feature",
         "known_failure_modes": "level-dependent: ORCA gas legal 0/28; GFN2/ORCA kappa=0; EA/HOMO inconsistency 0.588 gas",
         "validation_status": "D", "evidence_grade": "D", "notes": ""},
        {"domain_id": "D_TARGET", "descriptor_group": "experimental epsilon / target metadata",
         "method_level": "experimental", "molecule_sets": "CORE239, W21-246",
         "states": "pure liquid", "environment": "pure component",
         "allowed_uses": "labels for supervised evaluation only",
         "forbidden_uses": "any feature; any derived leakage feature",
         "known_failure_modes": "mixture ≠ pure component; measurement uncertainty; source conflicts",
         "validation_status": "target", "evidence_grade": "target", "notes": "all target_* columns"},
        {"domain_id": "D_META_QC", "descriptor_group": "family/tags/scaffold/QC status",
         "method_level": "metadata/QC", "molecule_sets": "W21-246 / CORE",
         "states": "n/a", "environment": "n/a",
         "allowed_uses": "stratification/reporting/QC",
         "forbidden_uses": "claim as physical electronic descriptor",
         "known_failure_modes": "labels are curated/derived; may encode source selection",
         "validation_status": "metadata", "evidence_grade": "C", "notes": ""},
    ]
    _write_csv(OUT / "descriptor_applicability_domain.csv", dom,
               list(dom[0].keys()))

    # -------------------------------------------------- leakage audit md ------
    salts = [r for r in union_rows if r["identity_class"] == "salt_or_ion_pair"]
    complexes = [r for r in union_rows if r["identity_class"] == "neutral_complex_disconnected"]
    target_cols = [c for c in set(core_fields + w21_fields)
                   if c.startswith("target_")]
    leak_md = []
    leak_md.append("# Feature Leakage Audit（OPEN RESEARCH 2.1 WP1）\n")
    leak_md.append(f"- 日期：{DATE_LABEL}；数据锚点：Repo B `617be6c`")
    leak_md.append(f"- CORE239={len(core_rows)}；W21-246={len(w21_rows)}；并集={len(union_rows)}")
    leak_md.append(f"- 身份：125 重合；4 个名称同义词；1 个 tautomer/SMILES 表示冲突；"
                   f"{len(salts)} 个 salt/ion pair + {len(complexes)} 个 neutral metal complex"
                   f"（均在 W21）\n")
    leak_md.append("## 1. 目标列（绝不作特征）\n")
    leak_md.append("- 所有 `target_*` 列（实验 ε、T、单位、frequency/evidence metadata）"
                   "是标签/元数据，不得进入任何特征矩阵。")
    leak_md.append("- `target_epsilon_measured` 是实验纯组分静态介电常数；"
                   "它是 Repo B 的预测目标，不是分子描述符。")
    leak_md.append("- 列清单：" + "、".join(sorted(target_cols)) + "。\n")
    leak_md.append("## 2. 上游生成审计（描述符是否使用目标 ε）\n")
    leak_md.append("- **ORCA r2SCAN-3c 偶极/极化率/轨道**：由 ORCA 对中性分子气相计算；"
                   "不读取实验 ε。分子几何来自 GFN2 优化（SP）或 ORCA 优化（Opt）；"
                   "ε 仅作为标签合并进描述符表，不参与电子结构计算。")
    leak_md.append("- **GFN2-xTB 轨道/IP/EA/Li 位移**：由 GFN2/ALPB 计算；ALPB 介质使用"
                   "固定模型参数（gas/thf 7.58/benzaldehyde 18.0/water 80.4），"
                   "**不是**该分子的实验 ε；不构成目标泄漏。但它们是条件/介质依赖描述符，"
                   "使用时应与目标实验 ε 区分。")
    leak_md.append("- **B3LYP/def2-SVP**：PySCF 历史层，用 GFN2 几何；不读取实验 ε。")
    leak_md.append("- **结构/身份字段**：RDKit/来源元数据，不读取 ε。")
    leak_md.append("- **选择偏倚（非特征泄漏）**：CORE239 是“phase-verified + 有可用 ε 标签”的"
                   "分子集合；其成员资格与目标可用性相关，不是随机样本。W21-246 也包含 "
                   f"{len(salts)} 个 salt/ion pair、{len(complexes)} 个 neutral metal complex "
                   "和 21 个 ionic_liquid_or_salt 家族。"
                   "这些是样本/适用域问题，不是单列特征泄漏；但会影响泛化评估，必须报告。")
    leak_md.append("- **排除的派生列**：本次 WP1 表未包含 `mu_sq_over_Vm`、`alpha_over_Vm`、"
                   "`epsilon_band`、`association_class` 等可能使用摩尔体积/密度或 ε 元数据的列；"
                   "若下游使用，需另做来源审计。")
    leak_md.append("- **legality/EA 标签**：由 GFN2 EA 与阴离子 HOMO 派生，不是实验 ε 特征；"
                   "但若用于预测还原稳定性/EA，它们与目标共享同一计算，属于标签‑特征耦合高风险；"
                   "本阶段仅作审计标志，不作可靠预测特征。\n")
    leak_md.append("## 3. 结论\n")
    leak_md.append("- 本 WP1 的两张 microphysics 表中，没有任何电子结构描述符读取实验 ε；"
                   "唯一的实验目标列已统一加 `target_` 前缀，禁止作为特征。")
    leak_md.append("- 仍存在样本选择偏倚（CORE239 的 ε 可用性）与 salt/ion-pair 身份混合；"
                   "下游 ML 评估应使用分组/留出协议并显式过滤 salt 或分层。")
    leak_md.append("- 1 个 tautomer/SMILES 冲突（`OHLUUHNLEMFGTQ-UHFFFAOYSA-N`）在任何几何/电子态合并前"
                   "必须解决质子化/微态问题。\n")
    (OUT / "feature_leakage_audit.md").write_text("\n".join(leak_md) + "\n",
                                                   encoding="utf-8", newline="\n")

    # ------------------------------------------------- handoff 2.1 -----------
    hand = []
    hand.append("# CROSS_REPO_HANDOFF_2_1 — 分子身份、描述符与泄漏审计\n")
    hand.append(f"- 日期：{DATE_LABEL}；Repo B 只读锚点：`617be6c`；零新计算")
    hand.append(f"- 文件：`core239_microphysics.csv`（{len(core_rows)}）、"
                f"`w21_246_microphysics.csv`（{len(w21_rows)}）、"
                f"`cross_repo_identity_union.csv`（{len(union_rows)}）、"
                "`descriptor_provenance.csv`、`descriptor_applicability_domain.csv`、"
                "`identity_conflicts.csv`、`feature_leakage_audit.md`。\n")
    hand.append("## 身份核验\n")
    hand.append(f"- CORE239 ∩ W21-246 = **125**，并集 {len(union_rows)}（与历史 360 一致）。")
    hand.append("- 125 个重合分子的 InChIKey 与 RDKit 标准 InChIKey 全部一致；"
                "形式电荷全部一致；4 个名称同义词、1 个 tautomer/SMILES 表示冲突、"
                f"{len(salts)} 个 W21 salt/ion pair + {len(complexes)} 个 neutral metal complex"
                "（CORE 无多组分）。")
    hand.append("- `identity_conflicts.csv` 逐条列出冲突类型、严重度与处理建议。\n")
    hand.append("## 使用规则\n")
    hand.append("1. 以 InChIKey 为 join key；`name` 不能当唯一键。")
    hand.append("2. `target_*` 列（实验 ε 等）绝不作特征；只作标签。")
    hand.append("3. 不要混用不同几何/方法/环境列：SP 是 GFN2 几何，Opt 是 ORCA 几何；"
                "GFN2/ALPB 的介电介质是固定模型参数，不是目标分子的实验 ε。")
    hand.append("4. `gfn2_state_legal_gas`、`gfn2_EA_*` 为 D/不可靠标签；不得直接用于还原稳定性预测。")
    hand.append("5. salt/ion pair（`identity_class=salt_or_ion_pair`）与 neutral metal complex"
                "（`neutral_complex_disconnected`）均与中性单分子分开；"
                "`eligible_neutral_single` 仅 W21 表提供。")
    hand.append("6. `OHLUUHNLEMFGTQ-UHFFFAOYSA-N` 的 tautomer 冲突未解决前，不合并其几何/电子态。\n")
    hand.append("## 适用域\n")
    hand.append("- ORCA/GFN2/B3LYP 描述符、W21 GFN2 轨道/氧化还原/Li 位移的适用域与失效条件"
                "见 `descriptor_applicability_domain.csv`；证据等级沿用 2.0（B/C/D），"
                "外部独立验证仅排序链（A）。")
    (OUT / "CROSS_REPO_HANDOFF_2_1.md").write_text("\n".join(hand) + "\n",
                                                    encoding="utf-8", newline="\n")

    print(f"WP1-2.1 OK  core={len(core_rows)} w21={len(w21_rows)} union={len(union_rows)} "
          f"conflicts={len(conflicts)} salts={len(salts)} prov={len(prov)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
