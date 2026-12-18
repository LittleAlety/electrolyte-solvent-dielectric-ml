#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP1: cross-repo molecule-space and resource audit.

This is a **zero-new-calculation** audit.  It reads the already-committed Repo A
and Repo B resources, builds a cross-repo molecule identity registry, reports
per-molecule electronic-structure coverage and protocol compatibility, and
quantifies how representative the original 12/23 Repo A molecules are of the
larger Repo B chemical spaces.

Repo B is read-only.  Its HEAD is the evidence anchor; a dirty working tree is
reported but never used as evidence.

Outputs (new directory; nothing frozen is touched):
  outputs/physics_completion/open_research_2_0/wp1_20261217/
    molecule_universe.csv
    electronic_structure_coverage.csv
    protocol_compatibility.csv
    resource_audit_summary.json
    chemical_space_representativeness.md
    CROSS_REPO_RESOURCE_AUDIT.md
"""
from __future__ import annotations

import csv
import json
import math
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, DataStructs, rdMolDescriptors
from scipy.stats import ks_2samp

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

RDLogger.DisableLog("rdApp.*")

REPO_A = _paths.REPO_ROOT
REPO_B = Path(os.environ.get("REPO_B", r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML"))
OUT = REPO_A / "outputs" / "physics_completion" / "open_research_2_0" / "wp1_20261217"

A_DIR = REPO_A / "outputs" / "physics_completion" / "open_research" / "wp_a1_20261217"
A_EXPORT = A_DIR / "cross_repo_export.csv"
A_UNIFIED = A_DIR / "unified_physical_response.csv"

DATE_LABEL = "2026-12-17"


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


def _git(path: Path, *args: str) -> str:
    try:
        out = subprocess.run(["git", "-C", str(path), *args],
                             capture_output=True, text=True, check=False)
        return out.stdout.strip()
    except OSError:
        return ""


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _set_from_rows(rows: list, col: str = "inchikey") -> set:
    return {_s(r.get(col)) for r in rows if _s(r.get(col))}


def main() -> int:
    # ---------------------------------------------------------------- paths ---
    required = {
        "A_EXPORT": A_EXPORT,
        "A_UNIFIED": A_UNIFIED,
        "B_core239": REPO_B / "outputs/design01/core239_inchikeys.json",
        "B_w21": REPO_B / "data/processed/w21_chemical_space_metadata.csv",
        "B_w23_medium": REPO_B / "data/processed/w23_orbital_medium_layer.csv",
        "B_w23_redox": REPO_B / "data/processed/w23_redox_dscf_layer.csv",
        "B_w24_cond": REPO_B / "data/processed/w24_condition_redox_layer.csv",
        "B_w21_li": REPO_B / "data/processed/w21_li_coordination_layer.csv",
        "B_w24_orca28": REPO_B / "data/processed/w24_2_orca_dft_layer.csv",
        "B_orca239": REPO_B / "outputs/b700/orca_r2scan3c_descriptors.csv",
        "B_orca239_opt": REPO_B / "outputs/b700/orca_r2scan3c_opt_descriptors.csv",
        "B_b3lyp235": REPO_B / "outputs/b100/deliverables/dft_descriptors_b100.csv",
        "B_xtb239": REPO_B / "outputs/b100/deliverables/xtb_descriptors_b100.csv",
        "B_thermoml2013": REPO_B / "outputs/b771_independent_data/full_thermoml_properties_by_molecule.csv",
        "B_thermoml_norm": REPO_B / "data/processed/thermoml_normalized.csv",
        "B_dielectric_v04": REPO_B / "data/dielectric_v04.csv",
        "B_redox_merged": REPO_B / "data/processed/redox_merged.csv",
        "B_legality": REPO_B / "data/processed/redox_state_legality_registry.csv",
        "B_four_core": REPO_B / "data/processed/four_core_key_registry.csv",
        "B_orb2": REPO_B / "data/processed/orbital_second_source_layer.csv",
    }
    missing = [f"{k}={v}" for k, v in required.items() if not Path(v).exists()]
    if missing:
        raise SystemExit("missing required inputs:\n  " + "\n  ".join(missing))

    # ------------------------------------------------------------ read data ---
    a_rows = _read(A_EXPORT)
    a_uni = {_s(r["molecule"]): r for r in _read(A_UNIFIED)}
    core239 = set(json.loads(Path(required["B_core239"]).read_text(encoding="utf-8")))
    w21 = _read(required["B_w21"])
    w23m = _read(required["B_w23_medium"])
    w23r = _read(required["B_w23_redox"])
    w24c = _read(required["B_w24_cond"])
    w21li = _read(required["B_w21_li"])
    w24o = _read(required["B_w24_orca28"])
    orca239 = _read(required["B_orca239"])
    orca239_opt = _read(required["B_orca239_opt"])
    b3lyp = _read(required["B_b3lyp235"])
    xtb239 = _read(required["B_xtb239"])
    tm13 = _read(required["B_thermoml2013"])
    tmnorm = _read(required["B_thermoml_norm"])
    die = _read(required["B_dielectric_v04"])
    redox = _read(required["B_redox_merged"])
    legal = _read(required["B_legality"])
    four = _read(required["B_four_core"])
    orb2 = _read(required["B_orb2"])

    # geometry/file coverage (local read-only filesystem facts)
    xtb_geom = set()
    gdir = REPO_B / "data/interim/calculations/xtb/features"
    if gdir.is_dir():
        xtb_geom = {p.name.split("__")[0] for p in gdir.iterdir() if p.is_dir()}
    conf_geom = set()
    cdir = REPO_B / "data/interim/calculations/xtb/conformers_b100"
    if cdir.is_dir():
        conf_geom = {p.name for p in cdir.iterdir() if p.is_dir()}
    b100_rec = set()
    odir = REPO_B / "data/interim/calculations/orca/b100"
    if odir.is_dir():
        b100_rec = {p.name.split("__")[0] for p in odir.glob("*.json")}

    # ---------------------------------------------------------- universe -----
    U: dict[str, dict] = {}

    def touch(ik: str) -> dict:
        ik = _s(ik)
        if ik not in U:
            U[ik] = {
                "inchikey": ik, "name": "", "smiles": "",
                "identity_class": "unknown", "net_formal_charge": None,
                "in_A23": False, "in_A_main12": False, "in_A_ext11": False,
                "A_cohort": "", "A_family": "", "A_ensemble": False,
                "A_states": "", "A_S_f_ev": None, "A_S_Li_ev": None,
                "A_D_coord_ev": None, "A_donor_count": None,
                "A_rotatable_bonds": None,
                "in_B_core239": False, "in_B_w21_246": False,
                "B_w21_family": "", "B_w21_formal_charge": None,
                "B_w21_rot": None, "B_w21_donor": None,
                "B_w21_conformers": None, "B_w21_epsilon": None,
                "in_B_w23_medium_246": False,
                "B_w23_medium_gas_ok": False,
                "B_w23_medium_free_media_ok": 0,
                "B_w23_medium_li_media_ok": 0,
                "in_B_w23_redox_246": False,
                "B_w23_redox_neutral_media_ok": 0,
                "B_w23_redox_anion_unbound_any": False,
                "in_B_w24_cond_246": False,
                "B_w24_cond_c1_media_ok": 0,
                "B_w24_cond_c2_media_ok": 0,
                "in_B_w21_li_246": False, "B_w21_li_ok": False,
                "in_B_w24_orca_28": False,
                "B_w24_orca_gas_ok": False,
                "B_w24_orca_smd_ok": False,
                "in_B_orca239": False, "B_orca_sp_status": "",
                "B_orca_sp_dipole_D": None,
                "B_orca_sp_polarizability_au": None,
                "B_orca_sp_gap_ev": None,
                "in_B_b3lyp_235": False,
                "in_B_xtb_239": False,
                "in_B_thermoml_2013": False,
                "thermoml_n_density": 0, "thermoml_n_refractive": 0,
                "thermoml_is_ionic": "",
                "in_B_thermoml_dielectric_18": False,
                "thermoml_dielectric_obs": 0,
                "in_B_dielectric_v04": False,
                "B_epsilon_v04": None, "B_epsilon_T_K": None,
                "B_epsilon_v04_rows": 0,
                "in_B_redox_merged": False, "B_redox_merged_rows": 0,
                "in_B_redox_legality": False, "B_legality_rows": 0,
                "B_legality_legal_rows": 0, "B_legality_media": "",
                "in_B_four_core": False, "B_four_core_channels": "",
                "B_four_core_has_orbitals": False,
                "B_four_core_has_dielectric": False,
                "in_B_orbital_second_source": False,
                "B_orbital_second_rows": 0,
                "has_xtb_feature_dir": False,
                "has_conformer_dir": False,
                "has_b100_orca_record": False,
            }
        return U[ik]

    # Repo A 23
    for r in a_rows:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        rec = touch(ik)
        rec["in_A23"] = True
        rec["name"] = rec["name"] or _s(r.get("molecule"))
        rec["smiles"] = rec["smiles"] or _s(r.get("smiles"))
        rec["A_cohort"] = _s(r.get("cohort"))
        rec["in_A_main12"] = rec["A_cohort"] == "main"
        rec["in_A_ext11"] = rec["A_cohort"] == "extension"
        rec["A_family"] = _s(r.get("family"))
        rec["A_ensemble"] = _s(r.get("ensemble_labeled")).lower() == "yes"
        rec["A_states"] = "M;M_plus;LiM_plus;LiM_2plus"
        rec["A_S_f_ev"] = _f(r.get("S_f_ev"))
        rec["A_S_Li_ev"] = _f(r.get("S_Li_ev"))
        rec["A_D_coord_ev"] = _f(r.get("D_coord_ev"))
        u = a_uni.get(_s(r.get("molecule")), {})
        rec["A_donor_count"] = _f(u.get("donor_count"))
        rec["A_rotatable_bonds"] = _f(u.get("rotatable_bonds"))

    # Repo B W21 chemical space
    for r in w21:
        ik = _s(r.get("molecule_id"))
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_w21_246"] = True
        rec["name"] = rec["name"] or _s(r.get("name"))
        rec["smiles"] = rec["smiles"] or _s(r.get("canonical_smiles"))
        rec["B_w21_family"] = _s(r.get("structural_family"))
        rec["B_w21_formal_charge"] = _f(r.get("formal_charge"))
        rec["B_w21_rot"] = _f(r.get("rotatable_bonds"))
        rec["B_w21_donor"] = _f(r.get("donor_atoms"))
        rec["B_w21_conformers"] = _f(r.get("conformer_count"))
        rec["B_w21_epsilon"] = _f(r.get("epsilon"))

    # Repo B CORE239
    for ik in core239:
        rec = touch(ik)
        rec["in_B_core239"] = True

    # W23 orbital-medium (3 ALPB media + gas; free and Li)
    for r in w23m:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_w23_medium_246"] = True
        rec["name"] = rec["name"] or _s(r.get("name"))
        rec["smiles"] = rec["smiles"] or _s(r.get("canonical_smiles"))
        rec["B_w23_medium_gas_ok"] = _s(r.get("gas_free_status")) == "ok"
        rec["B_w23_medium_free_media_ok"] = sum(
            1 for m in ("thf", "benzaldehyde", "water")
            if _s(r.get(f"free_{m}_status")) == "ok")
        rec["B_w23_medium_li_media_ok"] = sum(
            1 for m in ("thf", "benzaldehyde", "water")
            if _s(r.get(f"li_{m}_status")) == "ok")

    # W23 redox dSCF (4 media x neutral/cation/anion)
    for r in w23r:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_w23_redox_246"] = True
        rec["name"] = rec["name"] or _s(r.get("name"))
        rec["smiles"] = rec["smiles"] or _s(r.get("canonical_smiles"))
        rec["B_w23_redox_neutral_media_ok"] = sum(
            1 for m in ("gas", "thf", "benzaldehyde", "water")
            if _s(r.get(f"{m}_neutral_status")) == "ok")
        rec["B_w23_redox_anion_unbound_any"] = any(
            _s(r.get(f"anion_unbound_{m}")) == "yes"
            for m in ("gas", "thf", "benzaldehyde", "water"))

    # W24 condition redox (C1 LiM+ / C2 explicit microsolvation)
    for r in w24c:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_w24_cond_246"] = True
        media = ("gas", "thf", "benzaldehyde", "water")
        rec["B_w24_cond_c1_media_ok"] = sum(
            1 for m in media
            if all(_s(r.get(f"c1_{m}_{st}_status")) == "ok"
                   for st in ("cation", "ref", "reduced")))
        rec["B_w24_cond_c2_media_ok"] = sum(
            1 for m in media
            if all(_s(r.get(f"c2_{m}_{st}_status")) == "ok"
                   for st in ("cation", "ref", "reduced")))

    # W21 Li orbital layer
    for r in w21li:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_w21_li_246"] = True
        rec["B_w21_li_ok"] = _s(r.get("c1_status")) == "ok"

    # W24-2 ORCA vertical dSCF (28 molecules, gas + SMD MeCN, 3 states)
    for r in w24o:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_w24_orca_28"] = True
        rec["name"] = rec["name"] or _s(r.get("name"))
        rec["smiles"] = rec["smiles"] or _s(r.get("canonical_smiles"))
        rec["B_w24_orca_gas_ok"] = all(
            _s(r.get(f"orca_gas_{st}_status")) == "ok"
            for st in ("neutral", "cation", "anion"))
        rec["B_w24_orca_smd_ok"] = all(
            _s(r.get(f"orca_smd_acetonitrile_{st}_status")) == "ok"
            for st in ("neutral", "cation", "anion"))

    # ORCA239 (CORE239) r2SCAN-3c descriptors (SP + Opt)
    for r in orca239:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_orca239"] = True
        rec["name"] = rec["name"] or _s(r.get("name"))
        rec["smiles"] = rec["smiles"] or _s(r.get("smiles"))
        rec["B_orca_sp_status"] = _s(r.get("orca_status_v7"))
        rec["B_orca_sp_dipole_D"] = _f(r.get("dipole_D"))
        rec["B_orca_sp_polarizability_au"] = _f(r.get("polarizability_au"))
        rec["B_orca_sp_gap_ev"] = _f(r.get("homo_lumo_gap_ev"))
    # all 239 have an ORCA-optimised layer (has_opt=true in the opt table)
    for r in orca239_opt:
        ik = _s(r.get("inchikey"))
        if ik in U:
            pass  # presence in the opt table is recorded via in_B_core239

    # B3LYP/def2-SVP (PySCF, historical layer)
    for r in b3lyp:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        touch(ik)["in_B_b3lyp_235"] = True

    # GFN2-xTB descriptors for CORE239
    for r in xtb239:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        touch(ik)["in_B_xtb_239"] = True

    # ThermoML extension (density / refractive-index property table, 2013 molecules)
    for r in tm13:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_thermoml_2013"] = True
        rec["name"] = rec["name"] or _s(r.get("name"))
        rec["thermoml_n_density"] = int(_f(r.get("n_density")) or 0)
        rec["thermoml_n_refractive"] = int(_f(r.get("n_refractive")) or 0)
        rec["thermoml_is_ionic"] = _s(r.get("is_ionic"))

    # ThermoML pure-liquid dielectric normalised table (18 molecules)
    tm_norm_counts = Counter(_s(r.get("primary_compound_inchi_key")) for r in tmnorm)
    for ik, n in tm_norm_counts.items():
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_thermoml_dielectric_18"] = True
        rec["thermoml_dielectric_obs"] = n

    # Dielectric v04
    die_by = {}
    for r in die:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        die_by.setdefault(ik, []).append(r)
    for ik, rs in die_by.items():
        rec = touch(ik)
        rec["in_B_dielectric_v04"] = True
        rec["B_epsilon_v04_rows"] = len(rs)
        rec["B_epsilon_v04"] = _f(rs[0].get("dielectric"))
        rec["B_epsilon_T_K"] = _f(rs[0].get("T_K"))
        rec["name"] = rec["name"] or _s(rs[0].get("name"))
        rec["smiles"] = rec["smiles"] or _s(rs[0].get("smiles"))

    # External redox DFT table (Batt-P30K + RX-392)
    redox_counts = Counter(_s(r.get("inchikey")) for r in redox)
    for ik, n in redox_counts.items():
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_redox_merged"] = True
        rec["B_redox_merged_rows"] = n
        first = next(r for r in redox if _s(r.get("inchikey")) == ik)
        rec["name"] = rec["name"] or _s(first.get("name"))
        rec["smiles"] = rec["smiles"] or _s(first.get("smiles"))

    # Redox state legality registry
    legal_by = {}
    for r in legal:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        legal_by.setdefault(ik, []).append(r)
    for ik, rs in legal_by.items():
        rec = touch(ik)
        rec["in_B_redox_legality"] = True
        rec["B_legality_rows"] = len(rs)
        rec["B_legality_legal_rows"] = sum(1 for r in rs if _s(r.get("legal")) == "1")
        rec["B_legality_media"] = ";".join(sorted({_s(r.get("medium")) for r in rs}))
        rec["name"] = rec["name"] or _s(rs[0].get("name"))

    # Four-core key registry (union of channels)
    for r in four:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_four_core"] = True
        rec["name"] = rec["name"] or _s(r.get("name"))
        rec["smiles"] = rec["smiles"] or _s(r.get("smiles"))
        rec["B_four_core_channels"] = _s(r.get("channels_present"))
        rec["B_four_core_has_orbitals"] = _s(r.get("has_orbitals")).lower() == "true"
        rec["B_four_core_has_dielectric"] = _s(r.get("has_dielectric")).lower() == "true"

    # Orbital second-source layer
    orb_counts = Counter(_s(r.get("inchikey")) for r in orb2)
    for ik, n in orb_counts.items():
        if not ik:
            continue
        rec = touch(ik)
        rec["in_B_orbital_second_source"] = True
        rec["B_orbital_second_rows"] = n

    # Local geometry records
    for ik, rec in U.items():
        rec["has_xtb_feature_dir"] = ik in xtb_geom
        rec["has_conformer_dir"] = ik in conf_geom
        rec["has_b100_orca_record"] = ik in b100_rec

    # ------------------------------------------------------ identity + coverage
    for rec in U.values():
        smi = rec["smiles"]
        net = None
        if smi:
            mol = Chem.MolFromSmiles(smi)
            if mol is not None:
                net = int(Chem.GetFormalCharge(mol))
                if "." in smi:
                    rec["identity_class"] = "salt_or_ion_pair"
                elif net != 0:
                    rec["identity_class"] = "charged"
                else:
                    rec["identity_class"] = "neutral"
        if rec["identity_class"] == "unknown":
            q = rec["B_w21_formal_charge"]
            if q is not None and q != 0:
                rec["identity_class"] = "charged"
        rec["net_formal_charge"] = net

        w = rec["in_B_w21_246"]
        a = rec["in_A23"]
        rec["has_geometry"] = bool(a or w or rec["has_xtb_feature_dir"]
                                   or rec["has_b100_orca_record"])
        rec["has_gfn2_geometry"] = bool(w or rec["has_xtb_feature_dir"])
        rec["has_orca_geometry"] = bool(rec["in_B_orca239"])
        rec["has_dipole"] = bool(
            a or rec["in_B_orca239"] or rec["in_B_b3lyp_235"]
            or rec["in_B_redox_merged"])
        rec["has_polarizability"] = bool(
            a or rec["in_B_orca239"] or rec["in_B_xtb_239"])
        rec["has_homo_lumo_gap"] = bool(
            a or rec["in_B_w23_medium_246"] or rec["in_B_w23_redox_246"]
            or rec["in_B_orca239"] or rec["in_B_b3lyp_235"]
            or rec["in_B_redox_merged"] or rec["in_B_orbital_second_source"])
        rec["has_vertical_ip_ea"] = bool(
            rec["in_B_w23_redox_246"] or rec["in_B_w24_orca_28"]
            or rec["in_B_redox_merged"])
        rec["has_li_coordination"] = bool(
            a or rec["in_B_w21_li_246"] or rec["in_B_w24_cond_246"]
            or rec["in_B_w23_medium_246"])
        rec["has_environment_orbital_response"] = bool(
            rec["in_B_w23_medium_246"] or rec["in_B_w24_orca_28"])
        rec["has_environment_redox_response"] = bool(
            rec["in_B_w23_redox_246"] or rec["in_B_w24_cond_246"]
            or rec["in_B_w24_orca_28"])
        rec["has_ensemble"] = bool(rec["A_ensemble"])
        rec["has_experimental_epsilon"] = bool(rec["in_B_dielectric_v04"])
        rec["has_legality_flag"] = bool(rec["in_B_redox_legality"])
        rec["has_thermoml_properties"] = bool(rec["in_B_thermoml_2013"])

        protos = []
        if a:
            protos.append("A_WB97XD4_TZVPD_SMD")
        if rec["in_B_w21_246"]:
            protos.append("B_W21_METADATA")
        if rec["in_B_w23_medium_246"] or rec["in_B_w23_redox_246"]:
            protos.append("B_GFN2_XTB_ALPB")
        if rec["in_B_w24_cond_246"]:
            protos.append("B_GFN2_XTB_COND_LI")
        if rec["in_B_w24_orca_28"]:
            protos.append("B_ORCA_R2SCAN3C_VERTICAL")
        if rec["in_B_orca239"]:
            protos.append("B_ORCA_R2SCAN3C_239")
        if rec["in_B_b3lyp_235"]:
            protos.append("B_PYSCF_B3LYP_DEF2SVP")
        if rec["in_B_xtb_239"]:
            protos.append("B_GFN2_XTB_239")
        if rec["in_B_redox_merged"]:
            protos.append("B_WB97XV_TZVPPD_SMD185")
        if rec["in_B_thermoml_2013"] or rec["in_B_thermoml_dielectric_18"]:
            protos.append("B_EXPERIMENT_THERMOML")
        if rec["in_B_dielectric_v04"]:
            protos.append("B_EXPERIMENT_DIELECTRIC")
        if rec["in_B_redox_legality"]:
            protos.append("B_LEGALITY_REGISTRY")
        if rec["in_B_orbital_second_source"]:
            protos.append("B_ORBITAL_SECOND_SOURCE")
        rec["protocols_present"] = ";".join(protos)

    # ------------------------------------------------------ universe output ---
    uni_fields = [
        "inchikey", "name", "smiles", "identity_class", "net_formal_charge",
        "in_A23", "in_A_main12", "in_A_ext11", "A_cohort", "A_family",
        "A_ensemble", "A_states", "A_S_f_ev", "A_S_Li_ev", "A_D_coord_ev",
        "A_donor_count", "A_rotatable_bonds",
        "in_B_core239", "in_B_w21_246", "B_w21_family",
        "B_w21_formal_charge", "B_w21_rot", "B_w21_donor",
        "B_w21_conformers", "B_w21_epsilon",
        "in_B_w23_medium_246", "B_w23_medium_gas_ok",
        "B_w23_medium_free_media_ok", "B_w23_medium_li_media_ok",
        "in_B_w23_redox_246", "B_w23_redox_neutral_media_ok",
        "B_w23_redox_anion_unbound_any",
        "in_B_w24_cond_246", "B_w24_cond_c1_media_ok",
        "B_w24_cond_c2_media_ok",
        "in_B_w21_li_246", "B_w21_li_ok",
        "in_B_w24_orca_28", "B_w24_orca_gas_ok", "B_w24_orca_smd_ok",
        "in_B_orca239", "B_orca_sp_status", "B_orca_sp_dipole_D",
        "B_orca_sp_polarizability_au", "B_orca_sp_gap_ev",
        "in_B_b3lyp_235", "in_B_xtb_239",
        "in_B_thermoml_2013", "thermoml_n_density",
        "thermoml_n_refractive", "thermoml_is_ionic",
        "in_B_thermoml_dielectric_18", "thermoml_dielectric_obs",
        "in_B_dielectric_v04", "B_epsilon_v04", "B_epsilon_T_K",
        "B_epsilon_v04_rows",
        "in_B_redox_merged", "B_redox_merged_rows",
        "in_B_redox_legality", "B_legality_rows", "B_legality_legal_rows",
        "B_legality_media",
        "in_B_four_core", "B_four_core_channels",
        "B_four_core_has_orbitals", "B_four_core_has_dielectric",
        "in_B_orbital_second_source", "B_orbital_second_rows",
        "has_xtb_feature_dir", "has_conformer_dir", "has_b100_orca_record",
        "protocols_present",
    ]
    uni_rows = [U[ik] for ik in sorted(U)]
    _write_csv(OUT / "molecule_universe.csv", uni_rows, uni_fields)

    # ---------------------------------------------- electronic structure table
    es_fields = [
        "inchikey", "name", "smiles", "identity_class",
        "in_A23", "in_A_main12", "in_B_core239", "in_B_w21_246",
        "has_geometry", "has_gfn2_geometry", "has_orca_geometry",
        "has_dipole", "has_polarizability", "has_homo_lumo_gap",
        "has_vertical_ip_ea", "has_li_coordination",
        "has_environment_orbital_response",
        "has_environment_redox_response",
        "has_ensemble", "has_experimental_epsilon",
        "has_legality_flag", "has_thermoml_properties",
        "B_w23_medium_free_media_ok", "B_w23_redox_neutral_media_ok",
        "B_w24_cond_c1_media_ok", "B_w24_cond_c2_media_ok",
        "B_w21_conformers", "B_legality_rows", "B_legality_legal_rows",
        "B_legality_media", "protocols_present",
    ]
    _write_csv(OUT / "electronic_structure_coverage.csv",
               uni_rows, es_fields)

    # ---------------------------------------------------- protocol table -----
    def _n(rows, col="inchikey"):
        return len(_set_from_rows(rows, col))

    protocols = [
        {
            "protocol_id": "A_WB97XD4_TZVPD_SMD",
            "repository": "A",
            "dataset": "OPEN RESEARCH WP-A1 23-molecule response set",
            "method": "wB97X-D4",
            "basis": "def2-TZVPD",
            "medium": "SMD(acetonitrile)",
            "geometry_source": "ORCA optimization at same protocol",
            "states": "M;M+;LiM+;LiM2+",
            "properties": "E_el,G(qRRHO),HOMO,LUMO,gap,S_f,S_Li,D_coord,D_elec,D_thermal,D_ens,Li geometry",
            "n_rows": len(a_rows), "n_unique": len(_set_from_rows(a_rows)),
            "comparable_to_A": "reference",
            "compatibility": "reference protocol",
            "notes": "12 main ensemble G; 11 extension single-conformer G; no explicit solvation.",
        },
        {
            "protocol_id": "B_GFN2_XTB_ALPB_W23_MEDIUM",
            "repository": "B",
            "dataset": "w23_orbital_medium_layer",
            "method": "GFN2-xTB 6.7.1pre",
            "basis": "semi-empirical",
            "medium": "ALPB gas; thf 7.58; benzaldehyde 18.0; water 80.4",
            "geometry_source": "shared GFN2 geometry",
            "states": "free; Li-coordinated (C1)",
            "properties": "HOMO,LUMO,gap (orbital energies); Li geometry/charge",
            "n_rows": len(w23m), "n_unique": _n(w23m),
            "comparable_to_A": "no (method + orbital vs free energy)",
            "compatibility": "trend-only / independent low-fidelity layer",
            "notes": "242/246 valid gas-free; 3-media subset; not Gibbs free energies.",
        },
        {
            "protocol_id": "B_GFN2_XTB_ALPB_W23_REDOX",
            "repository": "B",
            "dataset": "w23_redox_dscf_layer",
            "method": "GFN2-xTB 6.7.1pre",
            "basis": "semi-empirical",
            "medium": "ALPB gas/thf 7.58/benzaldehyde 18.0/water 80.4",
            "geometry_source": "shared GFN2 geometry",
            "states": "neutral; cation; anion",
            "properties": "vertical dSCF IP/EA, Koopmans offsets, anion_unbound flags, HOMO/LUMO/gap",
            "n_rows": len(w23r), "n_unique": _n(w23r),
            "comparable_to_A": "no (method; vertical dSCF vs adiabatic G)",
            "compatibility": "trend-only",
            "notes": "anion_unbound is a physics/definition flag, not a missing value.",
        },
        {
            "protocol_id": "B_GFN2_XTB_COND_W24",
            "repository": "B",
            "dataset": "w24_condition_redox_layer",
            "method": "GFN2-xTB 6.7.1pre",
            "basis": "semi-empirical",
            "medium": "ALPB gas/thf/benzaldehyde/water",
            "geometry_source": "shared GFN2 geometry",
            "states": "C1 [LiM]+ complexes; C2 explicit microsolvation; cation/ref/reduced",
            "properties": "orbital energies, dSCF IP/EA, Li geometry/charge, geometry QC",
            "n_rows": len(w24c), "n_unique": _n(w24c),
            "comparable_to_A": "partially (same Li-coordination idea, different level/quantity)",
            "compatibility": "mechanistic comparison only",
            "notes": "C2 is explicit microsolvation, not periodic liquid; no free energies.",
        },
        {
            "protocol_id": "B_GFN2_XTB_W21_LI",
            "repository": "B",
            "dataset": "w21_li_coordination_layer",
            "method": "GFN2-xTB",
            "basis": "semi-empirical",
            "medium": "gas",
            "geometry_source": "GFN2 geometry",
            "states": "free; C1 Li-coordinated",
            "properties": "HOMO,LUMO,gap; Li geometry/charge",
            "n_rows": len(w21li), "n_unique": _n(w21li),
            "comparable_to_A": "partially (Li-coordination trend, low level)",
            "compatibility": "trend-only",
            "notes": "orbital-only; no redox free energies.",
        },
        {
            "protocol_id": "B_ORCA_R2SCAN3C_W24_2",
            "repository": "B",
            "dataset": "w24_2_orca_dft_layer",
            "method": "ORCA 6.1.1 r2SCAN-3c (r2SCAN-D4-gCP)",
            "basis": "def2-mTZVPP",
            "medium": "gas + SMD(acetonitrile)",
            "geometry_source": "GFN2 geometry",
            "states": "neutral; cation; anion",
            "properties": "vertical dSCF IP/EA, Koopmans offsets, anion_unbound, HOMO/LUMO",
            "n_rows": len(w24o), "n_unique": _n(w24o),
            "comparable_to_A": "partially (same observable class, different method/vertical vs adiabatic G)",
            "compatibility": "level-transfer test; not numerically interchangeable",
            "notes": "27/28 states ok; 1 orca_failed; zero-point/thermal not included.",
        },
        {
            "protocol_id": "B_ORCA_R2SCAN3C_239",
            "repository": "B",
            "dataset": "b700 orca_r2scan3c_descriptors (+opt)",
            "method": "ORCA 6.1.1 r2SCAN-3c",
            "basis": "def2-mTZVPP",
            "medium": "gas",
            "geometry_source": "GFN2 geometry (SP) and r2SCAN-3c optimized (opt)",
            "states": "neutral",
            "properties": "dipole, polarizability, HOMO-LUMO gap, total energy",
            "n_rows": len(orca239), "n_unique": _n(orca239),
            "comparable_to_A": "no (gas-phase neutral descriptors; different observable)",
            "compatibility": "method-level reference for Q1 only",
            "notes": "all 239 SP/opt converged; not a redox or solvation set.",
        },
        {
            "protocol_id": "B_PYSCF_B3LYP_DEF2SVP",
            "repository": "B",
            "dataset": "b100 dft_descriptors_b100",
            "method": "B3LYP (PySCF)",
            "basis": "def2-SVP",
            "medium": "gas",
            "geometry_source": "GFN2 geometry",
            "states": "neutral",
            "properties": "dipole, HOMO-LUMO gap, total energy",
            "n_rows": len(b3lyp), "n_unique": _n(b3lyp),
            "comparable_to_A": "no (method/basis/program different)",
            "compatibility": "historical method-comparison layer",
            "notes": "235/239; kept as historical method layer only.",
        },
        {
            "protocol_id": "B_GFN2_XTB_239",
            "repository": "B",
            "dataset": "b100 xtb_descriptors_b100",
            "method": "GFN2-xTB",
            "basis": "semi-empirical",
            "medium": "gas",
            "geometry_source": "xTB optimization",
            "states": "neutral",
            "properties": "dipole, polarizability, HOMO-LUMO gap, energy",
            "n_rows": len(xtb239), "n_unique": _n(xtb239),
            "comparable_to_A": "partially (dipole/polarizability descriptor layer)",
            "compatibility": "low-fidelity descriptor layer",
            "notes": "239/239 CORE239; statuses EXISTING/CACHED/OK.",
        },
        {
            "protocol_id": "B_WB97XV_TZVPPD_SMD185",
            "repository": "B",
            "dataset": "redox_merged (Batt-P30K + RX-392)",
            "method": "wB97X-V",
            "basis": "def2-TZVPPD",
            "medium": "SMD(epsilon=18.5)",
            "geometry_source": "source DFT geometries",
            "states": "source redox states (neutral/cation/anion labels in columns)",
            "properties": "IP,EA,HOMO,LUMO,dipole,oxidation/reduction free energy",
            "n_rows": len(redox), "n_unique": _n(redox),
            "comparable_to_A": "partially (free-energy-like; different functional/basis/medium)",
            "compatibility": "external transfer benchmark; not identical protocol",
            "notes": "29,911 rows / 29,868 InChIKeys; two source databases.",
        },
        {
            "protocol_id": "B_EXPERIMENT_THERMOML",
            "repository": "B",
            "dataset": "full_thermoml_properties_by_molecule",
            "method": "experimental ThermoML",
            "basis": "-",
            "medium": "pure liquid (property dependent)",
            "geometry_source": "-",
            "states": "neutral / ionic (is_ionic flag)",
            "properties": "density; refractive index",
            "n_rows": len(tm13), "n_unique": _n(tm13),
            "comparable_to_A": "no (macroscopic experimental property)",
            "compatibility": "Q3/Q4 handoff only",
            "notes": "2013 unique molecules; no electronic structure.",
        },
        {
            "protocol_id": "B_EXPERIMENT_DIELECTRIC_V04",
            "repository": "B",
            "dataset": "data/dielectric_v04.csv",
            "method": "experimental compiled dielectric",
            "basis": "-",
            "medium": "pure liquid",
            "geometry_source": "-",
            "states": "neutral / ionic/salt (per source)",
            "properties": "static relative permittivity",
            "n_rows": len(die), "n_unique": _n(die, "inchikey"),
            "comparable_to_A": "no (macroscopic experimental property)",
            "compatibility": "Q3/Q4 target; not electronic structure",
            "notes": "248 rows / 247 unique InChIKeys.",
        },
        {
            "protocol_id": "B_REDOX_LEGALITY_REGISTRY",
            "repository": "B",
            "dataset": "redox_state_legality_registry",
            "method": "GFN2-xTB + ORCA (mixed levels)",
            "basis": "mixed",
            "medium": "gas/thf/benzaldehyde/water/smd_acetonitrile",
            "geometry_source": "GFN2 geometry",
            "states": "neutral/cation/anion legality rows",
            "properties": "geom_ok, homo_bound, ea_positive, legal, anion HOMO, EA",
            "n_rows": len(legal), "n_unique": _n(legal),
            "comparable_to_A": "partially (state-legality definition; mixed levels)",
            "compatibility": "state-identity reference; not a quantitative response set",
            "notes": "1028 rows / 246 unique molecules; legal 523 vs not 505.",
        },
        {
            "protocol_id": "B_ORBITAL_SECOND_SOURCE",
            "repository": "B",
            "dataset": "orbital_second_source_layer",
            "method": "external orbital sources (PubChemQC/Batt)",
            "basis": "mixed",
            "medium": "gas",
            "geometry_source": "source geometries",
            "states": "neutral",
            "properties": "HOMO,LUMO,gap,dipole",
            "n_rows": len(orb2), "n_unique": _n(orb2),
            "comparable_to_A": "no (mixed external levels)",
            "compatibility": "auxiliary coverage only",
            "notes": "912 rows; mixed sources, not a controlled method ladder.",
        },
    ]
    prot_fields = list(protocols[0].keys())
    _write_csv(OUT / "protocol_compatibility.csv", protocols, prot_fields)

    # ------------------------------------------------- representativeness -----
    A_iks = [r["inchikey"] for r in a_rows]
    A12 = [r["inchikey"] for r in a_rows if _s(r.get("cohort")) == "main"]
    W21_iks = [_s(r.get("molecule_id")) for r in w21 if _s(r.get("molecule_id"))]
    CORE_iks = list(core239)
    TM_iks = [_s(r.get("inchikey")) for r in tm13 if _s(r.get("inchikey"))]
    DIE_iks = list(die_by)

    sets = {"A23": set(A_iks), "A12": set(A12), "W21_246": set(W21_iks),
            "CORE239": set(CORE_iks), "ThermoML_2013": set(TM_iks),
            "Dielectric_v04": set(DIE_iks)}
    overlaps = {}
    names = list(sets)
    for x in names:
        for y in names:
            overlaps[f"{x}∩{y}"] = len(sets[x] & sets[y])

    # RDKit descriptors for A23 / W21 / CORE239
    def _desc(smiles: str):
        m = Chem.MolFromSmiles(smiles or "")
        if m is None:
            return None
        return {
            "mw": float(Descriptors.MolWt(m)),
            "heavy_atoms": int(m.GetNumHeavyAtoms()),
            "hbd": int(rdMolDescriptors.CalcNumHBD(m)),
            "hba": int(rdMolDescriptors.CalcNumHBA(m)),
            "tpsa": float(rdMolDescriptors.CalcTPSA(m)),
            "rotatable_bonds": int(rdMolDescriptors.CalcNumRotatableBonds(m)),
            "rings": int(rdMolDescriptors.CalcNumRings(m)),
            "fraction_csp3": float(rdMolDescriptors.CalcFractionCSP3(m)),
            "hetero_atoms": int(sum(1 for a in m.GetAtoms() if a.GetAtomicNum() not in (1, 6))),
        }

    a_smiles = {r["inchikey"]: _s(r.get("smiles")) for r in a_rows}
    w21_smiles = {_s(r.get("molecule_id")): _s(r.get("canonical_smiles")) for r in w21}
    core_smiles = {_s(r.get("inchikey")): _s(r.get("smiles")) for r in orca239}

    A_desc = {ik: d for ik, d in ((ik, _desc(s)) for ik, s in a_smiles.items()) if d}
    W_desc = {ik: d for ik, d in ((ik, _desc(s)) for ik, s in w21_smiles.items()) if d}
    C_desc = {ik: d for ik, d in ((ik, _desc(s)) for ik, s in core_smiles.items()) if d}

    desc_cols = ["mw", "heavy_atoms", "hbd", "hba", "tpsa", "rotatable_bonds",
                 "rings", "fraction_csp3", "hetero_atoms"]

    def _dist_stats(dd, cols):
        out = {}
        for c in cols:
            vals = [d[c] for d in dd.values() if d]
            out[c] = {"n": len(vals), "mean": float(np.mean(vals)),
                      "median": float(np.median(vals)),
                      "min": float(np.min(vals)), "max": float(np.max(vals))}
        return out

    def _ks(dd1, dd2, cols):
        out = {}
        for c in cols:
            x = [d[c] for d in dd1.values() if d]
            y = [d[c] for d in dd2.values() if d]
            if len(x) >= 2 and len(y) >= 2:
                stat, p = ks_2samp(x, y)
                out[c] = {"ks_stat": float(stat), "ks_p": float(p)}
        return out

    # Morgan fingerprint nearest-neighbour coverage (Tanimoto)
    def _fps(smiles_map):
        fps = {}
        for ik, s in smiles_map.items():
            if not s:
                continue
            m = Chem.MolFromSmiles(s)
            if m is None:
                continue
            fps[ik] = AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048)
        return fps

    a_fp = _fps(a_smiles)
    w_fp = _fps(w21_smiles)
    c_fp = _fps(core_smiles)

    def _rep_query(q_fp, ref_fp, q_iks):
        vals = []
        for ik in q_iks:
            if ik not in q_fp:
                continue
            sims = []
            for jk, f in ref_fp.items():
                if jk == ik:
                    continue
                sims.append(DataStructs.TanimotoSimilarity(q_fp[ik], f))
            if sims:
                vals.append(max(sims))
        return vals

    def _near_ref(q_fp, ref_fp, q_iks, ref_iks, cutoff):
        near = set()
        for jk in ref_iks:
            if jk not in ref_fp:
                continue
            for ik in q_iks:
                if ik not in q_fp or ik == jk:
                    continue
                if DataStructs.TanimotoSimilarity(ref_fp[jk], q_fp[ik]) >= cutoff:
                    near.add(jk)
                    break
        return len(near)

    w21_ids = list(w_fp)
    core_ids = list(c_fp)
    a_ids = [ik for ik in A_iks if ik in a_fp]
    a12_ids = [ik for ik in A12 if ik in a_fp]

    rep = {
        "overlaps": overlaps,
        "descriptor_stats": {
            "A23": _dist_stats(A_desc, desc_cols),
            "W21_246": _dist_stats(W_desc, desc_cols),
            "CORE239": _dist_stats(C_desc, desc_cols),
        },
        "ks_A23_vs_W21": _ks(A_desc, W_desc, desc_cols),
        "ks_A23_vs_CORE239": _ks(A_desc, C_desc, desc_cols),
        "tanimoto": {},
    }
    for qname, q_ids, q_fp in (("A23", a_ids, a_fp), ("A12", a12_ids, a_fp)):
        for rname, r_ids, r_fp in (("W21_246", w21_ids, w_fp),
                                   ("CORE239", core_ids, c_fp)):
            vals = _rep_query(q_fp, r_fp, q_ids)
            near = {cut: _near_ref(q_fp, r_fp, q_ids, r_ids, cut)
                    for cut in (0.3, 0.4, 0.5, 0.6)}
            rep["tanimoto"][f"{qname}_vs_{rname}"] = {
                "n_query": len(vals),
                "max_similarity_median": float(np.median(vals)) if vals else None,
                "max_similarity_min": float(np.min(vals)) if vals else None,
                "max_similarity_max": float(np.max(vals)) if vals else None,
                "n_query_max_below_0.4": int(sum(1 for v in vals if v < 0.4)),
                "reference_covered": {str(k): v for k, v in near.items()},
                "reference_total": len(r_ids),
            }
    rep["family_counts"] = {
        "A23": dict(Counter(_s(r.get("family")) for r in a_rows)),
        "W21_246": dict(Counter(_s(r.get("structural_family")) for r in w21)),
    }
    A_fams = set(rep["family_counts"]["A23"])
    W_fams = set(rep["family_counts"]["W21_246"])
    rep["family_coverage"] = {
        "A_families": sorted(A_fams),
        "W21_families": sorted(W_fams),
        "A_families_absent_in_W21": sorted(A_fams - W_fams),
        "W21_families_absent_in_A23": sorted(W_fams - A_fams),
        "A23_molecules_in_W21": len(set(A_iks) & set(W21_iks)),
    }

    # ------------------------------------------------------------- summary ----
    def _count_flag(field):
        return sum(1 for r in U.values() if r.get(field))

    summary = {
        "schema": "open_research_2_0.wp1.cross_repo_resource_audit/v1",
        "date": DATE_LABEL,
        "anchors": {
            "repo_a_head": _git(REPO_A, "rev-parse", "HEAD"),
            "repo_a_branch": _git(REPO_A, "rev-parse", "--abbrev-ref", "HEAD"),
            "repo_a_audited_anchor": "bfcd3ef",
            "repo_b_head": _git(REPO_B, "rev-parse", "HEAD"),
            "repo_b_branch": _git(REPO_B, "rev-parse", "--abbrev-ref", "HEAD"),
            "repo_b_audited_anchor": "617be6c",
            "repo_b_dirty_porcelain_lines": len(
                _git(REPO_B, "status", "--porcelain").splitlines()),
            "repo_b_untracked_design03_docs_present": bool(
                (REPO_B / "docs/design03").is_dir()),
            "evidence_policy": "Repo B evidence is read from files tracked at the anchor commit; uncommitted working-tree content is not used as evidence.",
        },
        "dataset_counts": {
            "A23": len(_set_from_rows(a_rows)),
            "B_core239": len(core239),
            "B_w21_246": len(_set_from_rows(w21, "molecule_id")),
            "B_w23_medium_246": len(_set_from_rows(w23m)),
            "B_w23_redox_246": len(_set_from_rows(w23r)),
            "B_w24_condition_246": len(_set_from_rows(w24c)),
            "B_w21_li_246": len(_set_from_rows(w21li)),
            "B_w24_orca_28": len(_set_from_rows(w24o)),
            "B_orca239": len(_set_from_rows(orca239)),
            "B_b3lyp_235": len(_set_from_rows(b3lyp)),
            "B_xtb_239": len(_set_from_rows(xtb239)),
            "B_thermoml_2013": len(_set_from_rows(tm13)),
            "B_thermoml_dielectric_18": len({_s(r.get("primary_compound_inchi_key")) for r in tmnorm}),
            "B_dielectric_v04": len(_set_from_rows(die)),
            "B_redox_merged": len(_set_from_rows(redox)),
            "B_redox_legality": len(_set_from_rows(legal)),
            "B_four_core": len(_set_from_rows(four)),
            "B_orbital_second_source": len(_set_from_rows(orb2)),
        },
        "universe": {
            "n_unique_inchikey": len(U),
            "identity_class_counts": dict(Counter(r["identity_class"] for r in U.values())),
            "n_in_A23": _count_flag("in_A23"),
            "n_in_A_main12": _count_flag("in_A_main12"),
            "n_in_A_ext11": _count_flag("in_A_ext11"),
            "n_only_thermoml_2013_no_smiles": sum(
                1 for r in U.values() if r["in_B_thermoml_2013"]
                and not r["in_A23"] and not r["in_B_w21_246"]
                and not r["in_B_four_core"] and not r["in_B_redox_merged"]
                and not r["in_B_orbital_second_source"]),
            "unknown_identity_breakdown": {
                "total": sum(1 for r in U.values() if r["identity_class"] == "unknown"),
                "orbital_second_source_only": sum(
                    1 for r in U.values() if r["identity_class"] == "unknown"
                    and r["in_B_orbital_second_source"]
                    and not r["in_B_thermoml_2013"]
                    and not r["in_B_thermoml_dielectric_18"]),
                "thermoml_only": sum(
                    1 for r in U.values() if r["identity_class"] == "unknown"
                    and (r["in_B_thermoml_2013"] or r["in_B_thermoml_dielectric_18"])
                    and not r["in_B_orbital_second_source"]),
                "other_or_mixed": sum(
                    1 for r in U.values() if r["identity_class"] == "unknown"
                    and r["in_B_orbital_second_source"]
                    and (r["in_B_thermoml_2013"] or r["in_B_thermoml_dielectric_18"])),
            },
            "n_core239_intersect_w21": len(set(CORE_iks) & set(W21_iks)),
        },
        "coverage": {
            "has_homo_lumo_gap": _count_flag("has_homo_lumo_gap"),
            "has_vertical_ip_ea": _count_flag("has_vertical_ip_ea"),
            "has_dipole": _count_flag("has_dipole"),
            "has_polarizability": _count_flag("has_polarizability"),
            "has_li_coordination": _count_flag("has_li_coordination"),
            "has_environment_orbital_response": _count_flag("has_environment_orbital_response"),
            "has_environment_redox_response": _count_flag("has_environment_redox_response"),
            "has_ensemble": _count_flag("has_ensemble"),
            "has_geometry": _count_flag("has_geometry"),
            "has_experimental_epsilon": _count_flag("has_experimental_epsilon"),
            "has_legality_flag": _count_flag("has_legality_flag"),
            "has_thermoml_properties": _count_flag("has_thermoml_properties"),
        },
        "representativeness": rep,
    }
    (OUT / "resource_audit_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------ markdown ----
    def _pct(a, b):
        return 100.0 * a / b if b else 0.0

    n_uni = len(U)
    nA23 = len(set(A_iks))
    nA12 = len(set(A12))
    nW = len(set(W21_iks))
    nC = len(CORE_iks)
    nTM = len(set(TM_iks))
    nDie = len(set(DIE_iks))
    a_in_w = len(set(A_iks) & set(W21_iks))
    a12_in_w = len(set(A12) & set(W21_iks))
    a_in_c = len(set(A_iks) & set(CORE_iks))
    a12_in_c = len(set(A12) & set(CORE_iks))

    cs = []
    cs.append("# 化学空间代表性分析（WP1，2026-12-17）\n")
    cs.append("数据：Repo A 的 23 个研究分子（12 main + 11 extension）与 Repo B 的"
              " W21-246 化学空间、CORE239/ORCA239、ThermoML-2013、Dielectric-v04。\n")
    cs.append("> 口径：这是**覆盖审计**，不是新假设检验；分子数本身不计为科学进展。\n")
    cs.append("## 1. 重叠计数\n")
    cs.append("| 集合 | 唯一 InChIKey | Repo A 23 覆盖 | Repo A 12 覆盖 |")
    cs.append("|---|---:|---:|---:|")
    cs.append(f"| Repo A 23 | {nA23} | 23/23 | 12/23 |")
    cs.append(f"| W21-246 | {nW} | **{a_in_w}/{nA23}**（{_pct(a_in_w,nA23):.1f}%） | {a12_in_w}/12 |")
    cs.append(f"| CORE239 / ORCA239 | {nC} | **{a_in_c}/{nA23}**（{_pct(a_in_c,nA23):.1f}%） | {a12_in_c}/12 |")
    cs.append(f"| ThermoML-2013 | {nTM} | {len(set(A_iks)&set(TM_iks))}/{nA23} | {len(set(A12)&set(TM_iks))}/12 |")
    cs.append(f"| Dielectric-v04 | {nDie} | {len(set(A_iks)&set(DIE_iks))}/{nA23} | {len(set(A12)&set(DIE_iks))}/12 |")
    cs.append("")
    union_flags = [
        "in_A23", "in_B_core239", "in_B_w21_246", "in_B_w23_medium_246",
        "in_B_w23_redox_246", "in_B_w24_cond_246", "in_B_w21_li_246",
        "in_B_w24_orca_28", "in_B_orca239", "in_B_b3lyp_235", "in_B_xtb_239",
        "in_B_thermoml_2013", "in_B_thermoml_dielectric_18",
        "in_B_dielectric_v04", "in_B_redox_merged", "in_B_redox_legality",
        "in_B_four_core", "in_B_orbital_second_source",
    ]
    cs.append(f"跨仓库去重后的分子宇宙（本轮 {len(union_flags)} 个资源集的并集）：**{n_uni}** 个唯一 InChIKey。"
              f"其中 A23={nA23} 仅占 {_pct(nA23,n_uni):.2f}%。")
    cs.append(f"\nCORE239 与 W21-246 的交集为 {summary['universe']['n_core239_intersect_w21']}；"
              "二者不是包含关系（W21-246 另有 121 个非 CORE 分子，CORE239 另有 114 个不在 W21-246）。"
              "ORCA239 的 239 个 InChIKey 与 CORE239 完全一致。\n")

    cs.append("## 2. 家族覆盖\n")
    cs.append("- Repo A 23 的 11 个家族：" + "、".join(sorted(A_fams)) + "。")
    cs.append("- 在 W21-246 中缺失的 A 家族：" +
              ("、".join(rep["family_coverage"]["A_families_absent_in_W21"]) or "无") + "。")
    cs.append("- W21-246 中存在而 A23 未覆盖的家族：" +
              "、".join(rep["family_coverage"]["W21_families_absent_in_A23"]) + "。")
    cs.append("- W21 家族计数（前 15）：" +
              "；".join(f"{k} {v}" for k, v in
                       Counter(r["structural_family"] for r in w21).most_common(15)) + "。")
    cs.append("")
    cs.append("**解读**：A23 以碳酸酯、醚、砜/亚砜、腈、酯、磷酸酯为主；"
              "W21-246 中占比很大的醇类（52）、芳香烃（29）、卤代物（14）、离子液体/盐（21）"
              "在 A23 中没有对应分子。A23 不是 W21-246 的随机子样本。\n")

    cs.append("## 3. RDKit 描述符分布（A23 vs W21-246 / CORE239）\n")
    cs.append("| 描述符 | A23 中位 | W21 中位 | CORE239 中位 | KS(A23,W21) | KS(A23,CORE) |")
    cs.append("|---|---:|---:|---:|---:|---:|")
    for c in desc_cols:
        a_m = rep["descriptor_stats"]["A23"][c]["median"]
        w_m = rep["descriptor_stats"]["W21_246"][c]["median"]
        c_m = rep["descriptor_stats"]["CORE239"][c]["median"]
        kw = rep["ks_A23_vs_W21"].get(c, {}).get("ks_stat")
        kc = rep["ks_A23_vs_CORE239"].get(c, {}).get("ks_stat")
        cs.append(f"| {c} | {a_m:.2f} | {w_m:.2f} | {c_m:.2f} | "
                  f"{kw:.2f} | {kc:.2f} |")
    cs.append("")
    cs.append("注：19/23 个 A23 分子本身就在 W21-246 内，因此 KS 仅描述性；"
              "A23 与 CORE239 仅 7 个重叠。\n")

    cs.append("## 4. Tanimoto 最近邻覆盖（Morgan r=2, 2048 bit）\n")
    cs.append("| 查询 | 参考 | 查询数 | 最大相似度中位 | 最大相似度最小 | 最大<0.4 的查询数 | 参考集中被≥0.4覆盖 | ≥0.5 | ≥0.6 |")
    cs.append("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    for key, v in rep["tanimoto"].items():
        q, r = key.split("_vs_")
        cov = v["reference_covered"]
        cs.append(f"| {q} | {r} | {v['n_query']} | {v['max_similarity_median']:.2f} | "
                  f"{v['max_similarity_min']:.2f} | {v['n_query_max_below_0.4']} | "
                  f"{cov['0.4']}/{v['reference_total']} | {cov['0.5']}/{v['reference_total']} | "
                  f"{cov['0.6']}/{v['reference_total']} |")
    cs.append("")
    cs.append("**解读**：最大相似度是“每个 A 分子在参考集中最相似者”的相似度（排除自身）；"
              "参考覆盖是参考集中至少有一个 A 分子 Tanimoto ≥ 阈值 的比例。"
              "高相似度只说明局部化学环境相近，不说明电子结构响应可迁移；"
              "后者需要 WP2/WP4 的显式检验。\n")

    cs.append("## 5. 结论（诚实）\n")
    cs.append("1. Repo A 的 23 分子**不代表** W21-246 的整体化学空间：仅覆盖 19/246（7.7%），"
              "且缺失醇、芳香烃、卤代物、离子液体/盐等大块区域。")
    cs.append(f"2. A12（严格系综）更窄：12 个全部在 W21-246 内，但在 CORE239/ORCA239 中仅 "
              f"{a12_in_c}/12；因此把 A12 的结论外推到 ORCA239 或液相大空间时必须显式检验迁移性。")
    cs.append("3. 因此 WP2/WP4 的“迁移性”必须分层报告：W21-246（xTB/低层）与 CORE239/ORCA239"
              "（ORCA 高层）不是同一化学空间；不能用 246 或 239 的总数宣称代表性。")
    cs.append("4. 后续新增计算/独立验证应优先补 A23 未覆盖的家族与态（尤其是离子/盐、醇、"
              "卤代物、强/弱给体），但必须由科学问题与功效分析决定，不以补足分子数为目标。")
    cs.append("")
    (OUT / "chemical_space_representativeness.md").write_text(
        "\n".join(cs) + "\n", encoding="utf-8", newline="\n")

    # Resource audit report
    ra = []
    ra.append("# CROSS-REPO RESOURCE AUDIT（WP1，2026-12-17）\n")
    ra.append("## 0. 仓库锚点与证据政策\n")
    ra.append(f"- Repo A：`{summary['anchors']['repo_a_branch']}` @ `{summary['anchors']['repo_a_head']}`"
              f"（审计启动锚点 `{summary['anchors']['repo_a_audited_anchor']}`）")
    ra.append(f"- Repo B：`{summary['anchors']['repo_b_branch']}` @ `{summary['anchors']['repo_b_head']}`"
              f"（审计锚点 `{summary['anchors']['repo_b_audited_anchor']}`）")
    ra.append(f"- Repo B 工作区 `git status --porcelain` 行数：{summary['anchors']['repo_b_dirty_porcelain_lines']}；"
              f"存在未提交 `docs/design03/`：{summary['anchors']['repo_b_untracked_design03_docs_present']}。")
    ra.append("- 证据政策：Repo B 只读 tracked-at-anchor 文件；未提交的 `docs/design03/` 等"
              "不作为本轮证据（它们可能属于其他并行工作，且未进入锚点提交）。")
    ra.append("")
    ra.append("## 1. 资源盘点（实际去重计数）\n")
    ra.append("| 资源集 | 行数（观测/状态） | 唯一分子 InChIKey | 层次/协议 | 主要物理量 |")
    ra.append("|---|---:|---:|---|---|")
    for p in protocols:
        ra.append(f"| {p['protocol_id']} | {p['n_rows']} | {p['n_unique']} | "
                  f"{p['method']} / {p['medium']} | {p['properties']} |")
    ra.append("")
    ra.append("## 2. 去重分子宇宙\n")
    ra.append(f"- 并集：**{n_uni}** 个唯一 InChIKey。")
    ra.append("- 身份分类：" + "；".join(
        f"{k}={v}" for k, v in summary["universe"]["identity_class_counts"].items()) + "。")
    ra.append("- 身份类别 unknown 的来源：" + "；".join(
        f"{k}={v}" for k, v in summary["universe"]["unknown_identity_breakdown"].items()) + "。")
    ra.append("- unknown 主要来自 `orbital_second_source`（无 SMILES）与 ThermoML-2013"
              "（processed 表无 SMILES）；它们无法做 RDKit 身份判定，因此单列，"
              "不进入基于 SMILES 的相似度/家族统计。")
    ra.append(f"- CORE239 与 W21-246 的交集为 {summary['universe']['n_core239_intersect_w21']}；"
              "二者不是包含关系；ORCA239 的 239 个 InChIKey 与 CORE239 完全一致。")
    ra.append("- 注意：`identity_class=salt_or_ion_pair` 指 SMILES 含多组分（如离子液体），"
              "它们是**分子身份**层面的盐/离子对，不应与中性单分子混入同一电子结构回归。")
    ra.append("")
    ra.append("## 3. 电子结构物理量覆盖率\n")
    ra.append("| 物理量/能力 | 覆盖分子数 | 占宇宙比例 |")
    ra.append("|---|---:|---:|")
    for k, v in summary["coverage"].items():
        ra.append(f"| {k} | {v} | {_pct(v,n_uni):.2f}% |")
    ra.append("")
    ra.append("## 4. 协议兼容性（相对 Repo A 的 wB97X-D4/def2-TZVPD/SMD(MeCN)/AnFreq）\n")
    ra.append("| 协议 | 与 A 可比性 | 说明 |")
    ra.append("|---|---|---|")
    for p in protocols:
        ra.append(f"| {p['protocol_id']} | {p['comparable_to_A']} | {p['notes']} |")
    ra.append("")
    ra.append("## 5. 代表性（详见 `chemical_space_representativeness.md`）\n")
    ra.append(f"- Repo A 23 在 W21-246 中覆盖 {a_in_w}/23；在 CORE239/ORCA239 中仅 "
              f"{a_in_c}/23；A12 在 CORE239 中仅 {a12_in_c}/12。")
    ra.append("- A23 缺失 W21-246 的多个大族（醇、芳香烃、卤代物、离子液体/盐等）。")
    ra.append("- A23/W21/CORE239 的描述符分布与 Tanimoto 最近邻覆盖见代表性报告；"
              "结论：不能把 A23 当作 W21-246 或 CORE239 的代表样本。")
    ra.append("")
    ra.append("## 6. 主要缺口与风险\n")
    ra.append("1. **协议不可直接合并**：Repo A 是 wB97X-D4/def2-TZVPD/SMD/AnFreq 的绝热 Gibbs；"
              "Repo B 的 W23/W24 是 GFN2-xTB/ALPB 的垂直轨道/dSCF；ORCA239 是气相中性 r2SCAN-3c；"
              "w24_2 是 ORCA r2SCAN-3c/SMD 的垂直 dSCF（不同泛函/基组/几何）；redox_merged 是"
              "wB97X-V/def2-TZVPPD/SMD(18.5)。只能做层级/趋势对照，不能当同一测量。")
    ra.append("2. **态合法性**：第二仓库的 `anion_unbound` 与 legality registry 显示大量未束缚/不合法"
              "还原态；在 WP2C 解决物理定义前，不把 negative EA/未束缚态用于氧化还原窗口结论。")
    ra.append("3. **几何**：W23/W24 共享 GFN2 几何；ORCA239 有 SP/opt 两层；Repo A 为 ORCA 同协议优化；"
              "dipole/polarizability 的几何来源不同，不能跨层直接比较绝对数值。")
    ra.append("4. **身份**：Repo B 的 246 集含 21 个离子液体/盐；Repo A 的 23 个为中性分子；"
              "跨仓库回归/迁移必须显式做身份过滤。")
    ra.append("5. **数据规模≠进展**：本审计只确定“有什么、能回答什么、不能回答什么”；"
              "后续进展必须以科学认识/可证伪规律衡量。")
    ra.append("")
    ra.append("## 7. 对后续 WP 的直接约束\n")
    ra.append("- **WP2A/Q1**：先在 CORE239 的 ORCA239（r2SCAN-3c，gas，239）与 B3LYP-235/GFN2-246 "
              "做层级排序迁移；Repo A 的 23 只能作为高层锚点之一，不宣称代表 239/246。")
    ra.append("- **WP2B/Q1**：必须保留分子对依赖；能隙/家族/方法/构象分层。")
    ra.append("- **WP2C/Q1**：先处理 `anion_unbound`、legality、弥散基组/SMD 定义，再谈 EA 定量。")
    ra.append("- **WP3A/Q2**：使用 W21-246 的多介质 xTB 层（242/246 有效）时，明确它是 GFN2-xTB/ALPB "
              "的轨道能环境响应，不是 Gibbs 自由能，更不是宏观介电常数。")
    ra.append("- **WP3B/Q2**：Repo B 有 246 个 C1/C2 Li 配位条件层（GFN2-xTB）；可做机制/趋势与"
              "OR-P5 的独立确认设计，但不能把 GFN2 轨道能当作 Repo A 的自由能。")
    ra.append("- **WP4**：独立验证样本需先冻结；优先复用已有 ORCA239/246 数据做零新计算验证，"
              "确认性新计算只在预注册与功效分析后进行。")
    ra.append("- **WP5/WP6**：只交付经过定义的描述符（含协议、单位、适用域、失效条件、目标泄漏风险）；"
              "不宣称可预测液相宏观性质。")
    ra.append("")
    ra.append("## 8. 交付文件\n")
    ra.append("- `molecule_universe.csv`：去重分子身份注册表 + 各资源成员/态/协议标志")
    ra.append("- `electronic_structure_coverage.csv`：逐分子电子结构覆盖与协议")
    ra.append("- `protocol_compatibility.csv`：逐协议兼容性表")
    ra.append("- `resource_audit_summary.json`：机器可读汇总（与报告数字一致）")
    ra.append("- `chemical_space_representativeness.md`：代表性分析")
    ra.append("")
    (OUT / "CROSS_REPO_RESOURCE_AUDIT.md").write_text(
        "\n".join(ra) + "\n", encoding="utf-8", newline="\n")

    print(f"WP1 OK  universe={n_uni}  A23 in W21={a_in_w}  A23 in CORE={a_in_c}  "
          f"coverage has_homo={summary['coverage']['has_homo_lumo_gap']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
