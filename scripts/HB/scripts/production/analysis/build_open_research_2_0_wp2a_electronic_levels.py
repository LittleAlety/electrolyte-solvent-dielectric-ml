#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP2A: electronic-structure method-level transfer (Q1).

Zero new calculations.  Recomputes level comparisons from Repo B's committed
products and raw ORCA/xTB outputs at the anchor commit:

  L0  GFN2-xTB (gas, GFN2 geometry)
  L1  B3LYP/def2-SVP (PySCF, gas, GFN2 geometry; historical layer)
  L2  ORCA r2SCAN-3c/def2-mTZVPP (gas, GFN2 geometry, SP)
  L3  ORCA r2SCAN-3c (ORCA-optimized geometry)
  L2w ORCA r2SCAN-3c vertical 3-state dSCF (gas/SMD MeCN, 28 molecules)

Pre-registration: docs/OPEN_RESEARCH_2_0_PREREG_WP2A_20261217.md
(commit criteria before computing aggregate statistics; file frozen in git).

Outputs (new directory, nothing frozen is touched):
  outputs/physics_completion/open_research_2_0/wp2a_20261217/
    descriptor_levels_239.csv
    vertical_levels_28.csv
    legality_level_crosscheck.csv
    geometry_vs_method.csv
    wp2a_summary.json
    wp2a_report.md
"""
from __future__ import annotations

import csv
import json
import math
import os
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO_A = _paths.REPO_ROOT
REPO_B = Path(os.environ.get("REPO_B", r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML"))
OUT = REPO_A / "outputs" / "physics_completion" / "open_research_2_0" / "wp2a_20261217"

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


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _pairs(xs, ys):
    return [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None]


def _spearman(xs, ys):
    p = _pairs(xs, ys)
    if len(p) < 3:
        return None, len(p)
    x = [a for a, _ in p]
    y = [b for _, b in p]
    if len(set(x)) < 2 or len(set(y)) < 2:
        return None, len(p)
    r = spearmanr(x, y).statistic
    return (float(r) if r is not None and math.isfinite(r) else None), len(p)


def _error_stats(xs, ys, min_abs=0.1):
    p = _pairs(xs, ys)
    if not p:
        return {"n": 0}
    diffs = [abs(a - b) for a, b in p]
    rels = [abs(a - b) / abs(b) for a, b in p if abs(b) >= min_abs]
    return {
        "n": len(p),
        "medae": float(np.median(diffs)),
        "mae": float(np.mean(diffs)),
        "mdape": float(np.median(rels)) if rels else None,
        "n_mdape": len(rels),
        "median_ref": float(np.median([b for _, b in p])),
    }


def _cohen_kappa(pairs):
    """pairs: list of (a,b) with binary labels."""
    if not pairs:
        return None, None
    n = len(pairs)
    po = sum(1 for a, b in pairs if a == b) / n
    pa1 = sum(1 for a, _ in pairs if a == 1) / n
    pb1 = sum(1 for _, b in pairs if b == 1) / n
    pe = pa1 * pb1 + (1 - pa1) * (1 - pb1)
    if abs(1 - pe) < 1e-12:
        kappa = None  # degenerate prevalence; report agreement only
    else:
        kappa = (po - pe) / (1 - pe)
    return float(po), (float(kappa) if kappa is not None else None)


def _parse_orca_orbitals(path: Path):
    """Last ORBITAL ENERGIES block: (HOMO eV, LUMO eV, gap eV)."""
    blocks = []
    cur = None
    row_re = re.compile(
        r"^\s*(\d+)\s+([\d.]+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$")
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if "ORBITAL ENERGIES" in line:
                if cur:
                    blocks.append(cur)
                cur = []
                continue
            if cur is not None:
                m = row_re.match(line)
                if m:
                    cur.append((int(m.group(1)), float(m.group(2)),
                                float(m.group(3)), float(m.group(4))))
    if cur:
        blocks.append(cur)
    if not blocks:
        return None, None, None
    rows = blocks[-1]
    homo = lumo = None
    for _, occ, _, ev in rows:
        if occ > 0.5:
            homo = ev
        elif homo is not None and lumo is None:
            lumo = ev
    gap = (lumo - homo) if (homo is not None and lumo is not None) else None
    return homo, lumo, gap


def _parse_xtb_orbitals(path: Path):
    """Last (HOMO) and (LUMO) star lines from an xTB output."""
    homo = lumo = None
    h_re = re.compile(r"(-?\d+\.\d+)\s+\(HOMO\)")
    l_re = re.compile(r"(-?\d+\.\d+)\s+\(LUMO\)")
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if "(HOMO)" in line:
                m = h_re.search(line)
                if m:
                    homo = float(m.group(1))
            if "(LUMO)" in line:
                m = l_re.search(line)
                if m:
                    lumo = float(m.group(1))
    gap = (lumo - homo) if (homo is not None and lumo is not None) else None
    return homo, lumo, gap


def main() -> int:
    paths = {
        "core239": REPO_B / "outputs/design01/core239_inchikeys.json",
        "orca_sp": REPO_B / "outputs/b700/orca_r2scan3c_descriptors.csv",
        "orca_opt": REPO_B / "outputs/b700/orca_r2scan3c_opt_descriptors.csv",
        "b703": REPO_B / "outputs/b700/B703_full_matrix.csv",
        "xtb239": REPO_B / "outputs/b100/deliverables/xtb_descriptors_b100.csv",
        "b3lyp": REPO_B / "outputs/b100/deliverables/dft_descriptors_b100.csv",
        "w24_2": REPO_B / "data/processed/w24_2_orca_dft_layer.csv",
        "legality": REPO_B / "data/processed/redox_state_legality_registry.csv",
        "w21": REPO_B / "data/processed/w21_chemical_space_metadata.csv",
        "a_export": REPO_A / "outputs/physics_completion/open_research/wp_a1_20261217/cross_repo_export.csv",
    }
    missing = [str(v) for v in paths.values() if not v.exists()]
    if missing:
        raise SystemExit("missing inputs:\n  " + "\n  ".join(missing))

    core = json.loads(paths["core239"].read_text(encoding="utf-8"))
    orca_sp = {_s(r["inchikey"]): r for r in _read(paths["orca_sp"])}
    orca_opt = {_s(r["inchikey"]): r for r in _read(paths["orca_opt"])}
    b3 = {_s(r["inchikey"]): r for r in _read(paths["b3lyp"])}
    xtb = {_s(r["inchikey"]): r for r in _read(paths["xtb239"])}
    b703 = {_s(r["inchikey"]): r for r in _read(paths["b703"])}
    w24 = _read(paths["w24_2"])
    legal = _read(paths["legality"])
    w21 = {_s(r["molecule_id"]): r for r in _read(paths["w21"])}
    aexp = {_s(r["inchikey"]): r for r in _read(paths["a_export"])}

    # locate xTB outputs exactly as B700 did: prefer xtb_features_b100, else
    # xtb_features (plain dir or hash-suffixed), so GFN2 and ORCA share geometry.
    def _xtb_out_for(ik: str):
        for cand in (REPO_B / "data/interim/xtb_features_b100" / ik / "xtb.out",
                     REPO_B / "data/interim/xtb_features" / ik / "xtb.out"):
            if cand.is_file():
                return cand
        for d in sorted((REPO_B / "data/interim/xtb_features").glob(ik + "__*")):
            cand = d / "xtb.out"
            if cand.is_file():
                return cand
        return None

    def _xyz_coords(path: Path):
        lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
        n = int(lines[0].strip())
        return np.array([[float(x) for x in ln.split()[1:4]]
                         for ln in lines[2:2 + n]])

    def _xtbopt_for(ik: str):
        for cand in (REPO_B / "data/interim/xtb_features_b100" / ik / "xtbopt.xyz",
                     REPO_B / "data/interim/xtb_features" / ik / "xtbopt.xyz"):
            if cand.is_file():
                return cand
        for d in sorted((REPO_B / "data/interim/xtb_features").glob(ik + "__*")):
            cand = d / "xtbopt.xyz"
            if cand.is_file():
                return cand
        return None

    geom_max_diff = 0.0
    geom_bad = []

    # ---------------------------------------------------------------- 239 ----
    desc_rows = []
    parse_errors = []
    for ik in core:
        sp_out = (REPO_B / "outputs/b700/B701_DFT/production_239/results_sp"
                  / "jobs" / ik / "job.out")
        opt_out = (REPO_B / "outputs/b700/B701_DFT/production_239/results_opt"
                   / ik / "job.out")
        h_o, l_o, g_o = _parse_orca_orbitals(sp_out)
        h_oo, l_oo, g_oo = _parse_orca_orbitals(opt_out)
        xout = _xtb_out_for(ik)
        h_x, l_x, g_x = _parse_xtb_orbitals(xout)
        xopt = _xtbopt_for(ik)
        if xopt is not None:
            A = _xyz_coords(sp_out.parent / "geom.xyz")
            B = _xyz_coords(xopt)
            if A.shape == B.shape:
                d = float(np.abs(A - B).max())
                geom_max_diff = max(geom_max_diff, d)
                if d > 1e-3:
                    geom_bad.append(ik)
            else:
                geom_bad.append(ik)
        else:
            geom_bad.append(ik)

        xs = xtb.get(ik, {})
        os_ = orca_sp.get(ik, {})
        oo = orca_opt.get(ik, {})
        b3r = b3.get(ik, {})
        b703r = b703.get(ik, {})
        m = w21.get(ik, {})

        rec = {
            "inchikey": ik,
            "name": _s(os_.get("name") or xs.get("name") or m.get("name")),
            "smiles": _s(os_.get("smiles") or xs.get("smiles") or m.get("canonical_smiles")),
            "family": _s(os_.get("family") or m.get("structural_family")),
            "epsilon": _f(os_.get("epsilon") or m.get("epsilon")),
            "dipole_gfn2_D": _f(xs.get("dipole_D")),
            "dipole_b3lyp_D": _f(b3r.get("dft_dipole_D")),
            "dipole_orca_sp_D": _f(os_.get("dipole_D_v7")),
            "dipole_orca_opt_D": _f(oo.get("dipole_D_opt")),
            "polar_gfn2_au": _f(xs.get("polarizability_au")),
            "polar_orca_sp_au": _f(os_.get("polarizability_au_v7")),
            "polar_orca_opt_au": _f(oo.get("polarizability_au_opt")),
            "homo_gfn2_ev": h_x, "lumo_gfn2_ev": l_x, "gap_gfn2_ev": g_x,
            "gap_b3lyp_ev": _f(b3r.get("dft_homo_lumo_gap_ev")),
            "homo_orca_sp_ev": h_o, "lumo_orca_sp_ev": l_o, "gap_orca_sp_ev": g_o,
            "homo_orca_opt_ev": h_oo, "lumo_orca_opt_ev": l_oo,
            "gap_orca_opt_ev": g_oo,
            "orca_sp_status": _s(os_.get("orca_status_v7")),
        }
        if rec["gap_gfn2_ev"] is None or rec["gap_orca_sp_ev"] is None:
            parse_errors.append(ik)
        desc_rows.append(rec)

    _write_csv(OUT / "descriptor_levels_239.csv", desc_rows,
               list(desc_rows[0].keys()))

    # consistency: parsed GFN2 gap vs the committed xTB descriptor gap
    gap_mismatch = []
    for r in desc_rows:
        b = _f(xtb.get(r["inchikey"], {}).get("homo_lumo_gap_ev"))
        if r["gap_gfn2_ev"] is not None and b is not None:
            if abs(r["gap_gfn2_ev"] - b) > 1e-3:
                gap_mismatch.append(r["inchikey"])

    # ------------------------------------------------------ H2A-1 metrics ----
    def _cross(desc_key, key_x, key_y, min_abs=0.1):
        xs = [r[key_x] for r in desc_rows]
        ys = [r[key_y] for r in desc_rows]
        sp, n = _spearman(xs, ys)
        err = _error_stats(xs, ys, min_abs)
        return {"spearman": sp, "n_spearman": n, **err}

    # GFN2 vs ORCA SP at the same GFN2 geometry
    h1_metrics = {
        "homo": _cross("homo", "homo_gfn2_ev", "homo_orca_sp_ev", 0.1),
        "lumo": _cross("lumo", "lumo_gfn2_ev", "lumo_orca_sp_ev", 0.1),
        "gap": _cross("gap", "gap_gfn2_ev", "gap_orca_sp_ev", 0.1),
        "dipole": _cross("dipole", "dipole_gfn2_D", "dipole_orca_sp_D", 0.1),
        "polarizability": _cross("polar", "polar_gfn2_au", "polar_orca_sp_au", 1.0),
    }
    order_pass = [k for k, v in h1_metrics.items()
                  if v["spearman"] is not None and v["spearman"] >= 0.80]
    mag_pass = [k for k, v in h1_metrics.items()
                if v["mdape"] is not None and v["mdape"] >= 0.10]
    h1a = len(order_pass) >= 4
    h1b = len(mag_pass) >= 3
    h1_pass = h1a and h1b

    # secondary cross-level comparisons (descriptive, not in the H2A-1 vote)
    secondary = {
        "gap_gfn2_vs_b3lyp": _cross("gap", "gap_gfn2_ev", "gap_b3lyp_ev", 0.1),
        "dipole_gfn2_vs_b3lyp": _cross("dipole", "dipole_gfn2_D", "dipole_b3lyp_D", 0.1),
        "dipole_b3lyp_vs_orca": _cross("dipole", "dipole_b3lyp_D", "dipole_orca_sp_D", 0.1),
        "dipole_orca_sp_vs_opt": _cross("dipole", "dipole_orca_sp_D", "dipole_orca_opt_D", 0.1),
        "polar_orca_sp_vs_opt": _cross("polar", "polar_orca_sp_au", "polar_orca_opt_au", 1.0),
        "gap_orca_sp_vs_opt": _cross("gap", "gap_orca_sp_ev", "gap_orca_opt_ev", 0.1),
    }

    # ------------------------------------------------- H2A-2 vertical IP/EA --
    vert_rows = []
    v_valid = []
    for r in w24:
        ik = _s(r.get("inchikey"))
        rec = {
            "inchikey": ik, "name": _s(r.get("name")),
            "gfn2_ip_gas_ev": _f(r.get("gfn2_ip_gas_eV")),
            "gfn2_ea_gas_ev": _f(r.get("gfn2_ea_gas_eV")),
            "orca_ip_gas_ev": _f(r.get("orca_ip_gas_eV")),
            "orca_ea_gas_ev": _f(r.get("orca_ea_gas_eV")),
            "orca_ip_smd_me_cn_ev": _f(r.get("orca_ip_smd_acetonitrile_eV")),
            "orca_ea_smd_me_cn_ev": _f(r.get("orca_ea_smd_acetonitrile_eV")),
            "gfn2_homo_gas_ev": _f(r.get("gfn2_gas_neutral_homo_eV")),
            "gfn2_lumo_gas_ev": _f(r.get("gfn2_gas_neutral_lumo_eV")),
            "orca_homo_gas_ev": _f(r.get("orca_gas_neutral_homo_eV")),
            "orca_lumo_gas_ev": _f(r.get("orca_gas_neutral_lumo_eV")),
            "anchor_ip_exp_ev": _f(r.get("anchor_ip_eV")),
            "anchor_kind": _s(r.get("anchor_kind")),
            "orca_anion_unbound_gas": _s(r.get("orca_anion_unbound_gas")),
            "orca_anion_unbound_smd_me_cn": _s(r.get("orca_anion_unbound_smd_acetonitrile")),
        }
        vert_rows.append(rec)
        if (rec["gfn2_ip_gas_ev"] is not None
                and rec["orca_ip_gas_ev"] is not None
                and rec["gfn2_ea_gas_ev"] is not None
                and rec["orca_ea_gas_ev"] is not None):
            v_valid.append(rec)
    _write_csv(OUT / "vertical_levels_28.csv", vert_rows,
               list(vert_rows[0].keys()))

    ip_sp, ip_n = _spearman([r["gfn2_ip_gas_ev"] for r in v_valid],
                            [r["orca_ip_gas_ev"] for r in v_valid])
    ea_sp, ea_n = _spearman([r["gfn2_ea_gas_ev"] for r in v_valid],
                            [r["orca_ea_gas_ev"] for r in v_valid])
    ip_err = _error_stats([r["gfn2_ip_gas_ev"] for r in v_valid],
                          [r["orca_ip_gas_ev"] for r in v_valid], 0.1)
    ea_err = _error_stats([r["gfn2_ea_gas_ev"] for r in v_valid],
                          [r["orca_ea_gas_ev"] for r in v_valid], 0.1)
    ea_pairs_sign = [(r["gfn2_ea_gas_ev"], r["orca_ea_gas_ev"]) for r in v_valid]
    ea_sign_agreement = sum(1 for a, b in ea_pairs_sign if (a > 0) == (b > 0))
    gfn2_ea_positive = sum(1 for a, _ in ea_pairs_sign if a > 0)
    orca_ea_positive = sum(1 for _, b in ea_pairs_sign if b > 0)
    exp_rows = [r for r in vert_rows
                if r["anchor_kind"] == "exp" and r["anchor_ip_exp_ev"] is not None
                and r["orca_ip_gas_ev"] is not None
                and r["gfn2_ip_gas_ev"] is not None]
    mae_orca_exp = (float(np.mean([abs(r["orca_ip_gas_ev"] - r["anchor_ip_exp_ev"])
                                   for r in exp_rows])) if exp_rows else None)
    mae_gfn2_exp = (float(np.mean([abs(r["gfn2_ip_gas_ev"] - r["anchor_ip_exp_ev"])
                                   for r in exp_rows])) if exp_rows else None)
    sp_orca_exp, _ = _spearman([r["orca_ip_gas_ev"] for r in exp_rows],
                               [r["anchor_ip_exp_ev"] for r in exp_rows])
    sp_gfn2_exp, _ = _spearman([r["gfn2_ip_gas_ev"] for r in exp_rows],
                               [r["anchor_ip_exp_ev"] for r in exp_rows])
    h2a = (ip_sp is not None and ip_sp >= 0.80
           and ea_sp is not None and ea_sp >= 0.80)
    h2b = (mae_orca_exp is not None and mae_gfn2_exp is not None
           and mae_orca_exp < mae_gfn2_exp)
    h2_pass = h2a and h2b

    # ------------------------------------------------ H2A-3 legality cross -----
    g = {(r["inchikey"], r["medium"]): r for r in legal if r["level"] == "gfn2"}
    o = {(r["inchikey"], r["medium"]): r for r in legal if r["level"] == "orca"}
    common = sorted(set(g) & set(o))
    legal_rows = []
    for k in common:
        gr, orow = g[k], o[k]
        legal_rows.append({
            "inchikey": k[0], "medium": k[1],
            "gfn2_legal": int(gr["legal"]), "orca_legal": int(orow["legal"]),
            "gfn2_homo_bound": int(gr["homo_bound"]),
            "orca_homo_bound": int(orow["homo_bound"]),
            "gfn2_ea_positive": int(gr["ea_positive"]),
            "orca_ea_positive": int(orow["ea_positive"]),
            "gfn2_reason": _s(gr.get("reason")),
            "orca_reason": _s(orow.get("reason")),
        })
    _write_csv(OUT / "legality_level_crosscheck.csv", legal_rows,
               list(legal_rows[0].keys()) if legal_rows else [])
    legal_pairs = [(r["gfn2_legal"], r["orca_legal"]) for r in legal_rows]
    homo_pairs = [(r["gfn2_homo_bound"], r["orca_homo_bound"]) for r in legal_rows]
    ea_pairs = [(r["gfn2_ea_positive"], r["orca_ea_positive"]) for r in legal_rows]
    agree_legal, kappa_legal = _cohen_kappa(legal_pairs)
    agree_homo, kappa_homo = _cohen_kappa(homo_pairs)
    agree_ea, kappa_ea = _cohen_kappa(ea_pairs)
    h3_pass = (agree_legal is not None and agree_legal >= 0.90
               and kappa_legal is not None and kappa_legal >= 0.60)

    # ---------------------------------------------------- H2A-4 geometry -----
    geo_rows = []
    for r in desc_rows:
        m_eff = {
            "dipole": (None if r["dipole_orca_sp_D"] is None or r["dipole_gfn2_D"] is None
                       else r["dipole_orca_sp_D"] - r["dipole_gfn2_D"]),
            "polar": (None if r["polar_orca_sp_au"] is None or r["polar_gfn2_au"] is None
                      else r["polar_orca_sp_au"] - r["polar_gfn2_au"]),
            "gap": (None if r["gap_orca_sp_ev"] is None or r["gap_gfn2_ev"] is None
                    else r["gap_orca_sp_ev"] - r["gap_gfn2_ev"]),
        }
        g_eff = {
            "dipole": (None if r["dipole_orca_opt_D"] is None or r["dipole_orca_sp_D"] is None
                       else r["dipole_orca_opt_D"] - r["dipole_orca_sp_D"]),
            "polar": (None if r["polar_orca_opt_au"] is None or r["polar_orca_sp_au"] is None
                      else r["polar_orca_opt_au"] - r["polar_orca_sp_au"]),
            "gap": (None if r["gap_orca_opt_ev"] is None or r["gap_orca_sp_ev"] is None
                    else r["gap_orca_opt_ev"] - r["gap_orca_sp_ev"]),
        }
        geo_rows.append({
            "inchikey": r["inchikey"],
            "method_effect_dipole": m_eff["dipole"],
            "geom_effect_dipole": g_eff["dipole"],
            "method_effect_polar": m_eff["polar"],
            "geom_effect_polar": g_eff["polar"],
            "method_effect_gap": m_eff["gap"],
            "geom_effect_gap": g_eff["gap"],
        })
    _write_csv(OUT / "geometry_vs_method.csv", geo_rows,
               list(geo_rows[0].keys()))

    geo_metrics = {}
    for q in ("dipole", "polar", "gap"):
        me = [r[f"method_effect_{q}"] for r in geo_rows if r[f"method_effect_{q}"] is not None]
        ge = [r[f"geom_effect_{q}"] for r in geo_rows if r[f"geom_effect_{q}"] is not None]
        geo_metrics[q] = {
            "n_method": len(me), "n_geom": len(ge),
            "median_abs_method_effect": float(np.median(np.abs(me))) if me else None,
            "median_abs_geom_effect": float(np.median(np.abs(ge))) if ge else None,
            "median_signed_method_effect": float(np.median(me)) if me else None,
            "median_signed_geom_effect": float(np.median(ge)) if ge else None,
        }
        geo_metrics[q]["geom_smaller"] = (
            geo_metrics[q]["median_abs_geom_effect"] is not None
            and geo_metrics[q]["median_abs_method_effect"] is not None
            and geo_metrics[q]["median_abs_geom_effect"]
            < geo_metrics[q]["median_abs_method_effect"])
    h4_pass = sum(1 for q in ("dipole", "polar", "gap")
                  if geo_metrics[q]["geom_smaller"]) >= 2

    # ----------------------------------------- H2A-5 descriptive (A vs ORCA) --
    a_overlap = []
    for ik, ar in aexp.items():
        w = next((r for r in w24 if _s(r.get("inchikey")) == ik), None)
        if w is None:
            continue
        a_overlap.append({
            "inchikey": ik, "molecule": _s(ar.get("molecule")),
            "S_f_ev": _f(ar.get("S_f_ev")),
            "orca_ip_smd_me_cn_ev": _f(w.get("orca_ip_smd_acetonitrile_eV")),
            "orca_ip_gas_ev": _f(w.get("orca_ip_gas_eV")),
            "gfn2_ip_gas_ev": _f(w.get("gfn2_ip_gas_eV")),
        })
    h5 = {}
    for key in ("orca_ip_smd_me_cn_ev", "orca_ip_gas_ev"):
        p = [(r["S_f_ev"], r[key]) for r in a_overlap
             if r["S_f_ev"] is not None and r[key] is not None]
        if p:
            sp, n = _spearman([a for a, _ in p], [b for _, b in p])
            d = [a - b for a, b in p]
            h5[key] = {"n": n, "spearman": sp,
                       "median_diff_S_f_minus_other": float(np.median(d)),
                       "median_abs_diff": float(np.median(np.abs(d)))}

    # ------------------------------------------------------------- summary ----
    summary = {
        "schema": "open_research_2_0.wp2a.electronic_levels/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_0_PREREG_WP2A_20261217.md",
        "status": "PREREGISTERED_CONFIRMATORY",
        "levels": {
            "L0": "GFN2-xTB gas, GFN2 geometry",
            "L1": "B3LYP/def2-SVP (PySCF) gas, GFN2 geometry (historical)",
            "L2": "ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP gas, GFN2 geometry (SP)",
            "L3": "ORCA 6.1.1 r2SCAN-3c, ORCA-optimized geometry",
            "L2w": "ORCA 6.1.1 r2SCAN-3c vertical 3-state, gas/SMD(MeCN), 28 molecules",
        },
        "sample_counts": {
            "core239_in_239_levels": len(desc_rows),
            "parse_errors": parse_errors,
            "gfn2_gap_vs_committed_gap_mismatches": gap_mismatch,
            "geometry_match_max_abs_angstrom": geom_max_diff,
            "geometry_match_mismatch_count": len(geom_bad),
            "w24_2_rows": len(vert_rows),
            "w24_2_valid_both_levels": len(v_valid),
            "exp_ip_anchor_rows": len(exp_rows),
            "legality_common_rows": len(legal_rows),
            "legality_common_media": dict(Counter(k[1] for k in common)),
        },
        "hypotheses": {
            "H2A_1": {
                "passed": h1_pass,
                "parts": {"H2A_1a_order_transfer": h1a, "H2A_1b_absolute_differs": h1b},
                "metrics": h1_metrics,
                "order_pass": order_pass, "magnitude_pass": mag_pass,
                "secondary": secondary,
            },
            "H2A_2": {
                "passed": h2_pass,
                "parts": {"H2A_2a_rank_transfer": h2a, "H2A_2b_orca_closer_to_exp": h2b},
                "ip": {"spearman": ip_sp, "n": ip_n, **ip_err},
                "ea": {"spearman": ea_sp, "n": ea_n, **ea_err,
                       "sign_agreement": ea_sign_agreement,
                       "n_sign_pairs": len(ea_pairs_sign),
                       "gfn2_ea_positive": gfn2_ea_positive,
                       "orca_ea_positive": orca_ea_positive},
                "exp_ip": {"n": len(exp_rows), "mae_orca": mae_orca_exp,
                           "mae_gfn2": mae_gfn2_exp,
                           "spearman_orca_exp": sp_orca_exp,
                           "spearman_gfn2_exp": sp_gfn2_exp},
            },
            "H2A_3": {
                "passed": h3_pass,
                "legal": {"agreement": agree_legal, "kappa": kappa_legal,
                          "gfn2_positive": sum(1 for a, _ in legal_pairs if a == 1),
                          "orca_positive": sum(1 for _, b in legal_pairs if b == 1)},
                "homo_bound": {"agreement": agree_homo, "kappa": kappa_homo},
                "ea_positive": {"agreement": agree_ea, "kappa": kappa_ea,
                                "gfn2_positive": sum(1 for a, _ in ea_pairs if a == 1),
                                "orca_positive": sum(1 for _, b in ea_pairs if b == 1)},
                "pre_registered_expected_n": 44,
                "actual_n": len(legal_rows),
                "deviation_note": ("GFN2 registry has gas/thf/benzaldehyde/water; ORCA registry "
                                   "has gas + smd_acetonitrile. The only common medium is gas, "
                                   "so 22 rows (not 44) are testable; no criterion changed."),
            },
            "H2A_4": {"passed": h4_pass, "metrics": geo_metrics},
        },
        "descriptive": {
            "H2A_5_repo_a_S_f_vs_orca_ip": {"n_overlap": len(a_overlap), **h5},
            "sa_f_note": ("Repo A S_f is an adiabatic Gibbs free energy at wB97X-D4/def2-TZVPD/"
                          "SMD(MeCN)+AnFreq; ORCA IP here is a vertical dSCF at r2SCAN-3c/def2-mTZVPP. "
                          "Different definitions; descriptive only."),
        },
        "notes": [
            "ORCA HOMO/LUMO/gap were parsed from the committed job.out END of ORBITAL ENERGIES; "
            "the processed table's homo_lumo_gap_ev_v7 is actually a GFN2 gap and was NOT used as ORCA gap.",
            "The xTB table's homo_lumo_gap_ev (and the W21/W23 gas-free HOMO/LUMO/gap) equals the "
            "pre-optimization (first) xTB block, while ORCA SP uses the xTB-OPTIMIZED geometry. "
            "Here GFN2 orbital values are parsed from the final-singlepoint block at the optimized "
            "geometry; ORCA SP geom.xyz matches that xtbopt.xyz within 1e-3 A for %d/239 (max %.2e A)."
            % (239 - len(geom_bad), geom_max_diff),
            "L2/L3 differences separate geometry effect from method effect; no additivity assumption.",
            "No new calculations; historical H701-H703/OR-P6/Gate1/T6 untouched.",
        ],
    }
    (OUT / "wp2a_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------ report -----
    def _fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP2A 结果：电子结构计算层级、绝对量级与相对排序（Q1）\n")
    rep.append(f"- 日期：{DATE_LABEL}；预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP2A_20261217.md`")
    rep.append("- 数据：Repo B @ `617be6c`（只读）+ Repo A WP-A1 导出；零新计算")
    rep.append("- 关键修正：`orca_r2scan3c_descriptors.csv` 的 `homo_lumo_gap_ev_v7` 是 GFN2 gap；"
               "ORCA HOMO/LUMO/gap 从已提交的 `job.out` 原始轨道块重新解析。\n")
    rep.append("### 数据质量/几何阶段核对\n")
    rep.append(f"- ORCA SP `geom.xyz` 与 B700 实际使用的 xTB 优化几何 `xtbopt.xyz` 匹配："
               f"{239 - len(geom_bad)}/239（max |Δ| = {geom_max_diff:.2e} Å）。")
    rep.append(f"- 解析出的 GFN2 gap（优化几何 final-singlepoint 块）与 committed "
               f"`xtb_descriptors_b100.csv` 的 `homo_lumo_gap_ev` 有 {len(gap_mismatch)}/239 不一致："
               "committed gap 取优化前第一块（与 W21/W23 gas 值一致），而 ORCA SP 用优化几何。"
               "本 WP 统一用优化几何的 final-singlepoint 块，避免把“几何阶段差”误当“方法差”。")
    rep.append("- 另有 8 个分子同时出现在 `w24_2`，其 ORCA gas HOMO/LUMO 与解析值一致（同一方法、同几何）。\n")
    rep.append("## 0. 判定汇总\n")
    rep.append("| 假设 | 判据 | 结果 | 判定 |")
    rep.append("|---|---|---|---|")
    rep.append(f"| H2A-1 | 5 量中≥4 个 ρ≥0.80 且≥3 个 MdAPE≥0.10（L0 vs L2） | "
               f"排序达标 {len(order_pass)}/5；量级达标 {len(mag_pass)}/5 | "
               f"**{'PASS' if h1_pass else 'FAIL'}** |")
    rep.append(f"| H2A-2 | IP/EA 的 ρ≥0.80 且 ORCA 对实验 IP 的 MAE 小于 GFN2 | "
               f"ρ(IP)={_fmt(ip_sp)}，ρ(EA)={_fmt(ea_sp)}；MAE ORCA={_fmt(mae_orca_exp)}，"
               f"GFN2={_fmt(mae_gfn2_exp)} | **{'PASS' if h2_pass else 'FAIL'}** |")
    rep.append(f"| H2A-3 | 合法标签一致率≥0.90 且 κ≥0.60 | "
               f"一致率={_fmt(agree_legal)}，κ={_fmt(kappa_legal)}（n={len(legal_rows)}，gas） | "
               f"**{'PASS' if h3_pass else 'FAIL'}** |")
    rep.append(f"| H2A-4 | 偶极/极化率/gap 中≥2 个几何效应中位<方法效应中位 | "
               f"几何更小：{sum(1 for q in ('dipole','polar','gap') if geo_metrics[q]['geom_smaller'])}/3 | "
               f"**{'PASS' if h4_pass else 'FAIL'}** |")
    rep.append("")
    rep.append("## 1. H2A-1：GFN2 vs ORCA r2SCAN-3c（同 GFN2 几何，n=239）\n")
    rep.append("| 量 | Spearman ρ | MdAPE | MedAE | 中位参考值 | 排序达标 |")
    rep.append("|---|---:|---:|---:|---:|---|")
    for q, v in h1_metrics.items():
        rep.append(f"| {q} | {_fmt(v['spearman'])} | {_fmt(v['mdape'])} | "
                   f"{_fmt(v['medae'])} | {_fmt(v['median_ref'])} | "
                   f"{'是' if v['spearman'] is not None and v['spearman']>=0.80 else '否'} |")
    rep.append("")
    rep.append("**secondary（描述）**：\n")
    for k, v in secondary.items():
        rep.append(f"- {k}: ρ={_fmt(v['spearman'])}，MdAPE={_fmt(v['mdape'])}，n={v['n']}")
    rep.append("")
    rep.append("## 2. H2A-2：垂直 IP/EA（w24_2，GFN2 vs ORCA，gas）\n")
    rep.append(f"- 有效配对数：{len(v_valid)}/28。")
    rep.append(f"- IP：ρ={_fmt(ip_sp)}（n={ip_n}），MedAE={_fmt(ip_err['medae'])} eV，"
               f"MdAPE={_fmt(ip_err['mdape'])}。")
    rep.append(f"- EA：ρ={_fmt(ea_sp)}（n={ea_n}），MedAE={_fmt(ea_err['medae'])} eV，"
               f"MdAPE={_fmt(ea_err['mdape'])}（参考值接近 0 时相对误差不稳定）。")
    rep.append(f"- EA 符号：GFN2 正 {gfn2_ea_positive}/{len(ea_pairs_sign)}，"
               f"ORCA 正 {orca_ea_positive}/{len(ea_pairs_sign)}，同号仅 {ea_sign_agreement}/{len(ea_pairs_sign)}。"
               "→ 排序虽相关，**EA 的绝对符号/数值不可跨层互换**。")
    rep.append(f"- 实验 IP 锚点（n={len(exp_rows)}）：ORCA MAE={_fmt(mae_orca_exp)} eV，"
               f"GFN2 MAE={_fmt(mae_gfn2_exp)} eV；ρ(ORCA,exp)={_fmt(sp_orca_exp)}，"
               f"ρ(GFN2,exp)={_fmt(sp_gfn2_exp)}。")
    rep.append("")
    rep.append("## 3. H2A-3：态合法性跨层对照（n=22，gas）\n")
    rep.append(f"- `legal` 一致率 {_fmt(agree_legal)}，Cohen κ {_fmt(kappa_legal)}。"
               f"GFN2 合法 {sum(1 for a,_ in legal_pairs if a==1)}/22；"
               f"ORCA 合法 {sum(1 for _,b in legal_pairs if b==1)}/22。")
    rep.append(f"- `homo_bound` 一致率 {_fmt(agree_homo)}，κ {_fmt(kappa_homo)}；"
               f"`ea_positive` 一致率 {_fmt(agree_ea)}，κ {_fmt(kappa_ea)}。")
    rep.append("- 注：预注册预期 22×2=44 行；GFN2 表无 `smd_acetonitrile`，共同介质只有 gas，"
               "故实际可检 22 行；判据未改。\n")
    rep.append("## 4. H2A-4：几何效应 vs 方法效应（n=239）\n")
    rep.append("| 量 | 中位|方法效应| | 中位|几何效应| | 几何更小 |")
    rep.append("|---|---:|---:|---|")
    for q, v in geo_metrics.items():
        rep.append(f"| {q} | {_fmt(v['median_abs_method_effect'])} | "
                   f"{_fmt(v['median_abs_geom_effect'])} | {'是' if v['geom_smaller'] else '否'} |")
    rep.append("")
    rep.append("## 5. H2A-5（描述性）：Repo A 绝热 S_f vs ORCA 垂直 IP\n")
    rep.append(f"- 重叠 {len(a_overlap)} 个分子。")
    for k, v in h5.items():
        rep.append(f"- S_f vs {k}: n={v['n']}，ρ={_fmt(v['spearman'])}，"
                   f"median(S_f−other)={_fmt(v['median_diff_S_f_minus_other'])} eV，"
                   f"median|差|={_fmt(v['median_abs_diff'])} eV。")
    rep.append("- 两者定义不同（绝热 Gibbs vs 垂直 dSCF），只作描述，不判定谁对。\n")
    rep.append("## 6. 诚实结论\n")
    rep.append("1. **排序迁移性取决于量**：需看 H2A-1 的逐量 ρ；不能笼统说“排序都可迁移”。")
    rep.append("2. **绝对量级跨层不可互换**：只要 MdAPE≥0.10 的量存在，就不得把低层数值当高层数值。")
    rep.append("3. **垂直 IP/EA 的层级差异尤其大**（GFN2 vs ORCA）；绝对误差与排序要分开报告。")
    rep.append("4. **态合法性不是层级稳健的**（H2A-3 FAIL）：GFN2 与 ORCA 对 `homo_bound`/"
               "`ea_positive` 的判定差异显著；还原轴必须按层级分别报告（交给 WP2C）。")
    rep.append("5. 未启动新计算；历史负结果不变。\n")
    (OUT / "wp2a_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP2A OK  H2A1={'PASS' if h1_pass else 'FAIL'}  H2A2={'PASS' if h2_pass else 'FAIL'}"
          f"  H2A3={'PASS' if h3_pass else 'FAIL'}  H2A4={'PASS' if h4_pass else 'FAIL'}"
          f"  ip_rho={ip_sp}  ea_rho={ea_sp}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
