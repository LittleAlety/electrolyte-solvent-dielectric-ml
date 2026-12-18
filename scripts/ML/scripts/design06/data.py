#!/usr/bin/env python
"""DESIGN-06 data assembly and frozen input-level feature builders.

All data are public literature-derived repository tables.  No synthetic data replace
empirical measurements.  Measured mixture density/phi is NOT passed to zero-point models;
models use pure-endpoint molar volumes and ideal additive-volume phi.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design06"
DATA = OUT / "data"; DATA.mkdir(parents=True, exist_ok=True)
R05 = ROOT / "outputs/design05"
R04 = ROOT / "outputs/design04"
HG = ROOT / "data/design04/repoA_handoff"

# SMARTS based chemical families (electrolyte-relevant aprotic families explicitly flagged)
FAMILY_SMARTS = {
    "carbonate": "[CX3](=O)([OX2])[OX2]",
    "ether": "[OD2]([#6])[#6]",
    "nitrile": "[NX1]#[CX2]",
    "sulfone": "[SX4](=O)(=O)",
    "alcohol": "[OX2H]",
    "ketone": "[CX3](=O)[#6]",
    "ester": "[CX3](=O)[OX2][#6]",
    "amide": "[CX3](=O)[NX3]",
    "nitro": "[N+](=O)[O-]",
}
APROTIC_FAMILIES = ["carbonate", "ether", "nitrile", "sulfone"]
STRUCT_COLS = ["MW_mean", "MW_diff", "TPSA_mean", "TPSA_diff", "HBD_mean", "HBD_diff",
               "HBA_mean", "HBA_diff", "RotB_mean", "RotB_diff", "Rings_mean", "Rings_diff",
               "AroRings_mean", "AroRings_diff", "Fsp3_mean", "Fsp3_diff", "LogP_mean",
               "LogP_diff", "Heavy_mean", "Heavy_diff"]
COMPUTED_COLS = ["q_absmax_mean", "q_absmax_diff", "q_rms_mean", "q_rms_diff",
                 "q_possum_mean", "q_possum_diff", "q_negsum_mean", "q_negsum_diff",
                 "gfn2_dipole_D_mean", "gfn2_dipole_D_diff", "gfn2_polarizability_au_mean",
                 "gfn2_polarizability_au_diff", "gfn2_homo_ev_mean", "gfn2_homo_ev_diff",
                 "gfn2_lumo_ev_mean", "gfn2_lumo_ev_diff", "gfn2_gap_ev_mean", "gfn2_gap_ev_diff",
                 "orca_sp_dipole_D_mean", "orca_sp_dipole_D_diff", "orca_sp_polarizability_au_mean",
                 "orca_sp_polarizability_au_diff", "orca_sp_gap_ev_mean", "orca_sp_gap_ev_diff",
                 "gfn2_D_orb_gas_ev_mean", "gfn2_D_orb_gas_ev_diff", "gfn2_D_IP_gas_ev_mean",
                 "gfn2_D_IP_gas_ev_diff", "gfn2_environment_amp_free_ev_mean",
                 "gfn2_environment_amp_free_ev_diff", "hb_complement", "hb_sum", "hba_sum",
                 "dipole_product", "polarizability_product", "size_ratio", "logp_diff",
                 "charge_polarity_diff", "has_dipole", "has_polarizability", "has_li"]


def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def input_hash(*parts):
    s = "|".join(str(x) for x in parts)
    return hashlib.sha256(s.encode()).hexdigest()[:16]


def smiles_map():
    smi = {}
    for path, a, b in [(ROOT / "outputs/design04/common/dev_mixture.csv", "ik_a", "smiles_a"),
                       (ROOT / "outputs/design04/common/test_mixture.csv", "ik1", "smiles_a")]:
        if not path.exists():
            continue
        d = pd.read_csv(path, usecols=lambda c: c in (a, b, "ik_b", "smiles_b", "ik2", "ik1"))
        ca = a if a in d.columns else None
        cb = "ik_b" if "ik_b" in d.columns else ("ik2" if "ik2" in d.columns else None)
        sa = "smiles_a" if "smiles_a" in d.columns else None
        sb = "smiles_b" if "smiles_b" in d.columns else None
        if ca and sa:
            for k, s in zip(d[ca], d[sa]):
                if isinstance(s, str): smi.setdefault(str(k), s)
        if cb and sb:
            for k, s in zip(d[cb], d[sb]):
                if isinstance(s, str): smi.setdefault(str(k), s)
    u = ROOT / "data/design04/repoA_handoff/cross_repo_identity_union.csv"
    if u.exists():
        d = pd.read_csv(u)
        for k, s in zip(d["inchikey"], d["canonical_smiles"]):
            if isinstance(s, str): smi.setdefault(str(k), s)
    return smi


def family_of_smiles(smi):
    out = set()
    if not isinstance(smi, str) or not smi:
        return out
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return out
    for name, patt in FAMILY_SMARTS.items():
        try:
            if m.HasSubstructMatch(Chem.MolFromSmarts(patt)):
                out.add(name)
        except Exception:
            pass
    # avoid double-counting ester/amide as ketone/ether
    if "ester" in out:
        out.discard("ketone"); out.discard("ether")
    if "carbonate" in out:
        out.discard("ester"); out.discard("ether"); out.discard("ketone")
    if "amide" in out:
        out.discard("ketone")
    if not out:
        out.add("hydrocarbon_other")
    return out


def load_curves():
    dev = pd.read_csv(R04 / "common/dev_mixture.csv")
    test = pd.read_csv(R04 / "common/test_mixture.csv")
    ext = pd.read_csv(R05 / "wp0504/external_curves.csv")
    rows = []
    for name, d, xcol, Tcol, ecol in [("dev", dev, "x_a", "T", "epsilon_meas"),
                                      ("test", test, "x_a", "T", "epsilon_meas"),
                                      ("external", ext, "x_mole", "T_K", "eps")]:
        d = d.copy()
        if name != "external":
            ik1, ik2 = "ik_a", "ik_b"
            Va, Vb = "V_m_a_cm3_mol", "V_m_b_cm3_mol"
            smi_a, smi_b = "smiles_a", "smiles_b"
            phi = "phi_a"
        else:
            ik1, ik2 = "ik_a", "ik_b"
            # external_curves has no ik columns; derive from pair_key
            d["ik_a"] = d.pair_key.str.split("|").str[0]
            d["ik_b"] = d.pair_key.str.split("|").str[1]
            Va, Vb = "V_m_a", "V_m_b"
            smi_a = smi_b = None
            phi = None
        rows.append(pd.DataFrame({
            "split_origin": name, "doi": d.doi.astype(str), "pair_key": d.pair_key.astype(str),
            "T": pd.to_numeric(d[Tcol], errors="coerce"),
            "ik_a": d[ik1].astype(str), "ik_b": d[ik2].astype(str),
            "x": pd.to_numeric(d[xcol], errors="coerce"),
            "eps_meas": pd.to_numeric(d[ecol], errors="coerce"),
            "eps_a": pd.to_numeric(d.eps_a, errors="coerce"),
            "eps_b": pd.to_numeric(d.eps_b, errors="coerce"),
            "V_a": pd.to_numeric(d[Va], errors="coerce"),
            "V_b": pd.to_numeric(d[Vb], errors="coerce"),
            "phi_meas": pd.to_numeric(d[phi], errors="coerce") if phi else np.nan,
            "stratum": d.stratum.astype(str) if "stratum" in d.columns else "",
        }))
    pts = pd.concat(rows, ignore_index=True)
    # drop invalid; deduplicate exact (curve,x) replicates by mean; record duplicates
    pts = pts[np.isfinite(pts.x) & np.isfinite(pts.eps_meas) & (pts.eps_meas > 0)
              & np.isfinite(pts["T"]) & np.isfinite(pts.eps_a) & np.isfinite(pts.eps_b)]
    pts["x"] = pts.x.clip(0.0, 1.0)
    pts["curve_id"] = (pts.doi + "|" + pts.pair_key + "|" + pts["T"].map(lambda t: f"{t:.6g}"))
    dup = pts.duplicated(["curve_id", "x"], keep=False)
    dup_rows = int(dup.sum())
    pts = pts.groupby(["curve_id", "x", "split_origin", "doi", "pair_key", "T", "ik_a", "ik_b",
                       "eps_a", "eps_b", "V_a", "V_b", "stratum"], as_index=False, dropna=False).agg(
        eps_meas=("eps_meas", "mean"), phi_meas=("phi_meas", "mean"))
    pts["curve_id"] = (pts.doi + "|" + pts.pair_key + "|" + pts["T"].map(lambda t: f"{t:.6g}"))
    # pure density and viscosity lookups
    dens = pd.read_csv(ROOT / "data/density_v01.csv", usecols=["inchikey", "T_K", "density_kg_m3"])
    visc = pd.read_csv(ROOT / "data/viscosity_v02.csv", usecols=["inchikey", "T_K", "viscosity_Pa_s"])
    dens_map = {k: g.sort_values("T_K")[["T_K", "density_kg_m3"]].to_numpy(float) for k, g in dens.groupby("inchikey")}
    visc_map = {k: g.groupby("T_K", as_index=False).viscosity_Pa_s.median().sort_values("T_K").to_numpy(float)
                for k, g in visc.groupby("inchikey")}

    def nearest(arr, T, max_dt=5.0):
        if arr is None or len(arr) == 0:
            return np.nan
        i = int(np.argmin(np.abs(arr[:, 0] - T)))
        return float(arr[i, 1]) if abs(arr[i, 0] - T) <= max_dt else np.nan

    smi = smiles_map()
    pair_desc = pd.read_csv(R05 / "wp0509/pair_descriptors.csv")
    # component microphysics for KF
    core = pd.read_csv(HG / "core239_microphysics.csv").set_index("inchikey")
    w21 = pd.read_csv(HG / "w21_246_microphysics.csv").set_index("inchikey") if (HG / "w21_246_microphysics.csv").exists() else pd.DataFrame()

    def comp_prop(ik, col):
        for df in (core, w21):
            if len(df) and col in df.columns and ik in df.index:
                v = df.loc[ik, col]
                try:
                    if np.isfinite(float(v)):
                        return float(v)
                except Exception:
                    pass
        return np.nan

    curves = pts.groupby("curve_id", as_index=False).agg(
        split_origin=("split_origin", "first"), doi=("doi", "first"), pair_key=("pair_key", "first"),
        T=("T", "first"), ik_a=("ik_a", "first"), ik_b=("ik_b", "first"),
        eps_a=("eps_a", "first"), eps_b=("eps_b", "first"),
        V_a=("V_a", "first"), V_b=("V_b", "first"),
        stratum=("stratum", "first"), eps_meas=("eps_meas", "first"), x=("x", "first"))
    curves = curves.drop(columns=["eps_meas", "x"])
    curves["n_points"] = pts.groupby("curve_id").size().reindex(curves.curve_id).to_numpy()
    inter = pts[(pts.x > 0.05) & (pts.x < 0.95)].groupby("curve_id").size()
    curves["n_interior"] = curves.curve_id.map(inter).fillna(0).astype(int)
    curves["V_a"] = np.where(np.isfinite(curves.V_a), curves.V_a, np.nan)
    curves["V_b"] = np.where(np.isfinite(curves.V_b), curves.V_b, np.nan)
    # pure density/viscosity at curve T
    d_a, d_b, v_a, v_b = [], [], [], []
    for r in curves.itertuples(index=False):
        d_a.append(nearest(dens_map.get(r.ik_a), r.T)); d_b.append(nearest(dens_map.get(r.ik_b), r.T))
        v_a.append(nearest(visc_map.get(r.ik_a), r.T, 5.0)); v_b.append(nearest(visc_map.get(r.ik_b), r.T, 5.0))
    curves["rho_a"] = d_a; curves["rho_b"] = d_b
    curves["eta_a_pure"] = v_a; curves["eta_b_pure"] = v_b
    # component microphysics
    for col, name in [("gfn2_dipole_D", "mu_a_D"), ("gfn2_polarizability_au", "alpha_a_au"),
                      ("gfn2_gap_ev", "gap_a_ev"), ("orca_sp_dipole_D", "orca_mu_a_D")]:
        curves[name] = [comp_prop(ik, col) for ik in curves.ik_a]
        curves[name.replace("_a_", "_b_")] = [comp_prop(ik, col) for ik in curves.ik_b]
    # pair descriptors
    pd_ = pair_desc.drop(columns=["ik_a", "ik_b"], errors="ignore").copy()
    curves = curves.merge(pd_, on="pair_key", how="left")
    # chemical family
    fam_a, fam_b = [], []
    for ik in curves.ik_a:
        fam_a.append(sorted(family_of_smiles(smi.get(ik, ""))))
    for ik in curves.ik_b:
        fam_b.append(sorted(family_of_smiles(smi.get(ik, ""))))
    curves["family_a"] = [";".join(x) for x in fam_a]
    curves["family_b"] = [";".join(x) for x in fam_b]
    curves["families"] = [set(a) | set(b) for a, b in zip(fam_a, fam_b)]
    curves["has_aprotic_electrolyte_family"] = [int(bool(s & set(APROTIC_FAMILIES))) for s in curves.families]
    curves["families_str"] = [";".join(sorted(s)) for s in curves.families]
    curves["family_str"] = curves.families_str
    curves["is_water"] = ((curves.ik_a == "XLYOFNOQVPJJNP-UHFFFAOYSA-N") |
                          (curves.ik_b == "XLYOFNOQVPJJNP-UHFFFAOYSA-N")).astype(int)
    # pure endpoints / molar volumes check
    bad = curves[~np.isfinite(curves.V_a) | ~np.isfinite(curves.V_b) | (curves.V_a <= 0) | (curves.V_b <= 0)]
    pts = pts.merge(curves[["curve_id", "split_origin", "doi", "pair_key", "T", "ik_a", "ik_b",
                            "eps_a", "eps_b", "V_a", "V_b", "stratum"]], on="curve_id", how="left",
                    suffixes=("", "_c"))
    # remove duplicate origin columns from merge
    pts = pts[[c for c in pts.columns if not c.endswith("_c")]]
    pts["phi_ideal"] = pts.x * pts.V_a / (pts.x * pts.V_a + (1 - pts.x) * pts.V_b)
    pts["interior"] = ((pts.x > 0.05) & (pts.x < 0.95)).astype(int)
    pts["curve_id"] = pts.curve_id
    pts["family_str"] = pts.pair_key.map(dict(zip(curves.pair_key, curves.families_str)))
    pts.to_csv(DATA / "points.csv.gz", index=False, compression="gzip")
    curves.drop(columns=["families"]).to_csv(DATA / "curves.csv", index=False)
    # aux feature tables: excess rows + viscosity matched
    aux = pd.read_csv(R05 / "wp0513/excess_and_thermo_binary_rows.csv")
    aux["T_K"] = pd.to_numeric(aux.T_K, errors="coerce")
    aux["x"] = pd.to_numeric(aux.x1_mole, errors="coerce")
    aux["value"] = pd.to_numeric(aux.value, errors="coerce")
    aux_keys = {
        "H^E": "Excess molar enthalpy",
        "V^E": "Excess molar volume",
        "activity": "activity",
        "RI_NaD": "Refractive index (Na D-line)",
    }
    aux_out = []
    for key, patt in aux_keys.items():
        d = aux[aux.property_name.str.contains(patt, case=False, regex=False, na=False)].copy()
        d = d[np.isfinite(d.x) & np.isfinite(d.value) & np.isfinite(d.T_K)]
        d["aux_key"] = key
        aux_out.append(d[["doi", "pair_key", "T_K", "x", "value", "aux_key", "property_name", "unit"]])
    aux_all = pd.concat(aux_out, ignore_index=True)
    aux_all.to_csv(DATA / "aux_rows.csv", index=False)
    visc_j = pd.read_csv(R04 / "viscosity/joint_property_dataset.csv")
    visc_j[["doi", "pair_key", "T", "x_a", "viscosity_excess", "viscosity_Pa_s"]].to_csv(
        DATA / "viscosity_aux_rows.csv", index=False)
    diag = {
        "schema": "design06.data/v1",
        "n_points_raw": int(len(pts)),
        "n_curves": int(curves.curve_id.nunique()),
        "n_curves_interior_ge4": int((curves.n_interior >= 4).sum()),
        "duplicate_curve_x_rows": dup_rows,
        "n_pairs": int(curves.pair_key.nunique()), "n_dois": int(curves.doi.nunique()),
        "n_splits": curves.split_origin.value_counts().to_dict(),
        "n_stratum": curves.stratum.value_counts().to_dict(),
        "families": {f: int(curves.families_str.str.contains(f).sum()) for f in list(FAMILY_SMARTS) + ["hydrocarbon_other"]},
        "electrolyte_aprotic_family_coverage": {
            f: {"n_curves": int(curves.families_str.str.contains(f).sum()),
                "n_pairs": int(curves[curves.families_str.str.contains(f)].pair_key.nunique()),
                "n_dois": int(curves[curves.families_str.str.contains(f)].doi.nunique())}
            for f in APROTIC_FAMILIES},
        "aux_rows": {k: int((aux_all.aux_key == k).sum()) for k in aux_keys},
        "viscosity_aux_rows": int(len(visc_j)),
        "data_hashes": {
            "dev_mixture": sha_file(R04 / "common/dev_mixture.csv"),
            "test_mixture": sha_file(R04 / "common/test_mixture.csv"),
            "external_curves": sha_file(R05 / "wp0504/external_curves.csv"),
            "joint_property_dataset": sha_file(R04 / "viscosity/joint_property_dataset.csv"),
        },
        "excluded_or_missing": {
            "bad_endpoints_or_V": int(len(bad)),
            "curves_with_lt4_interior": int((curves.n_interior < 4).sum())},
    }
    (DATA / "data_diagnostics.json").write_text(json.dumps(diag, indent=2, ensure_ascii=False), encoding="utf-8")
    return curves, pts, aux_all, visc_j, diag


def add_calibration(tasks, pts, order=(0.5, 0.25, 0.75)):
    """Return calibration columns for each task and budget; target excluded."""
    curve_pts = {cid: g.sort_values("x") for cid, g in pts[pts.interior == 1].groupby("curve_id")}
    out = []
    for r in tasks.itertuples(index=False):
        g = curve_pts.get(r.curve_id)
        cx, ce = [], []
        if g is not None and r.x_query is not None:
            gg = g[~np.isclose(g.x.to_numpy(float), r.x_query, atol=1e-9)]
            xs = gg.x.to_numpy(float); es = gg.eps_meas.to_numpy(float)
            # original measured points only; exclude query; select nearest unused to design order
            avail = list(range(len(xs)))
            for dx in order:
                if not avail:
                    break
                j = min(avail, key=lambda i: (abs(xs[i] - dx), xs[i]))
                cx.append(float(xs[j])); ce.append(float(es[j])); avail.remove(j)
        row = {}
        for k in range(3):
            row[f"cal_x{k+1}"] = cx[k] if k < len(cx) else np.nan
            row[f"cal_eps{k+1}"] = ce[k] if k < len(ce) else np.nan
        row["cal_available"] = len(cx)
        out.append(row)
    cal = pd.DataFrame(out, index=tasks.index)
    return pd.concat([tasks, cal], axis=1)


def static_feature_frame(curves):
    """Static (curve-level) feature columns for input levels."""
    out = curves.copy()
    out["xq"] = np.nan
    return out


def feature_columns(level, curves):
    """Feature list for an input level (without calibration/query features)."""
    cols = []
    if level in ("I0", "I1", "I2", "I3", "I4"):
        cols += STRUCT_COLS + ["x", "T", "is_water"]
    if level in ("I1", "I2", "I3", "I4"):
        cols += ["eps_a", "eps_b", "V_a", "V_b", "phi_ideal", "F_ref"]
    if level in ("I2", "I3", "I4"):
        cols += ["rho_a", "rho_b", "eta_a_pure", "eta_b_pure"]
    if level in ("I3", "I4"):
        cols += COMPUTED_COLS
    if level == "I4":
        cols += ["aux_RI_NaD", "aux_visc_excess", "aux_H^E", "aux_V^E", "aux_activity",
                 "aux_any_available"]
    return cols


def build_features(tasks, curves, level, budget):
    """Build per-task feature matrix.

    tasks must contain: curve_id, x_query, cal_x1..3, cal_eps1..3.
    Returns DataFrame with feature columns; NaN retained for downstream imputation.
    """
    c = curves.set_index("curve_id")
    df = tasks[["curve_id", "x_query"]].copy()
    meta = c.reindex(df.curve_id)
    for col in ["eps_a", "eps_b", "V_a", "V_b", "T", "is_water"]:
        df[col] = meta[col].to_numpy()
    V_a = df.V_a.to_numpy(float); V_b = df.V_b.to_numpy(float); xq = df.x_query.to_numpy(float)
    phi = xq * V_a / (xq * V_a + (1 - xq) * V_b)
    df["phi_ideal"] = phi
    df["x"] = xq
    df["F_ref"] = phi * df.eps_a.to_numpy(float) + (1 - phi) * df.eps_b.to_numpy(float)
    # static pair features
    for col in STRUCT_COLS + COMPUTED_COLS:
        df[col] = meta[col].to_numpy() if col in meta.columns else np.nan
    for col in ["rho_a", "rho_b", "eta_a_pure", "eta_b_pure"]:
        df[col] = meta[col].to_numpy() if col in meta.columns else np.nan
    # aux at nearest x per curve from stored tables (cached)
    df["aux_RI_NaD"] = np.nan; df["aux_H^E"] = np.nan; df["aux_V^E"] = np.nan
    df["aux_activity"] = np.nan; df["aux_visc_excess"] = np.nan; df["aux_any_available"] = 0
    try:
        aux = pd.read_csv(DATA / "aux_rows.csv")
        aux["T"] = pd.to_numeric(aux.T_K, errors="coerce")
        keymap = {"RI_NaD": "aux_RI_NaD", "H^E": "aux_H^E", "V^E": "aux_V^E", "activity": "aux_activity"}
        aux_idx = {}
        for r in aux.itertuples(index=False):
            cid = f"{r.doi}|{r.pair_key}|{r.T:.6g}"
            aux_idx.setdefault((cid, r.aux_key), []).append((r.x, r.value))
        visc = pd.read_csv(DATA / "viscosity_aux_rows.csv")
        visc_idx = {}
        for r in visc.itertuples(index=False):
            cid = f"{r.doi}|{r.pair_key}|{r.T:.6g}"
            visc_idx.setdefault(cid, []).append((r.x_a, r.viscosity_excess))
        for i, r in enumerate(tasks.itertuples(index=False)):
            cid = r.curve_id; x = r.x_query
            for key, col in keymap.items():
                arr = aux_idx.get((cid, key))
                if arr:
                    xx = np.array([a[0] for a in arr]); vv = np.array([a[1] for a in arr], float)
                    df.iloc[i, df.columns.get_loc(col)] = float(vv[np.argmin(np.abs(xx - x))])
            arr = visc_idx.get(cid)
            if arr:
                xx = np.array([a[0] for a in arr]); vv = np.array([a[1] for a in arr], float)
                df.iloc[i, df.columns.get_loc("aux_visc_excess")] = float(vv[np.argmin(np.abs(xx - x))])
            if np.isfinite(df.iloc[i][["aux_RI_NaD", "aux_H^E", "aux_V^E", "aux_activity", "aux_visc_excess"]].to_numpy(float)).any():
                df.iloc[i, df.columns.get_loc("aux_any_available")] = 1
    except Exception:
        pass
    # calibration features (paid mixture measurements); present only if budget >= 1
    for k in (1, 2, 3):
        calx = tasks[f"cal_x{k}"].to_numpy(float) if f"cal_x{k}" in tasks else np.full(len(tasks), np.nan)
        cale = tasks[f"cal_eps{k}"].to_numpy(float) if f"cal_eps{k}" in tasks else np.full(len(tasks), np.nan)
        active = (budget >= k) & np.isfinite(calx) & np.isfinite(cale)
        df[f"cal{k}_x"] = np.where(active, calx, np.nan)
        df[f"cal{k}_eps"] = np.where(active, cale, np.nan)
        phic = calx * V_a / (calx * V_a + (1 - calx) * V_b)
        frefc = phic * df.eps_a.to_numpy(float) + (1 - phic) * df.eps_b.to_numpy(float)
        df[f"cal{k}_delta"] = np.where(active, cale - frefc, np.nan)
    df["n_cal"] = float(budget)
    return df


def select_tasks(curves, pts, min_interior=4, include_external=True):
    """Main evaluation tasks: all raw interior measured points of curves with >=min_interior."""
    cs = curves[curves.n_interior >= min_interior].copy()
    if not include_external:
        cs = cs[cs.split_origin != "external"]
    p = pts[(pts.interior == 1) & (pts.curve_id.isin(cs.curve_id))].copy()
    p = p.rename(columns={"x": "x_query", "eps_meas": "true_eps"})
    p = p[["curve_id", "x_query", "true_eps"]].copy()
    p["task_id"] = p.curve_id + "|x=" + p.x_query.map(lambda v: f"{v:.6f}")
    return cs, p
