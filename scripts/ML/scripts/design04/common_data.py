#!/usr/bin/env python
"""DESIGN-04 shared data loading and design-task construction.

Frozen rules (copied from DESIGN-01 `build_design_benchmark.py`; no label tuning):
  - groups = (DOI, pair, T); need >= 5 measured points with 0.05 <= x <= 0.95;
  - 3 target tasks: nearest measured point to x* in {0.3, 0.5, 0.7};
  - target = measured epsilon at that point; half-width = max(tier, 5% of target),
    tier in {0.5, 1.0, 2.0};
  - allowed x in [0.10, 0.90]; budgets 0/1/3; task_id deterministic.

Canonical orientation: components are ordered by InChIKey (ik_a < ik_b), composition
is x_a of component a, and phi_a is its volume fraction.  `pair_key` = "ik_a|ik_b".
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
DEV = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
TEST = ROOT / "outputs/design01/independent_mixture_testset.csv"
UNION = ROOT / "data/design04/repoA_handoff/cross_repo_identity_union.csv"
OUT_COMMON = ROOT / "outputs/design04/common"
WATER_IK = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
TARGET_XS = (0.30, 0.50, 0.70)
HALF_WIDTHS = (0.5, 1.0, 2.0)
BUDGETS = (0, 1, 3)


def _smiles_map():
    u = pd.read_csv(UNION)
    m = dict(zip(u.inchikey, u.canonical_smiles))
    return m


def _hbd(smiles):
    if not isinstance(smiles, str):
        return np.nan
    mol = Chem.MolFromSmiles(smiles)
    return int(rdMolDescriptors.CalcNumHBD(mol)) if mol is not None else np.nan


def canonicalize(df, ik1_col="ik1", ik2_col="ik2", x1_col="x1", phi1_col="phi1",
                 eps1_col="eps1", eps2_col="eps2", hbd1_col="hbd1", hbd2_col="hbd2",
                 smiles1_col="smiles1", smiles2_col="smiles2"):
    """Return a canonical (ik_a < ik_b) view; original row order is preserved."""
    ik1 = df[ik1_col].astype(str)
    ik2 = df[ik2_col].astype(str)
    swap = ik1.to_numpy() > ik2.to_numpy()
    out = pd.DataFrame(index=df.index)
    out["ik_a"] = np.where(swap, ik2, ik1)
    out["ik_b"] = np.where(swap, ik1, ik2)
    out["pair_key"] = out["ik_a"] + "|" + out["ik_b"]
    x = df[x1_col].astype(float).to_numpy()
    out["x_a"] = np.where(swap, 1.0 - x, x)
    if phi1_col in df:
        phi = df[phi1_col].astype(float).to_numpy()
        out["phi_a"] = np.where(swap, 1.0 - phi, phi)
    else:
        out["phi_a"] = np.nan
    out["eps_a"] = np.where(swap, df[eps2_col].to_numpy(), df[eps1_col].to_numpy())
    out["eps_b"] = np.where(swap, df[eps1_col].to_numpy(), df[eps2_col].to_numpy())
    for c in (smiles1_col, smiles2_col):
        if c not in df:
            out["smiles_a"] = np.nan
            out["smiles_b"] = np.nan
            break
    else:
        s1 = df[smiles1_col].to_numpy()
        s2 = df[smiles2_col].to_numpy()
        out["smiles_a"] = np.where(swap, s2, s1)
        out["smiles_b"] = np.where(swap, s1, s2)
    if hbd1_col in df and hbd2_col in df:
        h1 = df[hbd1_col].to_numpy()
        h2 = df[hbd2_col].to_numpy()
        out["hbd_a"] = np.where(swap, h2, h1)
        out["hbd_b"] = np.where(swap, h1, h2)
    return out


def _stratum(ik_a, ik_b, hbd_a, hbd_b):
    water = (ik_a == WATER_IK) | (ik_b == WATER_IK)
    hbd = np.nan_to_num(hbd_a, nan=0) + np.nan_to_num(hbd_b, nan=0)
    return np.where(water, "water", np.where(hbd > 0, "protic", "aprotic"))


def load_dev():
    """Dev mixture data (13 DOI / 36 pairs / 2,278 points) with unified columns."""
    d = pd.read_csv(DEV)
    smi = _smiles_map()
    d = d.rename(columns={"T_K": "T", "epsilon_1_pure": "eps1",
                          "epsilon_2_pure": "eps2", "epsilon_meas": "epsilon_meas"})
    d["smiles1"] = d.ik1.map(smi)
    d["smiles2"] = d.ik2.map(smi)
    d["hbd1"] = d.smiles1.map(_hbd)
    d["hbd2"] = d.smiles2.map(_hbd)
    d["pair"] = d.ik1 + "|" + d.ik2
    c = canonicalize(d)
    out = pd.concat([d.reset_index(drop=True), c.reset_index(drop=True)], axis=1)
    out["stratum"] = _stratum(out.ik_a, out.ik_b, out.hbd_a, out.hbd_b)
    out["split"] = "dev"
    out["V_m_a_cm3_mol"] = np.where(out.ik_a == out.ik1,
                                    d.V_m_1_cm3_mol.to_numpy(), d.V_m_2_cm3_mol.to_numpy())
    out["V_m_b_cm3_mol"] = np.where(out.ik_a == out.ik1,
                                    d.V_m_2_cm3_mol.to_numpy(), d.V_m_1_cm3_mol.to_numpy())
    return out


def load_test():
    """Independent test mixture data (22 DOI / 83 pairs / 2,788 points)."""
    d = pd.read_csv(TEST).rename(columns={"T": "T"})
    d["pair_s"] = d.pair
    c = canonicalize(d)
    out = pd.concat([d.reset_index(drop=True), c.reset_index(drop=True)], axis=1)
    out["stratum"] = _stratum(out.ik_a, out.ik_b, out.hbd_a, out.hbd_b)
    out["split"] = "test"
    v1 = d.mw1.astype(float) / d.rho1.astype(float)
    v2 = d.mw2.astype(float) / d.rho2.astype(float)
    out["V_m_a_cm3_mol"] = np.where(out.ik_a == out.ik1, v1, v2)
    out["V_m_b_cm3_mol"] = np.where(out.ik_a == out.ik1, v2, v1)
    return out


def build_tasks(df, xstar=TARGET_XS, tiers=HALF_WIDTHS, budgets=BUDGETS,
                id_prefix=""):
    """Build inverse-design tasks on a canonical mixture frame.

    Requires columns: doi, pair_key, T, x_a, eps_a, eps_b, phi_a, epsilon_meas,
    stratum, ik_a, ik_b, smiles_a, smiles_b, hbd_a, hbd_b.
    Returns (base_tasks, all_tasks_with_budgets).
    """
    f = df.copy()
    f["group"] = (f.doi.astype(str) + "|" + f.pair_key.astype(str) + "|"
                  + f["T"].astype(str))
    rows = []
    seen = set()
    for g, sub in f.groupby("group"):
        sub = sub.sort_values("x_a")
        interior = sub[(sub.x_a >= 0.05) & (sub.x_a <= 0.95)]
        if len(interior) < 5:
            continue
        for xs in xstar:
            i = int(np.argmin(np.abs(interior.x_a.to_numpy() - xs)))
            r = interior.iloc[i]
            key = (g, round(float(r.x_a), 4), round(float(r.epsilon_meas), 4))
            if key in seen:
                continue
            seen.add(key)
            eps_t = float(r.epsilon_meas)
            for tier in tiers:
                half = max(tier, 0.05 * eps_t)
                rows.append({
                    "task_id": id_prefix + f"{g}|x*={r.x_a:.4f}|tier={tier:.1f}",
                    "group": g, "doi": r.doi, "pair": r.pair_key,
                    "ik_a": r.ik_a, "ik_b": r.ik_b,
                    "smiles_a": r.smiles_a, "smiles_b": r.smiles_b,
                    "hbd_a": r.hbd_a, "hbd_b": r.hbd_b,
                    "T_K": float(r["T"]), "stratum": r.stratum,
                    "x_star": float(r.x_a),
                    "eps_target_center": eps_t,
                    "eps_target_lo": eps_t - half, "eps_target_hi": eps_t + half,
                    "half_width": half, "half_width_tier": float(tier),
                    "eps_a": float(r.eps_a), "eps_b": float(r.eps_b),
                    "phi_a": float(r.phi_a),
                    "allowed_x_min": 0.10, "allowed_x_max": 0.90,
                    "budget_measurements": 0,
                })
    base = pd.DataFrame(rows)
    if len(base) == 0:
        return base, base
    base = base.reset_index(drop=True)
    assert base.task_id.nunique() == len(base)
    out = []
    for b in budgets:
        d = base.copy()
        d["budget_measurements"] = b
        out.append(d)
    allt = pd.concat(out, ignore_index=True)
    return base, allt


def save_common():
    OUT_COMMON.mkdir(parents=True, exist_ok=True)
    dev = load_dev()
    test = load_test()
    dev.to_csv(OUT_COMMON / "dev_mixture.csv", index=False)
    test.to_csv(OUT_COMMON / "test_mixture.csv", index=False)
    dev_base, dev_all = build_tasks(dev, id_prefix="dev|")
    dev_base.to_csv(OUT_COMMON / "dev_tasks_base.csv", index=False)
    dev_all.to_csv(OUT_COMMON / "dev_tasks.csv", index=False)
    test_base = pd.read_csv(ROOT / "outputs/design01/inverse_design_tasks.csv")
    test_base = test_base[test_base.budget_measurements == 0]
    return dev, test, dev_base, dev_all, test_base


if __name__ == "__main__":
    dev, test, dev_base, dev_all, test_base = save_common()
    print("dev", dev.shape, "DOIs", dev.doi.nunique(), "pairs", dev.pair_key.nunique())
    print("test", test.shape, "DOIs", test.doi.nunique(), "pairs", test.pair_key.nunique())
    print("dev base tasks", len(dev_base), "all", len(dev_all),
          "DOIs", dev_base.doi.nunique(), "groups", dev_base.group.nunique(),
          "strata", dev_base.stratum.value_counts().to_dict())
    print("test base tasks (design01 frozen)", len(test_base),
          "DOIs", test_base.doi.nunique(), "strata", test_base.stratum.value_counts().to_dict())
