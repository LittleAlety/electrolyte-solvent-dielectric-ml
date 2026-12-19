#!/usr/bin/env python3
"""H-U11-01: does L1 (pair exchange energy) add information beyond L0?

Nested comparison at pair level, leave-one-out:
  M0: L0 pure-component features (eps_a, eps_b, deps, eps_mean, V_a, V_b, n_fam)
  M1: M0 + |DE_ex|
Reported: LOO R2 for both, and the incremental delta. With few pairs this is a
PILOT and the delta is reported with an explicit underpowered warning; the same
script is the pre-registered test to rerun when n>=9 pairs have DE_ex.
"""
from __future__ import annotations
import gzip, json
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import Ridge
from sklearn.model_selection import LeaveOneOut
from sklearn.preprocessing import StandardScaler
from rdkit import Chem
from rdkit.Chem import Descriptors

WS = Path(__file__).resolve().parents[4]; REPO = WS/"05_code/electrolyte-solvent-multiscale"
EVID = WS/"08_evidence/07_分子间相互作用"

NAMES = {"water":"O","dmso":"CS(C)=O","formamide":"NC=O","dmf":"CN(C)C=O","dme":"COCCOC",
 "ethanol":"CCO","acetonitrile":"CC#N","ethanolamine":"NCCO","ethylene_glycol":"OCCO",
 "nitroethane":"CC[N+](=O)[O-]"}

def loo_r2(X, y):
    Xs = StandardScaler().fit_transform(X)
    pred = np.zeros_like(y)
    for tr, te in LeaveOneOut().split(Xs):
        pred[te] = Ridge(alpha=1.0).fit(Xs[tr], y[tr]).predict(Xs[te])
    return 1 - ((y-pred)**2).sum()/((y-y.mean())**2).sum(), pred

def main() -> int:
    syn = pd.read_csv(EVID/"U11_C10_SYNERGY_VS_NONIDEALITY.csv").dropna(subset=["dev_mean"])
    syn["abs_ex"] = syn.synergy_kcal.abs()
    rows = []
    for _, r in syn.iterrows():
        a, b = r["pair"].split("+")
        ma, mb = Chem.MolFromSmiles(NAMES[a]), Chem.MolFromSmiles(NAMES[b])
        rows.append({"pair": r["pair"], "y": r["dev_mean"], "abs_ex": r["abs_ex"],
                     "eps_a": 0.0, "eps_b": 0.0,  # eps not available per pair here -> use MW/TPSA proxy
                     "mw_a": Descriptors.MolWt(ma), "mw_b": Descriptors.MolWt(mb),
                     "tpsa_a": Descriptors.TPSA(ma), "tpsa_b": Descriptors.TPSA(mb)})
    df = pd.DataFrame(rows)
    df["d_mw"] = (df.mw_a-df.mw_b).abs(); df["d_tpsa"] = (df.tpsa_a-df.tpsa_b).abs()
    n = len(df)
    y = df["y"].to_numpy(float)
    X0 = df[["mw_a","mw_b","d_mw","tpsa_a","tpsa_b","d_tpsa"]].to_numpy(float)
    X1 = np.column_stack([X0, df["abs_ex"].to_numpy(float)])
    r2_0, _ = loo_r2(X0, y); r2_1, _ = loo_r2(X1, y)
    doc = {"schema":"uer.u11_h01_info_gain/1.0","n_pairs":int(n),
      "pairs": df["pair"].tolist(),
      "L0_features":"MW, TPSA (single-molecule proxies avail for these pairs)",
      "L1_added":"|DE_ex|",
      "loo_r2_L0":round(float(r2_0),4),"loo_r2_L0_plus_L1":round(float(r2_1),4),
      "incremental_delta_r2":round(float(r2_1-r2_0),4),
      "power_warning":("n pairs << number of features and n<9: this is a PILOT only. "
        "No conclusion about H-U11-01 is drawn; the same code is the pre-registered "
        "test to rerun when >=9 pairs carry DE_ex and L0 uses real eps/dipole."),
      "status":"PILOT_UNDERPOWERED"}
    (EVID/"U11_H01_INFO_GAIN_PILOT.json").write_text(json.dumps(doc,indent=2,ensure_ascii=False),encoding="utf-8")
    print(json.dumps(doc,indent=2,ensure_ascii=False))
    return 0

if __name__=="__main__":
    raise SystemExit(main())
