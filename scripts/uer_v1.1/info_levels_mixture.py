#!/usr/bin/env python3
"""H-U11-01 / U11-E05: how much dielectric non-ideality is explainable at L0?

L0 = pure-component single-molecule physical information only:
  eps_a, eps_b, |eps_a-eps_b|, V_a, V_b, family one-hot.
Target (pair level): mean |dev| over the frozen design06 mixture points,
  dev = eps_meas - [phi*eps_a + (1-phi)*eps_b].

We fit Ridge with leave-one-pair-out CV over ALL pairs with >=8 points, and
report out-of-sample R^2. This is the L0 ceiling: if L0 already explains most
of the pair-level non-ideality, then L1 (pair exchange energy) has little room
to add information. If L0 explains little, the case for L1/L2/L3 is stronger.

Important: pair-level aggregation loses composition detail; this is a
coarse-grained test, stated as such.
"""
from __future__ import annotations
import gzip, json
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import Ridge
from sklearn.model_selection import LeaveOneOut
from sklearn.preprocessing import StandardScaler

WS = Path(__file__).resolve().parents[4]
REPO = WS/"05_code/electrolyte-solvent-multiscale"
EVID = WS/"08_evidence/07_分子间相互作用"

def main() -> int:
    with gzip.open(REPO/"outputs/design06/data/points.csv.gz","rt",encoding="utf-8") as f:
        d = pd.read_csv(f)
    d = d.dropna(subset=["eps_meas","phi_meas","eps_a","eps_b","V_a","V_b"]).copy()
    d["dev"] = d["eps_meas"] - (d["phi_meas"]*d["eps_a"] + (1-d["phi_meas"])*d["eps_b"])
    g = d.groupby(["ik_a","ik_b"]).agg(n=("dev","size"), y=("dev",lambda s:s.abs().mean()),
        eps_a=("eps_a","first"), eps_b=("eps_b","first"), Va=("V_a","first"), Vb=("V_b","first"),
        fam=("family_str","first")).reset_index()
    g = g[g.n >= 8].copy()
    g["deps"] = (g.eps_a-g.eps_b).abs()
    g["eps_mean"] = (g.eps_a+g.eps_b)/2
    g["dV"] = (g.Va-g.Vb).abs()
    g["same_family"] = (g.eps_a.round(3).rank().astype(int) >= 0).astype(int)  # placeholder
    # family overlap: count of shared tokens
    def shared(fs):
        parts = str(fs).split(";")
        return len(parts)
    g["n_family_tokens"] = g.fam.map(shared)
    feats = ["eps_a","eps_b","deps","eps_mean","Va","Vb","dV","n_family_tokens"]
    X = g[feats].to_numpy(float); y = g["y"].to_numpy(float)
    Xs = StandardScaler().fit_transform(X)
    pred = np.zeros_like(y)
    for tr, te in LeaveOneOut().split(Xs):
        m = Ridge(alpha=1.0).fit(Xs[tr], y[tr]); pred[te] = m.predict(Xs[te])
    ss_res = ((y-pred)**2).sum(); ss_tot = ((y-y.mean())**2).sum()
    r2 = 1 - ss_res/ss_tot
    mae = float(np.abs(y-pred).mean())
    base_mae = float(np.abs(y-y.mean()).mean())
    # also L0 with only pure eps (the simplest possible single-molecule info)
    X2 = g[["eps_a","eps_b"]].to_numpy(float); X2s = StandardScaler().fit_transform(X2)
    pred2 = np.zeros_like(y)
    for tr, te in LeaveOneOut().split(X2s):
        m = Ridge(alpha=1.0).fit(X2s[tr], y[tr]); pred2[te] = m.predict(X2s[te])
    r2_2 = 1 - ((y-pred2)**2).sum()/ss_tot
    doc = {"schema":"uer.u11_e05_l0_ceiling/1.0","target":"pair mean |dev| (dielectric non-ideality)",
      "n_pairs": int(len(g)), "features_L0": feats,
      "l0_full_loo_r2": round(float(r2),4), "l0_full_loo_mae": round(mae,3),
      "baseline_mae_predict_mean": round(base_mae,3),
      "l0_eps_only_loo_r2": round(float(r2_2),4),
      "interpretation": ("Pair-level non-ideality has an L0 (pure-component) ceiling. "
        "A high R2 means single-molecule info already captures much of it; a low R2 "
        "leaves room for L1 pair exchange energy. See H-U11-01: the test is about "
        "INCREMENTAL out-of-sample information, not raw correlation."),
      "caveat": "pair-level aggregation discards composition detail; n is pairs not points"}
    (EVID/"U11_E05_L0_CEILING.json").write_text(json.dumps(doc,indent=2,ensure_ascii=False),encoding="utf-8")
    print(json.dumps(doc,indent=2,ensure_ascii=False))
    return 0

if __name__=="__main__":
    raise SystemExit(main())
