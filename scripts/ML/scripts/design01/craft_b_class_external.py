#!/usr/bin/env python
"""D01-A: re-evaluate CRAFT-epsilon on B-class (confirmed non-overlap) molecules only.

B class = molecule NOT in the CRAFT-ε training list (Zenodo chcl3 column) and NOT in
its 17 excluded molecules.  This is the only set that can be called a strict external
test of CRAFT-ε.

Outputs: outputs/design01/craft_b_class_external.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design01"
INN1 = ROOT / "outputs/innovation/innov1"
INN2 = ROOT / "outputs/innovation/innov2"


def metrics(ae):
    ae = np.asarray(ae, float)
    return {"n": int(len(ae)), "MAE": float(ae.mean()) if len(ae) else None,
            "median": float(np.median(ae)) if len(ae) else None,
            "p90": float(np.quantile(ae, 0.9)) if len(ae) else None}


def main():
    aud = pd.read_csv(OUT / "training_overlap_audit.csv")
    bset = set(aud[aud.craft_class == "B_not_in_training"].inchikey)
    aset = set(aud[aud.craft_class == "A_overlap"].inchikey)
    res = {"schema": "design01.craft_b_class_external/v1",
           "class_sizes": {"A_overlap": len(aset), "B_not_in_training": len(bset)},
           "datasets": {}}

    # benchmark v2
    b2 = pd.read_csv(INN1 / "nbs514_open_benchmark_v2.csv")
    craft2 = json.loads((INN2 / "craft_epsilon_benchmark_v2.json").read_text(encoding="utf-8"))["results"]
    m0b = pd.read_csv(INN1 / "m0_on_benchmark_v2_predictions.csv")
    z = b2.merge(m0b[["inchikey", "eps_pred_M0"]], on="inchikey", how="left")
    z["craft"] = z.inchikey.map(lambda k: craft2.get(k, {}).get("epsilon_craft"))
    z["craft_class"] = np.where(z.inchikey.isin(aset), "A_overlap",
                                np.where(z.inchikey.isin(bset), "B_not_in_training", "C_unknown"))
    for cls in ("A_overlap", "B_not_in_training"):
        sub = z[(z.craft_class == cls) & z.craft.notna()].copy()
        sub["ae_c"] = (sub.craft - sub.epsilon).abs()
        sub["ae_m"] = (sub.eps_pred_M0 - sub.epsilon).abs()
        res["datasets"].setdefault("benchmark_v2", {})[cls] = {
            "n_total": int((z.craft_class == cls).sum()),
            "n_with_craft": int(len(sub)),
            "CRAFT": metrics(sub.ae_c),
            "M0": metrics(sub.ae_m[sub.ae_m.notna()]),
        }

    # NBS514 v1
    nbs = pd.read_csv(INN1 / "nbs514_independent_benchmark_v1.csv")
    cn = json.loads((INN2 / "craft_epsilon_nbs514.json").read_text(encoding="utf-8"))
    # craft_epsilon_nbs514.json is a list of {name, smiles, eps_exp, M3_eps, status}
    by_smiles = {}
    for r in cn if isinstance(cn, list) else []:
        sm = r.get("smiles")
        if sm:
            by_smiles[sm] = r
    nbs["craft"] = nbs.smiles.map(lambda sm: (by_smiles.get(sm) or {}).get("M3_eps"))
    nbs["craft_status"] = nbs.smiles.map(lambda sm: (by_smiles.get(sm) or {}).get("status"))
    nbs["craft_class"] = np.where(nbs.inchikey.isin(aset), "A_overlap",
                                  np.where(nbs.inchikey.isin(bset), "B_not_in_training", "C_unknown"))
    for cls in ("A_overlap", "B_not_in_training"):
        sub = nbs[(nbs.craft_class == cls) & nbs.craft.notna()].copy()
        sub["ae_c"] = (sub.craft - sub.dielectric).abs()
        res["datasets"].setdefault("nbs514_v1", {})[cls] = {
            "n_total": int((nbs.craft_class == cls).sum()),
            "n_with_craft": int(len(sub)), "CRAFT": metrics(sub.ae_c)}

    # COMBAT
    cb = pd.read_csv(INN1 / "combat_m0_predictions.csv")
    cc = json.loads((ROOT / "outputs/innovation/innov6/craft_epsilon_combat.json").read_text(encoding="utf-8"))["results"]
    cb["craft"] = cb["InChI Key"].map(lambda k: cc.get(k, {}).get("epsilon_craft"))
    cb["craft_class"] = np.where(cb["InChI Key"].isin(aset), "A_overlap",
                                 np.where(cb["InChI Key"].isin(bset), "B_not_in_training", "C_unknown"))
    for cls in ("A_overlap", "B_not_in_training"):
        sub = cb[(cb.craft_class == cls) & cb.De.notna() & cb.craft.notna()].copy()
        sub = sub[~sub.Abbreviation.isin({"NMA", "ACN"})]
        sub["ae_c"] = (sub.craft - sub.De).abs()
        res["datasets"].setdefault("combat", {})[cls] = {
            "n_total": int((cb.craft_class == cls).sum()),
            "n_with_craft_measured": int(len(sub)), "CRAFT": metrics(sub.ae_c)}

    (OUT / "craft_b_class_external.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                                    encoding="utf-8")
    print(json.dumps(res["datasets"], indent=1))


if __name__ == "__main__":
    main()
