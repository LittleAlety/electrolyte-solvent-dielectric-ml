#!/usr/bin/env python
"""D01-A: build the training-overlap audit (CRAFT-epsilon vs our datasets).

Inputs (outputs/design01/):
  craft_training_1393.json     (CRAFT-ε training list: 1393 SMILES)
  craft_excluded_17.json       (17 CRAFT-excluded molecules, useful for exclusion rules)
  core239_inchikeys.json
  data/dielectric_v04.csv
  outputs/innovation/innov1/nbs514_independent_benchmark_v1.csv
  outputs/innovation/innov1/nbs514_open_benchmark_v2.csv
  data/external_raw/combat/data.csv
  outputs/innovation/innov2/innov2_expanded_g_eff.csv   (n=79)

Outputs (outputs/design01/):
  training_overlap_audit.json
  training_overlap_audit.csv   (per-molecule membership matrix)
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import inchi

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design01"


def ik_of(smiles):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    try:
        return inchi.MolToInchiKey(m)
    except Exception:
        return None


def load_craft():
    tr = json.loads((OUT / "craft_training_1393.json").read_text(encoding="utf-8"))
    iks = {}
    for h, sm in tr.items():
        ik = ik_of(sm)
        if ik:
            iks[ik] = {"smiles": sm, "entry_hash": h}
    ex = json.loads((OUT / "craft_excluded_17.json").read_text(encoding="utf-8"))
    ex_ik = {}
    for h, sm in ex.items():
        ik = ik_of(sm)
        if ik:
            ex_ik[ik] = sm
    return iks, ex_ik


def main():
    craft, craft_ex = load_craft()
    craft_set = set(craft)
    print("CRAFT training molecules (InChIKey):", len(craft_set), "excluded:", len(craft_ex))

    sets = {}
    v04 = pd.read_csv(ROOT / "data/dielectric_v04.csv")
    sets["dielectric_v04"] = set(v04.inchikey.dropna())
    nbs = pd.read_csv(ROOT / "outputs/innovation/innov1/nbs514_independent_benchmark_v1.csv")
    sets["nbs514_v1"] = set(nbs.inchikey.dropna())
    b2 = pd.read_csv(ROOT / "outputs/innovation/innov1/nbs514_open_benchmark_v2.csv")
    sets["benchmark_v2"] = set(b2.inchikey.dropna())
    cb = pd.read_csv(ROOT / "data/external_raw/combat/data.csv")
    sets["combat"] = set(cb["InChI Key"].dropna())
    core239 = set(json.loads((OUT / "core239_inchikeys.json").read_text(encoding="utf-8")))
    sets["core239"] = core239
    g79 = pd.read_csv(ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv")
    sets["g_eff_n79"] = set(g79.inchikey.dropna())

    all_iks = sorted(set().union(*sets.values()) | craft_set)
    rows = []
    for ik in all_iks:
        r = {"inchikey": ik, "in_craft_training": ik in craft_set,
             "in_craft_excluded": ik in craft_ex}
        for k, s in sets.items():
            r["in_" + k] = ik in s
        if r["in_craft_training"]:
            r["craft_class"] = "A_overlap"
        elif r["in_craft_excluded"]:
            r["craft_class"] = "excluded_by_craft"
        else:
            r["craft_class"] = "B_not_in_training"
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "training_overlap_audit.csv", index=False)

    summary = {}
    for k, s in sets.items():
        n = len(s)
        ov = len(s & craft_set)
        ex = len(s & set(craft_ex))
        unknown = n - ov - ex
        summary[k] = {"n": n, "in_craft_training": ov, "in_craft_excluded": ex,
                      "not_in_craft_list": unknown,
                      "overlap_fraction": round(ov / n, 3) if n else None}
    # benchmark v2 by source
    b2m = b2.copy()
    b2m["in_craft"] = b2m.inchikey.isin(craft_set)
    b2m["in_craft_excl"] = b2m.inchikey.isin(set(craft_ex))
    by_source = {k: {"n": int(len(g)), "in_craft_training": int(g.in_craft.sum()),
                     "in_craft_excluded": int(g.in_craft_excl.sum())}
                 for k, g in b2m.groupby("benchmark_source")}
    res = {
        "schema": "design01.training_overlap_audit/v1",
        "craft_training_list": {"source": "Zenodo 10.5281/zenodo.23485588 conformer_results_paper.zip (CC-BY-4.0)",
                                "n_liquids": len(craft_set), "n_excluded": len(craft_ex),
                                "note": "chcl3 column = 1393 (paper dataset); acetone column = 1410 = 1393 + 17 excluded"},
        "overlap_by_dataset": summary,
        "benchmark_v2_by_source": by_source,
        "class_rule": {"A_overlap": "molecule in CRAFT-ε training list (chcl3 column)",
                       "B_not_in_training": "molecule NOT in CRAFT list and NOT in its 17 excluded",
                       "C_unknown": "cannot be determined (e.g. unresolved structure / no InChIKey)"},
        "conclusion": ("Only molecules NOT in the CRAFT training list and NOT in its 17 excluded "
                       "molecules qualify as 'B: confirmed non-overlap'. Any set with unresolved "
                       "structures or without a CRAFT-list check remains C (unknown). C is never "
                       "called a strict external test."),
    }
    (OUT / "training_overlap_audit.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                                     encoding="utf-8")
    print(json.dumps(res["overlap_by_dataset"], indent=1))
    print(json.dumps(by_source, indent=1))


if __name__ == "__main__":
    main()
