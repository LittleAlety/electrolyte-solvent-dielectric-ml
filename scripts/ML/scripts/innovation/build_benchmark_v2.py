#!/usr/bin/env python
"""INNOVATION-1 round 2: assemble a larger externally-sourced pure-liquid static
dielectric benchmark v2 from the earlier open-literature / PubChem / NBS514-expansion
extractions that were on disk but not yet used in the innovation program.

Sources (all already on disk, with source URL / license / sha in the raw files):
  data/raw/nbs514_expansion/expansion_observations.csv  (NBS Circ. 514 expansion track)
  data/raw/open_data_eps/eps_observations.csv           (CC-BY open-literature extraction, W17)
  data/raw/open_data_eps2/observations.csv              (CC-BY / Wikidata, W17)
  data/raw/pubchem_eps/pugview_eps.csv                  (PubChem PUG view)

Filters:
  * phase == liquid, component_count == 1
  * epsilon in (1, 200)
  * static only: frequency_mhz is NaN or 0 (explicit nonzero frequency -> excluded)
  * InChIKey not in dielectric_v04 (CORE) and not in the existing v1 NBS514 benchmark
  * one row per molecule (nearest T to 298.15)
We keep track of compilation vs primary-source independence.

Then evaluates M0 (structure model trained on n=79) on v2 and applies the family gate.

Outputs (outputs/innovation/innov1/):
  nbs514_open_benchmark_v2.csv
  nbs514_open_benchmark_v2.json
  m0_on_benchmark_v2_predictions.csv
  m0_on_benchmark_v2.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
from family_analysis import family  # noqa: E402
from evaluate_structure_model_nbs514 import desc, fit_predict  # noqa: E402

OUT = ROOT / "outputs/innovation/innov1"
DIE = ROOT / "data/dielectric_v04.csv"
TR = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
SRC = {
    "nbs514_expansion": ROOT / "data/raw/nbs514_expansion/expansion_observations.csv",
    "open_data_1": ROOT / "data/raw/open_data_eps/eps_observations.csv",
    "open_data_2": ROOT / "data/raw/open_data_eps2/observations.csv",
    "pubchem_view": ROOT / "data/raw/pubchem_eps/pugview_eps.csv",
}
COLS = ["inchikey", "name", "smiles", "t_k", "epsilon", "frequency_mhz", "phase",
        "component_count", "source_url", "source_sha256", "license",
        "source_id", "retrieved_at_utc"]


def load_norm(path, src):
    d = pd.read_csv(path).rename(columns=str.lower)
    for c in COLS:
        if c not in d.columns:
            d[c] = np.nan
    d = d[COLS].copy()
    d["benchmark_source"] = src
    return d


def main():
    core = pd.read_csv(DIE)
    core_ik = set(core.inchikey.dropna())
    v1 = pd.read_csv(OUT / "nbs514_independent_benchmark_v1.csv")
    v1_ik = set(v1.inchikey.dropna())

    parts = []
    for src, p in SRC.items():
        d = load_norm(p, src)
        d["n_rows_raw"] = 1
        parts.append(d)
    al = pd.concat(parts, ignore_index=True)
    n_raw = len(al)
    # filters
    al = al[al.phase.astype(str).str.lower() == "liquid"]
    al = al[al.component_count == 1]
    al["frequency_mhz"] = pd.to_numeric(al.frequency_mhz, errors="coerce")
    al = al[(al.frequency_mhz.isna()) | (al.frequency_mhz == 0)]
    al = al[al.epsilon.between(1.0, 200.0)]
    al = al[~al.inchikey.isin(core_ik) & ~al.inchikey.isin(v1_ik)]
    al["t_k"] = pd.to_numeric(al.t_k, errors="coerce")
    al["dt_to_298"] = (al.t_k - 298.15).abs()
    al = al.sort_values(["inchikey", "dt_to_298"]).drop_duplicates("inchikey", keep="first")
    al = al.reset_index(drop=True)
    keep_cols = ["inchikey", "name", "smiles", "t_k", "epsilon", "frequency_mhz",
                 "phase", "component_count", "benchmark_source", "source_url",
                 "source_sha256", "license", "source_id", "retrieved_at_utc"]
    al[keep_cols].to_csv(OUT / "nbs514_open_benchmark_v2.csv", index=False)

    summary = {
        "schema": "innov1.benchmark_v2/v1",
        "n_rows_raw": int(n_raw),
        "n_molecules_v2": int(len(al)),
        "by_source": al.benchmark_source.value_counts().to_dict(),
        "T_range": [float(al.t_k.min()), float(al.t_k.max())],
        "epsilon_range": [float(al.epsilon.min()), float(al.epsilon.max())],
        "epsilon_median": float(al.epsilon.median()),
        "n_sources_urls": int(al.source_url.nunique()),
        "licenses": al.license.fillna("NA").value_counts().head(8).to_dict(),
        "static_rule": "frequency_mhz NaN or 0; nonzero frequency excluded",
        "independence": {
            "nbs514_expansion": "same NBS Circ. 514 compilation, NEW molecules vs CORE and v1",
            "open_data_1/2": "CC-BY open-literature extraction (W17); primary-source independence "
                             "vs CORE not fully verified",
            "pubchem_view": "PubChem PUG-View compilation; secondary source",
        },
        "n_overlap_with_core_or_v1": 0,
        "status": "BENCHMARK_V2_CANDIDATE",
    }
    (OUT / "nbs514_open_benchmark_v2.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    # ---- M0 (trained on n=79) external evaluation ----
    tr = pd.read_csv(TR)
    die = pd.read_csv(DIE).drop_duplicates("inchikey").set_index("inchikey")
    tr["smiles"] = tr.inchikey.map(die.smiles)
    tr = tr.dropna(subset=["smiles"])
    _, Xtr_s, _ = desc(tr.smiles.tolist())
    Xtr = np.hstack([Xtr_s, tr.T_K.to_numpy(float)[:, None]])
    ytr = tr.epsilon.to_numpy(float)

    v = al.copy()
    v["family"] = [family(s) for s in v.smiles]
    train_fams = set(family(s) for s in tr.smiles)
    _, Xv_s, bad = desc(v.smiles.tolist())
    valid = ~np.isnan(Xv_s).any(axis=1)
    v = v[valid].reset_index(drop=True)
    Xv = np.hstack([Xv_s[valid], v.t_k.to_numpy(float)[:, None]])
    pred = fit_predict(Xtr, ytr, Xv).ravel()
    v["eps_pred_M0"] = pred
    v["abs_err"] = np.abs(pred - v.epsilon.to_numpy(float))
    v["seen_family"] = v.family.isin(train_fams)
    v[["inchikey", "name", "smiles", "t_k", "epsilon", "family", "benchmark_source",
       "seen_family", "eps_pred_M0", "abs_err"]].to_csv(
        OUT / "m0_on_benchmark_v2_predictions.csv", index=False)

    acc = v[v.seen_family]; rej = v[~v.seen_family]
    res = {
        "schema": "innov1.m0_benchmark_v2/v1",
        "n_train": int(len(tr)), "n_test": int(len(v)),
        "n_invalid_smiles": int(bad),
        "MAE": float(v.abs_err.mean()), "RMSE": float(np.sqrt((v.abs_err ** 2).mean())),
        "bias": float((v.eps_pred_M0 - v.epsilon).mean()),
        "by_source_MAE": v.groupby("benchmark_source").abs_err.mean().to_dict(),
        "by_family_n": v.family.value_counts().to_dict(),
        "by_family_MAE": v.groupby("family").abs_err.mean().round(2).to_dict(),
        "family_gate": {
            "n_accept": int(len(acc)), "n_reject": int(len(rej)),
            "coverage": float(len(acc) / len(v)),
            "MAE_accept_all": float(v.abs_err.mean()),
            "MAE_accept": float(acc.abs_err.mean()) if len(acc) else None,
            "MAE_reject": float(rej.abs_err.mean()) if len(rej) else None,
            "share_err_gt_10_accept_all": float((v.abs_err > 10).mean()),
            "share_err_gt_10_accept": float((acc.abs_err > 10).mean()) if len(acc) else None,
            "max_err_accept": float(acc.abs_err.max()) if len(acc) else None,
            "rejected_families": sorted(rej.family.unique().tolist()),
        },
        "n_negative_predictions": int((v.eps_pred_M0 < 0).sum()),
        "worst_10": v.nlargest(10, "abs_err")[["name", "smiles", "epsilon", "eps_pred_M0",
                                                "abs_err", "family"]].to_dict(orient="records"),
    }
    (OUT / "m0_on_benchmark_v2.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1, ensure_ascii=False)[:2000])
    print(json.dumps({k: v2 for k, v2 in res.items() if k not in ("worst_10",)}, indent=1, ensure_ascii=False)[:4000])


if __name__ == "__main__":
    main()
