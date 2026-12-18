#!/usr/bin/env python3
"""WPB7 H701: does adding electronic-structure / coordination-response
descriptors improve leave-one-family-out (LOFO) prediction of D_coord?

Pre-registered criteria (docs/WPB7_PREREGISTRATION_20261216.md):
  baseline (a) = LOFO training-mean predictor
  baseline (b) = LOFO on donor_count + rotatable_bonds
  candidate (c)= (b) + HOMO/LUMO/gap (M, M_plus, LiM_plus, LiM_2plus) + Li
                 coordination (min Li-donor distance, #donors within 2.6 A)
  models       = linear regression and kNN(k=3) on standardised features
  PASS         = LOFO MAE of (c) <= 0.8 * LOFO MAE of (b) AND >= 2/3 of the
                 family folds are not worse.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs" / "physics_completion" / "wpb7_20261216"
TAB = REPO / "outputs" / "physics_completion" / "wpb5_extension_23_molecules_20261216.csv"
FEAT = OUT / "electronic_features.csv"
STATES = ("M", "M_plus", "LiM_plus", "LiM_2plus")


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def build_matrix() -> tuple:
    feats = {(r["molecule"], r["state"]): r for r in _read(FEAT)}
    rows = _read(TAB)
    names, families, y = [], [], []
    Xb, Xe = [], []
    for r in rows:
        m = r["molecule"]
        names.append(m)
        families.append(r["family"])
        y.append(float(r["D_coord"]))
        f = {s: feats[(m, s)] for s in STATES}
        base = [float(r["donor_count"]), float(r["rotatable_bonds"])]
        elec = base + [
            float(f["M"]["HOMO_eV"]), float(f["M"]["LUMO_eV"]),
            float(f["M_plus"]["HOMO_eV"]), float(f["M_plus"]["LUMO_eV"]),
            float(f["LiM_plus"]["HOMO_eV"]), float(f["LiM_plus"]["LUMO_eV"]),
            float(f["LiM_2plus"]["HOMO_eV"]), float(f["LiM_2plus"]["LUMO_eV"]),
            float(f["LiM_plus"]["Li_min_donor_A"]),
            float(f["LiM_2plus"]["Li_min_donor_A"]),
            float(f["LiM_plus"]["Li_n_donors_2p6"]),
            float(f["LiM_2plus"]["Li_n_donors_2p6"]),
        ]
        Xb.append(base)
        Xe.append(elec)
    return names, families, y, Xb, Xe


def _linfit(X, y):
    import numpy as np
    A = np.hstack([np.ones((len(X), 1)), np.array(X, dtype=float)])
    w, *_ = np.linalg.lstsq(A, np.array(y, dtype=float), rcond=None)
    return lambda Z: np.hstack([np.ones((len(Z), 1)),
                                np.array(Z, dtype=float)]) @ w


def _knnfit(X, y, k=3):
    import numpy as np
    X = np.array(X, dtype=float)
    mu = X.mean(0)
    sd = X.std(0)
    sd[sd == 0] = 1.0
    B = (X - mu) / sd
    y = np.array(y, dtype=float)

    def pred(Z):
        Z = (np.array(Z, dtype=float) - mu) / sd
        out = []
        for z in Z:
            d = ((B - z) ** 2).sum(1)
            idx = d.argsort()[:k]
            out.append(y[idx].mean())
        return np.array(out)
    return pred


def lofo(names, families, y, X, model) -> dict:
    preds = {}
    folds = sorted(set(families))
    fold_mae = {}
    for fam in folds:
        tr = [i for i, f in enumerate(families) if f != fam]
        te = [i for i, f in enumerate(families) if f == fam]
        if model == "mean":
            p = [sum(y[i] for i in tr) / len(tr)] * len(te)
        else:
            fit = _linfit([X[i] for i in tr], [y[i] for i in tr]) if model == "linear" \
                else _knnfit([X[i] for i in tr], [y[i] for i in tr])
            p = list(fit([X[i] for i in te]))
        mae = sum(abs(p[j] - y[te[j]]) for j in range(len(te))) / len(te)
        fold_mae[fam] = round(mae, 4)
        for j, i in enumerate(te):
            preds[names[i]] = round(float(p[j]), 6)
    overall = sum(abs(preds[names[i]] - y[i]) for i in range(len(y))) / len(y)
    return {"mae": round(overall, 6), "fold_mae": fold_mae,
            "pred": preds}


def main() -> int:
    names, families, y, Xb, Xe = build_matrix()
    res = {}
    for model in ("linear", "knn3"):
        res[model] = {
            "mean_a": lofo(names, families, y, Xb, "mean"),
            "base_b": lofo(names, families, y, Xb, model),
            "elec_c": lofo(names, families, y, Xe, model),
        }
    doc = {"schema": "wpb7_h701_lofo/v1",
           "n_molecules": len(y), "n_families": len(set(families)),
           "criteria": {"pass_ratio": 0.8, "fold_fraction": 2.0 / 3.0},
           "results": {}, "verdict": {}}
    for model, arms in res.items():
        a, b, c = arms["mean_a"]["mae"], arms["base_b"]["mae"], arms["elec_c"]["mae"]
        better = sum(1 for f in res[model]["elec_c"]["fold_mae"]
                     if res[model]["elec_c"]["fold_mae"][f]
                     <= res[model]["base_b"]["fold_mae"][f] + 1e-12)
        ratio = c / b if b else None
        ok = (ratio is not None and ratio <= 0.8
              and better >= (2.0 / 3.0) * len(res[model]["elec_c"]["fold_mae"]))
        doc["results"][model] = {"mae_mean_a": a, "mae_base_b": b,
                                 "mae_elec_c": c, "ratio_c_over_b": round(ratio, 4),
                                 "folds_not_worse": "%d/%d" % (
                                     better, len(res[model]["elec_c"]["fold_mae"]))}
        doc["verdict"][model] = "PASS" if ok else "FAIL"
    (OUT / "h701_lofo.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    print(json.dumps(doc["results"], indent=1))
    print(doc["verdict"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
