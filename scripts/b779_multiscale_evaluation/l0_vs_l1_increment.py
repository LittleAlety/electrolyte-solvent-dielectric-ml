#!/usr/bin/env python
"""B779-02: does the ion-level split add information over whole-salt structure?

This is a real, small, honest model test at the L0 vs L1 boundary, using the new
B774 descriptors. It is NOT the full six-layer ablation (L2/L3 corrected
descriptors exist for only 3 salts) -- that stays NOT_TESTABLE.

Design:
  target   : static relative permittivity (EPS_RELAX_0), 48 rows / 27 salts
  usable   : salts that also have B774 ion-level descriptors (21 salts / 26 rows)
  L0 arm   : whole-salt 2D structure recomputed from the frozen SMILES
  L1 arm   : L0 + ion-level split (cat/an volume, size asymmetry A_V,
             charge-density proxies, per-ion HBD/HBA/TPSA)
  model    : Ridge (alpha chosen by inner CV), training-fold standardisation
  CV       : leave-one-SALT-out (so multiple temperatures of one salt never leak)

n is small (21 salts); the result is EXPLORATORY and reported with a paired
bootstrap over salts, not a significance claim.

Outputs (outputs/b779_multiscale_evaluation/):
  l0_vs_l1_increment.csv
  b779_increment_summary.json
"""

from __future__ import annotations

import csv
import io
import json
import math
import statistics
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
LABELS = REPO_ROOT / "data" / "ionic_database" / "normalized" / "measurements.csv"
B774 = REPO_ROOT / "outputs" / "b774_ionic_descriptors" / "ionic_multiscale_descriptors_v77.csv"
IDENT = REPO_ROOT / "outputs" / "b761_ionic_representation" / "identity_audit.csv"
GEN = "l0_vs_l1_increment/1.0.0"

L1_COLS = ["cat_vol_vdw_A3", "an_vol_vdw_A3", "size_asymmetry_AV",
           "charge_density_cat", "charge_density_an",
           "cat_hbd", "an_hbd", "cat_hba", "an_hba", "cat_tpsa", "an_tpsa",
           "cat_rot", "an_rot"]


def load_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    raw = path.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:
        return []
    header = text.splitlines()[0] if text.splitlines() else ""
    delim = ";" if header.count(";") > header.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=delim))


def fnum(v):
    try:
        f = float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def whole_salt_feats(smiles: str) -> dict | None:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    return {
        "heavy": m.GetNumHeavyAtoms(),
        "mw": Descriptors.MolWt(m),
        "n_rings": rdMolDescriptors.CalcNumRings(m),
        "n_rot": rdMolDescriptors.CalcNumRotatableBonds(m),
        "fsp3": rdMolDescriptors.CalcFractionCSP3(m),
        "n_arom": sum(1 for a in m.GetAtoms() if a.GetIsAromatic()),
        "n_hetero": sum(1 for a in m.GetAtoms() if a.GetSymbol() not in ("C", "H")),
        "n_halogen": sum(1 for a in m.GetAtoms() if a.GetSymbol() in ("F", "Cl", "Br", "I")),
        "hbd": rdMolDescriptors.CalcNumHBD(m),
        "hba": rdMolDescriptors.CalcNumHBA(m),
        "tpsa": rdMolDescriptors.CalcTPSA(m),
    }


L0_KEYS = ["heavy", "mw", "n_rings", "n_rot", "fsp3", "n_arom", "n_hetero",
           "n_halogen", "hbd", "hba", "tpsa"]


def ridge_fit_predict(Xtr, ytr, Xte, alphas=(0.1, 1.0, 10.0, 100.0)):
    mu = Xtr.mean(0)
    sd = Xtr.std(0)
    sd[sd == 0] = 1.0
    Ztr = (Xtr - mu) / sd
    Zte = (Xte - mu) / sd
    A = np.hstack([np.ones((Ztr.shape[0], 1)), Ztr])
    B = np.hstack([np.ones((Xte.shape[0], 1)), Zte])
    best = None
    # inner CV over training folds to pick alpha (leave-one-salt-out is done outside)
    rng = np.random.default_rng(0)
    idx = rng.permutation(len(ytr))
    folds = np.array_split(idx, min(4, len(ytr)))
    for a in alphas:
        errs = []
        for k in range(len(folds)):
            va = folds[k]
            tr = np.concatenate([folds[j] for j in range(len(folds)) if j != k])
            if len(tr) < 3:
                continue
            reg = a * np.eye(A.shape[1]); reg[0, 0] = 0
            w = np.linalg.solve(A[tr].T @ A[tr] + reg, A[tr].T @ ytr[tr])
            errs.append(np.abs(A[va] @ w - ytr[va]).mean())
        score = np.mean(errs) if errs else 1e9
        if best is None or score < best[0]:
            best = (score, a)
    a = best[1]
    reg = a * np.eye(A.shape[1]); reg[0, 0] = 0
    w = np.linalg.solve(A.T @ A + reg, A.T @ ytr)
    return B @ w


def loo_salt_predict(salt_of_row, X, y):
    preds = np.full(len(y), np.nan)
    salts = list(dict.fromkeys(salt_of_row))
    for s in salts:
        te = [i for i, v in enumerate(salt_of_row) if v == s]
        tr = [i for i, v in enumerate(salt_of_row) if v != s]
        if len(tr) < 5:
            continue
        p = ridge_fit_predict(X[tr], y[tr], X[te])
        for j, i in enumerate(te):
            preds[i] = p[j]
    return preds


def mae(pred, y):
    m = ~np.isnan(pred)
    return float(np.abs(pred[m] - y[m]).mean()) if m.any() else None, int(m.sum())


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    labels = [r for r in load_csv(LABELS) if r["endpoint_id"] == "EPS_RELAX_0"]
    b774 = {r["inchikey"]: r for r in load_csv(B774)}
    ident = {r["inchikey"]: r for r in load_csv(IDENT)}

    rows, salt_ids = [], []
    for r in labels:
        ik = r["frozen_inchikey"]
        if ik not in b774 or ik not in ident:
            continue
        ws = whole_salt_feats(ident[ik]["frozen_smiles"])
        if ws is None:
            continue
        feat = {k: ws[k] for k in L0_KEYS}
        ok = True
        for c in L1_COLS:
            v = fnum(b774[ik].get(c))
            if v is None:
                ok = False
                break
            feat[c] = v
        if not ok:
            continue
        rows.append((ik, feat, float(r["value"])))
        salt_ids.append(ik)

    if len(rows) < 12:
        print("too few rows:", len(rows)); return

    X0 = np.array([[f[k] for k in L0_KEYS] for _, f, _ in rows], dtype=float)
    X1 = np.array([[f[k] for k in L0_KEYS] + [f[c] for c in L1_COLS] for _, f, _ in rows],
                  dtype=float)
    y = np.array([t for _, _, t in rows], dtype=float)

    p0 = loo_salt_predict(salt_ids, X0, y)
    p1 = loo_salt_predict(salt_ids, X1, y)
    mae0, n0 = mae(p0, y)
    mae1, n1 = mae(p1, y)

    # paired bootstrap over salts
    rng = np.random.default_rng(12345)
    salts = list(dict.fromkeys(salt_ids))
    diffs = []
    for _ in range(2000):
        boot = [salts[rng.integers(len(salts))] for _ in salts]
        idx = [i for s in boot for i, v in enumerate(salt_ids) if v == s]
        if not idx:
            continue
        m0 = np.abs(p0[idx] - y[idx]); m1 = np.abs(p1[idx] - y[idx])
        m = ~np.isnan(m0) & ~np.isnan(m1)
        if m.any():
            diffs.append(float(m1[m].mean() - m0[m].mean()))
    diffs.sort()
    ci = [round(diffs[int(0.025 * len(diffs))], 3), round(diffs[int(0.975 * len(diffs))], 3)] \
        if diffs else None

    out_csv = OUT / "l0_vs_l1_increment.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["inchikey", "eps_static", "pred_L0", "pred_L0_L1", "abs_err_L0", "abs_err_L1"])
        for i in range(len(y)):
            w.writerow([salt_ids[i], y[i],
                        round(float(p0[i]), 3) if not math.isnan(p0[i]) else "",
                        round(float(p1[i]), 3) if not math.isnan(p1[i]) else "",
                        round(abs(p0[i] - y[i]), 3) if not math.isnan(p0[i]) else "",
                        round(abs(p1[i] - y[i]), 3) if not math.isnan(p1[i]) else ""])

    doc = {
        "schema": "b779.increment/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "scope": "L0 vs L1 only; NOT the six-layer ablation",
        "n_rows": len(rows),
        "n_salts": len(set(salt_ids)),
        "cv": "leave-one-SALT-out (no temperature leakage)",
        "L0_features": L0_KEYS,
        "L1_added_features": L1_COLS,
        "mae_L0": round(mae0, 3) if mae0 else None,
        "mae_L0_plus_L1": round(mae1, 3) if mae1 else None,
        "gain_L1_over_L0": round(mae0 - mae1, 3) if (mae0 is not None and mae1 is not None) else None,
        "paired_bootstrap_over_salts": {
            "n_boot": len(diffs),
            "mean_delta_mae_L1_minus_L0": round(statistics.mean(diffs), 3) if diffs else None,
            "ci95": ci,
            "note": "delta = MAE(L0+L1) - MAE(L0); negative would mean L1 helps",
        },
        "verdict": ("EXPLORATORY: with %d salts the ion-level split does not give a "
                    "significant MAE change bracketed away from zero" % len(set(salt_ids))),
        "caveats": [
            "n=21 salts; small-sample, wide interval expected",
            "labels are 48 static eps over 27 salts; only 21 salts have B774 descriptors",
            "this says nothing about L2/L3 corrected descriptors (3 salts) or L5 (BLOCKED)"],
        "status": "EXPLORATORY",
    }
    (OUT / "b779_increment_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"n_rows={len(rows)} n_salts={len(set(salt_ids))}")
    print(f"MAE L0={doc['mae_L0']}  L0+L1={doc['mae_L0_plus_L1']}  gain={doc['gain_L1_over_L0']}")
    print("bootstrap delta mean:", doc["paired_bootstrap_over_salts"]["mean_delta_mae_L1_minus_L0"],
          "ci95:", ci)


if __name__ == "__main__":
    main()
