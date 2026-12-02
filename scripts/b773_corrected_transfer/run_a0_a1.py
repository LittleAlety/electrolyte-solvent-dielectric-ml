#!/usr/bin/env python
"""B773-02: pre-registered A0 vs A1 ablation (executable now).

This runs the part of the A0-A6 protocol that needs no new DFT: A0 (whole-salt
structure) vs A1 (A0 + the HISTORICAL broken-geometry dipole/polarizability). A1
is a deliberate NEGATIVE control: B770 showed those dipoles come from exploded
geometries, so if A1 does not help (or hurts), that is exactly what a meaningless
descriptor should do -- and it validates the pre-registration's logic before the
corrected arms (A2-A6) exist.

Protocol frozen in A0_A6_PREREGISTRATION.md:
  salt-grouped LOO, Ridge (alpha by inner CV), training-fold standardisation,
  2000x salt-bootstrap paired CI, decision = help only if CI_upper < 0 AND
  |delta| > 1.0 dielectric unit.

Outputs (outputs/b773_corrected_transfer/):
  a0_a1_predictions.csv
  a0_a1_summary.json
"""

from __future__ import annotations

import csv
import io
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b773_corrected_transfer"
LABELS = REPO_ROOT / "data" / "ionic_database" / "normalized" / "measurements.csv"
LEDGER = REPO_ROOT / "outputs" / "b751_transfer" / "orca_acceptance_ledger.csv"
IDENT = REPO_ROOT / "outputs" / "b761_ionic_representation" / "identity_audit.csv"
GEN = "a0_vs_a1/1.0.0"
THRESHOLD = 1.0
L0_KEYS = ["heavy", "mw", "n_rings", "n_rot", "fsp3", "n_arom", "n_hetero",
           "n_halogen", "hbd", "hba", "tpsa"]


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
    h = text.splitlines()[0] if text.splitlines() else ""
    d = ";" if h.count(";") > h.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=d))


def fnum(v):
    try:
        f = float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def whole_salt_feats(smiles: str):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    return {
        "heavy": m.GetNumHeavyAtoms(), "mw": Descriptors.MolWt(m),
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


def ridge_fit_predict(Xtr, ytr, Xte, alphas=(0.1, 1.0, 10.0, 100.0)):
    mu, sd = Xtr.mean(0), Xtr.std(0)
    sd[sd == 0] = 1.0
    Ztr, Zte = (Xtr - mu) / sd, (Xte - mu) / sd
    A = np.hstack([np.ones((Ztr.shape[0], 1)), Ztr])
    B = np.hstack([np.ones((Xte.shape[0], 1)), Zte])
    rng = np.random.default_rng(0)
    idx = rng.permutation(len(ytr))
    folds = np.array_split(idx, min(4, len(ytr)))
    best = None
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


def loo_salt(salt_of, X, y):
    preds = np.full(len(y), np.nan)
    for s in dict.fromkeys(salt_of):
        te = [i for i, v in enumerate(salt_of) if v == s]
        tr = [i for i, v in enumerate(salt_of) if v != s]
        if len(tr) < 5:
            continue
        p = ridge_fit_predict(X[tr], y[tr], X[te])
        for j, i in enumerate(te):
            preds[i] = p[j]
    return preds


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    labels = [r for r in load_csv(LABELS) if r["endpoint_id"] == "EPS_RELAX_0"]
    led = {r["inchikey"]: r for r in load_csv(LEDGER)}
    ident = {r["inchikey"]: r for r in load_csv(IDENT)}

    rows, salt_of = [], []
    for r in labels:
        ik = r["frozen_inchikey"]
        if ik not in led or ik not in ident:
            continue
        ws = whole_salt_feats(ident[ik]["frozen_smiles"])
        dip = fnum(led[ik]["dipole_D"])
        alp = fnum(led[ik]["polarizability_au"])
        if ws is None or dip is None or alp is None:
            continue
        feat = [ws[k] for k in L0_KEYS] + [dip, alp]
        rows.append((ik, feat, float(r["value"])))
        salt_of.append(ik)
    if len(rows) < 12:
        print("too few rows", len(rows)); return

    X = np.array([f for _, f, _ in rows], dtype=float)
    y = np.array([t for _, _, t in rows], dtype=float)
    n0 = len(L0_KEYS)
    X0, X1 = X[:, :n0], X

    p0 = loo_salt(salt_of, X0, y)
    p1 = loo_salt(salt_of, X1, y)
    m = ~np.isnan(p0) & ~np.isnan(p1)
    mae0 = float(np.abs(p0[m] - y[m]).mean())
    mae1 = float(np.abs(p1[m] - y[m]).mean())
    delta = mae1 - mae0

    rng = np.random.default_rng(7)
    salts = list(dict.fromkeys(salt_of))
    boots = []
    for _ in range(2000):
        pick = [salts[rng.integers(len(salts))] for _ in salts]
        idx = [i for s in pick for i, v in enumerate(salt_of) if v == s]
        if not idx:
            continue
        mm = [i for i in idx if m[i]]
        if not mm:
            continue
        d = np.abs(p1[mm] - y[mm]).mean() - np.abs(p0[mm] - y[mm]).mean()
        boots.append(float(d))
    boots.sort()
    ci = [round(boots[int(0.025 * len(boots))], 3), round(boots[int(0.975 * len(boots))], 3)] \
        if boots else None

    helps = (ci is not None and ci[1] < 0 and abs(delta) > THRESHOLD)
    verdict = ("A1_helps" if helps else "NOT_DISTINGUISHABLE_FROM_NOISE")

    with (OUT / "a0_a1_predictions.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["inchikey", "eps_static", "pred_A0", "pred_A1", "abs_err_A0", "abs_err_A1"])
        for i in range(len(y)):
            w.writerow([salt_of[i], y[i],
                        round(float(p0[i]), 3) if not math.isnan(p0[i]) else "",
                        round(float(p1[i]), 3) if not math.isnan(p1[i]) else "",
                        round(abs(p0[i] - y[i]), 3) if not math.isnan(p0[i]) else "",
                        round(abs(p1[i] - y[i]), 3) if not math.isnan(p1[i]) else ""])

    doc = {
        "schema": "b773.a0_a1/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "design": "pre-registered A0 (structure) vs A1 (structure + HISTORICAL broken dipole/alpha)",
        "n_rows": len(rows), "n_salts": len(set(salt_of)),
        "cv": "leave-one-salt-out",
        "mae_A0": round(mae0, 3), "mae_A1": round(mae1, 3),
        "delta_mae_A1_minus_A0": round(delta, 3),
        "paired_salt_bootstrap_ci95": ci,
        "threshold": THRESHOLD,
        "verdict": verdict,
        "interpretation": ("A1 uses the historically RECORDED dipole/polarizability, which "
                           "B770 showed come from exploded geometries. If A1 does not help "
                           "(verdict NOT_DISTINGUISHABLE), it confirms the historical "
                           "electronic descriptors were uninformative -- exactly the negative "
                           "control this pre-registration intended. It is NOT evidence about "
                           "corrected descriptors (A2-A6), which need B772."),
        "caveat": f"n={len(set(salt_of))} salts; small-sample; this is the A0/A1 arm only",
        "status": "EXECUTED_A0_A1_ONLY",
    }
    (OUT / "a0_a1_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"n_rows={len(rows)} n_salts={len(set(salt_of))}")
    print(f"MAE A0={mae0:.3f}  A1={mae1:.3f}  delta={delta:+.3f}")
    print(f"bootstrap CI95={ci}  threshold={THRESHOLD}")
    print("verdict:", verdict)


if __name__ == "__main__":
    main()
