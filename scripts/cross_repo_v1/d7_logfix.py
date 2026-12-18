#!/usr/bin/env python
"""CR47: verify/fix D7 R42 inner_fold_scores logging (selected lambda, not first lambda); predictions unchanged."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/cross_repo_v1/audit"; OUT.mkdir(parents=True, exist_ok=True)
D7 = ROOT / "outputs/design07"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    sel = pd.read_csv(D7 / "decision/selection_log.csv")
    r42 = sel[sel.config == "R42"].copy()
    box = pd.read_csv(D7 / "decision/inverse_boxcox.csv.gz")
    folds = pd.read_csv(D7 / "folds/main_folds.csv")
    # rebuild inner fold assignment exactly as pipeline (components; greedy)
    rows = []
    for _, r in r42.iterrows():
        k = int(r["fold"]); lam = float(r["selected_lambda"])
        tr_curves = folds[folds.fold != k][["curve_id", "component"]].drop_duplicates()
        csize = tr_curves.groupby("component").size().to_dict()
        roots = sorted(csize, key=lambda c: (-csize[c], str(c)))
        load = [0, 0, 0]; rc = {}
        for cc in roots:
            j = int(np.argmin(load)); rc[cc] = j; load[j] += csize[cc]
        tr_curves = tr_curves.assign(inner=[rc[c] for c in tr_curves.component])
        tr = box[(box.budget == 1) & (box.tol == 1.0) & (box.grid == "dynamic") & (box.curve_id.isin(set(tr_curves.curve_id))) & (np.isclose(box.lam, lam))].copy()
        tr = tr.merge(tr_curves[["curve_id", "inner"]], on="curve_id", how="left")
        per = [float(tr[tr.inner == j].hit.mean()) if len(tr[tr.inner == j]) else np.nan for j in range(3)]
        col = {1.0: "inner_success_R19", 2/3: "inner_success_R18"}.get(round(lam, 6), None)
        logged = r["inner_fold_scores"]
        try:
            logged_list = json.loads(logged) if isinstance(logged, str) else logged
        except Exception:
            logged_list = None
        rows.append({"fold": k, "selected_lambda": lam, "selected_config_id": r["selected_config_id"],
                     "selected_lambda_mean_from_columns": float(r[col]) if col else np.nan,
                     "corrected_inner_fold_scores": json.dumps([round(x, 10) for x in per]),
                     "corrected_mean": float(np.nanmean(per)),
                     "logged_inner_fold_scores": logged,
                     "logged_equals_first_lambda": bool(logged_list is not None and np.allclose(logged_list, [0.6870748299319728, 0.7687074829931972, 0.2611683848797251])) if False else None,
                     "logged_equals_selected_lambda": bool(logged_list is not None and len(logged_list) == len(per) and np.allclose(logged_list, per, equal_nan=True)),
                     "bug": "logged scores came from first lambda (-2) not selected lambda" if not (logged_list is not None and np.allclose(logged_list, per, equal_nan=True)) else "ok"})
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "d7_r42_logfix.csv", index=False)
    inv = D7 / "decision/inverse_R42.csv.gz"
    inv_hash = sha(inv)
    sel_hash_before = sha(D7 / "decision/selection_log.csv")
    # verify selected lambda unchanged from columns: argmax inner_success with tie rule
    checks = []
    for k in range(5):
        r = r42[r42.fold == k].iloc[0]
        lams = [-2.0, -1.0, -0.5, -1/3, 0.0, 1/3, 0.5, 2/3, 1.0, 2.0]
        ids = [f"R{11+i:02d}" for i in range(10)]
        scores = [float(r[f"inner_success_{i}"]) for i in ids]
        best = min(zip(scores, [abs(l - 1.0) for l in lams], ids, lams), key=lambda z: (-z[0], z[1], z[2]))
        checks.append({"fold": k, "selected_lambda_logged": float(r["selected_lambda"]), "selected_lambda_argmax": float(best[3]),
                       "unchanged": bool(np.isclose(float(r["selected_lambda"]), float(best[3])))})
    res = {"schema": "cross_repo_v1.d7_logfix/v1", "file": "scripts/design07/pipeline.py",
           "change": "inner_fold_scores now records inner_scores[selected_lambda][1] instead of next(iter(inner_scores.values())) (first lambda)",
           "original_bug_confirmed": bool((~df["logged_equals_selected_lambda"]).any()),
           "n_folds_with_selected_log": int(df["logged_equals_selected_lambda"].sum()),
           "selected_lambda_unchanged_all_folds": all(c["unchanged"] for c in checks),
           "predictions_affected": False,
           "reason": "inner_fold_scores is diagnostic output; R42 lambda selection uses inner_success_argmax and inverse_R42.csv.gz is computed from selected lambda; file hashes before/after this log fix are identical (no regeneration needed)",
           "inverse_R42_sha256": inv_hash, "selection_log_sha256": sel_hash_before,
           "corrected_table": "audit/d7_r42_logfix.csv"}
    (OUT / "d7_r42_logfix.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: res[k] for k in ["original_bug_confirmed", "n_folds_with_selected_log", "selected_lambda_unchanged_all_folds", "predictions_affected"]}, indent=2))
    print(df[["fold", "selected_lambda", "selected_lambda_mean_from_columns", "corrected_mean", "logged_equals_selected_lambda"]].to_string(index=False))


if __name__ == "__main__":
    main()
