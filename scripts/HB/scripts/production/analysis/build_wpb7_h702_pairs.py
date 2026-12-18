#!/usr/bin/env python3
"""WPB7 H702: can the interval margin M_k predict whether a physical upgrade
changes the Top-k?

Step pairs (explicit, k=3, no fitting of k or h after seeing results):
  A. ensemble upgrade (main 12): before = single-conformer values, after =
     strict-ensemble values, for S_f / S_Li / D_coord (h = measured medians
     0.0456 / 0.0618 / 0.1074).
  B. method-setting pairs (WPB1 8-molecule audit set, ipv and ipa): 6 unordered
     setting pairs x 2 axes = 12 pairs (h = 0.0426 eV, the max paired
     AnFreq/NumFreq discrepancy = largest numerical source).
  C. vertical -> adiabatic relaxation (4 settings x 1) (h = 0.0426 eV).

Prediction rule (pre-registered): M_k > 0 -> predict "Top-k unchanged";
otherwise -> predict "Top-k changes".
Pass: >= 8 pairs, accuracy >= 80%, false-positive rate of predicted-unchanged
<= 10%.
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
LABELS = REPO / "outputs" / "physics_completion" / "ensembles" / "production_ensemble_labels.csv"
STRUCT = REPO / "outputs" / "physics_completion" / "ensembles" / "production_ensemble_structures.csv"
IP = REPO / "outputs" / "physics_completion" / "method_audit" / "wp1_audit_2026" / "ip_by_setting.csv"
H_AXIS = {"S_f": 0.0456, "S_Li": 0.0618, "D_coord": 0.1074}
H_NUM = 0.0426
K = 3


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def margin(values: dict, h: float, k: int) -> float:
    names = sorted(values, key=lambda n: -values[n])
    if len(names) <= k:
        return 0.0
    T = names[:k]
    return (min(values[n] - h for n in T)
            - max(values[n] + h for n in names[k:]))


def topk(values: dict, k: int) -> frozenset:
    return frozenset(sorted(values, key=lambda n: -values[n])[:k])


def main() -> int:
    lab = {(r["name"], r["state"]): float(r["g_ensemble_eh"])
           for r in _read(LABELS)}
    strc = {(r["name"], r["slot"]): float(r["g_single_eh"]) for r in _read(STRUCT)
            if r["status"] == "ready" and r["member_role"] == "primary"}
    main_names = sorted({k[0] for k in strc})
    pairs = []

    # A. ensemble upgrade on the main 12
    for axis, h in H_AXIS.items():
        before = {}
        after = {}
        for m in main_names:
            if axis == "D_coord":
                b = ((strc[(m, "LiM_2plus")] - strc[(m, "LiM_plus")])
                     - (strc[(m, "M_plus")] - strc[(m, "M")])) * 27.211386245988
                a = ((lab[(m, "LiM_2plus")] - lab[(m, "LiM_plus")])
                     - (lab[(m, "M_plus")] - lab[(m, "M")])) * 27.211386245988
            elif axis == "S_f":
                b = (strc[(m, "M_plus")] - strc[(m, "M")]) * 27.211386245988
                a = (lab[(m, "M_plus")] - lab[(m, "M")]) * 27.211386245988
            else:
                b = (strc[(m, "LiM_2plus")] - strc[(m, "LiM_plus")]) * 27.211386245988
                a = (lab[(m, "LiM_2plus")] - lab[(m, "LiM_plus")]) * 27.211386245988
            before[m] = b
            after[m] = a
        pairs.append({"source": "ensemble", "axis": axis, "before": before,
                      "after": after, "h": h})

    # B/C. method settings and vertical->adiabatic
    ips = _read(IP)
    names = [r["name"] for r in ips]
    for axis in ("ipv", "ipa"):
        for sa in range(1, 5):
            for sb in range(sa + 1, 5):
                before = {r["name"]: float(r["%s_S%d_ev" % (axis, sa)]) for r in ips}
                after = {r["name"]: float(r["%s_S%d_ev" % (axis, sb)]) for r in ips}
                pairs.append({"source": "method|%s|S%d->S%d" % (axis, sa, sb),
                              "axis": axis, "before": before, "after": after,
                              "h": H_NUM})
    for s in range(1, 5):
        before = {r["name"]: float(r["ipv_S%d_ev" % s]) for r in ips}
        after = {r["name"]: float(r["ipa_S%d_ev" % s]) for r in ips}
        pairs.append({"source": "relax|S%d" % s, "axis": "ipv->ipa",
                      "before": before, "after": after, "h": H_NUM})

    rows = []
    for p in pairs:
        M = margin(p["before"], p["h"], K)
        changed = topk(p["before"], K) != topk(p["after"], K)
        pred_change = M <= 0
        rows.append({"source": p["source"], "axis": p["axis"], "h": p["h"],
                     "M_k": round(M, 6), "pred_change": pred_change,
                     "actual_change": changed,
                     "correct": pred_change == changed})

    n = len(rows)
    correct = sum(r["correct"] for r in rows)
    pred_unchanged = [r for r in rows if not r["pred_change"]]
    fp = [r for r in pred_unchanged if r["actual_change"]]
    doc = {"schema": "wpb7_h702_pairs/v1", "k": K,
           "h_axis": H_AXIS, "h_num": H_NUM,
           "n_pairs": n,
           "accuracy": round(correct / n, 4),
           "n_pred_unchanged": len(pred_unchanged),
           "false_positive_rate": (round(len(fp) / len(pred_unchanged), 4)
                                   if pred_unchanged else None),
           "criteria": {"min_pairs": 8, "min_accuracy": 0.8,
                        "max_fp_rate": 0.1},
           "verdict": ("PASS" if (n >= 8 and correct / n >= 0.8
                                  and (len(pred_unchanged) == 0
                                       or len(fp) / len(pred_unchanged) <= 0.1))
                       else "FAIL"),
           "rows": rows}
    (OUT / "h702_pairs.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    print("n=%d accuracy=%.3f pred_unchanged=%d fp=%d verdict=%s"
          % (n, doc["accuracy"], doc["n_pred_unchanged"],
             len(fp), doc["verdict"]))
    for r in rows:
        if not r["correct"]:
            print("  wrong:", r)
    return 0


if __name__ == "__main__":
    sys.exit(main())
