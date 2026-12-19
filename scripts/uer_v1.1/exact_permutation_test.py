#!/usr/bin/env python3
"""Exact permutation test for the rank association |DE_ex| vs dielectric |dev|.

For n <= 9 the full n! permutation distribution is enumerated exactly (no
asymptotic approximation), which is the correct small-sample test that the
review asked for. Also reports the number of pairs sharing a common component
(formamide), because that breaks independence.
"""
from __future__ import annotations
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

WS = Path(__file__).resolve().parents[4]
EVID = WS / "08_evidence/07_分子间相互作用"


def spearman(x, y) -> float:
    rx, ry = rankdata(x), rankdata(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    den = np.sqrt((rx**2).sum() * (ry**2).sum())
    return float((rx * ry).sum() / den) if den else 0.0


def main() -> int:
    f = EVID / "U11_C10_SYNERGY_VS_NONIDEALITY.csv"
    if not f.exists():
        print("missing", f); return 1
    d = pd.read_csv(f).dropna(subset=["dev_mean"])
    d["abs_ex"] = d["synergy_kcal"].abs()
    n = len(d)
    if n < 3:
        print(f"only {n} usable pairs"); return 1
    rho = spearman(d["abs_ex"].values, d["dev_mean"].values)

    if n <= 9:
        ys = d["dev_mean"].values
        cnt = 0; tot = 0; extreme = 0
        for perm in itertools.permutations(range(n)):
            r = spearman(d["abs_ex"].values, ys[list(perm)])
            tot += 1
            if abs(r) >= abs(rho) - 1e-12:
                extreme += 1
        p_exact = extreme / tot
        method = f"exact full permutation ({tot} permutations)"
    else:
        rng = np.random.default_rng(20261219)
        ys = d["dev_mean"].values
        B = 200000; extreme = 0
        for _ in range(B):
            r = spearman(d["abs_ex"].values, rng.permutation(ys))
            if abs(r) >= abs(rho) - 1e-12:
                extreme += 1
        p_exact = extreme / B
        method = f"Monte-Carlo permutation ({B})"

    shared = d["pair"].str.split("+").explode().value_counts()
    common = shared[shared > 1].to_dict()

    out = {
        "schema": "uer.u11_c10_permutation_test/1.0",
        "n_pairs": int(n),
        "pairs": d["pair"].tolist(),
        "spearman_rho_abs_exchange_vs_dev": round(rho, 4),
        "test": method,
        "p_value_two_sided": round(p_exact, 4),
        "independence_warning": {
            "shared_components": common,
            "note": ("pairs sharing a common component are not independent; treat the "
                      "p-value as descriptive. With formamide in several pairs the "
                      "effective number of independent systems is smaller than n."),
        },
        "interpretation": ("hypothesis-generating only; do not report as a validated "
                            "association until independent systems and the L0-vs-L1 "
                            "information-gain test (H-U11-01) are done"),
    }
    (EVID / "U11_C10_PERMUTATION_TEST.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
