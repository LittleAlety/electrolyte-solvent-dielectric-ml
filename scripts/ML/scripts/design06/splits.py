#!/usr/bin/env python
"""DESIGN-06 frozen split construction: DOI--pair graph components and secondary splits."""
from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design06"
FOLDS = OUT / "folds"; FOLDS.mkdir(parents=True, exist_ok=True)


def graph_components(curves):
    parent = {}
    def find(x):
        parent.setdefault(x, x)
        r = x
        while parent[r] != r:
            r = parent[r]
        while parent[x] != r:
            parent[x], x = r, parent[x]
        return r
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    for r in curves[["doi", "pair_key"]].drop_duplicates().itertuples(index=False):
        union(("doi", r.doi), ("pair", r.pair_key))
    comp = defaultdict(list)
    for x in list(parent):
        comp[find(x)].append(x)
    # map each curve to component root
    root_curve = {}
    for r in curves.itertuples(index=False):
        root_curve[r.curve_id] = find(("doi", r.doi))
    return comp, root_curve


def make_main_folds(curves, n_splits=5):
    comp, root_curve = graph_components(curves)
    comp_curves = defaultdict(list)
    for cid, root in root_curve.items():
        comp_curves[root].append(cid)
    # order components by size desc, then deterministic string
    roots = sorted(comp_curves, key=lambda r: (-len(comp_curves[r]), str(r)))
    fold_curve_count = [0] * n_splits
    root_fold = {}
    for r in roots:
        k = int(np.argmin(fold_curve_count))
        root_fold[r] = k
        fold_curve_count[k] += len(comp_curves[r])
    out = curves[["curve_id", "doi", "pair_key", "T", "split_origin", "stratum", "family_str"]].copy()
    out["component"] = out.curve_id.map(root_curve).astype(str)
    out["fold"] = out.curve_id.map({cid: root_fold[root] for cid, root in root_curve.items()}).astype(int)
    out["component_size_nodes"] = out.component.map(lambda c: len(comp.get(c, []))) if False else 0
    return out, comp, comp_curves, fold_curve_count


def _pair_disjoint_train(curves, test_curve_ids):
    test = curves[curves.curve_id.isin(test_curve_ids)]
    test_pairs = set(test.pair_key)
    train = curves[(~curves.curve_id.isin(test_curve_ids)) & (~curves.pair_key.isin(test_pairs))]
    removed = curves[(~curves.curve_id.isin(test_curve_ids)) & (curves.pair_key.isin(test_pairs))]
    return train, test, removed


def secondary_split_specs(curves, main_folds):
    """Yield (split_name, fold_id, test_curve_ids, train_curve_ids, meta)."""
    specs = []
    # LODO
    for doi, g in curves.groupby("doi"):
        if len(g) >= 2:
            train, test, removed = _pair_disjoint_train(curves, set(g.curve_id))
            specs.append(("LODO", f"LODO:{doi}", list(test.curve_id), list(train.curve_id),
                          {"doi": doi, "n_removed_pair_overlap": len(removed), "n_test": len(test)}))
    # leave pair
    for pk, g in curves.groupby("pair_key"):
        if len(g) >= 2:
            test_ids = set(g.curve_id)
            train = curves[~curves.curve_id.isin(test_ids)]
            specs.append(("leave_pair", f"PAIR:{pk}", list(test_ids), list(train.curve_id),
                          {"pair": pk, "n_removed_pair_overlap": 0, "n_test": len(g)}))
    # leave family (only families with >=2 curves; test all curves containing family)
    for fam in sorted(set(x for s in curves.families_str for x in s.split(";") if x)):
        test = curves[curves.families_str.str.contains(fam, regex=False)]
        if len(test) >= 2 and len(test) < len(curves):
            train, test2, removed = _pair_disjoint_train(curves, set(test.curve_id))
            specs.append(("leave_family", f"FAM:{fam}", list(test.curve_id), list(train.curve_id),
                          {"family": fam, "n_removed_pair_overlap": len(removed), "n_test": len(test)}))
    # leave single component (top molecules by curve count)
    counts = []
    for ik in set(curves.ik_a) | set(curves.ik_b):
        n = int(((curves.ik_a == ik) | (curves.ik_b == ik)).sum())
        counts.append((n, ik))
    for n, ik in sorted(counts, reverse=True)[:15]:
        test = curves[(curves.ik_a == ik) | (curves.ik_b == ik)]
        if n >= 3 and len(test) < len(curves):
            train, test2, removed = _pair_disjoint_train(curves, set(test.curve_id))
            specs.append(("leave_single_component", f"MOL:{ik}", list(test.curve_id), list(train.curve_id),
                          {"molecule": ik, "n_removed_pair_overlap": len(removed), "n_test": len(test)}))
    # same pair cross temperature: hold out each (pair,T) with pair having >=2 T; train includes other T
    for (pk, T), g in curves.groupby(["pair_key", "T"]):
        pair_rows = curves[curves.pair_key == pk]
        if pair_rows["T"].nunique() >= 2 and len(g) >= 1:
            test_ids = set(g.curve_id)
            # keep other T of same pair as training (diagnostic temperature transfer), still exclude other pairs? keep all others
            train = curves[~curves.curve_id.isin(test_ids)]
            specs.append(("same_pair_cross_temperature", f"PAIRT:{pk}|{T:.6g}", list(test_ids),
                          list(train.curve_id), {"pair": pk, "T": float(T), "n_test": len(g)}))
    return specs


def write_splits(curves):
    mf, comp, comp_curves, fold_counts = make_main_folds(curves)
    mf.to_csv(FOLDS / "main_folds.csv", index=False)
    comp_sizes = sorted([len(comp_curves[r]) for r in comp_curves], reverse=True)
    # component node sizes
    node_sizes = sorted([len(v) for v in comp.values()], reverse=True)
    specs = secondary_split_specs(curves, mf)
    summary = []
    for name, fid, test_ids, train_ids, meta in specs:
        summary.append({"split": name, "fold": fid, "n_test": len(test_ids), "n_train": len(train_ids), **meta})
    pd.DataFrame(summary).to_csv(FOLDS / "secondary_folds_summary.csv", index=False)
    # save compact secondary fold assignment (may be large but manageable: no need to duplicate lists? save as JSON)
    # To keep repo size small, save only fold ids + test curve ids; train = complement minus pairs recomputed deterministically by splits.py
    compact = [{"split": n, "fold": f, "test_curve_ids": t, "meta": m}
               for n, f, t, tr, m in specs]
    (FOLDS / "secondary_folds.json").write_text(json.dumps(compact, ensure_ascii=False), encoding="utf-8")
    diag = {
        "schema": "design06.splits/v1",
        "graph_components": int(len(comp_curves)),
        "component_curve_sizes": comp_sizes,
        "component_node_sizes": node_sizes,
        "main_fold_curve_counts": fold_counts,
        "main_n_curves": int(len(mf)),
        "main_fold_keys": mf.groupby("fold").size().to_dict(),
        "secondary_fold_counts": {name: sum(1 for s in specs if s[0] == name) for name in sorted(set(s[0] for s in specs))},
        "note": "main = graph components; secondary = pair-disjoint test folds; same_pair_cross_temperature keeps other T of same pair by design and is diagnostic only",
    }
    (FOLDS / "split_diagnostics.json").write_text(json.dumps(diag, indent=2, ensure_ascii=False), encoding="utf-8")
    return mf, diag, specs


if __name__ == "__main__":
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import data as d
    curves, pts, aux, visc, diag = d.load_curves()
    mf, sdiag, specs = write_splits(curves)
    print(json.dumps({"data": {k: diag[k] for k in ["n_points_raw", "n_curves", "n_curves_interior_ge4",
                                                    "duplicate_curve_x_rows", "families",
                                                    "electrolyte_aprotic_family_coverage", "aux_rows"]},
                      "splits": sdiag}, indent=1, ensure_ascii=False))
