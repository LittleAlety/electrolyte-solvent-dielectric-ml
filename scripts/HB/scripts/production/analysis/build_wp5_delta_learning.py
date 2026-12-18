"""WP5 v3 -- Delta-learning: direct S_Li prediction vs shift learning.

The plan (v3.0 §13.1) asks for one comparison, run under IDENTICAL conditions:

    direct :  P_hat(S_Li)      = f(X)             target = S_Li
    shift  :  delta_hat_coord  = f(X),  P_hat(S_Li) = S_f + delta_hat
              target = S_Li - S_f  (the coordination shift, NOT the bare Li
              two-state difference -- that difference IS S_Li)

Both models therefore see the same features, the same folds, the same frozen
hyper-parameters and the same (zero) tuning budget.  The only thing that differs
is the parameterisation of the target.

FROZEN DECISIONS (declared before any result was computed)
----------------------------------------------------------
* models: the three predictors frozen in ``wp5_formal_models`` (ridge_std,
  krr_rbf, gpr_rbf) with their frozen hyper-parameters.  No tuning, no model
  added because a result looks bad.
* feature sets: ``X0`` = the 12 label-free week7 descriptors; ``X0+X1`` adds the
  four free-molecule DFT redox proxies (p1_ox, p1_red, p2_ox, p2_red), i.e. the
  information available AFTER the free label was paid for (v3.0 §13.1).
* information variants:
      ``matched``            -- both models receive S_f as a feature, so the
                                comparison isolates the target parameterisation;
      ``direct_no_baseline`` -- direct does NOT receive S_f while shift still
                                uses it.  This is the naive framing; it is
                                reported only as a sensitivity, because the two
                                arms then differ in information, not only in
                                parameterisation.
* splits (the molecule is the unit; every state/conformer of a molecule is in
  the same fold BY CONSTRUCTION because the label row is one row per molecule):
      random          -- repeated 4-fold, 10 repeats, sha256-derived seeds;
      group_scaffold  -- leave-one-skeleton-class-out (4 frozen classes);
      lofo            -- leave-one-chemical-family-out (8 families).
* cohorts: ``all12`` (every molecule with a label; limited/provisional pairs stay
  in and are flagged) and ``qc10`` (both legs accepted -- the confirmatory pool).

Outputs:
    active_learning/wp5_v3/delta_learning.csv
    active_learning/wp5_v3/delta_learning_index.json

``--check`` recomputes in memory and byte-compares.
"""
from __future__ import annotations

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (仓库根 + scripts/production/* 注册到 sys.path)

import argparse
import csv
import hashlib
import io
import json
import math
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
import sys as _sys
_sys.path.insert(0, str(HERE))

from build_wp5_uncertainty import (  # noqa: E402
    best_selected_regret, kendall_tau_b, set_mean_regret, spearman_rho, topk,
)
from wp5_formal_models import PREDICTORS, model_contract  # noqa: E402

REPO = _paths.REPO_ROOT
PC = REPO / "outputs" / "physics_completion"
TARGET_POOL = PC / "active_learning" / "blind_replay" / "target_pool_AB.csv"
FEATURES = REPO / "outputs" / "week7" / "features_core.csv"
OUTDIR = PC / "active_learning" / "wp5_v3"
OUT_CSV = OUTDIR / "delta_learning.csv"
OUT_INDEX = OUTDIR / "delta_learning_index.json"

X0_COLUMNS = ("mw", "donor_count", "n_heavy", "rotatable_bonds", "tpsa",
              "is_cyclic", "has_fluorine", "p0_ox_ev", "p0_red_ev",
              "hl_gap_ev", "dipole_debye", "aux_alpha_bohr3")
X1_COLUMNS = ("p1_ox_ev", "p1_red_ev", "p2_ox_ev", "p2_red_ev")

MODELS = ("ridge_std", "krr_rbf", "gpr_rbf")
SPLITS = ("random", "group_scaffold", "lofo")
VARIANTS = ("matched", "direct_no_baseline")
FEATURE_SETS = ("X0", "X0+X1")
COHORTS = ("all12", "qc10")

RANDOM_FOLDS = 4
RANDOM_REPEATS = 10
RANDOM_SEED = 20261126

#: FROZEN skeleton classes for the group/scaffold split (declared, not fitted).
SKELETON_CLASS = {
    "DEC": "carbonate", "DMC": "carbonate", "EMC": "carbonate",
    "EC": "carbonate", "PC": "carbonate",
    "DME": "ether_ester", "DOL": "ether_ester", "GBL": "ether_ester",
    "SL": "sulfur", "DMSO": "sulfur",
    "AN": "hetero_n_p", "TMP": "hetero_n_p",
}


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _stable_seed(*parts) -> int:
    key = "|".join(str(p) for p in parts)
    return int.from_bytes(hashlib.sha256(key.encode("utf-8")).digest()[:8], "big")


def load_pool(cohort: str) -> list[dict]:
    """Rows for task B (the Li target) with features, S_f, S_Li and the shift."""
    feats = {r["name"]: r for r in _read(FEATURES)}
    rows = []
    for r in _read(TARGET_POOL):
        if r["task"] != "B":
            continue
        if cohort == "qc10" and r.get("qc_complete_pair") != "True":
            continue
        name = r["name"]
        s_f, s_li = _f(r.get("label_S_f_ev")), _f(r.get("label_S_Li_ev"))
        if s_f is None or s_li is None or name not in feats:
            continue
        f = feats[name]
        rows.append({
            "name": name,
            "family": f["family"],
            "skeleton": SKELETON_CLASS.get(name, "other"),
            "S_f": s_f,
            "S_Li": s_li,
            "D": s_li - s_f,
            "x0": [_f(f[c]) for c in X0_COLUMNS],
            "x1": [_f(f[c]) for c in X1_COLUMNS],
            "qc_complete": r.get("qc_complete_pair") == "True",
        })
    if any(v is None for r in rows for v in r["x0"] + r["x1"]):
        raise SystemExit("feature hole in the task-B pool")
    return rows


def fold_list(rows, split: str) -> list[tuple[str, list[int], list[int]]]:
    """[(fold_label, train_idx, test_idx)] -- frozen definitions."""
    n = len(rows)
    idx = list(range(n))
    if split == "group_scaffold":
        keys = sorted({r["skeleton"] for r in rows})
        out = []
        for k in keys:
            test = [i for i in idx if rows[i]["skeleton"] == k]
            train = [i for i in idx if i not in set(test)]
            if test and train:
                out.append(("skeleton=%s" % k, train, test))
        return out
    if split == "lofo":
        keys = sorted({r["family"] for r in rows})
        out = []
        for k in keys:
            test = [i for i in idx if rows[i]["family"] == k]
            train = [i for i in idx if i not in set(test)]
            if test and train:
                out.append(("family=%s" % k, train, test))
        return out
    # random: repeated k-fold with a stable seed
    import random as _random
    out = []
    for rep in range(RANDOM_REPEATS):
        rng = _random.Random(_stable_seed("delta-learning", split, rep))
        order = idx[:]
        rng.shuffle(order)
        for fold in range(RANDOM_FOLDS):
            test = sorted(order[fold::RANDOM_FOLDS])
            train = [i for i in idx if i not in set(test)]
            if test and train:
                out.append(("repeat=%d/fold=%d" % (rep, fold), train, test))
    return out


def _design(rows, feature_set: str, variant: str):
    """Feature matrix per the frozen information contract."""
    import numpy as np
    X, names = [], []
    for r in rows:
        v = list(r["x0"])
        if feature_set == "X0+X1":
            v += r["x1"]
        if variant == "matched":
            v.append(r["S_f"])
        X.append(v)
        names.append(r["name"])
    return np.asarray(X, dtype=float), names


def _fit_predict(model: str, X, y, train, test):
    """Fit on the training fold only, predict the test fold.

    PREPROCESSING IS PART OF THE FROZEN CONTRACT: features are standardised with
    TRAINING-FOLD statistics before any predictor runs, for every arm and every
    model.  Without it the RBF models operate on raw columns whose scales span
    three orders of magnitude (mw 41-222 vs is_cyclic 0/1 vs p0_red -6), the
    kernel degenerates to an almost-constant prediction and the direct-vs-shift
    comparison measures feature scaling instead of the target parameterisation.
    The decision is symmetric (identical for both arms), inside the fold (no
    test statistics), and declared before any number was computed.  The
    ``*_pred_sd`` diagnostics below make a degenerated arm visible rather than
    letting it masquerade as a Δ-learning gain.
    """
    import numpy as np
    X = np.asarray(X, dtype=float)
    tr = list(train)
    mu = X[tr].mean(axis=0)
    sd = X[tr].std(axis=0)
    sd[sd < 1e-12] = 1.0
    Z = (X - mu) / sd
    # y-centring is the same kind of affine preprocessing: estimated on the
    # training fold only and applied to every arm.  Without it the frozen RBF
    # predictors have NO mean function, so a test point away from the training
    # cloud is pulled toward 0 instead of toward the training mean -- which
    # penalises the arm whose target has the larger absolute scale (direct,
    # S_Li ~ 8.9 eV) and would fake a Δ-learning gain for the shift arm
    # (delta ~ 0.5 eV).
    y_mean = sum(y[i] for i in tr) / len(tr)
    y_centred = list(y)
    for i in tr:
        y_centred[i] = y[i] - y_mean
    labels = {i: y_centred[i] for i in tr}
    raw = PREDICTORS[model](Z, tr, labels, list(test))
    return [float(v) + y_mean for v in raw]


def run_cell(rows, model: str, split: str, variant: str, feature_set: str):
    """Out-of-fold predictions for one cell (pooled over folds/repeats)."""
    X, names = _design(rows, feature_set, variant)
    y_direct = [r["S_Li"] for r in rows]
    y_shift = [r["D"] for r in rows]
    s_f = [r["S_f"] for r in rows]
    folds = fold_list(rows, split)
    per_fold = []
    if split == "random":
        # average the metric across repeats instead of pooling 10x duplicated
        # predictions; pool WITHIN a repeat, then average over repeats
        by_rep = {}
        for label, train, test in folds:
            rep = label.split("/")[0]
            pred_d = _fit_predict(model, X, y_direct, train, test)
            pred_s = _fit_predict(model, X, y_shift, train, test)
            entry = by_rep.setdefault(rep, {"test": [], "direct": [], "shift": []})
            entry["test"] += test
            entry["direct"] += pred_d
            entry["shift"] += [s_f[i] + p for i, p in zip(test, pred_s)]
        for rep, entry in sorted(by_rep.items()):
            per_fold.append(_metrics(rows, y_direct, entry["test"],
                                     entry["direct"], entry["shift"]))
    else:
        # single-holdout splits: every molecule is tested exactly once, so the
        # out-of-fold predictions are POOLED and the ranking metrics are computed
        # once over the whole cohort.  Averaging per-fold tau_b instead would be
        # undefined for singleton families and would silently discard them.
        pooled = []
        for label, train, test in folds:
            pred_d = _fit_predict(model, X, y_direct, train, test)
            pred_s = _fit_predict(model, X, y_shift, train, test)
            for k, idx in enumerate(test):
                pooled.append((idx, pred_d[k], s_f[idx] + pred_s[k]))
        pooled.sort(key=lambda t: t[0])
        per_fold.append(_metrics(rows, y_direct, [p[0] for p in pooled],
                                 [p[1] for p in pooled], [p[2] for p in pooled]))
    return _average(per_fold)


def _sd(vals) -> float:
    n = len(vals)
    if n < 2:
        return 0.0
    m = sum(vals) / n
    return math.sqrt(sum((v - m) ** 2 for v in vals) / n)


def _metrics(rows, y_true, test, pred_direct, pred_shift) -> dict:
    out = {}
    order = sorted(range(len(test)), key=lambda k: test[k])
    t = [y_true[test[k]] for k in order]
    true_sd = _sd(t)
    for tag, preds in (("direct", pred_direct), ("shift", pred_shift)):
        p = [preds[k] for k in order]
        err = [a - b for a, b in zip(p, t)]
        pred_sd = _sd(p)
        out[tag] = {
            "mae": sum(abs(e) for e in err) / len(err),
            "rmse": math.sqrt(sum(e * e for e in err) / len(err)),
            "max_abs": max(abs(e) for e in err),
            "pred_sd": pred_sd,
            "degenerate": bool(pred_sd < 0.05 * true_sd),
            "tau_b": kendall_tau_b(p, t) if len(t) > 2 else float("nan"),
            "spearman": spearman_rho(p, t) if len(t) > 2 else float("nan"),
            "o3": (len(set(topk(p, 3)) & set(topk(t, 3))) / 3.0
                   if len(t) >= 3 else float("nan")),
            "r3_mean": set_mean_regret(t, p, 3) if len(t) >= 3 else float("nan"),
            "best_selected": best_selected_regret(t, p) if len(t) >= 3 else float("nan"),
        }
    out["n_test"] = len(t)
    out["true_sd"] = true_sd
    return out


def _avg(vals):
    vals = [v for v in vals if v is not None and not (isinstance(v, float)
                                                      and math.isnan(v))]
    return sum(vals) / len(vals) if vals else None


def _average(folds: list[dict]) -> dict:
    """Average each metric over folds/repeats; n_test is the total tested."""
    keys = ("mae", "rmse", "max_abs", "tau_b", "spearman", "o3", "r3_mean",
            "best_selected", "pred_sd")
    out = {"n_folds": len(folds), "n_test_total": sum(f["n_test"] for f in folds)}
    for arm in ("direct", "shift"):
        for k in keys:
            out["%s_%s" % (arm, k)] = _avg([f[arm][k] for f in folds])
        out["%s_degenerate_fraction" % arm] = _avg(
            [1.0 if f[arm]["degenerate"] else 0.0 for f in folds])
    for k in ("mae", "rmse", "tau_b", "o3", "r3_mean"):
        a, b = out["direct_%s" % k], out["shift_%s" % k]
        out["delta_%s" % k] = (b - a) if (a is not None and b is not None) else None
    return out


def build() -> list[dict]:
    rows_out = []
    for cohort in COHORTS:
        rows = load_pool(cohort)
        for feature_set in FEATURE_SETS:
            for variant in VARIANTS:
                for split in SPLITS:
                    for model in MODELS:
                        m = run_cell(rows, model, split, variant, feature_set)
                        row = {"cohort": cohort, "n_molecules": len(rows),
                               "feature_set": feature_set, "variant": variant,
                               "split": split, "model": model}
                        for k, v in m.items():
                            row[k] = v
                        row["shift_better_mae"] = (
                            (row["delta_mae"] is not None and row["delta_mae"] < 0))
                        row["shift_better_tau"] = (
                            (row["delta_tau_b"] is not None
                             and row["delta_tau_b"] > 0))
                        rows_out.append(row)
    return rows_out


def _fields(rows) -> list[str]:
    out = []
    for r in rows:
        for k in r:
            if k not in out:
                out.append(k)
    return out


def _csv_text(rows) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=_fields(rows), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def write_outputs(rows) -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    OUT_CSV.write_text(_csv_text(rows), encoding="utf-8", newline="\n")
    index = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "inputs": {str(p.relative_to(REPO)): _sha256(p)
                   for p in (TARGET_POOL, FEATURES)},
        "frozen_decisions": {
            "models": list(MODELS),
            "hyperparameters": model_contract(MODELS[0], len(X0_COLUMNS))["hyperparameters"],
            "tuning_budget": "zero: frozen hyper-parameters, identical for every cell",
            "feature_sets": {"X0": list(X0_COLUMNS), "X0+X1": list(X0_COLUMNS + X1_COLUMNS)},
            "splits": {
                "random": "%d-fold x %d repeats, sha256 seeds"
                          % (RANDOM_FOLDS, RANDOM_REPEATS),
                "group_scaffold": "leave-one-skeleton-class-out; classes: %s"
                                  % json.dumps(SKELETON_CLASS, sort_keys=True),
                "lofo": "leave-one-chemical-family-out",
            },
            "same_fold_rule": ("the molecule is the unit and one label row holds "
                               "all of a molecule's states/conformers, so every "
                               "state of a molecule is in the same fold by "
                               "construction"),
            "variants": {
                "matched": "both arms receive S_f; only the target parameterisation differs",
                "direct_no_baseline": ("direct does not receive S_f while shift "
                                       "still uses it -- information-asymmetric, "
                                       "sensitivity only"),
            },
            "cohorts": {
                "all12": "every task-B label row (limited/provisional flagged upstream)",
                "qc10": "qc_complete_pair only (confirmatory pool)",
            },
            "metrics": ("MAE/RMSE/max_abs on out-of-fold predictions; tau_b and "
                        "Spearman on the pooled out-of-fold ranking; O_3 and "
                        "R_3_mean over the same pooled out-of-fold set. A repeat "
                        "is averaged over its folds first, then over repeats."),
        },
        "convention": ("shift restores S_Li as S_f + delta_hat, so both arms are "
                       "scored on the SAME quantity S_Li; delta_* = shift - direct"),
        "rows": len(rows),
    }
    OUT_INDEX.write_text(json.dumps(index, ensure_ascii=False, indent=2) + "\n",
                         encoding="utf-8", newline="\n")


def check() -> int:
    want = _csv_text(build())
    disk = OUT_CSV.read_text(encoding="utf-8") if OUT_CSV.is_file() else ""
    if disk != want:
        print("CHECK FAILED -- %s drifted" % OUT_CSV.name)
        return 1
    print("CHECK OK -- delta-learning table matches recomputation")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="READ-ONLY: recompute in memory and byte-compare")
    args = ap.parse_args(argv)
    if args.check:
        return check()
    rows = build()
    write_outputs(rows)
    win = sum(1 for r in rows if r["shift_better_mae"])
    print("wrote delta_learning: cells=%d shift_better_mae=%d" % (len(rows), win))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
