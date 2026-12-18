"""WP5 v3 -- post-analysis of the A/B active-learning replay (both acquisition versions).

The replay itself is produced by ``run_wp5_AB_replay.py``; this module does not
re-run it.  It reads the two run directories (``blind_replay`` = the historical
``knn_v1`` control, ``blind_replay_model_v2`` = acquisition wired to the executed
model) and produces the tables the plan asks for:

* ``n_T -> {tau_b, O_k, R_k}`` curves, including the Jaccard index and the
  unqueried-only generalisation ranking;
* the frozen stop budget (v3.0 §13.4: the SAME batch of 20 repeats must succeed
  at BOTH consecutive non-exhausted points, >=16/20; the reported budget is
  n+1), reported as ``not_reached`` when it is not reached -- never replaced by
  an endpoint mean;
* the auxiliary tau_b >= 0.80 criterion, reported separately so it can never
  be silently substituted for the main one;
* measured cost per budget point (allocated cores x wall-hours from the
  production ledger), with ``MISSING`` kept as MISSING;
* the ACQUISITION-IDENTITY AUDIT: under ``knn_v1`` the queried sequence must be
  identical across all four executed models (the known defect: the acquisition
  used its own internal kNN and never the model), and under ``model_v2`` the
  uncertainty / ranking_aware sequences must differ across models.  Both are
  measured here, not asserted.

Outputs:
    active_learning/wp5_v3/replay_curves.csv
    active_learning/wp5_v3/replay_budgets.csv
    active_learning/wp5_v3/acquisition_check.csv
    active_learning/wp5_v3/replay_index.json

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
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
import sys as _sys
_sys.path.insert(0, str(HERE))

from build_wp5_uncertainty import (  # noqa: E402
    best_selected_regret, kendall_tau_b, overlap_metrics, set_mean_regret, topk,
)
from wp5_replay_contract import empirical_stop_budget  # noqa: E402

REPO = _paths.REPO_ROOT
PC = REPO / "outputs" / "physics_completion"
AL = PC / "active_learning"
VERSIONS = {"knn_v1": AL / "blind_replay",
            "model_v2": AL / "blind_replay_model_v2"}
OUTDIR = AL / "wp5_v3"
OUT_CURVES = OUTDIR / "replay_curves.csv"
OUT_BUDGETS = OUTDIR / "replay_budgets.csv"
OUT_ACQ = OUTDIR / "acquisition_check.csv"
OUT_INDEX = OUTDIR / "replay_index.json"

#: FROZEN acceptance constants (v3.0 §13.4) -- declared before any analysis.
K_VALUES = (2, 3, 4)
K_MAIN = 3
O3_THRESHOLD = 2.0 / 3.0
R3_THRESHOLD_EV = 0.10
TAU_AUX_THRESHOLD = 0.80
MIN_SUCCESS = 16
REPEATS = 20


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _mean(vals):
    vals = [v for v in vals if v is not None and not (isinstance(v, float)
                                                      and math.isnan(v))]
    return sum(vals) / len(vals) if vals else None


def load_rounds(dirpath: Path):
    """(candidates, summary) grouped by cell; also the per-round vectors."""
    cand_path = dirpath / "AB_candidate_rounds.csv"
    sum_path = dirpath / "AB_round_summary.csv"
    if not cand_path.is_file():
        raise SystemExit("missing replay table: %s" % cand_path)
    rounds = defaultdict(lambda: {"pred": {}, "true": {}, "queried": {},
                                 "names": {}})
    with cand_path.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            cell = (r["task"], r["baseline"], r["executed_model"], int(r["repeat"]))
            n = int(r["n_T"])
            d = rounds[(cell, n)]
            d["pred"].setdefault(r["candidate"], _f(r["pred_ev"]))
            d["true"].setdefault(r["candidate"], _f(r["true_ev"]))
            d["queried"][r["candidate"]] = r["queried"] == "1"
    summary = defaultdict(list)
    with sum_path.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            cell = (r["task"], r["baseline"], r["executed_model"], int(r["repeat"]))
            summary[(cell, int(r["n_T"]))].append(r)
    return rounds, summary


def round_metrics(d: dict) -> dict:
    """All decision metrics for one (cell, n_T)."""
    names = sorted(d["pred"])
    pred = [d["pred"][n] for n in names]
    true = [d["true"][n] for n in names]
    queried = [d["queried"][n] for n in names]
    out = {"n_candidates": len(names)}
    for k in K_VALUES:
        o, jac = overlap_metrics(true, pred, k)
        out["O_%d" % k] = o
        out["J_%d" % k] = jac
        out["R_%d_mean_ev" % k] = set_mean_regret(true, pred, k)
        out["best_selected_regret_ev_k%d" % k] = best_selected_regret(true, pred)
    unseen = [i for i, q in enumerate(queried) if not q]
    out["n_unqueried"] = len(unseen)
    out["tau_b_full"] = kendall_tau_b(pred, true) if len(names) > 2 else float("nan")
    out["tau_b_unqueried"] = (
        kendall_tau_b([pred[i] for i in unseen], [true[i] for i in unseen])
        if len(unseen) > 2 else float("nan"))
    errs = [abs(pred[i] - true[i]) for i in unseen]
    out["unqueried_mae"] = _mean(errs)
    out["unqueried_max_abs"] = max(errs) if errs else None
    return out


def build_curves(version: str, dirpath: Path):
    rounds, summary = load_rounds(dirpath)
    # cell -> n_T -> list of per-repeat metric dicts
    agg = defaultdict(lambda: defaultdict(list))
    per_repeat_rows = defaultdict(list)
    cost_points = defaultdict(list)
    missing_cells = defaultdict(int)
    for (cell, n), d in rounds.items():
        m = round_metrics(d)
        task, baseline, model, repeat = cell
        cell3 = (task, baseline, model)
        agg[cell3][n].append(m)
        srows = summary.get((cell, n)) or []
        cost = None
        status = ""
        for s in srows:
            status = s.get("cumulative_cost_status") or s.get("cost_basis") or ""
            v = _f(s.get("cumulative_core_hours_measured")
                   or s.get("total_core_hours_incl_prerequisite"))
            if v is not None:
                cost = v
        if srows and (status == "MISSING"):
            missing_cells[cell3] += 1
        per_repeat_rows[cell3].append({
            "repeat": repeat, "n_T": n, "n_pool": m["n_candidates"],
            "O_3": m["O_3"], "R_3_mean_ev": m["R_3_mean_ev"],
            **{"tau_b_full": m["tau_b_full"]},
        })
        cost_points[(cell3, n)].append(cost)

    curves = []
    for cell, by_n in sorted(agg.items()):
        task, baseline, model = cell
        for n in sorted(by_n):
            ms = by_n[n]
            row = {"acquisition_version": version, "task": task,
                   "baseline": baseline, "model": model, "n_T": n,
                   "n_pool": ms[0]["n_candidates"], "n_repeats": len(ms)}
            for key in ("O_2", "O_3", "O_4", "J_2", "J_3", "J_4",
                        "R_2_mean_ev", "R_3_mean_ev", "R_4_mean_ev",
                        "best_selected_regret_ev_k3", "tau_b_full",
                        "tau_b_unqueried", "unqueried_mae", "unqueried_max_abs",
                        "n_unqueried"):
                row[key] = _mean([m[key] for m in ms])
            cs = cost_points.get((cell, n)) or []
            row["cumulative_core_hours_mean"] = _mean(cs)
            row["cost_status"] = ("MISSING" if any(c is None for c in cs)
                                  else "measured_cost_ledger")
            row["n_cost_missing_repeats"] = sum(1 for c in cs if c is None)
            curves.append(row)

    budgets = []
    for cell, rows in sorted(per_repeat_rows.items()):
        task, baseline, model = cell
        try:
            stop = empirical_stop_budget(rows, repeats=REPEATS,
                                         min_success=MIN_SUCCESS,
                                         o3_threshold=O3_THRESHOLD,
                                         r3_threshold_ev=R3_THRESHOLD_EV)
            stop_err = ""
        except ValueError as exc:
            stop, stop_err = None, str(exc)
        # per-point success counts (same rule, single point) for transparency
        passing = defaultdict(int)
        tau_aux = defaultdict(int)
        for r in rows:
            if r["n_T"] >= r["n_pool"]:
                continue
            ok = (r["O_3"] >= O3_THRESHOLD and r["R_3_mean_ev"] <= R3_THRESHOLD_EV)
            if ok:
                passing[r["n_T"]] += 1
                if (r["tau_b_full"] or -1) >= TAU_AUX_THRESHOLD:
                    tau_aux[r["n_T"]] += 1
        single = [n for n in sorted(passing) if passing[n] >= MIN_SUCCESS]
        cost_at = {}
        for (c, n), cs in cost_points.items():
            if c == cell:
                cost_at[n] = _mean(cs)
        n_pool = rows[0]["n_pool"]
        budgets.append({
            "acquisition_version": version, "task": task, "baseline": baseline,
            "model": model, "repeats": REPEATS, "n_pool": n_pool,
            "stop_budget_joint_n_T": (stop if stop is not None else ""),
            "stop_budget_status": ("not_reached" if stop is None and not stop_err
                                   else ("invalid_batch" if stop_err else "computed")),
            "stop_budget_invalid_reason": stop_err,
            "n_unqueried_at_stop_budget": ((n_pool - stop)
                                           if stop is not None else ""),
            "near_exhaustion_flag": (
                "True" if stop is not None and (n_pool - stop) <= 2 else "False"),
            "min_n_T_with_16of20_single_point": (min(single) if single else ""),
            "n_budget_points_with_16of20": len(single),
            "max_repeats_passing_any_point": max(passing.values()) if passing else 0,
            "max_aux_tau080_at_any_point": max(tau_aux.values()) if tau_aux else 0,
            "cost_core_hours_at_stop_budget": (
                cost_at.get(stop) if stop is not None else ""),
            "cost_status_at_stop_budget": (
                "measured_cost_ledger" if stop is not None
                and cost_at.get(stop) is not None else "MISSING_or_not_reached"),
            "note": ("joint rule = the SAME 20 repeats must pass at n and n+1; "
                     "the single-point minimum is shown for transparency only; "
                     "near_exhaustion_flag marks a budget that leaves <=2 "
                     "candidates unqueried, where 'selection ability' is weak"),
        })
    return curves, budgets


def acquisition_check() -> list[dict]:
    """Does the acquisition actually follow the executed model?

    Measured, not asserted: the ordered queried sequence is rebuilt from the
    candidate tables for every (task, baseline, repeat) and compared across the
    executed models.  Under ``knn_v1`` the sequences must be identical (the
    defect); under ``model_v2`` they must differ for the model-driven baselines
    and stay identical for the label-free ones.
    """
    rows = []
    for version, dirpath in VERSIONS.items():
        path = dirpath / "AB_candidate_rounds.csv"
        if not path.is_file():
            continue
        sets = defaultdict(lambda: defaultdict(dict))
        with path.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                key = (r["task"], r["baseline"], int(r["repeat"]))
                model = r["executed_model"]
                n = int(r["n_T"])
                sets[key][model].setdefault(n, set())
                if r["queried"] == "1":
                    sets[key][model][n].add(r["candidate"])
        per_base = defaultdict(lambda: {"total": 0, "differs": 0})
        for key, by_model in sets.items():
            baseline = key[1]
            seqs = {}
            for model, by_n in by_model.items():
                ns = sorted(by_n)
                seq = []
                for a, b in zip(ns, ns[1:]):
                    seq.append(tuple(sorted(by_n[b] - by_n[a])))
                seqs[model] = tuple(seq)
            per_base[baseline]["total"] += 1
            if len(set(seqs.values())) > 1:
                per_base[baseline]["differs"] += 1
        for baseline in sorted(per_base):
            t = per_base[baseline]["total"]
            d = per_base[baseline]["differs"]
            rows.append({
                "acquisition_version": version, "baseline": baseline,
                "n_task_repeat_cells": t,
                "n_cells_with_model_dependent_sequence": d,
                "fraction_model_dependent": (d / t if t else None),
                "expected": ("model_dependent (executed-model bootstrap)"
                             if version == "model_v2"
                             and baseline in ("uncertainty", "ranking_aware")
                             else "model_independent (label-free or internal kNN)"),
                "verdict": ("USES_EXECUTED_MODEL" if d and version == "model_v2"
                            and baseline in ("uncertainty", "ranking_aware")
                            else ("DEFECT_CONFIRMED_ACQUISITION_IGNORES_MODEL"
                                  if d == 0 and version == "knn_v1"
                                  and baseline in ("uncertainty", "ranking_aware")
                                  else "label_free_by_design")),
            })
    return rows


def build() -> dict:
    curves, budgets = [], []
    for version, dirpath in VERSIONS.items():
        if not (dirpath / "AB_candidate_rounds.csv").is_file():
            continue
        c, b = build_curves(version, dirpath)
        curves += c
        budgets += b
    return {"curves": curves, "budgets": budgets, "acq": acquisition_check()}


def _fields(rows) -> list[str]:
    out = []
    for r in rows:
        for k in r:
            if k not in out:
                out.append(k)
    return out


def _csv_text(rows) -> str:
    if not rows:
        return ""
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=_fields(rows), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def write_outputs(data) -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    OUT_CURVES.write_text(_csv_text(data["curves"]), encoding="utf-8", newline="\n")
    OUT_BUDGETS.write_text(_csv_text(data["budgets"]), encoding="utf-8", newline="\n")
    OUT_ACQ.write_text(_csv_text(data["acq"]), encoding="utf-8", newline="\n")
    index = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "inputs": {str((p / n).relative_to(REPO)): _sha256(p / n)
                   for p, names in ((VERSIONS["knn_v1"],
                                     ("AB_candidate_rounds.csv",
                                      "AB_round_summary.csv")),
                                    (VERSIONS["model_v2"],
                                     ("AB_candidate_rounds.csv",
                                      "AB_round_summary.csv")))
                   if p.is_dir() for n in names if (p / n).is_file()},
        "frozen_decisions": {
            "k_main": K_MAIN, "k_reported": list(K_VALUES),
            "o3_threshold": "%.6f" % O3_THRESHOLD,
            "r3_threshold_ev": R3_THRESHOLD_EV,
            "tau_aux_threshold": TAU_AUX_THRESHOLD,
            "tau_is_auxiliary": ("tau_b >= 0.80 is an auxiliary criterion; the "
                                 "success event is O_3 >= 2/3 AND R_3_mean <= 0.10 eV"),
            "stop_rule": ("the same %d repeats must succeed at BOTH consecutive "
                          "non-exhausted points; reported budget = n+1"
                          % REPEATS),
            "min_success": MIN_SUCCESS,
            "exhausted_pool": "rounds with n_T >= n_pool never count as ability",
        },
        "acquisition_identity": {
            "knn_v1": ("the acquisition scores candidates from its own kNN "
                       "spread; the executed model cannot change the queried "
                       "sequence"),
            "model_v2": ("uncertainty / ranking_aware consume the executed "
                         "model's bootstrap predictions over the visible rows"),
            "verified_where": "acquisition_check.csv (measured sequences)",
        },
        "cost": ("allocated cores x wall-hours from "
                 "outputs/physics_completion/cost/production_cost_ledger.csv; "
                 "task B carries the full-pool free-label prerequisite once; "
                 "a leg with no measured value is MISSING, never 0"),
        "rows": {k: len(v) for k, v in data.items()},
    }
    OUT_INDEX.write_text(json.dumps(index, ensure_ascii=False, indent=2) + "\n",
                         encoding="utf-8", newline="\n")


def check() -> int:
    data = build()
    bad = []
    for path, rows in ((OUT_CURVES, data["curves"]),
                       (OUT_BUDGETS, data["budgets"]),
                       (OUT_ACQ, data["acq"])):
        want = _csv_text(rows)
        disk = path.read_text(encoding="utf-8") if path.is_file() else ""
        if disk != want:
            bad.append(path.name)
    if bad:
        print("CHECK FAILED -- drifted: %s" % ", ".join(bad))
        return 1
    print("CHECK OK -- replay tables match recomputation")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="READ-ONLY: recompute in memory and byte-compare")
    args = ap.parse_args(argv)
    if args.check:
        return check()
    data = build()
    write_outputs(data)
    reached = sum(1 for b in data["budgets"] if b["stop_budget_joint_n_T"] != "")
    print("wrote replay tables: curves=%d budgets=%d (reached=%d) acq=%d"
          % (len(data["curves"]), len(data["budgets"]), reached, len(data["acq"])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
