"""WP5 tasks A/B: the blind replay on the 12-molecule QC-labelled pools.

The contract (v2, plan 2026-10-20 night):

* pools come from ``build_wp5_target_pool.py`` -- the FINAL production
  ensemble labels (12 registered, qc-complete admission A=6/B=5) x {A: free oxidation shift, B: coordination shift};
* the four baselines share the paired initial four labels per task+repeat;
* the stop rule is per-repeat counting at non-exhausted budget points
  (>=16/20 at two consecutive points), never a round-mean comparison;
* query costs are TRACEABLE per query: task A's label costs the production
  M and M_plus legs of that molecule (from the cost ledger, measured);
  task B's costs the LiM_plus and LiM_2plus legs PLUS the free-label
  acquisition cost the plan says B must carry (the M/M_plus legs) -- when
  the ledger has no value for a leg, the cost cell is MISSING, never a
  guess.  The ASSUMED_CONSTANT 0.6 scenario stays available for comparison
  as a clearly labelled sensitivity column.

Outputs (new):

    active_learning/blind_replay/AB_candidate_rounds.csv
    active_learning/blind_replay/AB_round_summary.csv
    active_learning/blind_replay/AB_axis_endpoint.csv
    active_learning/blind_replay/AB_index.json

``--check`` recomputes in memory and byte-compares; determinism by sha256
seeds (contract module).
"""
from __future__ import annotations

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (仓库根 + scripts/production/* 注册到 sys.path)

import argparse
import csv
import hashlib
import json
import math
import random
import statistics
import io
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = _paths.REPO_ROOT

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from wp5_formal_models import PREDICTORS as _FORMAL, model_contract as _contract

from wp5_replay_contract import (
    descriptive_mean, empirical_stop_budget, initial_visible, stable_seed,
)

BLIND = REPO / "outputs" / "physics_completion" / "active_learning" / "blind_replay"
POOL = BLIND / "target_pool_AB.csv"
COST = REPO / "outputs" / "physics_completion" / "cost" / "production_cost_ledger.csv"
OUT_CAND = BLIND / "AB_candidate_rounds.csv"
OUT_SUM = BLIND / "AB_round_summary.csv"
OUT_END = BLIND / "AB_axis_endpoint.csv"
OUT_INDEX = BLIND / "AB_index.json"


def output_paths(acq_version: str = None, run_root=None) -> dict:
    """Artifact paths for one acquisition version.

    ``knn_v1`` (the default) resolves to the historical ``blind_replay/``
    directory so the control products stay byte-identical.  Every other version
    writes to its own sibling directory, so a formal ``model_v2`` run can never
    overwrite the control it is being compared against.

    With ``--run-root`` the version directory is ``<run_root>/<acq_version>/``;
    the historical directories are never touched.
    """
    v = DEFAULT_ACQ_VERSION if acq_version is None else acq_version
    if v not in ACQ_VERSIONS:
        raise ValueError("unknown acquisition version %r (have %s)"
                         % (v, list(ACQ_VERSIONS)))
    if run_root is not None:
        base = Path(run_root) / v
    else:
        base = BLIND if v == DEFAULT_ACQ_VERSION else \
            BLIND.parent / ("blind_replay_" + v)
    return {
        "dir": base,
        "candidates": base / "AB_candidate_rounds.csv",
        "summary": base / "AB_round_summary.csv",
        "endpoints": base / "AB_axis_endpoint.csv",
        "index": base / "AB_index.json",
    }

INITIAL_SEED_SIZE = 4
BASELINES = ("random", "diversity", "uncertainty", "ranking_aware")

#: The executed model is an explicit axis.  ``knn_baseline`` is the
#: previous neighbour-mean predictor, kept under its own name -- it is a
#: BASELINE and must never be presented as one of the formal models.
LEGACY_MODEL = "knn_baseline"
FORMAL_MODELS = ("ridge_std", "krr_rbf", "gpr_rbf")
MODELS = (LEGACY_MODEL,) + FORMAL_MODELS

#: Acquisition VERSIONS.  `knn_v1` is the legacy mechanism and stays the default
#: so no published number changes silently; `model_v2` drives uncertainty and
#: ranking_aware from the executed model's own bootstrap outputs.
ACQ_VERSIONS = ("knn_v1", "model_v2")
DEFAULT_ACQ_VERSION = "knn_v1"
K_TOP = 3
O3_THRESHOLD = 2.0 / 3.0
R3_THRESHOLD_EV = 0.10
REPEATS = 20

#: v3.0 §13.1 label columns per task:
#:   A -> S_f (free oxidation shift);  B -> D_coord (coordination shift,
#:   the Li label MINUS the free label -- never the bare Li difference).
TASK_LABEL = {
    "A": "label_S_f_ev",
    "B": "label_D_coord_ev",
}

#: v3.0 §13.2 admission: the CONFIRMATORY replay pool holds only
#: qc-complete target pairs (both legs accepted).  Molecules whose labels
#: exist but are limited/provisional never enter this pool silently; the
#: restricted rows stay in target_pool_AB.csv for sensitivity display.
POOL_ADMISSION = "qc_complete_pair"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _run_root_pool(run_root=None) -> Path:
    return (POOL if run_root is None
            else Path(run_root) / "target_pool" / "target_pool_AB.csv")


def _pool(task: str, admission: str = "qc_complete_pair",
          run_root=None) -> tuple[list[list[float]], list[float], list[str], list[str]]:
    """Candidate features from the frozen X0 columns + the final-label target.

    Feature space is the SAME frozen X0 descriptor set the legacy replay
    used (mw;donor_count;n_heavy;rotatable_bonds;tpsa;is_cyclic;
    has_fluorine;p0_ox_ev;p0_red_ev;hl_gap_ev;dipole_debye;aux_alpha_bohr3),
    which is label-free by construction (week7 screening-level physics).

    With ``run_root`` the features come from ``learner_view/<task>_features.csv``
    (name + 12 label-free columns), so the replay cannot accidentally read a
    truth column from the pool; labels come from the run-root target pool.
    """
    rows = _read(_run_root_pool(run_root))
    if run_root is None:
        feats_all = _read(REPO / "outputs" / "week7" / "features_core.csv")
        columns = ("mw", "donor_count", "n_heavy", "rotatable_bonds", "tpsa",
                   "is_cyclic", "has_fluorine", "p0_ox_ev", "p0_red_ev",
                   "hl_gap_ev", "dipole_debye", "aux_alpha_bohr3")
    else:
        feats_all = _read(Path(run_root) / "learner_view" / ("%s_features.csv" % task))
        if not feats_all:
            raise SystemExit("learner view for task %s is empty" % task)
        columns = [c for c in feats_all[0] if c != "name"]
        if len(columns) != 12:
            raise SystemExit("learner view %s must have 12 feature columns, got %d"
                             % (task, len(columns)))
    by_name = {r["name"]: r for r in feats_all}
    X, y, names, missing = [], [], [], []
    for r in rows:
        if r["task"] != task:
            continue
        # v3.0 §13.2 admission: confirmatory replays only take qc-complete
        # pairs; restricted rows live in the target pool for sensitivity.
        if admission == "qc_complete_pair" and r.get("qc_complete_pair") != "True":
            continue
        frow = by_name.get(r["name"])
        target = _f(r.get(TASK_LABEL[task]))
        if frow is None or target is None:
            missing.append(r["name"])
            continue
        feats = [_f(frow.get(c)) for c in columns]
        if any(v is None for v in feats):
            missing.append(r["name"])
            continue
        X.append(feats)
        y.append(target)
        names.append(r["name"])
    if missing:
        raise SystemExit("pool rows without features/target: %s" % sorted(set(missing)))
    return X, y, names, [r["name"] for r in rows if r["task"] == task]


def _leg_cost(name: str, state: str) -> float | None:
    """Measured, COMPLETE core_hours for one molecule+state leg; None -> MISSING.

    (2026-12-11) This used to fall back to ``hpc_core_hours`` whenever
    ``core_hours`` was blank.  For DEC, ``M_plus``/``LiM_plus`` carry
    ``cost_status=incomplete`` with only the HPC segment measured (17.21 /
    17.45 CH): the local Opt/NumFreq wall time is unknown.  Falling back turned
    a partial measurement into a complete-looking total, and a subsequent
    "active learning saved X core-hours" claim would have been built on it.

    Rule: a leg is usable as cost evidence ONLY when its ``cost_status`` is
    ``complete`` AND it carries a measured value.  Everything else is MISSING
    (``None``) -- never 0, never a partial carried silently.
    """
    cache = getattr(_leg_cost, "_cache", None)
    if cache is None:
        cache = {}
        for r in _read(COST):
            key = (r.get("name"), r.get("state"))
            status = (r.get("cost_status") or "").strip().lower()
            if status != "complete":
                # record the refusal so a caller cannot mistake absence for zero
                cache.setdefault(key, None)
                continue
            v = _f(r.get("core_hours"))
            if v is None:
                cache.setdefault(key, None)
                continue
            cache.setdefault(key, v)
        _leg_cost._cache = cache
    return cache.get((name, state))


def prerequisite_cost(task: str, run_root=None) -> tuple[int, float | None]:
    """Fixed cost paid BEFORE any query, per task.

    Task A's label IS the free pair, so there is no separate prerequisite.

    Task B predicts ``shift = li - free`` and restores ``li = free + shift``.
    Establishing that decomposition for the WHOLE pool requires the free label
    of every molecule up front -- the plan is explicit: "B若事先拥有全池12分子
    的free标签，就必须支付这12个free标签的前置成本；不能只给后来查询的Li候选
    附带free成本".  So B carries the full 12-molecule free-label cost once,
    and per-query cost adds only the Li legs.

    Returns ``(n_legs_paid, core_hours | None)``; ``None`` = MISSING (a leg has
    no measured value), never 0.
    """
    if task != "B":
        return 0, 0.0
    names = sorted({r["name"] for r in _read(_run_root_pool(run_root))
                    if r.get("task") == "B"})
    total: float | None = 0.0
    missing: list[str] = []
    for name in names:
        for state in ("M_tzvpd", "M_plus"):
            v = _leg_cost(name, state)
            if v is None:
                missing.append("%s|%s" % (name, state))
                total = None
            elif total is not None:
                total += v
    if total is None:
        return len(names) * 2, None
    return len(names) * 2, total


def _query_cost(task: str, name: str) -> tuple[str, float | None]:
    """Traceable per-query cost basis + value; value None = MISSING.

    Task A's label = M_plus - M production legs (that pair is the label).
    Task B's label = LiM_2plus - LiM_plus legs PLUS the free-label
    acquisition (the M and M_plus legs) -- the plan's explicit rule.
    """
    # v3.0 §13.4 cost integrity: the free label comes from the M_tzvpd
    # leg (the production labels' basis for the neutral state), NOT the
    # legacy def2-TZVP M leg; the bare "M" rows in the ledger belong to a
    # different basis and must not silently stand in for it.
    if task == "A":
        legs = ("M_tzvpd", "M_plus")
    else:
        # the free-label acquisition is charged ONCE as the prerequisite
        # (see prerequisite_cost); a query adds only its Li legs
        legs = ("LiM_plus", "LiM_2plus")
    total, miss, missing_legs = 0.0, False, []
    for state in legs:
        v = _leg_cost(name, state)
        if v is None:
            miss = True
            missing_legs.append(state)
        else:
            total += v
    basis = "measured_cost_ledger"
    if miss:
        return basis + "|MISSING_LEGS=" + ";".join(missing_legs), None
    return basis, total


class Acquirer:
    """Baseline acquisition on label-free features + VISIBLE labels only."""

    def __init__(self, features, visible, y_vis, baseline, rng, *,
                 acq_version: str = DEFAULT_ACQ_VERSION, model: str = "",
                 bootstrap_seed: int | None = None):
        self.features = features
        self.visible = list(visible)
        self.y_vis = list(y_vis)
        self.baseline = baseline
        self.rng = rng
        if acq_version not in ACQ_VERSIONS:
            raise ValueError("unknown acquisition version %r" % (acq_version,))
        self.acq_version = acq_version
        self.model = model
        # (2026-12-11) the bootstrap resample must differ per repeat AND per
        # acquisition step; a single global seed made every repeat reuse the
        # same indices.  The caller derives it from (task, repeat, model, step).
        self.bootstrap_seed = bootstrap_seed
        # the acquirer states what drives it; under knn_v1 it is NOT the model
        self.acquisition_model = acquisition_identity(
            baseline, model or "unset", acq_version)[0]
        self._assert_blind()

    def _assert_blind(self):
        for name in vars(self):
            assert "y_all" not in name and "labels_all" not in name, \
                "acquirer must never hold the complete label vector"
        # NOTE: an earlier version tried to "prove" a callback was safe by
        # walking __closure__.  That guard could never fire: Python stores
        # DEFAULT ARGUMENTS in __defaults__, not in __closure__, so a callback
        # capturing the full truth through defaults passed it silently.  The
        # fix is structural -- there is no external callback any more -- and the
        # label containers the acquirer legitimately holds are bounded by the
        # visible set, which the construction does:
        #   self.y_vis     has len(visible) entries   (visible labels only)
        #   self.features  is the LABEL-FREE feature matrix by construction
        assert len(self.y_vis) == len(self.visible), (
            "acquirer must hold exactly the visible labels, got %d for %d "
            "visible candidates" % (len(self.y_vis), len(self.visible)))

    def _model_v2(self) -> bool:
        """Is this baseline driven by the executed model in this version?"""
        return (self.acq_version == "model_v2"
                and self.model in _FORMAL
                and self.baseline in ("uncertainty", "ranking_aware"))

    def _unlabeled(self):
        vis = set(self.visible)
        return [i for i in range(len(self.features)) if i not in vis]

    def _model_scores(self, query):
        """Model-output-driven scores, computed from the acquirer's OWN state.

        The feature matrix it holds is label-free by construction and the label
        mapping is built from ``self.y_vis`` / ``self.visible`` -- there is no
        closure and no external callback that could carry a hidden value.
        """
        import wp5_formal_models as _fmodels
        labels = {i: self.y_vis[k] for k, i in enumerate(self.visible)}
        return _fmodels.model_acquisition_scores(
            self.features, self.visible, labels, list(query), self.model,
            seed=self.bootstrap_seed)

    def next_index(self):
        unl = self._unlabeled()
        if not unl:
            return None
        if self.baseline == "random":
            return unl[self.rng.randrange(len(unl))]
        if self.baseline == "diversity":
            cols = range(len(self.features[0]))
            means = [statistics.fmean(self.features[i][c] for i in self.visible)
                     for c in cols]
            stds = []
            for c in cols:
                vals = [self.features[i][c] for i in self.visible]
                s = statistics.pstdev(vals) if len(vals) > 1 else 1.0
                stds.append(s or 1.0)
            best, best_d = None, -1.0
            for i in unl:
                d = math.sqrt(sum(((self.features[i][c] - means[c]) / stds[c]) ** 2
                                  for c in cols))
                if d > best_d:
                    best, best_d = i, d
            return best
        if self.baseline == "uncertainty" and self._model_v2():
            scores = self._model_scores(unl)["uncertainty"]
            return max(unl, key=lambda i: (scores.get(i, 0.0), -i))
        if self.baseline == "uncertainty":
            k = min(3, len(self.visible))
            sigma = {}
            for i in unl:
                dists = sorted(
                    (math.sqrt(sum((a - b) ** 2 for a, b in
                                   zip(self.features[i], self.features[j]))), j)
                    for j in self.visible)
                neigh = [j for _, j in dists[:k]]
                vals = [self.y_vis[self.visible.index(j)] for j in neigh]
                sigma[i] = statistics.pstdev(vals) if len(vals) > 1 else 0.0
            return max(unl, key=lambda i: (sigma[i], -i))
        if self.baseline == "ranking_aware" and self._model_v2():
            scores = self._model_scores(unl)["topk_entropy"]
            return max(unl, key=lambda i: (scores.get(i, 0.0), -i))
        # ranking_aware: posterior top-3 membership entropy (kNN bootstrap)
        k = min(3, len(self.visible))
        spreads = {}
        for i in unl:
            dists = sorted(
                (math.sqrt(sum((a - b) ** 2 for a, b in
                               zip(self.features[i], self.features[j]))), j)
                for j in self.visible)
            neigh = [j for _, j in dists[:k]]
            vals = [self.y_vis[self.visible.index(j)] for j in neigh]
            mean = statistics.fmean(vals)
            sd = statistics.pstdev(vals) if len(vals) > 1 else 0.0
            spreads[i] = (mean, sd if sd > 0 else 1e-6)
        best_three = sorted(spreads, key=lambda i: -spreads[i][0])[:K_TOP]
        third = spreads[best_three[-1]][0] if best_three else 0.0
        ent = {}
        for i in unl:
            mean, sd = spreads[i]
            z = (third - mean) / sd
            p = 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))
            p = min(max(p, 1e-12), 1.0 - 1e-12)
            ent[i] = -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))
        return max(unl, key=lambda i: (ent[i], -i))


class Evaluator:
    def __init__(self, y_true):
        self.y = list(y_true)

    def _top(self, values, k=K_TOP):
        return sorted(range(len(self.y)), key=lambda i: -values[i])[:k]

    def o3(self, prediction):
        return len(set(self._top(prediction)) & set(self._top(self.y))) / float(K_TOP)

    def r3_mean(self, prediction):
        """v3.0 §11.2 MAIN metric: the Top-k SET-MEAN loss.

        R_k^mean = mean(y over true top-k) - mean(y over predicted top-k).
        It measures the loss of the whole selected SET; the old
        best-in-selected metric is kept under its own name and must not
        share the R_3 name or the 0.10 eV acceptance gate.
        """
        true_top = self._top(self.y)
        pred_top = self._top(prediction)
        return (sum(self.y[i] for i in true_top) / K_TOP
                - sum(self.y[i] for i in pred_top) / K_TOP)

    def best_selected_regret(self, prediction):
        """max(y_all) - max(y_selected): did we catch ONE good candidate.
        Secondary only -- never shares the R_3 name or threshold."""
        best = max(self.y)
        achieved = max(self.y[i] for i in self._top(prediction))
        return (best - achieved) if (best - achieved) >= 0 else 0.0

    def remaining_error(self, prediction, visible):
        vis = set(visible)
        errs = [abs(prediction[i] - self.y[i]) for i in range(len(self.y))
                if i not in vis]
        if not errs:
            return 0.0, 0.0
        return max(errs), sum(errs) / len(errs)


def _predict(features, y, visible, n, model=LEGACY_MODEL):
    """Predict unseen members with the chosen executor.

    ``knn_baseline`` is the historical neighbour mean (kept verbatim so old
    results stay reproducible); the formal models are the frozen predictors
    from ``wp5_formal_models`` -- same features, same visible set, no lookahead.
    """
    if model != LEGACY_MODEL:
        return _predict_formal(features, y, visible, n, model)
    if len(visible) <= INITIAL_SEED_SIZE:
        mean = statistics.fmean(y[i] for i in visible)
        return [mean] * n
    k = min(3, len(visible))
    preds = [0.0] * n
    vis = set(visible)
    for i in range(n):
        if i in vis:
            preds[i] = y[i]
            continue
        dists = sorted((math.sqrt(sum((a - b) ** 2 for a, b in
                                      zip(features[i], features[j]))), j)
                       for j in visible)
        neigh = [j for _, j in dists[:k]]
        preds[i] = statistics.fmean(y[j] for j in neigh)
    return preds


def _bootstrap_seed_for(task, repeat, model, n_visible):
    """Per-(task, repeat, model, step) bootstrap seed -- frozen, never tuned.

    Kept as a thin wrapper so the replay never has to import the formal-models
    module at top level (it is imported lazily inside the model paths).
    """
    import wp5_formal_models as _fm
    return _fm.bootstrap_seed_for(task, repeat, model, n_visible)


def _predict_formal(features, y, visible, n, model):
    """Bridge to wp5_formal_models: same contract as the baseline path.

    * the model sees ONLY the visible rows (no lookahead);
    * already-visible members return their own label (as in the baseline);
    * the model is refit from scratch on every acquisition step, exactly like
      the baseline -- no warm start that could leak a previous step's view.
    """
    import numpy as _np
    fn = _FORMAL[model]
    X = _np.asarray(features, dtype=float)
    seen = set(visible)
    unseen = [i for i in range(n) if i not in seen]
    preds = [0.0] * n
    for i in visible:
        preds[i] = y[i]
    if unseen:
        # ONLY the visible labels cross the interface (probe gap 6).  A dict
        # keyed by candidate index serves the predictors' `labels[j]` access
        # exactly like the old full list did, but the hidden truth is now
        # structurally absent from the call rather than merely unread.
        visible_labels = {i: y[i] for i in visible}
        raw = fn(X, list(visible), visible_labels, unseen)
        for k, i in enumerate(unseen):
            preds[i] = float(raw[k])
    return preds



#: What actually chooses the next candidate, per baseline.  Declared here so the
#: products can never imply that the executed model drove the acquisition.
ACQUISITION_IDENTITY = {
    "random": ("none_label_free", None),
    "diversity": ("none_label_free", None),
    "uncertainty": ("internal_knn_k3_v1", None),
    "ranking_aware": ("internal_knn_k3_v1", None),
}


def acquisition_identity(baseline: str, model: str,
                         acq_version: str = DEFAULT_ACQ_VERSION
                         ) -> tuple[str, str, str]:
    """(acquisition_model, acquisition_uses_executed_model, note).

    Pure: the answer is a property of the implementation, not of the data, so it
    can be asserted without running a replay.  ``model_v2`` makes the
    prediction-driven baselines consume the EXECUTED model; the label-free ones
    stay label-free in both versions (a model cannot legitimately change them).
    """
    if acq_version not in ACQ_VERSIONS:
        raise ValueError("unknown acquisition version %r (have %s)"
                         % (acq_version, list(ACQ_VERSIONS)))
    if acq_version == "model_v2" and baseline in ("uncertainty",
                                                  "ranking_aware"):
        if model in _FORMAL:
            return ("executed_model_bootstrap_v2", "true",
                    "model_v2: uncertainty/ranking_aware consume the executed "
                    "model's bootstrap predictions over the visible rows only")
        # the legacy neighbour mean is NOT a formal predictor, so there is no
        # model output to consume: say so instead of pretending the fallback is
        # a model-driven acquisition
        return ("internal_knn_k3_v1", "false",
                "model_v2 requested but the executed model is the legacy "
                "neighbour-mean baseline, which exposes no formal predictor "
                "interface -- the acquisition keeps its internal kNN scoring "
                "and this row must not be read as model-driven")
    name, _ = ACQUISITION_IDENTITY.get(baseline, ("unknown", None))
    used = name == "executed_model_predictions"
    if name == "none_label_free":
        note = ("baseline is label-free: it never consumes any model's "
                "predictions, so the executed model cannot affect which "
                "candidate is queried")
    else:
        note = ("acquisition scores candidates from its own k-nearest-neighbour "
                "spread over the visible labels (an internal proxy), NOT from "
                "the executed model's predictions -- measured identical queried "
                "sequences across all four executed models")
    return name, "true" if used else "false", note

def replay_one(task, baseline, repeat, model=LEGACY_MODEL,
               acq_version=DEFAULT_ACQ_VERSION, run_root=None,
               isolate_truth=False):
    X, y, names, _ = _pool(task, run_root=run_root)
    n = len(y)
    visible = sorted(initial_visible("AB|" + task, repeat, n, INITIAL_SEED_SIZE))
    rng = random.Random(stable_seed("AB|" + task, repeat,
                                    "acquisition|" + baseline))
    ev = Evaluator(y)
    cost_basis = {}
    cand_rows, sum_rows = [], []
    cum_cost: dict[str, float | None] = {nm: 0.0 for nm in names}
    cum_missing = set()
    while len(visible) <= n:
        preds = _predict(X, y, visible, n, model)
        o3 = ev.o3(preds)
        r3 = ev.r3_mean(preds)
        bsr = ev.best_selected_regret(preds)
        rem_max, rem_mean = ev.remaining_error(preds, visible)
        for nm in names:
            if nm not in cost_basis:
                basis, val = _query_cost(task, nm)
                cost_basis[nm] = (basis, val)
        total_cost: float | None = 0.0
        for i, nm in enumerate(names):
            if i in set(visible):
                basis, val = cost_basis[nm]
                if val is None:
                    total_cost = None
                    cum_missing.add(nm)
                elif total_cost is not None:
                    total_cost += val
        prereq_legs, prereq_hours = prerequisite_cost(task, run_root=run_root)
        if prereq_hours is None:
            total_with_prereq: float | None = None
        elif total_cost is None:
            total_with_prereq = None
        else:
            total_with_prereq = prereq_hours + total_cost
        sum_rows.append({
            "task": task, "baseline": baseline, "repeat": str(repeat),
            "n_T": str(len(visible)), "n_pool": str(n),
            "O_3": "%.6f" % o3, "R_3_mean_ev": "%.6f" % r3,
            "best_selected_regret_ev": "%.6f" % bsr,
            "remaining_error_max_ev": "%.6f" % rem_max,
            "remaining_error_mean_ev": "%.6f" % rem_mean,
            "cumulative_core_hours_measured": ("%.3f" % total_cost
                                               if total_cost is not None else ""),
            "cumulative_cost_status": ("MISSING" if total_cost is None
                                       else "measured_cost_ledger"),
            "prerequisite_legs_paid": str(prereq_legs),
            "prerequisite_core_hours": ("%.3f" % prereq_hours
                                        if prereq_hours is not None else ""),
            "prerequisite_status": ("not_applicable" if prereq_legs == 0
                                    else ("MISSING" if prereq_hours is None
                                          else "measured_cost_ledger")),
            # the printed total is derived from the two PRINTED components, so a
            # reader can add the columns by hand and get the published total
            # (independent rounding made 756 rows differ by 0.001).
            "total_core_hours_incl_prerequisite": (
                ("%.3f" % (float("%.3f" % prereq_hours)
                           + float("%.3f" % total_cost)))
                if (total_cost is not None and prereq_hours is not None) else ""),
            "cost_basis_note": ("task B carries the free-label acquisition cost "
                                "(M + M_plus legs) per the plan; the user ACCEPTED this "
                                "caliber on 2026-10-21, so the B cost is reported "
                                "inclusive, never truncated"
                                if task == "B" else ""),
            "endpoint_status": ("pass" if (o3 >= O3_THRESHOLD
                                            and r3 <= R3_THRESHOLD_EV)
                                else "below_threshold"),
        })
        for i, nm in enumerate(names):
            cand_rows.append({
                "task": task, "baseline": baseline, "repeat": str(repeat),
                "n_T": str(len(visible)), "candidate": nm,
                "pred_ev": "%.6f" % preds[i],
                # D4 isolation: in a run-root replay an unqueried candidate must
                # never carry its truth value; only the queried rows may show it.
                "true_ev": ("%.6f" % y[i]
                            if (not isolate_truth or i in set(visible)) else ""),
                "queried": "1" if i in set(visible) else "0",
            })
        if len(visible) >= n:
            break
        acq = Acquirer(X, visible, [y[i] for i in visible], baseline, rng,
                       acq_version=acq_version, model=model,
                       bootstrap_seed=_bootstrap_seed_for(
                           task, repeat, model, len(visible)))
        chosen = acq.next_index()
        acq._assert_blind()
        if chosen is None or chosen in set(visible):
            break
        visible = sorted(visible + [chosen])
    return cand_rows, sum_rows


def build(repeats: int, models=MODELS,
          acq_version=DEFAULT_ACQ_VERSION, run_root=None) -> dict:
    all_cand, all_sum, endpoints = [], [], []
    for model in models:
        for task in sorted(TASK_LABEL):
            for baseline in BASELINES:
                o3s, r3s = [], []
                for repeat in range(repeats):
                    cand, srows = replay_one(task, baseline, repeat, model,
                                             acq_version, run_root=run_root,
                                             isolate_truth=run_root is not None)
                    # every row names its executor: a baseline run can never be
                    # read as a formal-model run
                    acq_name, acq_used, acq_note = acquisition_identity(
                        baseline, model, acq_version)
                    for r in cand + srows:
                        r["executed_model"] = model
                        r["prediction_model"] = model
                        r["acquisition_model"] = acq_name
                        r["acquisition_uses_executed_model"] = acq_used
                        r["acquisition_note"] = acq_note
                        r["acquisition_version"] = acq_version
                    all_cand.extend(cand)
                    all_sum.extend(srows)
                    non = [r for r in srows if int(r["n_T"]) < int(r["n_pool"])]
                    if non:
                        o3s.append(_f(non[-1]["O_3"]))
                        r3s.append(_f(non[-1]["R_3_mean_ev"]))
                rows = [r for r in all_sum
                        if r["task"] == task and r["baseline"] == baseline
                        and r["executed_model"] == model]
                try:
                    stop = empirical_stop_budget(rows, repeats=repeats)
                    stop_invalid = ""
                except ValueError as exc:
                    # an invalid batch can never yield a budget; record WHY
                    stop, stop_invalid = None, str(exc)

                desc = descriptive_mean([r for r in rows
                                         if int(r["n_T"]) < int(r["n_pool"])])
                mean_o3 = sum(o3s) / len(o3s) if o3s else None
                mean_r3 = sum(r3s) / len(r3s) if r3s else None
                endpoints.append({
                    "task": task, "baseline": baseline, "repeats": str(repeats),
                    "executed_model": model,
                    "prediction_model": model,
                    "acquisition_model": acq_name,
                    "acquisition_version": acq_version,
                    "acquisition_uses_executed_model": acq_used,
                    "model_is": ("baseline_not_formal" if model == LEGACY_MODEL
                                 else "formal_frozen_predictor"),
                    "pool_label": "wp5_AB_acceptance_replay",
                    "mean_O_3": ("%.6f" % mean_o3) if mean_o3 is not None else "",
                    "mean_R_3_mean_ev": ("%.6f" % mean_r3) if mean_r3 is not None else "",
                    "metric": "R_3_mean (v3.0 §11.2 set-mean loss)",
                    "mean_is": "descriptive_statistic_not_stop_budget",
                    "stop_budget_n_T": (str(stop) if stop is not None else ""),
                    # v3.0 §13.4: a pool too small to host TWO non-exhausted
                    # budget points (pool - 1 <= initial seed) can never host the
                    # 16/20x2 rule -- that is blocked_target_pool, which is a
                    # different statement from "the strategies did not reach it".
                    "stop_budget_status": ("invalid_input" if stop_invalid
                                           else ("computed" if stop is not None
                                                 else ("blocked_target_pool"
                                                       if len(_pool(task, run_root=run_root)[1]) <= INITIAL_SEED_SIZE + 1
                                                       else "not_reached_within_pool"))),
                    "stop_budget_invalid_reason": stop_invalid,
                    "stop_budget_note": ("not_reached_within_pool is an honest "
                                         "'the pool never reached it'; "
                                         "invalid_input means the batch could "
                                         "not be evaluated at all"),
                    "O_3_threshold": "%.6f" % O3_THRESHOLD,
                    "R_3_threshold_ev": "%.6f" % R3_THRESHOLD_EV,
                    "n_pool": str(len(_pool(task, run_root=run_root)[1])),
                })
    return {"candidates": all_cand, "summary": all_sum, "endpoints": endpoints}


def _fields_of(rows: list[dict]) -> list[str]:
    base = []
    for r in rows:
        for k in r:
            if k not in base:
                base.append(k)
    return base


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=_fields_of(rows), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def write_outputs(data: dict, repeats: int,
                  models_at_write=MODELS,
                  acq_version=DEFAULT_ACQ_VERSION, run_root=None) -> None:
    _n_features = len(_pool("A", run_root=run_root)[0][0])
    paths = output_paths(acq_version, run_root)
    paths["dir"].mkdir(parents=True, exist_ok=True)
    _write_csv(paths["candidates"], data["candidates"])
    _write_csv(paths["summary"], data["summary"])
    _write_csv(paths["endpoints"], data["endpoints"])
    index = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "inputs": {_display(p): _sha256(p)
                   for p in ([_run_root_pool(run_root), COST]
                             + ([REPO / "outputs" / "week7" / "features_core.csv"]
                                if run_root is None else
                                [Path(run_root) / "learner_view" / "A_features.csv",
                                 Path(run_root) / "learner_view" / "B_features.csv"]))},
        "contract": {
            "pool": ("target_pool_AB.csv holds all 12 molecules for audit, but the "
                     "CONFIRMATORY replay admits only qc_complete_pair rows (task "
                     "A: 6 -> 8 today, task B: 5 -> 7 today as recovery released "
                     "states; the stop budget is evaluated ON THIS SUBSET and "
                     "must never be read as the full 12-molecule pool"),
            "subset_sizes_at_write": {
                "task_A_pool": len(_pool("A", run_root=run_root)[1]),
                "task_B_pool": len(_pool("B", run_root=run_root)[1]),
                "frozen_target": 12,
                "note": "derived from _pool() at write time; a stop point reached "
                        "on a subset is a subset result by construction",
            },
            "paired_initial_set": "shared by all four baselines per task+repeat",
            "stop_rule": ("JOINT success (v3.0 §13.4): the same batch of repeats "
                          "must succeed at BOTH consecutive non-exhausted points "
                          "(set intersection >= 16/20), never per-point counts"),
            "cost": ("measured_cost_ledger; task B pays the FULL-POOL free-label "
                     "prerequisite once (12 molecules x M_tzvpd+M_plus) and then "
                     "only Li legs per query; task A pays its free pair per query; "
                     "MISSING when a leg has no measured value; the 0.6/yr "
                     "ASSUMED_CONSTANT scenario stays in the legacy replay only"),
            "blindness": "Acquirer never receives the full label vector",
            # v3.1 item 5: the model is an EXECUTED axis, not a claim about a
            # library file.  The legacy neighbour mean stays under its own name.
            "executed_models": list(models_at_write),
            "model_contracts": {
                m: ({"executed_model": m,
                     "kind": "baseline_not_formal",
                     "note": "legacy k-nearest-neighbour mean, kept so older "
                             "results stay reproducible; NEVER presented as a "
                             "formal model"}
                    if m == LEGACY_MODEL else _contract(m, _n_features))
                for m in models_at_write
            },
            # NEXT_ACTIONS item 2: the acquisition identity is declared, and the
            # ONE honest thing to say about it today is that it is NOT the model
            "acquisition_identity": {
                b: acquisition_identity(b, "unset", acq_version)[0]
                for b in BASELINES
            },
            "acquisition_version_in_this_run": acq_version,
            "acquisition_versions_available": list(ACQ_VERSIONS),
            "acquisition_version_default": DEFAULT_ACQ_VERSION,
            "acquisition_uses_executed_model": {
                b: acquisition_identity(b, "unset", acq_version)[1]
                for b in BASELINES
            },
            "acquisition_v2_status": (
                "model_v2 is IMPLEMENTED and dev-verified on the current "
                "sub-pool (tests/test_wp5_acquisition_v2.py), but the plan "
                "requires the formal full replay to wait for STABLE labels: "
                + (("the products here were produced by the default knn_v1, so "
                    "this index describes the CONTROL run.  A full model_v2 replay "
                    "must be a separate, declared run once the ensemble labels "
                    "stop moving.")
                   if acq_version == DEFAULT_ACQ_VERSION else
                   ("the products here were produced by the ACQUISITION "
                    "model_v2 (model-driven uncertainty / ranking-aware), NOT by "
                    "knn_v1 -- this directory is the model_v2 sibling and never "
                    "overwrites the control.  Treat it as a DEV-VERIFICATION run: "
                    "a formal, declared run must still be re-issued once the "
                    "ensemble labels stop moving."))),
            "acquisition_open_decision": (
                "wiring the acquisition to the executed model WOULD CHANGE every "
                "reported number, so it is a plan-level decision and has NOT been "
                "done here.  Until it is, the A/B comparison varies the EVALUATION "
                "model and holds the ACQUISITION fixed; the four models therefore "
                "share one queried sequence per (task, baseline, repeat).  "
                "Measured evidence: tests/test_wp5_model_axis_invariants.py pins "
                "the identical sequences."),
            "model_comparison_rule": (
                "the formal comparison runs every declared model on the SAME "
                "split, features and acquisition budgets; a baseline winning on "
                "this subset is a result, not a failure to report"),
        },
        "rows": {"AB_candidate_rounds": len(data["candidates"]),
                 "AB_round_summary": len(data["summary"]),
                 "AB_axis_endpoint": len(data["endpoints"])},
        "protocol": declared_protocol(),
        "outputs": dict({
            "directory": _display(paths["dir"]),
            "is_control_directory":
                (acq_version == DEFAULT_ACQ_VERSION and run_root is None),
            "acquisition_version": acq_version,
        }, **({} if run_root is None else {
            "run_root": _display(Path(run_root)),
            "learner_evaluator_isolated": True,
        })),
    }
    paths["index"].write_text(
        json.dumps(index, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")


def declared_protocol() -> dict:
    """The FROZEN protocol a run directory must declare.

    Written into the index so any table can be traced to the exact
    hyperparameters, seeds, thresholds and acquisition version that produced it.
    A drifted constant makes ``run_manifest_problems`` fail -- silently changing
    a hyperparameter would otherwise be invisible in the artifacts.
    """
    import wp5_formal_models as _fm
    return {
        "feature_dim": _fm.FEATURE_DIM,
        "rbf_gamma": _fm.RBF_GAMMA,
        "ridge_lambda": _fm.RIDGE_LAMBDA,
        "gpr_noise": _fm.GPR_NOISE,
        "acq_bootstrap_replicates": _fm.ACQ_BOOTSTRAP_REPLICATES,
        "acq_bootstrap_seed": _fm.ACQ_BOOTSTRAP_SEED,
        "repeats": REPEATS,
        "k_top": K_TOP,
        "o3_threshold": "%.6f" % O3_THRESHOLD,
        "r3_threshold_ev": "%.6f" % R3_THRESHOLD_EV,
        "frozen_target_molecules": 12,
    }


def _display(path: Path) -> str:
    """A readable path that never raises.

    The check must not crash on a directory outside the checkout (a redirected
    output root, a tmp fixture): a validator that raises reports nothing.
    """
    try:
        return str(path.relative_to(REPO))
    except ValueError:
        return str(path)


def run_manifest_problems(acq_version=DEFAULT_ACQ_VERSION, run_root=None) -> list:
    """READ-ONLY consistency check of one version's run directory.

    Returns a list of human-readable problems ([] = consistent).  Never writes,
    never creates a directory, and never falls back to another version's files.

    With ``run_root`` the whole D4 root is validated first (manifest, input
    hashes, learner/evaluator split, protocol, pending D5/D6 outputs).  A missing
    version directory is VALID at D4: the replay has not run yet.
    """
    if run_root is not None:
        from build_wp5_target_pool import validate_run_root
        problems = ["run root: %s" % p
                    for p in validate_run_root(run_root)["problems"]]
        paths = output_paths(acq_version, run_root)
        d = paths["dir"]
        if not d.is_dir():
            return problems          # D5/D6 pending: valid D4 environment
        if not paths["index"].is_file():
            problems.append("version manifest missing: %s" % paths["index"].name)
            return problems
        try:
            index = json.loads(paths["index"].read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            problems.append("version manifest unreadable: %r" % (exc,))
            return problems
        if (index.get("outputs") or {}).get("acquisition_version") != acq_version:
            problems.append("version manifest declares acquisition_version=%r, "
                            "directory is %r" % (
                                (index.get("outputs") or {}).get("acquisition_version"),
                                acq_version))
        for key, name in (("candidates", "AB_candidate_rounds"),
                          ("summary", "AB_round_summary"),
                          ("endpoints", "AB_axis_endpoint")):
            path = paths[key]
            if not path.is_file():
                problems.append("table missing: %s" % path.name)
                continue
            with path.open(encoding="utf-8") as fh:
                n = sum(1 for _ in fh) - 1
            want = (index.get("rows") or {}).get(name)
            if want is not None and int(want) != n:
                problems.append("%s has %d rows, manifest declares %s"
                                % (name, n, want))
        return problems

    problems = []
    paths = output_paths(acq_version)
    d = paths["dir"]
    if not d.is_dir():
        return ["run directory missing: %s" % _display(d)]
    if not paths["index"].is_file():
        return ["run manifest missing: %s" % paths["index"].name]
    try:
        index = json.loads(paths["index"].read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return ["run manifest unreadable: %r" % (exc,)]

    is_control = acq_version == DEFAULT_ACQ_VERSION
    declared = index.get("outputs") or {}
    if declared.get("acquisition_version") != acq_version:
        problems.append("manifest declares acquisition_version=%r, directory is %r"
                        % (declared.get("acquisition_version"), acq_version))
    if bool(declared.get("is_control_directory")) != is_control:
        problems.append("manifest is_control_directory=%r for %r"
                        % (declared.get("is_control_directory"), acq_version))
    if is_control and d != BLIND:
        problems.append("the control run must live in %s" % BLIND.name)

    # protocol drift
    recorded = index.get("protocol")
    if not recorded:
        problems.append("manifest declares no protocol (hyperparameters cannot be traced)")
    else:
        for k, want in sorted(declared_protocol().items()):
            if str(recorded.get(k)) != str(want):
                problems.append("protocol drift on %s: recorded %r, current %r"
                                % (k, recorded.get(k), want))

    # stale inputs
    for rel, want in sorted((index.get("inputs") or {}).items()):
        path = REPO / rel
        if not path.is_file():
            problems.append("declared input missing: %s" % rel)
            continue
        if _sha256(path) != want:
            problems.append("declared input changed since the run: %s" % rel)

    # the tables must exist and hold the declared number of rows
    for key, name in (("candidates", "AB_candidate_rounds"),
                      ("summary", "AB_round_summary"),
                      ("endpoints", "AB_axis_endpoint")):
        path = paths[key]
        if not path.is_file():
            problems.append("table missing: %s" % path.name)
            continue
        with path.open(encoding="utf-8") as fh:
            n = sum(1 for _ in fh) - 1
        want = (index.get("rows") or {}).get(name)
        if want is not None and int(want) != n:
            problems.append("%s has %d rows, manifest declares %s" % (name, n, want))
    return problems


def check_run(acq_version=DEFAULT_ACQ_VERSION, run_root=None) -> int:
    problems = run_manifest_problems(acq_version, run_root)
    if problems:
        print("RUN MANIFEST FAILED -- %s" % acq_version)
        for p in problems:
            print("  - %s" % p)
        return 1
    if run_root is not None and not output_paths(acq_version, run_root)["dir"].is_dir():
        print("RUN ROOT OK -- %s; replay outputs PENDING_D5_D6 (%s)"
              % (_display(Path(run_root)), acq_version))
        return 0
    print("RUN MANIFEST OK -- %s is self-consistent and current" % acq_version)
    return 0


def check(repeats: int, acq_version=DEFAULT_ACQ_VERSION, run_root=None) -> int:
    paths = output_paths(acq_version, run_root)
    if (run_root is not None
            and not any(paths[k].is_file()
                        for k in ("candidates", "summary", "endpoints"))):
        print("CHECK OK -- %s environment valid; replay outputs PENDING_D5_D6"
              % _display(Path(run_root)))
        return 0
    data = build(repeats, acq_version=acq_version, run_root=run_root)
    for path, rows in ((paths["candidates"], data["candidates"]),
                       (paths["summary"], data["summary"]),
                       (paths["endpoints"], data["endpoints"])):
        if not rows:
            continue
        buf = io.StringIO()
        w = csv.DictWriter(buf, fieldnames=_fields_of(rows), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        disk = path.read_text(encoding="utf-8") if path.is_file() else ""
        if disk != buf.getvalue():
            print("CHECK FAILED -- %s drifted" % path.name)
            return 1
    print("CHECK OK -- %s A/B replay tables match recomputation"
          % acq_version)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--repeats", type=int, default=REPEATS)
    ap.add_argument("--quick", action="store_true", help="smoke: 2 repeats, task A")
    ap.add_argument("--check", action="store_true",
                    help="READ-ONLY: recompute in memory and byte-compare")
    ap.add_argument("--check-run", action="store_true",
                    help="READ-ONLY: validate this version's run manifest "
                         "(directory ownership, protocol drift, stale inputs, "
                         "row counts) and never write")
    ap.add_argument("--acq-version", default=DEFAULT_ACQ_VERSION,
                    choices=list(ACQ_VERSIONS),
                    help="knn_v1 (legacy, default) or model_v2 (model-driven; "
                         "dev verification only until the labels are stable)")
    ap.add_argument("--run-root", default=None,
                    help="D4 versioned run root; omit for the historical "
                         "blind_replay path (byte-identical behaviour)")
    args = ap.parse_args(argv)
    if args.check:
        return check(args.repeats, args.acq_version, args.run_root)
    if args.check_run:
        return check_run(args.acq_version, args.run_root)
    data = build(2 if args.quick else args.repeats,
                 acq_version=args.acq_version, run_root=args.run_root)
    write_outputs(data, 2 if args.quick else args.repeats,
                  acq_version=args.acq_version, run_root=args.run_root)
    print("wrote A/B replay: candidates=%d summary=%d endpoints=%d"
          % (len(data["candidates"]), len(data["summary"]), len(data["endpoints"])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
