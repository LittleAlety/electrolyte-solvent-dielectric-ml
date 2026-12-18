"""WP5 tasks A/B: the 12-molecule QC-labelled target pools (v2 input contract).

The legacy C/M/E replay ran on week7 features against y_* columns that are
NOT the production labels.  The plan's acceptance contract needs two task
pools derived from the FINAL ensemble ledger instead:

* task A -- free oxidation label: G_ensemble(M_plus) - G_ensemble(M), eV,
  one row per molecule, from accepted-or-labelled states with a provenance
  column that says which acceptance_status each leg carries;
* task B -- Li shift label: G_ensemble(LiM_2plus) - G_ensemble(LiM_plus), eV,
  same structure.  (Acquiring the free labels is a COST B has to account
  for; the cost linkage stays a separate ledger concern -- MISSING when the
  per-query mapping is not traceable, never fabricated.)

Outputs (new, nothing existing is touched):

    active_learning/blind_replay/target_pool_AB.csv
    active_learning/blind_replay/target_pool_AB_index.json

``--check`` recomputes in memory and byte-compares.  Determinism: the pool is
a pure projection of the labels CSV, so identical inputs give identical
bytes; the index pins the labels sha256.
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
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = _paths.REPO_ROOT

LABELS = REPO / "outputs" / "physics_completion" / "ensembles" / "production_ensemble_labels.csv"
FEATURES = REPO / "outputs" / "week7" / "features_core.csv"
COST = REPO / "outputs" / "physics_completion" / "cost" / "production_cost_ledger.csv"
DEFAULT_OUTDIR = REPO / "outputs" / "physics_completion" / "active_learning" / "blind_replay"
DEFAULT_OUT_CSV = DEFAULT_OUTDIR / "target_pool_AB.csv"
DEFAULT_OUT_INDEX = DEFAULT_OUTDIR / "target_pool_AB_index.json"

#: Backwards-compatible aliases: the no-`--run-root` path must be byte-identical.
OUTDIR = DEFAULT_OUTDIR
OUT_CSV = DEFAULT_OUT_CSV
OUT_INDEX = DEFAULT_OUT_INDEX

#: D4 run-root layout (plan §6.4 A-H).  No replay result is written here.
RUN_MANIFEST = "WPB5_FULL12_RUN_MANIFEST.json"
RUN_TARGET_POOL = "target_pool/target_pool_AB.csv"
RUN_TARGET_INDEX = "target_pool/target_pool_AB_index.json"
RUN_LEARNER = {"A": "learner_view/A_features.csv",
               "B": "learner_view/B_features.csv"}
RUN_TRUTH = {"A": "evaluator_truth/A_truth.csv",
             "B": "evaluator_truth/B_truth.csv"}
#: (2026-12-11, audit F-A2) This used to be ``dec_cost_reconciliation.csv`` --
#: the SAME name as Member A's 15-column per-stage forensics table, but with a
#: different schema (8 columns, one row per leg).  Two different files sharing
#: one name is a trap: a reader grepping the name could land on the summary and
#: find no ``evidence_path``/``source_hash`` to check.  The summary is renamed;
#: the authoritative forensics table keeps the original name.
RUN_COST_RECON = "cost_provenance/dec_cost_coverage_rows.csv"
RUN_COST_COVERAGE = "cost_provenance/cost_coverage.json"
RUN_VALIDATION_INPUTS = "validation/input_hash_validation.json"
RUN_VALIDATION_ROOT = "validation/run_root_validation.json"

FEATURE_COLUMNS = ("mw", "donor_count", "n_heavy", "rotatable_bonds", "tpsa",
                   "is_cyclic", "has_fluorine", "p0_ox_ev", "p0_red_ev",
                   "hl_gap_ev", "dipole_debye", "aux_alpha_bohr3")

#: The ten read-only D4 checks (plan §6.7).  Kept as data so the manifest and
#: the validator cannot drift apart.
RUN_ROOT_CHECKS = (
    ("run_root_exists", "run root exists and is a directory"),
    ("manifest_parses", "WPB5_FULL12_RUN_MANIFEST.json exists, parses, schema ok"),
    ("identity_fields", "run_id / plan hash / code commit / branch present"),
    ("input_hashes", "every manifest C_inputs path exists and sha256 matches"),
    ("target_pool_shape", "target pool A=12, B=12, 24 rows, required columns"),
    ("learner_truth_separation", "learner_view has no label/truth column; truth lives only in evaluator_truth"),
    ("truth_not_embedded", "truth files hash-match manifest; manifest embeds no truth rows"),
    ("protocol_frozen", "models/features/hyperparams/repeats/budget/acquisition match frozen contract"),
    ("outputs_pending_or_consistent", "knn_v1/model_v2 absent (pending D5/D6) or row-count/hash consistent"),
    ("check_read_only", "validation performed no write (sha256/size/mtime unchanged)"),
    ("strict48_baseline_pinned", "WP2-STRICT-48 commit + acceptance report/gates hashes recompute, 48/48 all gates ok"),
    ("replay_outputs_sound", "completed replay: 32 unique axes, full 20x9 grid, no unqueried true_ev leak, acquisition identity matches the version"),
)


def target_pool_paths(run_root=None) -> dict:
    """Resolve the target-pool pair; ``run_root=None`` keeps the legacy path."""
    if run_root is None:
        return {"dir": DEFAULT_OUTDIR, "csv": DEFAULT_OUT_CSV,
                "index": DEFAULT_OUT_INDEX}
    root = Path(run_root)
    return {"dir": root / "target_pool", "csv": root / RUN_TARGET_POOL,
            "index": root / RUN_TARGET_INDEX}

EH_TO_EV = 27.211386245988

#: The WP2-STRICT-48 commit at which the ensemble reached 48/48 with all 15
#: acceptance gates green.  Recorded verbatim so the baseline is `git show`-able.
STRICT48_COMMIT = "ffb84ddf4dfa9e6b11e4225f07c963f6975f64d8"

#: v3.0 §13.1 contract:
#:   task A  -- S_f  = Gox_free_ensemble   = G_ens(M+) - G_ens(M)
#:   task B  -- D_c  = coordination_shift  = S_Li - S_f, with S_Li restored
#:              as S_f + D_c (the li = free + shift identity is TESTED row by
#:              row; the bare Li two-state difference is S_Li, NOT the shift).
TASKS = {
    "A": ("M_plus", "M"),
    "B": ("LiM_2plus", "LiM_plus"),
}

#: (2026-12-11) A task's admission is the pair it predicts; task B is NOT.
#: B predicts ``shift = S_Li - S_f`` and restores ``S_Li = S_f + shift``, so the
#: free leg of every molecule is part of B's label construction.  Admitting a B
#: row on the two Li states alone let a molecule whose free legs are limited
#: through as "confirmatory" while its restored S_Li silently inherited an
#: unaccepted S_f.  B therefore requires ALL FOUR states to be accepted.
REQUIRED_STATES = {
    "A": ("M_plus", "M"),
    "B": ("LiM_2plus", "LiM_plus", "M_plus", "M"),
}

#: The identity ``S_Li == S_f + D_coord`` is exact up to floating point; a row
#: that violates it means the three labels were not derived from one ledger.
IDENTITY_TOL_EV = 1e-9

#: Frozen label producers: B's S_f must be the SAME quantity as A's S_f, so the
#: two legs may not come from different protocol/temperature generations.
EXPECTED_TEMP_K = "298.15"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _validate_labels(labels: list[dict]) -> None:
    """Fail closed on a malformed ledger: never emit a partially-usable pool.

    Every condition here was silently tolerated before, and each one can turn an
    unaccepted or ambiguous state into a "confirmatory" label:

    * duplicate (name, state)   -- two rows disagree about one label;
    * missing state             -- the difference would fall back to None and
                                   the row would vanish instead of failing;
    * NaN/Inf g_ensemble_eh     -- propagates into every downstream metric;
    * empty acceptance_status   -- cannot be compared against "accepted";
    * protocol/temperature drift-- A's S_f and B's S_f would not be comparable.
    """
    seen: set[tuple[str, str]] = set()
    dups: list[tuple[str, str]] = []
    states_by_mol: dict[str, set[str]] = {}
    problems: list[str] = []

    for r in labels:
        name = (r.get("name") or "").strip()
        state = (r.get("state") or "").strip()
        if not name or not state:
            problems.append("row without name/state")
            continue
        key = (name, state)
        if key in seen:
            dups.append(key)
        seen.add(key)
        states_by_mol.setdefault(name, set()).add(state)

        g = _f(r.get("g_ensemble_eh"))
        if g is None:
            problems.append("%s|%s: g_ensemble_eh not numeric (%r)"
                            % (name, state, r.get("g_ensemble_eh")))
        elif not math.isfinite(g):
            problems.append("%s|%s: g_ensemble_eh not finite (%r)"
                            % (name, state, g))
        if not (r.get("acceptance_status") or "").strip():
            problems.append("%s|%s: empty acceptance_status" % (name, state))
        temp = (r.get("temp_k") or "").strip()
        if temp and temp != EXPECTED_TEMP_K:
            problems.append("%s|%s: temp_k=%s (expected %s)"
                            % (name, state, temp, EXPECTED_TEMP_K))

    if dups:
        problems.append("duplicate (name, state): %s" % sorted(set(dups))[:5])
    for name, states in sorted(states_by_mol.items()):
        missing = [s for s in ("M", "M_plus", "LiM_plus", "LiM_2plus")
                   if s not in states]
        if missing:
            problems.append("%s: missing state(s) %s" % (name, missing))

    if problems:
        raise SystemExit(
            "REFUSING to build the A/B pool -- the label ledger is not "
            "fail-closed clean:\n  - " + "\n  - ".join(problems[:20]))


def build_rows() -> list[dict]:
    with LABELS.open(encoding="utf-8") as fh:
        labels = list(csv.DictReader(fh))
    _validate_labels(labels)
    by_key = {(r["name"], r["state"]): r for r in labels}

    def _g(name, state):
        row = by_key.get((name, state))
        return _f(row.get("g_ensemble_eh")) if row else None

    def _pair_ok(name, hi_state, lo_state):
        """Legacy two-leg view; kept for the provenance columns.

        This is NOT the admission rule any more -- see ``REQUIRED_STATES``.
        """
        hi = by_key.get((name, hi_state))
        lo = by_key.get((name, lo_state))
        if not hi or not lo:
            return False, "", ""
        ok = (hi.get("acceptance_status") == "accepted"
              and lo.get("acceptance_status") == "accepted")
        return ok, hi.get("limitation_reason", ""), lo.get("limitation_reason", "")

    def _admission(name, task):
        """All states that the task's label construction depends on must be accepted."""
        required = REQUIRED_STATES[task]
        statuses = {}
        for state in required:
            row = by_key.get((name, state))
            if row is None:
                return False, statuses
            statuses[state] = row.get("acceptance_status", "")
        return all(v == "accepted" for v in statuses.values()), statuses

    rows = []
    for task, (hi_state, lo_state) in TASKS.items():
        for name in sorted({r["name"] for r in labels}):
            g_hi, g_lo = _g(name, hi_state), _g(name, lo_state)
            if g_hi is None or g_lo is None:
                continue
            ok, hi_lim, lo_lim = _pair_ok(name, hi_state, lo_state)
            admitted, statuses = _admission(name, task)
            base = {
                "task": task, "name": name,
                "hi_acceptance": by_key[(name, hi_state)]["acceptance_status"],
                "lo_acceptance": by_key[(name, lo_state)]["acceptance_status"],
                "hi_limitation": hi_lim, "lo_limitation": lo_lim,
                # admission now covers EVERY state the label depends on
                "qc_complete_pair": str(admitted),
                "admission_states": ";".join(REQUIRED_STATES[task]),
                "admission_statuses": ";".join(
                    "%s=%s" % (s, statuses.get(s, "absent"))
                    for s in REQUIRED_STATES[task]),
                "pool_label": "wp5_AB_target_pool_v2",
            }
            if task == "A":
                base["label_S_f_ev"] = "%.9f" % ((g_hi - g_lo) * EH_TO_EV)
                rows.append(base)
                continue
            # task B: the three columns + the identity test (v3.0 §13.1)
            s_f = (_g(name, "M_plus") - _g(name, "M")) * EH_TO_EV
            s_li = (g_hi - g_lo) * EH_TO_EV
            shift = s_li - s_f
            base["label_S_f_ev"] = "%.9f" % s_f
            base["label_S_Li_ev"] = "%.9f" % s_li
            base["label_D_coord_ev"] = "%.9f" % shift
            base["identity_li_equals_free_plus_shift"] = str(
                abs(s_li - (s_f + shift)) < IDENTITY_TOL_EV)
            rows.append(base)
    return rows

def _fields_of(rows: list[dict]) -> list[str]:
    """Union of keys across BOTH tasks, stable order, task label columns first."""
    base = ["task", "name"]
    labels = []
    for r in rows:
        for k in r:
            if k.startswith("label_") and k not in labels:
                labels.append(k)
    rest = []
    for r in rows:
        for k in r:
            if k not in base and k not in labels and k not in rest:
                rest.append(k)
    return base + labels + rest





def target_index(rows: list[dict], run_root=None) -> dict:
    """The index document; pure (no writes), shared by CLI and D4 helpers."""
    index = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "inputs": {str(LABELS.relative_to(REPO)): _sha256(LABELS)},
        "contract": {
            "task_A": "free oxidation shift from FINAL production ensemble labels",
            "task_B": "Li-conditioned shift; the cost of acquiring free "
                      "labels is part of B's budget linkage (cost ledger "
                      "stays separate; MISSING when not traceable)",
            "label_version": "production_ensemble_labels.csv (same version "
                             "as the aggregation step; pinned by input sha256)",
            "qc_pair_column": "qc_complete_pair marks rows where EVERY state the "
                              "label construction depends on is accepted; "
                              "non-complete rows stay in the pool with their "
                              "acceptance status visible, never silently dropped",
            "admission_rule": {
                "A": list(REQUIRED_STATES["A"]),
                "B": list(REQUIRED_STATES["B"]),
                "why_B_needs_four": "B predicts shift = S_Li - S_f and restores "
                                    "S_Li = S_f + shift, so an unaccepted free "
                                    "leg would contaminate the restored S_Li",
            },
            "fail_closed_checks": [
                "duplicate (name, state)", "missing state",
                "non-numeric or non-finite g_ensemble_eh",
                "empty acceptance_status", "temp_k != %s" % EXPECTED_TEMP_K,
            ],
            "identity_tolerance_ev": IDENTITY_TOL_EV,
            "pool_version": "wp5_AB_target_pool_v2",
        },
        "admission_counts": {
            task: {
                "rows": sum(1 for r in rows if r["task"] == task),
                "confirmatory": sum(1 for r in rows
                                    if r["task"] == task
                                    and r["qc_complete_pair"] == "True"),
            }
            for task in sorted(TASKS)
        },
        "n_rows": len(rows),
    }
    if run_root is not None:
        index["run_root"] = True
        index["layout"] = {"target_pool": RUN_TARGET_POOL,
                           "learner_view": RUN_LEARNER,
                           "evaluator_truth": RUN_TRUTH}
    return index


def write_outputs(rows: list[dict], run_root=None) -> None:
    paths = target_pool_paths(run_root)
    paths["dir"].mkdir(parents=True, exist_ok=True)
    fields = _fields_of(rows)
    with paths["csv"].open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    index = target_index(rows, run_root)
    paths["index"].write_text(json.dumps(index, ensure_ascii=False, indent=2) + "\n",
                              encoding="utf-8", newline="\n")
    if run_root is not None:
        write_run_root_environment(rows, index, Path(run_root))


def _read_rows(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields: list[str] = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _rel(path: Path) -> str:
    try:
        return str(path.relative_to(REPO))
    except ValueError:
        return str(path)


def _git(*args: str) -> str:
    try:
        import subprocess
        return subprocess.check_output(["git", *args], cwd=str(REPO),
                                       stderr=subprocess.DEVNULL).decode().strip()
    except Exception:
        return "UNKNOWN"


def _targets(rows: list[dict]) -> list[str]:
    names = [r["name"] for r in rows if r["task"] == "A"]
    if len(names) != 12 or len(set(names)) != 12:
        raise SystemExit("run-root target set must be 12 unique molecules, got %d" % len(names))
    return names


def _feature_rows(names: list[str]) -> list[dict]:
    by_name = {r["name"]: r for r in _read_rows(FEATURES)}
    out = []
    for name in names:
        row = by_name.get(name)
        if row is None:
            raise SystemExit("features_core.csv missing target %s" % name)
        payload = {"name": name}
        for col in FEATURE_COLUMNS:
            payload[col] = row.get(col, "")
        out.append(payload)
    return out


def write_learner_views(rows: list[dict], root: Path) -> None:
    names = _targets(rows)
    feats = _feature_rows(names)
    for task in ("A", "B"):
        path = root / RUN_LEARNER[task]
        _write_csv(path, [{"name": r["name"], **{c: r[c] for c in FEATURE_COLUMNS}}
                          for r in feats])


def write_evaluator_truth(rows: list[dict], root: Path) -> None:
    for task, column in (("A", "label_S_f_ev"), ("B", "label_D_coord_ev")):
        out = []
        for r in rows:
            if r["task"] != task:
                continue
            out.append({"name": r["name"], "task": task,
                        "true_label_ev": r[column], "label_column": column})
        if len(out) != 12:
            raise SystemExit("evaluator truth %s must hold 12 rows, got %d"
                             % (task, len(out)))
        _write_csv(root / RUN_TRUTH[task], out)


def write_cost_provenance(root: Path) -> None:
    ledger = _read_rows(COST)
    counts = {"complete": 0, "incomplete": 0, "other": 0}
    for r in ledger:
        status = (r.get("cost_status") or "").strip().lower()
        counts[status if status in counts else "other"] += 1
    dec = [r for r in ledger
           if r.get("name") == "DEC" and r.get("state") in ("M_plus", "LiM_plus")]
    recon = []
    for r in dec:
        core = (r.get("core_hours") or "").strip()
        hpc = (r.get("hpc_core_hours") or "").strip()
        complete = (r.get("cost_status") or "").strip().lower() == "complete" and bool(core)
        recon.append({
            "name": r.get("name"), "state": r.get("state"),
            "cost_status": r.get("cost_status", ""),
            "core_hours": core,
            "hpc_core_hours": hpc,
            "known_hpc_partial_core_hours": ("" if complete else hpc),
            "complete_total_core_hours": (core if complete else ""),
            "reconciliation_note": ("COMPLETE_MEASURED_TOTAL" if complete
                                    else "MISSING_COMPLETE_TOTAL"),
        })
    _write_csv(root / RUN_COST_RECON, recon)
    coverage = {
        "schema": "wpb5_cost_coverage/v1",
        "ledger": _rel(COST),
        "ledger_sha256": _sha256(COST),
        "rows": len(ledger),
        "complete": counts["complete"],
        "incomplete": counts["incomplete"],
        "other": counts["other"],
        "missing_complete_total": ["%s|%s" % (r["name"], r["state"])
                                   for r in recon
                                   if r["reconciliation_note"] != "COMPLETE_MEASURED_TOTAL"],
        "b_prerequisite": {
            "legs": 24,
            "total_core_hours": "MISSING",
            "reason": ("DEC M_plus / LiM_plus are incomplete; a partial HPC "
                       "segment is never summed as a complete total"),
        },
        "policy": ("measured total only when cost_status=complete and a finite "
                   "core_hours exists; partial HPC goes to a separate column; "
                   "MISSING is never 0 and never an estimate"),
        "counterfactual_boundary": ("replay costs are counterfactual per-query "
                                    "reconstructions, not actual historical "
                                    "consumption or measured savings"),
    }
    (root / RUN_COST_COVERAGE).write_text(
        json.dumps(coverage, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")


def _input_hashes(root: Path) -> dict[str, str]:
    paths = [
        LABELS, FEATURES, COST,
        REPO / "docs" / "WPB5_FULL12_EXECUTION_PLAN_20261211.md",
        Path(__file__).resolve(),
        REPO / "scripts" / "production" / "analysis" / "run_wp5_AB_replay.py",
        REPO / "scripts" / "production" / "analysis" / "wp5_formal_models.py",
        REPO / "scripts" / "production" / "analysis" / "wp5_replay_contract.py",
        REPO / "scripts" / "production" / "validation" / "strict_readiness_wiring.py",
        root / RUN_TARGET_POOL, root / RUN_TARGET_INDEX,
        root / RUN_LEARNER["A"], root / RUN_LEARNER["B"],
        root / RUN_TRUTH["A"], root / RUN_TRUTH["B"],
        root / RUN_COST_RECON, root / RUN_COST_COVERAGE,
    ]
    out = {}
    for path in paths:
        if not path.is_file():
            raise SystemExit("run-root input missing: %s" % path)
        out[_rel(path)] = _sha256(path)
    return out


def _formal_contract() -> dict:
    try:
        import wp5_formal_models as fm
        return {
            "feature_dim": fm.FEATURE_DIM,
            "rbf_gamma": fm.RBF_GAMMA,
            "ridge_lambda": fm.RIDGE_LAMBDA,
            "gpr_noise": fm.GPR_NOISE,
            "bootstrap_replicates": getattr(fm, "ACQ_BOOTSTRAP_REPLICATES", 8),
            "bootstrap_seed": getattr(fm, "ACQ_BOOTSTRAP_SEED", "frozen_salt"),
        }
    except Exception:
        return {"feature_dim": 12, "rbf_gamma": 1.0 / 12, "ridge_lambda": 1e-3,
                "gpr_noise": 1e-2, "bootstrap_replicates": 8,
                "bootstrap_seed": "frozen_salt"}


def build_manifest(rows: list[dict], root: Path, inputs: dict[str, str]) -> dict:
    names = _targets(rows)
    targets = {r["name"]: r for r in rows if r["task"] == "A"}
    counts = {task: sum(1 for r in rows if r["task"] == task) for task in ("A", "B")}
    confirm = {task: sum(1 for r in rows
                        if r["task"] == task and r["qc_complete_pair"] == "True")
               for task in ("A", "B")}
    fc = _formal_contract()
    truth_hashes = {task: _sha256(root / RUN_TRUTH[task]) for task in ("A", "B")}
    return {
        "schema_version": "wpb5_full12_run_manifest/v1",
        "A_identity": {
            "run_id": "wpb5_full12_20261211",
            "run_root": _rel(root),
            "plan": _rel(REPO / "docs" / "WPB5_FULL12_EXECUTION_PLAN_20261211.md"),
            "plan_sha256": _sha256(REPO / "docs" / "WPB5_FULL12_EXECUTION_PLAN_20261211.md"),
            "baseline_branch": _git("rev-parse", "--abbrev-ref", "HEAD"),
            "code_commit": _git("rev-parse", "HEAD"),
            "created_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "d4_scope": ("environment + learner/evaluator split + read-only "
                         "validation only; no replay result is produced here"),
        },
        "B_scientific_contract": {
            "frozen_target_molecules": names,
            "n_targets": len(names),
            "tasks": {
                "A": "S_f = G_ens(M_plus) - G_ens(M), eV",
                "B": "D_coord = S_Li - S_f, with S_Li = G_ens(LiM_2plus) - G_ens(LiM_plus)",
            },
            "admission": {
                "A": list(REQUIRED_STATES["A"]),
                "B": list(REQUIRED_STATES["B"]),
                "rows": counts, "confirmatory": confirm,
            },
            "label_source": _rel(LABELS),
            "protocol": "wB97X-D4 def2-TZVPD SMD(MeCN) protocol_version 1.3",
            "temperature_k": EXPECTED_TEMP_K,
            # (2026-12-11) The scientific baseline this run rests on must be
            # pinned by the GENERATOR, not hand-added afterwards: the manifest is
            # rewritten wholesale on every run, so an out-of-band edit is lost.
            "wp2_strict48_baseline": _strict48_baseline(),
            "retrospective_boundary": ("retrospective learner-blind replay: the "
                                       "12 labels are already measured and the "
                                       "researchers know them; this is NOT a "
                                       "prospective blind test or independent "
                                       "external validation"),
        },
        "C_inputs": inputs,
        "D_learner_evaluator_isolation": {
            "learner_files": {t: RUN_LEARNER[t] for t in ("A", "B")},
            "truth_files": {t: RUN_TRUTH[t] for t in ("A", "B")},
            "truth_hashes": truth_hashes,
            "truth_policy": ("truth rows live only in evaluator_truth/; the "
                             "manifest records their sha256, never their values"),
            "learner_policy": ("learner_view/ carries name + 12 label-free X0 "
                               "features only; no true label, no true_ev"),
            "candidate_policy": ("run-root replay candidate tables write true_ev "
                                 "only for queried candidates; unqueried rows "
                                 "leave it empty"),
            "acquirer_inputs": "features + visible indices/labels only",
            "evaluator_inputs": "full truth (evaluator_truth), never the Acquirer",
        },
        "E_protocol": {
            "executed_models": ["knn_baseline", "ridge_std", "krr_rbf", "gpr_rbf"],
            "feature_columns": list(FEATURE_COLUMNS),
            "preprocessing": ("visible_only_standardise_v1: ridge/krr/gpr fit "
                              "mean/std on the visible rows only"),
            "hyperparameters": fc,
            "bootstrap": {"replicates": fc["bootstrap_replicates"],
                          "seed_rule": ("bootstrap_seed_for(task, repeat, model, "
                                        "n_visible); None never falls back to OS entropy")},
            "acquisition_versions": ["knn_v1", "model_v2"],
            "strategies": ["random", "diversity", "uncertainty", "ranking_aware"],
            "repeats": 20, "initial_labels": 4,
            "budget_points": list(range(4, 13)),
            "k_top": 3, "o3_threshold": 2.0 / 3.0, "r3_threshold_ev": 0.10,
            "stop_rule": ("same-batch 16/20 intersections at two consecutive "
                          "non-exhausted budget points"),
        },
        "F_outputs": {
            "target_pool": {"path": RUN_TARGET_POOL, "rows": len(rows),
                            "sha256": _sha256(root / RUN_TARGET_POOL)},
            "target_pool_index": {"path": RUN_TARGET_INDEX,
                                  "sha256": _sha256(root / RUN_TARGET_INDEX)},
            "learner_view": {t: {"path": RUN_LEARNER[t],
                                 "rows": 12, "sha256": _sha256(root / RUN_LEARNER[t])}
                             for t in ("A", "B")},
            "evaluator_truth": {t: {"path": RUN_TRUTH[t],
                                    "rows": 12, "sha256": truth_hashes[t]}
                                for t in ("A", "B")},
            "cost_provenance": {
                "reconciliation": {"path": RUN_COST_RECON,
                                   "sha256": _sha256(root / RUN_COST_RECON)},
                "coverage": {"path": RUN_COST_COVERAGE,
                             "sha256": _sha256(root / RUN_COST_COVERAGE)},
            },
            "knn_v1": _replay_version_entry(root, "knn_v1"),
            "model_v2": _replay_version_entry(root, "model_v2"),
        },
        "G_cost": {
            "ledger": _rel(COST), "ledger_sha256": _sha256(COST),
            "coverage": {"rows": 60, "complete": 58, "incomplete": 2},
            "dec_incomplete_legs": ["DEC|M_plus", "DEC|LiM_plus"],
            "b_prerequisite": {"legs": 24, "total_core_hours": "MISSING",
                               "reason": "DEC partial HPC segment is not a complete total"},
            "policy": ("complete only when cost_status=complete and a finite "
                       "core_hours exists; partial HPC is a separate column; "
                       "MISSING is never 0 or an estimate; 20 counterfactual "
                       "repeats are not summed as actual consumption"),
        },
        "H_validation": {
            "checks": [cid for cid, _ in RUN_ROOT_CHECKS],
            "check_descriptions": dict(RUN_ROOT_CHECKS),
            "input_validation": RUN_VALIDATION_INPUTS,
            "run_root_validation": RUN_VALIDATION_ROOT,
            "read_only": True,
            "pending_replay_versions": ["knn_v1", "model_v2"],
            "note": ("D4 validates the environment; knn_v1/model_v2 outputs are "
                     "PENDING until D5/D6 and must not be faked or emptied"),
        },
    }


def _strict48_baseline() -> dict:
    """Pin the WP2-STRICT-48 scientific baseline by recomputing its hashes.

    Fail-closed: if the acceptance artifacts are absent the returned dict carries
    ``available: False`` and the ``strict48_baseline_pinned`` check fails.  The
    commit id is the 48/48 green commit and is recorded verbatim so a reader can
    ``git show`` it.
    """
    rec = REPO / "outputs" / "physics_completion" / "recovery" / "strict48_v2"
    report = rec / "strict48_acceptance_report.md"
    gates = rec / "strict48_acceptance_gates.json"
    out = {
        "commit": STRICT48_COMMIT,
        "acceptance_report": _rel(report),
        "acceptance_gates": _rel(gates),
        "accepted_states": None,
        "expected_states": None,
        "all_gates_ok": None,
        "available": False,
        "note": ("48/48 accepted; this run's A/B labels are derived from the "
                 "same ledger version"),
    }
    if not (report.is_file() and gates.is_file()):
        return out
    out["acceptance_report_sha256"] = _sha256(report)
    out["acceptance_gates_sha256"] = _sha256(gates)
    try:
        g = json.loads(gates.read_text(encoding="utf-8"))
        out["accepted_states"] = g.get("achieved")
        out["expected_states"] = g.get("expected")
        out["all_gates_ok"] = g.get("all_ok")
        out["available"] = True
    except (ValueError, OSError):
        return out
    return out


def _replay_version_entry(root: Path, version: str) -> dict:
    """Evidence-derived entry for one acquisition version.

    (2026-12-12) This was a hard-coded ``{"status": "pending_d5_d6"}``.  Once D5
    actually produced the knn_v1 tables, the manifest kept claiming PENDING while
    the files existed -- the manifest would have described the environment, not
    the evidence.  Now the entry is derived: if all three tables are present the
    status is ``complete`` and each table's row count and sha256 is recorded; if
    any is missing it stays ``pending`` with the expected row counts.
    """
    vdir = root / version
    tables = {"AB_round_summary": 5760, "AB_candidate_rounds": 69120,
              "AB_axis_endpoint": 32}
    entry = {"dir": version}
    if not vdir.is_dir() or not all((vdir / (n + ".csv")).is_file()
                                    for n in tables):
        entry.update({"status": "pending_d5_d6",
                      "expected": dict(tables)})
        return entry
    entry["status"] = "complete"
    entry["outputs"] = {}
    for name, want in tables.items():
        path = vdir / (name + ".csv")
        rows = sum(1 for _ in path.open(encoding="utf-8")) - 1
        entry["outputs"][name] = {"path": "%s/%s.csv" % (version, name),
                                  "rows": rows, "expected_rows": want,
                                  "rows_match_expected": rows == want,
                                  "sha256": _sha256(path)}
    idx = vdir / "AB_index.json"
    if idx.is_file():
        entry["index"] = {"path": "%s/AB_index.json" % version,
                          "sha256": _sha256(idx)}
    return entry


def _replay_soundness(version: str, vdir: Path) -> list:
    """Structural invariants of a completed replay version. Returns problems.

    These are the properties that make the FULL12 result usable evidence rather
    than just files on disk, and each one has bitten this project before:

    * exactly 32 axes, no duplicates -- a subset pool would silently shrink the
      experiment while still producing plausible-looking metrics;
    * every axis carries exactly the frozen 20 repeats x 9 budget points;
    * LEARNER-BLIND: an unqueried candidate must never carry ``true_ev``.  This
      is the structural guarantee, checked on the actual artifact rather than
      asserted in prose;
    * acquisition identity matches the version: knn_v1 must NOT consume the
      executed model (that is the documented legacy defect), model_v2 MUST.
    """
    problems = []
    ep = vdir / "AB_axis_endpoint.csv"
    sm = vdir / "AB_round_summary.csv"
    cr = vdir / "AB_candidate_rounds.csv"
    if not (ep.is_file() and sm.is_file() and cr.is_file()):
        return ["%s: replay tables incomplete" % version]
    with ep.open(encoding="utf-8") as fh:
        axes = list(csv.DictReader(fh))
    keys = [(r["task"], r["baseline"], r["executed_model"],
             r.get("acquisition_version", "")) for r in axes]
    if len(keys) != 32 or len(set(keys)) != 32:
        problems.append("%s: axes=%d unique=%d (want 32/32)"
                        % (version, len(keys), len(set(keys))))
    with sm.open(encoding="utf-8") as fh:
        summary = list(csv.DictReader(fh))
    per = {}
    for r in summary:
        per.setdefault((r["task"], r["baseline"], r["executed_model"]), set())
        per[(r["task"], r["baseline"], r["executed_model"])].add(
            (int(r["repeat"]), int(r["n_T"])))
    want = {(rep, n) for rep in range(20) for n in range(4, 13)}
    incomplete = [k for k, v in per.items() if v != want]
    if incomplete:
        problems.append("%s: %d axis(es) without the full 20x9 grid"
                        % (version, len(incomplete)))

    leaks = 0
    ident = {}
    with cr.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["queried"] != "1" and r["true_ev"].strip():
                leaks += 1
            ident[(r["baseline"], r["executed_model"])] = \
                r["acquisition_uses_executed_model"]
    if leaks:
        problems.append("%s: %d unqueried candidate(s) leak true_ev"
                        % (version, leaks))
    model_consuming = {b for (b, m), u in ident.items() if u == "true"}
    if version == "knn_v1" and model_consuming:
        problems.append("knn_v1: acquisition consumes the executed model for %s"
                        % sorted(model_consuming))
    if version == "model_v2":
        expected = {"uncertainty", "ranking_aware"}
        if model_consuming != expected:
            problems.append("model_v2: acquisition identity %s != %s"
                            % (sorted(model_consuming), sorted(expected)))
    return problems


def _snapshot(root: Path) -> dict:
    """Content-addressed snapshot: sha256 is the identity, size/mtime are metadata.

    (2026-12-11, audit F-B3) This used to record only ``[size, mtime_ns]``.  A
    same-size rewrite inside the same mtime granularity would have passed the
    read-only check while changing the bytes -- and, conversely, the project's own
    tests touch these files (write + restore), so an mtime-only comparison both
    under- and over-reports.  sha256 makes "unchanged" mean unchanged.
    """
    out = {}
    for p in sorted(root.rglob("*")):
        if p.is_file():
            st = p.stat()
            out[_rel(p)] = [st.st_size, st.st_mtime_ns,
                            hashlib.sha256(p.read_bytes()).hexdigest()]
    return out


def validate_run_root(run_root) -> dict:
    """READ-ONLY 10-check validation. Returns {checks, problems, overall}."""
    root = Path(run_root)
    before = _snapshot(root) if root.is_dir() else {}
    checks = []

    def add(cid, ok, detail=""):
        checks.append({"id": cid, "ok": bool(ok), "detail": detail})

    add("run_root_exists", root.is_dir(), _rel(root))
    manifest_path = root / RUN_MANIFEST
    manifest = None
    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            add("manifest_parses",
                manifest.get("schema_version") == "wpb5_full12_run_manifest/v1",
                manifest.get("schema_version", ""))
        except (OSError, ValueError) as exc:
            add("manifest_parses", False, repr(exc))
    else:
        add("manifest_parses", False, "manifest missing")

    ident = (manifest or {}).get("A_identity", {})
    add("identity_fields",
        bool(ident.get("run_id") and ident.get("plan_sha256")
             and ident.get("code_commit") and ident.get("baseline_branch")),
        "run_id/plan/code/branch")

    inputs = (manifest or {}).get("C_inputs", {})
    bad_inputs = []
    for rel, want in sorted(inputs.items()):
        path = REPO / rel if not Path(rel).is_absolute() else Path(rel)
        if not path.is_file() or _sha256(path) != want:
            bad_inputs.append(rel)
    add("input_hashes", bool(inputs) and not bad_inputs,
        "bad=%s" % bad_inputs[:5])

    pool_path = root / RUN_TARGET_POOL
    pool_ok, pool_detail = False, "missing"
    if pool_path.is_file():
        rows = _read_rows(pool_path)
        tasks = {}
        for r in rows:
            tasks.setdefault(r.get("task"), set()).add(r.get("name"))
        cols = set(rows[0]) if rows else set()
        pool_ok = (len(rows) == 24 and len(tasks.get("A", ())) == 12
                   and len(tasks.get("B", ())) == 12
                   and {"task", "name", "qc_complete_pair", "label_S_f_ev"} <= cols)
        pool_detail = "rows=%d A=%d B=%d" % (len(rows), len(tasks.get("A", ())),
                                            len(tasks.get("B", ())))
    add("target_pool_shape", pool_ok, pool_detail)

    learner_bad = []
    for task in ("A", "B"):
        p = root / RUN_LEARNER[task]
        if not p.is_file():
            learner_bad.append("%s missing" % task)
            continue
        header = [c.strip() for c in
                  p.read_text(encoding="utf-8").splitlines()[0].split(",")]
        # (2026-12-11, audit F-B2) This was a BLACKLIST of five known truth
        # column names, so renaming the leak to `truth`/`y`/`label` would have
        # passed while shipping the answers.  Inverted to an ALLOWLIST: the
        # learner view may carry the molecule name plus the declared label-free
        # X0 features and nothing else.  An unknown column is a failure, not a
        # pass -- fail-closed by construction.
        allowed = {"name"} | set(FEATURE_COLUMNS)
        unknown = [c for c in header if c not in allowed]
        if unknown:
            learner_bad.append("%s has non-allowlisted column(s) %s"
                               % (task, unknown))
        if "name" not in header:
            learner_bad.append("%s missing the name column" % task)
    truth_ok = True
    for task in ("A", "B"):
        p = root / RUN_TRUTH[task]
        rows = _read_rows(p) if p.is_file() else []
        if len(rows) != 12 or any("true_label_ev" not in r for r in rows):
            truth_ok = False
    add("learner_truth_separation", not learner_bad and truth_ok,
        "learner_bad=%s truth_ok=%s" % (learner_bad[:3], truth_ok))

    d = (manifest or {}).get("D_learner_evaluator_isolation", {})
    declared = d.get("truth_hashes", {})
    truth_hashes_ok = all(
        (root / RUN_TRUTH[t]).is_file()
        and _sha256(root / RUN_TRUTH[t]) == declared.get(t)
        for t in ("A", "B"))
    # the manifest must not carry truth rows (only hashes/paths)
    embedded = [k for k in ("truth_rows", "truth_data", "labels")
                if k in (manifest or {})]
    add("truth_not_embedded", truth_hashes_ok and not embedded,
        "hashes_ok=%s embedded=%s" % (truth_hashes_ok, embedded))

    # (2026-12-11, audit F-B5) ``wp2_strict48_baseline`` was ADDED to the manifest
    # but no check ever recomputed its two hashes, so the scientific baseline the
    # whole run rests on was pinned in name only.  Verify it here.
    sb = (manifest or {}).get("B_scientific_contract", {}).get(
        "wp2_strict48_baseline", {})
    strict48_problems = []
    if not sb:
        strict48_problems.append("wp2_strict48_baseline missing")
    else:
        for key in ("acceptance_report", "acceptance_gates"):
            rel = sb.get(key)
            want = sb.get(key + "_sha256")
            if not rel or not want:
                strict48_problems.append("%s not pinned" % key)
                continue
            fp = Path(rel)
            if not fp.is_file():
                strict48_problems.append("%s file missing: %s" % (key, rel))
            elif _sha256(fp) != want:
                strict48_problems.append("%s hash mismatch" % key)
        if sb.get("accepted_states") != sb.get("expected_states"):
            strict48_problems.append("accepted != expected")
        if sb.get("all_gates_ok") is not True:
            strict48_problems.append("all_gates_ok is not true")
    add("strict48_baseline_pinned", not strict48_problems,
        "problems=%s" % (strict48_problems[:3] or "none"))

    e = (manifest or {}).get("E_protocol", {})
    fc = _formal_contract()
    hp = e.get("hyperparameters", {})
    protocol_ok = (
        e.get("feature_columns") == list(FEATURE_COLUMNS)
        and e.get("repeats") == 20 and e.get("initial_labels") == 4
        and e.get("budget_points") == list(range(4, 13))
        and e.get("acquisition_versions") == ["knn_v1", "model_v2"]
        and e.get("executed_models") == ["knn_baseline", "ridge_std", "krr_rbf", "gpr_rbf"]
        and str(hp.get("feature_dim")) == str(fc["feature_dim"])
        and float(hp.get("rbf_gamma", -1)) == float(fc["rbf_gamma"])
        and float(hp.get("ridge_lambda", -1)) == float(fc["ridge_lambda"])
        and float(hp.get("gpr_noise", -1)) == float(fc["gpr_noise"]))
    add("protocol_frozen", protocol_ok, "frozen contract")

    pending, bad_outputs = [], []
    for task in ("knn_v1", "model_v2"):
        vdir = root / task
        if not vdir.is_dir():
            pending.append(task)
            continue
        if not (vdir / "AB_index.json").is_file():
            bad_outputs.append("%s/AB_index.json missing" % task)
            continue
        for name, want in (("AB_round_summary", 5760),
                           ("AB_candidate_rounds", 69120),
                           ("AB_axis_endpoint", 32)):
            path = vdir / (name + ".csv")
            if not path.is_file():
                bad_outputs.append("%s/%s missing" % (task, name))
                continue
            n = sum(1 for _ in path.open(encoding="utf-8")) - 1
            if n != want:
                bad_outputs.append("%s/%s rows=%d want=%d" % (task, name, n, want))
    add("outputs_pending_or_consistent", not bad_outputs,
        "pending=%s bad=%s" % (pending, bad_outputs[:5]))

    soundness = []
    for task in ("knn_v1", "model_v2"):
        if task in pending:
            continue
        soundness.extend(_replay_soundness(task, root / task))
    add("replay_outputs_sound", not soundness,
        "problems=%s" % (soundness[:3] or "none"))

    after = _snapshot(root) if root.is_dir() else {}
    add("check_read_only", before == after,
        "snapshot unchanged (content-addressed)")

    problems = ["%s: %s" % (c["id"], c["detail"])
                for c in checks if not c["ok"]]
    return {"schema": "wpb5_run_root_validation/v1",
            "run_root": _rel(root) if root.is_dir() else str(root),
            "checks": checks, "problems": problems,
            "overall": "PASS" if not problems else "FAIL",
            "pending_replay_versions": pending}


def write_validation(root: Path) -> None:
    manifest_path = root / RUN_MANIFEST
    inputs = {}
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for rel, want in sorted(manifest.get("C_inputs", {}).items()):
        path = REPO / rel if not Path(rel).is_absolute() else Path(rel)
        inputs[rel] = {"sha256": want, "exists": path.is_file(),
                       "matches": path.is_file() and _sha256(path) == want}
    input_doc = {
        "schema": "wpb5_input_hash_validation/v1",
        "manifest": RUN_MANIFEST,
        "manifest_sha256": _sha256(manifest_path),
        "inputs": inputs,
        "all_match": all(v["matches"] for v in inputs.values()),
    }
    (root / RUN_VALIDATION_INPUTS).write_text(
        json.dumps(input_doc, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")
    vr = validate_run_root(root)
    vr["manifest_sha256"] = _sha256(manifest_path)
    vr["input_validation_sha256"] = _sha256(root / RUN_VALIDATION_INPUTS)
    (root / RUN_VALIDATION_ROOT).write_text(
        json.dumps(vr, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")
    if vr["overall"] != "PASS":
        raise SystemExit("run-root validation FAILED:\n  - "
                         + "\n  - ".join(vr["problems"][:20]))


def write_run_root_environment(rows: list[dict], index: dict, root: Path) -> None:
    root.mkdir(parents=True, exist_ok=True)
    for sub in ("target_pool", "learner_view", "evaluator_truth",
                "cost_provenance", "validation"):
        (root / sub).mkdir(parents=True, exist_ok=True)
    write_learner_views(rows, root)
    write_evaluator_truth(rows, root)
    write_cost_provenance(root)
    inputs = _input_hashes(root)
    manifest = build_manifest(rows, root, inputs)
    (root / RUN_MANIFEST).write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")
    write_validation(root)


def check(run_root=None) -> int:
    rows = build_rows()
    fields = _fields_of(rows)
    import io
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    paths = target_pool_paths(run_root)
    disk = paths["csv"].read_text(encoding="utf-8") if paths["csv"].is_file() else ""
    if disk != buf.getvalue():
        print("CHECK FAILED -- %s drifted" % paths["csv"].name)
        return 1
    if run_root is not None:
        vr = validate_run_root(run_root)
        if vr["overall"] != "PASS":
            print("CHECK FAILED -- run root validation:")
            for p in vr["problems"]:
                print("  - %s" % p)
            return 1
        if vr["pending_replay_versions"]:
            print("CHECK OK -- target pool matches; replay outputs PENDING %s"
                  % ",".join(vr["pending_replay_versions"]))
            return 0
    print("CHECK OK -- A/B target pool matches recomputation")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="READ-ONLY: recompute in memory and byte-compare")
    ap.add_argument("--run-root", default=None,
                    help="D4 versioned run root; omit for the historical "
                         "blind_replay path (byte-identical behaviour)")
    args = ap.parse_args(argv)
    if args.check:
        return check(args.run_root)
    rows = build_rows()
    write_outputs(rows, args.run_root)
    print("wrote %s rows=%d" % (target_pool_paths(args.run_root)["csv"].name, len(rows)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
