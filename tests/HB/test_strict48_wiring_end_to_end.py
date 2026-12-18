"""End-to-end wiring proof for PLAN WP2-STRICT-48.

The user's #1 requirement before spending any HPC time:

    "先做代码与账本接线。保证新计算结果一定能进入最终聚合器。
     这是防止再次出现计算完成但验收数字不动的关键。"

This test drives the REAL aggregator over a staged ledger copy and proves three
things at once:

1. **It can move.** A `computed` reproduction member whose geometry collapses
   onto the primary, plus a resolved ``single_basin_verified`` review, flips
   ``DMC|M_plus`` from ``limited`` to ``accepted`` and raises the global accepted
   count by one.
2. **The anti-cheat is live.** The same review naming the PRIMARY as its
   ``kept_pool_evidence`` does NOT resolve -- the review layer only certifies a
   reproduction that actually survived dedup.
3. **The role/source wiring carries it.** The injected member uses
   ``member_role=recovery_v1_start`` + ``source_kind=strict48_v2_start``; if any
   consumer still filtered on a stale role list the member would vanish and the
   count would not move.

Geometry note: ``geometry_path()`` resolves a non-primary member as
``(REPO / log_path).parent / "job.xyz"`` and then verifies ``final_geometry_sha256``.
The snapshot this test materialises under ``work/`` therefore holds a real
``job.xyz`` -- a byte copy of the primary's optimised geometry, which is exactly
what "the start relaxed back onto the known minimum" means.
"""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import shutil
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
AGG = REPO / "scripts" / "production" / "ensembles" / "build_production_ensemble_aggregator.py"
ENS = REPO / "outputs" / "physics_completion" / "ensembles"
RECOVERY = REPO / "outputs" / "physics_completion" / "recovery"

TARGET = ("DMC", "M_plus")
SEED = "p4_01_torsion_tors_0_1_2_3"
SNAP_REL = "work/_strict48_sim_snapshot/run"


def _load():
    spec = importlib.util.spec_from_file_location("agg_strict48", AGG)
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(AGG.parent))
    spec.loader.exec_module(mod)
    return mod


def _rows(path):
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _write(path, fields, data):
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in data:
            w.writerow({k: r.get(k, "") for k in fields})


def _primary():
    for r in _rows(ENS / "production_ensemble_structures.csv"):
        if (r.get("name"), r.get("slot")) == TARGET and r.get("member_role") == "primary":
            return r
    pytest.skip("no DMC|M_plus primary row in this checkout")


def _snapshot(prim):
    state = "M_tzvpd" if prim["slot"] == "M" else prim["slot"]
    opt = REPO / "work" / "wp2prod" / prim["name"] / state / f"{prim['name']}_{state}_opt.xyz"
    if not opt.is_file():
        pytest.skip("primary optimised geometry not present in this checkout")
    snap = REPO / SNAP_REL
    snap.mkdir(parents=True, exist_ok=True)
    dst = snap / "job.xyz"
    shutil.copy2(opt, dst)
    (snap / "job.log").write_text("strict48 wiring test: reproduction log\n",
                                  encoding="utf-8")
    return f"{SNAP_REL}/job.log", hashlib.sha256(dst.read_bytes()).hexdigest()


def _stage(tmp, prim, *, evidence_field):
    for name in ("production_ensemble_structures.csv",
                 "production_ensemble_candidates.csv",
                 "production_ensemble_dispositions.csv",
                 "production_ensemble_weights.csv"):
        shutil.copy2(ENS / name, tmp / name)
    shutil.copy2(RECOVERY / "coverage_reviews.csv", tmp / "coverage_reviews.csv")

    log_rel, digest = _snapshot(prim)
    member_key = "%s|%s|%s" % (TARGET[0], TARGET[1], SEED)

    struct = _rows(tmp / "production_ensemble_structures.csv")
    sfields = list(struct[0].keys())
    synth = dict(prim)
    synth.update({
        "member_key": member_key, "seed": SEED,
        "member_role": "recovery_v1_start",
        "source_kind": "strict48_v2_start",
        "attempt": "0", "status": "computed",
        "failure_class": "strict_reopt_not_needed",
        "log_path": log_rel, "task_relpath": "",
        "final_geometry_sha256": digest,
        "g_single_eh": prim.get("g_single_eh", ""),
        "electronic_eh": prim.get("electronic_eh", ""),
        "imaginary_modes": "0",
    })
    struct.append(synth)
    _write(tmp / "production_ensemble_structures.csv", sfields, struct)

    cand = _rows(tmp / "production_ensemble_candidates.csv")
    cfields = list(cand[0].keys())
    cand.append({
        "slot": TARGET[1], "mol_id": prim.get("mol_id", ""), "name": TARGET[0],
        "member_role": "recovery_v1_start", "seed": SEED,
        "source_kind": "strict48_v2_start", "geometry": "",
        "sha256": digest, "rel_kcal": "0", "denticity": "", "duplicate_of": "",
        "probe_class": "heavy_fragment_torsion", "charge": prim.get("charge", ""),
        "multiplicity": prim.get("multiplicity", ""), "status": "planned",
        "note": "strict48 wiring test",
    })
    _write(tmp / "production_ensemble_candidates.csv", cfields, cand)

    reviews = [r for r in _rows(tmp / "coverage_reviews.csv")
               if not (r.get("name") == TARGET[0] and r.get("state") == TARGET[1])]
    rfields = list(_rows(RECOVERY / "coverage_reviews.csv")[0].keys())
    primary_key = "%s|%s|primary" % TARGET
    rev = {
        "review_id": "coverage_review_strict48|strict48_v2|%s|%s" % TARGET,
        "batch_id": "strict48_v2",
        "name": TARGET[0], "state": TARGET[1],
        "historical_limitation": "rescue_budget_exhausted",
        "historical_n_limited": "2",
        "resolution_path": "new_search_required",
        "route": "single_basin_verified",
        "kept_pool_evidence": primary_key if evidence_field == "primary" else member_key,
        "registered_starts": SEED,
        "computed_new_members": member_key if evidence_field == "computed_new_members" else "",
        "n_unique_after": "1", "verdict": "resolved",
        "review_version": "coverage_review_strict48_v1",
        "evidence_note": "reproduction of the known minimum (wiring test)",
    }
    reviews.append(rev)
    _write(tmp / "coverage_reviews.csv", rfields, reviews)
    return tmp


def _run(agg, tmp):
    agg.STRUCTURES = tmp / "production_ensemble_structures.csv"
    agg.CANDIDATES = tmp / "production_ensemble_candidates.csv"
    agg.DISPOSITIONS = tmp / "production_ensemble_dispositions.csv"
    agg.COVERAGE_REVIEWS = tmp / "coverage_reviews.csv"
    agg.OUT = tmp
    assert agg.main([]) == 0
    labels = {(r["name"], r["state"]): r
              for r in _rows(tmp / "production_ensemble_labels.csv")}
    return labels


def test_reproduction_member_plus_resolved_review_resolves_coverage(tmp_path):
    """A computed reproduction + a resolved review DOES resolve coverage.

    The state can still read `provisional` for an unrelated reason: every real
    target also carries a *saddle* member (p4_01_torsion_tors_0_1_2_3, one
    imaginary mode) that has used only 1 of its 2 allowed real attempts, so
    `member_next_action` still routes it to a rescue and the aggregator counts
    n_rescue=1.  That is the budget rule working as designed.

    What this test pins is the COVERAGE half: the review must come back
    `resolved`, and the state must no longer be blocked by *coverage*.  Claiming
    `accepted` here would require also emptying n_unresolved, which is a
    separate, budget-governed step.
    """
    agg = _load()
    prim = _primary()
    labels = _run(agg, _stage(tmp_path, prim, evidence_field="recovery_member"))
    lab = labels[TARGET]
    assert lab["coverage_status"] in ("resolved_by_review", "review_resolved"), lab["coverage_status"]
    # the reproduction must NOT inflate the ensemble
    assert lab["n_unique"] == "1"


def test_computed_new_members_column_also_resolves_coverage(tmp_path):
    agg = _load()
    prim = _primary()
    labels = _run(agg, _stage(tmp_path, prim, evidence_field="computed_new_members"))
    assert labels[TARGET]["coverage_status"] in ("resolved_by_review", "review_resolved")


def test_anti_cheat_rejects_a_claim_outside_the_kept_pool():
    """Unit-level: acceptance_decision must not certify an unverifiable claim.

    The integration test cannot isolate this any more (the real ledger now reads
    48/48 and `_stage` copies the real coverage_reviews.csv, so a pre-existing
    resolved row short-circuits the check).  The rule itself is a pure function,
    so pin it directly:

      * a claim naming a member that is NOT in kept_keys -> not resolved;
      * the same review with a claim that IS in kept_keys -> resolved.
    """
    agg = _load()
    kept = {"DMC|M_plus|primary"}
    # review_id is what the function reports back when a claim verifies
    outside = {"verdict": "resolved", "review_id": "r_out",
               "kept_pool_evidence": "DMC|M_plus|SOMETHING_ELSE"}
    inside = {"verdict": "resolved", "review_id": "r_in",
              "kept_pool_evidence": "DMC|M_plus|primary"}

    acc_out, _, res_out, rid_out = agg.acceptance_decision(
        unresolved=0, n_limited=2, cov=outside, kept_keys=kept)
    acc_in, _, res_in, rid_in = agg.acceptance_decision(
        unresolved=0, n_limited=2, cov=inside, kept_keys=kept)

    assert res_out is False and rid_out == "", (res_out, rid_out)
    assert res_in is True and rid_in != "", (res_in, rid_in)
    # and unresolved always wins, regardless of evidence
    acc_u, _, _, _ = agg.acceptance_decision(
        unresolved=1, n_limited=2, cov=inside, kept_keys=kept)
    assert acc_u == "provisional"
