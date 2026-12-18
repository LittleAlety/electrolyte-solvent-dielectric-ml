#!/usr/bin/env python3
"""End-to-end wiring simulation for PLAN WP2-STRICT-48.

Purpose (the user's #1 requirement): prove that a REAL computed recovery member
plus a resolved coverage review actually moves a state from `limited`/`provisional`
to `accepted` in the aggregator -- BEFORE any HPC compute is spent.

Method: copy the three ledgers + coverage_reviews to a temp dir, monkeypatch the
aggregator's path constants there (REPO stays real so geometry resolution uses the
genuine files), inject a synthetic `computed` reproduction member that reuses the
PRIMARY's own geometry (so the frozen dedup really runs and really collapses it),
then try several coverage-review evidence variants and print which one the
anti-cheat accepts.

Read-only with respect to the real ledgers.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import shutil
import sys
import tempfile
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402
REPO = _paths.REPO_ROOT
AGG_PATH = REPO / "scripts" / "production" / "ensembles" / "build_production_ensemble_aggregator.py"
ENS = REPO / "outputs" / "physics_completion" / "ensembles"
RECOVERY = REPO / "outputs" / "physics_completion" / "recovery"

TARGET = ("DMC", "M_plus")


def load_agg():
    spec = importlib.util.spec_from_file_location("agg_e2e", AGG_PATH)
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(AGG_PATH.parent))
    spec.loader.exec_module(m)
    return m


def rows(p):
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def write(p, fields, data):
    with p.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in data:
            w.writerow({k: r.get(k, "") for k in fields})


def stage(tmp: Path):
    for name in ("production_ensemble_structures.csv",
                 "production_ensemble_candidates.csv",
                 "production_ensemble_dispositions.csv",
                 "production_ensemble_weights.csv"):
        src = ENS / name
        if src.is_file():
            shutil.copy2(src, tmp / name)
    shutil.copy2(RECOVERY / "coverage_reviews.csv", tmp / "coverage_reviews.csv")


def make_repro_snapshot(prim) -> tuple[str, str]:
    """Materialise a snapshot whose job.xyz IS the primary's optimised geometry.

    geometry_path() resolves a non-primary member as
    ``(REPO / log_path).parent / 'job.xyz'`` and then verifies it against
    ``final_geometry_sha256``.  So a reproduction needs a real job.xyz whose
    bytes hash to the recorded digest -- which is exactly what "the start
    relaxed back onto the primary" means.  The snapshot lives under work/
    (gitignored scratch); nothing in a ledger is touched.
    """
    import hashlib
    state = "M_tzvpd" if prim["slot"] == "M" else prim["slot"]
    opt = REPO / "work" / "wp2prod" / prim["name"] / state / f"{prim['name']}_{state}_opt.xyz"
    if not opt.is_file():
        # the primary may also be stored under the plain name
        opt = REPO / "work" / "wp2prod" / prim["name"] / state / f"{prim['name']}_{state}.xyz"
    if not opt.is_file():
        raise SystemExit("primary geometry not found: %s" % opt)
    snap = REPO / "work" / "_strict48_sim_snapshot" / "run"
    snap.mkdir(parents=True, exist_ok=True)
    dst = snap / "job.xyz"
    shutil.copy2(opt, dst)
    (snap / "job.log").write_text("simulation: reproduction log\n", encoding="utf-8")
    digest = hashlib.sha256(dst.read_bytes()).hexdigest()
    # geometry_path() does (repo / log_path).parent / "job.xyz", so log_path must
    # name the LOG FILE, not its directory.
    return "work/_strict48_sim_snapshot/run/job.log", digest


def main() -> int:
    agg = load_agg()
    out = {"schema": "strict48_wiring_simulation_v1", "target": "%s|%s" % TARGET,
           "variants": []}

    prim = None
    for r in rows(ENS / "production_ensemble_structures.csv"):
        if (r.get("name"), r.get("slot")) == TARGET and r.get("member_role") == "primary":
            prim = r
            break
    if prim is None:
        print("missing primary row")
        return 2

    for variant in ("kept_pool_evidence=primary",
                    "kept_pool_evidence=recovery_member",
                    "computed_new_members=recovery_member"):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            stage(tmp)

            # --- inject the reproduction member: status=computed, PRIMARY geometry ---
            struct = rows(tmp / "production_ensemble_structures.csv")
            fields = list(struct[0].keys())
            seed = "p4_01_torsion_tors_0_1_2_3"
            member_key = "%s|%s|%s" % (TARGET[0], TARGET[1], seed)
            snap_rel, snap_digest = make_repro_snapshot(prim)
            synth = dict(prim)
            synth.update({
                "member_key": member_key,
                "seed": seed,
                "member_role": "recovery_v1_start",
                "source_kind": "strict48_v2_start",
                "attempt": "0",
                "status": "computed",
                "failure_class": "strict_reopt_not_needed",
                # the snapshot's job.xyz IS the primary geometry -> dedup MUST
                # collapse it, which is exactly what a reproduction looks like
                "log_path": snap_rel,
                "task_relpath": "",
                "final_geometry_sha256": snap_digest,
                "g_single_eh": prim.get("g_single_eh", ""),
                "electronic_eh": prim.get("electronic_eh", ""),
                "imaginary_modes": "0",
            })
            struct.append(synth)
            write(tmp / "production_ensemble_structures.csv", fields, struct)

            # --- register it (candidates) ---
            cand = rows(tmp / "production_ensemble_candidates.csv")
            cfields = list(cand[0].keys())
            cand.append({
                "slot": TARGET[1], "mol_id": prim.get("mol_id", ""),
                "name": TARGET[0], "member_role": "recovery_v1_start",
                "seed": seed, "source_kind": "strict48_v2_start",
                "geometry": "", "sha256": prim.get("final_geometry_sha256", ""),
                "rel_kcal": "0", "denticity": "", "duplicate_of": "",
                "probe_class": "heavy_fragment_torsion", "charge": prim.get("charge", ""),
                "multiplicity": prim.get("multiplicity", ""), "status": "planned",
                "note": "strict48 wiring simulation",
            })
            write(tmp / "production_ensemble_candidates.csv", cfields, cand)

            # --- coverage review variant ---
            reviews = rows(tmp / "coverage_reviews.csv")
            rfields = list(reviews[0].keys())
            reviews = [r for r in reviews
                       if not (r.get("name") == TARGET[0] and r.get("state") == TARGET[1])]
            primary_key = "%s|%s|primary" % TARGET
            rev = {
                "review_id": "coverage_review_strict48|strict48_v2|%s|%s" % TARGET,
                "batch_id": "strict48_v2",
                "name": TARGET[0], "state": TARGET[1],
                "historical_limitation": "rescue_budget_exhausted",
                "historical_n_limited": "2",
                "resolution_path": "new_search_required",
                "route": "single_basin_verified",
                "kept_pool_evidence": primary_key if variant.startswith("kept_pool_evidence=primary") else member_key,
                "registered_starts": seed,
                "computed_new_members": member_key if variant.startswith("computed_new_members") else "",
                "n_unique_after": "1",
                "verdict": "resolved",
                "review_version": "coverage_review_strict48_v1",
                "evidence_note": "reproduction of the known minimum (simulation)",
            }
            reviews.append(rev)
            write(tmp / "coverage_reviews.csv", rfields, reviews)

            agg.STRUCTURES = tmp / "production_ensemble_structures.csv"
            agg.CANDIDATES = tmp / "production_ensemble_candidates.csv"
            agg.DISPOSITIONS = tmp / "production_ensemble_dispositions.csv"
            agg.COVERAGE_REVIEWS = tmp / "coverage_reviews.csv"
            agg.OUT = tmp

            rc = agg.main([])
            labels = {(r["name"], r["state"]): r
                      for r in rows(tmp / "production_ensemble_labels.csv")}
            lab = labels.get(TARGET, {})
            rec = {"variant": variant, "rc": rc,
                   "acceptance_status": lab.get("acceptance_status"),
                   "coverage_status": lab.get("coverage_status"),
                   "coverage_review_id": lab.get("coverage_review_id"),
                   "n_unresolved": lab.get("n_unresolved"),
                   "n_unique": lab.get("n_unique"),
                   "n_members": lab.get("n_members")}
            out["variants"].append(rec)
            print(f"{variant:<42} rc={rc} acceptance={rec['acceptance_status']} "
                  f"cov={rec['coverage_status']} unresolved={rec['n_unresolved']} "
                  f"n_unique={rec['n_unique']}")

    dest = (REPO / "outputs" / "physics_completion" / "recovery" / "strict48_v2"
            / "wiring_simulation.json")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n",
                    encoding="utf-8")
    print(f"\nwrote {dest.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
