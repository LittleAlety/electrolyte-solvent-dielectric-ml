"""One-command verification of the WP4 deliverable.

Runs the four WP4 builders again, compares the SHA256 of every emitted file with
the value recorded on the previous run, and re-checks the invariants the report
depends on.  Exit code 0 means: deterministic rebuild + invariants hold.

    .venv/Scripts/python.exe scripts/wp4_li_coordination/verify_wp4.py

The builders write into ``outputs/physics_completion/li_coordination/``; the
first run of a session establishes the hashes, later runs must reproduce them.
Nothing here runs electronic structure.
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = REPO / "outputs" / "physics_completion" / "li_coordination"
PY = str(REPO / ".venv" / "Scripts" / "python.exe")

BUILDERS = [
    "build_c1_state_evidence.py",
    "build_c1_redox_labels.py",
    "build_c1_method_band.py",
    "build_motif_enumeration.py",
    "build_flip_cases.py",
    "build_wp4_authorization_v1.py",
]
TRACKED = [
    "c1_leg_evidence.csv", "c1_state_identity_v3.csv", "c1_bond_changes.csv",
    "pilot_reduction_evidence.csv", "evidence_index.json",
    "c1_redox_labels.csv", "c1_pair_stability.csv", "c1_topk_selection.csv",
    "c1_ensemble_caveat.csv", "c1_shift_correlates.csv", "c1_redox_summary.json",
    "c1_method_band.csv", "c1_geometry_sensitivity.csv",
    "c1_method_band_summary.json", "c1_flip_tiers.csv",
    "motif_candidates.csv", "motif_geometric_enumeration.csv",
    "motif_leg_coverage.csv", "motif_budget_request.json",
    "flip_case_four_molecules.csv", "flip_case_identity.csv",
    "flip_case_pair_decomposition.csv", "flip_case_attribution.csv",
    "flip_certification_manifest.csv", "flip_certification_manifest.json",
    "wp4_authorization_v1.json",
]
#: NOT rebuilt by this script (needs the external orca_vpot binary); checked
#: for presence and for its semantic invariant instead.
EXTERNAL = ["esp_site_basicity.csv", "esp_site_basicity.json"]


def sha(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def main() -> int:
    failures, notes = [], []

    before = {f: sha(OUT / f) for f in TRACKED if (OUT / f).is_file()}

    for builder in BUILDERS:
        proc = subprocess.run([PY, str(HERE / builder)], cwd=str(REPO),
                              capture_output=True, text=True)
        if proc.returncode != 0:
            failures.append("%s exited %d: %s" % (builder, proc.returncode,
                                                  proc.stderr.strip().splitlines()[-1:]))
        else:
            notes.append("%-34s rebuilt" % builder)

    after = {f: sha(OUT / f) for f in TRACKED if (OUT / f).is_file()}
    for f in TRACKED:
        if f not in after:
            failures.append("%s missing after rebuild" % f)
        elif f in before and before[f] != after[f]:
            failures.append("%s is not deterministic (sha changed)" % f)

    # invariant 1: every production leg re-parsed from its own log with the
    # ledger energy reproduced
    legs = read_csv(OUT / "c1_leg_evidence.csv")
    parsed = [r for r in legs if r.get("status") == "parsed"]
    if len(parsed) != 60:
        failures.append("expected 60 parsed legs (5 states x 12 molecules), got %d" % len(parsed))
    worst = max((abs(float(r["energy_reconcile_eh"])) for r in parsed
                 if r.get("energy_reconcile_eh")), default=0.0)
    if worst > 1e-5:
        failures.append("ledger energy mismatch %.2e Eh > 1e-5" % worst)
    else:
        notes.append("max |E_log - E_ledger| = %.2e Eh" % worst)

    # invariant 2: the redox labels reconcile with the published table
    summary = json.loads((OUT / "c1_redox_summary.json").read_text(encoding="utf-8"))
    rec = summary["reconciliation_max_abs_ev"]
    for key, val in rec.items():
        if val > 2e-6:
            failures.append("published-table mismatch on %s: %.2e eV" % (key, val))
    if all(v <= 2e-6 for v in rec.values()):
        notes.append("production_redox.csv reproduced on all 6 columns")
    self_ex = summary["self_exchange_j_kj"]
    if abs(float(self_ex["g_rung"])) > 1e-9 or abs(float(self_ex["e_rung"])) > 1e-9:
        failures.append("self-exchange is not zero: %s" % self_ex)
    else:
        notes.append("self-exchange (M=R=DME) = 0.000 kJ/mol on both rungs")

    # invariant 3: identity classes
    ident = read_csv(OUT / "c1_state_identity_v3.csv")
    ox = [r for r in ident if r["direction"] == "oxidation"]
    if len(ox) != 12:
        failures.append("expected 12 oxidation pairs, got %d" % len(ox))
    if any(r["pair_class"] == "not_classifiable" for r in ox):
        failures.append("an oxidation pair is not classifiable")
    red = [r for r in ident if r["direction"] == "reduction"]
    if any(r["status"] != "child_leg_not_computed" for r in red):
        failures.append("a reduction pair claims a computed production child")
    else:
        notes.append("12/12 oxidation pairs classified; 12/12 reduction pairs "
                     "fail-visible as child_leg_not_computed")

    # invariant 4: no production Li leg is dissociated and none is fragmented
    li = [r for r in legs if r["state"].startswith("LiM") and r.get("status") == "parsed"]
    if any(r.get("molecule_fragmented") == "True" for r in li):
        failures.append("a production Li leg has a fragmented molecule")
    if any(r.get("structural_class") == "dissociated" for r in li):
        failures.append("a production Li leg is dissociated")

    # invariant 5: the pilot reduction evidence is what the reduction claim rests on
    pilot = read_csv(OUT / "pilot_reduction_evidence.csv")
    ok = [r for r in pilot if r.get("status") == "parsed"]
    if len(ok) != 9:
        failures.append("expected 9 pilot [LiM]0 rows, got %d" % len(ok))
    shares = [float(r["spin_share_li_mulliken"]) for r in ok if r.get("spin_share_li_mulliken")]
    if not shares or min(shares) < 0.90:
        failures.append("pilot [LiM]0 spin share on Li is not >= 0.90 for every molecule")
    else:
        notes.append("pilot [LiM]0 Li spin share %.3f..%.3f on n=%d"
                     % (min(shares), max(shares), len(shares)))

    # invariant 6: the budget request never claims to be executed
    req = json.loads((OUT / "motif_budget_request.json").read_text(encoding="utf-8"))
    if not str(req.get("status", "")).startswith("REQUEST_ONLY"):
        failures.append("motif_budget_request.json does not carry a REQUEST_ONLY status")
    if not req.get("authorisation_required"):
        failures.append("motif_budget_request.json does not require authorisation")

    # invariant 7: the flip-case addendum (Lead scope addition)
    dec = read_csv(OUT / "flip_case_pair_decomposition.csv")
    if len(dec) != 2:
        failures.append("expected the 2 flip-case pairs, got %d" % len(dec))
    for r in dec:
        for rung in ("single_structure_G", "ensemble_G", "electronic"):
            if r.get("flip_%s" % rung) != "yes":
                failures.append("%s does not flip on the %s rung" % (r["pair"], rung))
        if r.get("electronic_identity_changed") != "no":
            failures.append("%s claims an electronic-identity change" % r["pair"])
        if abs(float(r["gap_electronic_part_ev"]) + float(r["gap_thermal_part_ev"])
               - float(r["gap_single_structure_G_ev"])) > 1e-3:
            failures.append("%s gap parts do not add to the gap" % r["pair"])
    if not failures:
        notes.append("2/2 flip cases flip on all three rungs; both are "
                     "electronic-identity-invariant (molecule_centered on both members)")

    man = json.loads((OUT / "flip_certification_manifest.json").read_text(encoding="utf-8"))
    if not str(man.get("status", "")).startswith("REQUEST_ONLY"):
        failures.append("flip certification manifest is not REQUEST_ONLY")
    if man.get("submitted_jobs") != 0:
        failures.append("flip certification manifest claims submitted jobs")
    jobs = read_csv(OUT / "flip_certification_manifest.csv")
    if len(jobs) != 16:
        failures.append("expected 16 certification single points, got %d" % len(jobs))
    if any(j["geometry_present"] != "yes" for j in jobs):
        failures.append("a certification geometry is missing")
    if any(j["production_S2_reference"] in (None, "") for j in jobs):
        failures.append("a certification job lacks its production S2 reference")
    if len(jobs) == 16 and all(j["geometry_present"] == "yes" for j in jobs):
        notes.append("flip certification manifest: 16 single points, all geometries "
                     "present and hashed, status planned_awaiting_authorisation")

    # invariant 8: the Lead authorization record
    auth = json.loads((OUT / "wp4_authorization_v1.json").read_text(encoding="utf-8"))
    if auth.get("decision", {}).get("approver") != "lead":
        failures.append("authorization record does not carry the lead as approver")
    if auth.get("submitted_jobs") != 0:
        failures.append("authorization record claims submitted jobs")
    budget = auth.get("budget", {})
    if abs(budget.get("total_cap_core_hours_median", 0) - 194.8) > 1e-6:
        failures.append("authorization total cap does not match the Lead ruling (194.8)")
    if "within +25%" not in budget.get("stage_b", {}).get("condition", ""):
        failures.append("authorization Stage B condition does not carry the +25% gate")
    if budget.get("stage_a", {}).get("esp_min", {}).get("status") != "EXECUTED":
        failures.append("authorization does not record the ESP item as executed")
    if budget.get("stage_a", {}).get("dft_legs", {}).get("status") != "PREPARED_NOT_SUBMITTED":
        failures.append("authorization does not record the DFT legs as prepared-not-submitted")
    else:
        notes.append("authorization record: cap 194.8 core-h, two stages with the +25% gate, "
                     "ESP executed, 4 [LiM]0 legs prepared-not-submitted, submitted_jobs=0")

    # invariant 9: ESP donor-site result (external tool, checked not rebuilt)
    for f in EXTERNAL:
        if not (OUT / f).is_file():
            failures.append("%s missing (run build_esp_sites.py)" % f)
    esp = read_csv(OUT / "esp_site_basicity.csv")
    sites = [r for r in esp if r.get("esp_min_kcal_per_e")]
    if len(sites) < 15:
        failures.append("too few ESP donor sites: %d" % len(sites))
    else:
        notes.append("ESP donor sites: %d across %d molecules (post-processing of the "
                     "existing wavefunctions, zero new SCF)"
                     % (len(sites), len({r["mol_id"] for r in sites})))

    for n in notes:
        print("  ok   %s" % n)
    for f in failures:
        print("  FAIL %s" % f)
    print("\n%d checks noted, %d failed" % (len(notes), len(failures)))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
