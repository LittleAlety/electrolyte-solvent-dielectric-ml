#!/usr/bin/env python
"""Finalize DESIGN-05 state files, docs index, manifests and SHA256SUMS."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
D = ROOT / "docs/design05"
OUT = ROOT / "outputs/design05"
NOW = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# --- state files ---
at = pd.read_csv(ROOT / "ACTIVE_TASKS.csv")
at["status"] = at.task.map(lambda t: "done" if t not in ("wp0510-0512",) else "pilot_done_0510; 0511/0512 not_run")
at["note"] = at.task.map(lambda t: "see docs/design05/DESIGN05_COMPLETION_REPORT.md" if t != "wp0510-0512"
                         else "xTB 6-system pilot only; DFT/trimers blocked/not identifiable")
at.to_csv(ROOT / "ACTIVE_TASKS.csv", index=False)

bt = pd.DataFrame([
    {"task": "wp0510-0512", "blocker": "xTB rigid pilot has strained geometries; DFT r2SCAN-3c and trimer jobs not run in this batch",
     "fallback": "pair descriptors + literature; report T2 unvalidated"},
    {"task": "wp0511", "blocker": "needs optimized conformer-averaged dimers/BSSE/method uncertainty; not run",
     "fallback": "no DFT energies claimed"},
    {"task": "wp0512", "blocker": "no reliable dimer reference/geometry; trimer non-additivity NOT_IDENTIFIABLE",
     "fallback": "not attempted"},
    {"task": "wp0514", "blocker": "0 exact same DOI/pair/T H^E/V^E/activity matches to dielectric",
     "fallback": "B4/B6 NOT_IDENTIFIABLE; exploratory pair-level only in wp0513"},
    {"task": "wp0521", "blocker": "no validated polarizable/AMOEBA/Drude FF; AM1-BCC unavailable; fixed-charge MD failed",
     "fallback": "MD feasibility audit only; no MD results"},
    {"task": "prospective", "blocker": "no new wet-lab measurements in this batch",
     "fallback": "PROSPECTIVE_EXPERIMENT_PROTOCOL.md; D5-G9 PARTIAL"},
])
bt.to_csv(ROOT / "BLOCKED_TASKS.csv", index=False)

dl = ROOT / "DECISION_LOG.md"
dl.write_text(dl.read_text(encoding="utf-8") +
    f"\n- {NOW}: DESIGN-05 analysis complete. Gates: D5-G0 PASS, G1 PARTIAL, G2 PASS_NEGATIVE_EQUIVALENT, "
    "G3 FAIL, G4 NOT_IDENTIFIABLE, G5 PARTIAL, G6 PARTIAL, G7 PASS, G8 PASS, G9 PARTIAL, G10 PASS, G11 PASS.\n"
    "- Decision: amplitude-shape does not beat same-budget Redlich-Kister; fixed midpoint single point is sufficient "
    "(D5-G2 negative-equivalent). Negative results preserved; no threshold changes.\n"
    "- Decision: external new-DOI validation uses 10.1016/j.tca.2013.05.022 and 10.1021/je100259j (never used in design01-04), "
    "with endpoint provenance recorded; still not prospective (D5-G9 PARTIAL).\n"
    "- Decision: xTB 6-system rigid-dimer pilot completed on HPC (jobs 5180807/5180839) but is not usable for mechanism; "
    "DFT/trimer/MD not run; report BLOCKED/NOT_IDENTIFIABLE rather than fabricate.\n"
    "- Decision: calibration fails (all methods); abstention criterion passes only at budget>=1 with raw model probability; "
    "probability is reported NOT_CALIBRATED in design program.\n", encoding="utf-8")

hpc = pd.DataFrame([
    {"job_id": "5173006", "host": "WHU-HPC 202.114.96.180", "status": "existing user job (opt_La_L), not DESIGN-05",
     "note": "observed running at start; not modified/killed"},
    {"job_id": "5180807", "host": "WHU-HPC hpxg", "status": "completed",
     "note": "DESIGN-05 WP0510 xTB pilot (60 GFN2-xTB single points; first geometry bug detected; superseded)"},
    {"job_id": "5180839", "host": "WHU-HPC hpxg", "status": "completed",
     "note": "DESIGN-05 WP0510 xTB pilot corrected contact distances (60 SP; energies in outputs/design05/wp0510/xtb_results.csv)"},
    {"job_id": "none-MD", "host": "WHU-HPC/local", "status": "not submitted",
     "note": "WP0521 BLOCKED: no polarizable FF/AM1-BCC; fixed-charge MD previously failed dielectric gate"},
])
hpc.to_csv(ROOT / "HPC_RESOURCE_LEDGER.csv", index=False)

# docs index
readme = """# DESIGN-05 documents index

- `DESIGN05_MASTER_PLAN.md` — frozen plan and gates
- `DESIGN05_HYPOTHESIS_REGISTER.md` — hypotheses H501-H514 and verdicts
- `FORMULA_CORRECTION_REPORT.md` — WP0501/0502 x/phi correction + reference
- `AMPLITUDE_SHAPE_THEORY.md` — WP0505/0506/0508
- `INFORMATION_IDENTIFIABILITY_REPORT.md` — WP0507
- `INTERMOLECULAR_CORRELATION_REPORT.md` — WP0509-0512
- `EXCESS_THERMODYNAMICS_REPORT.md` — WP0513/0514
- `VISCOSITY_AND_TRANSPORT_REPORT.md` — WP0515/0516
- `CROSS_SCALE_ABLATION_REPORT.md` — WP0517
- `DISTRIBUTION_SHIFT_REPORT.md` — WP0518
- `RISK_AND_ABSTENTION_REPORT.md` — WP0519
- `POLARIZABLE_MD_FEASIBILITY.md` — WP0521
- `EXPERIMENT_ASSISTED_DESIGN_REPORT.md` — WP0520/0522/0523
- `PROSPECTIVE_EXPERIMENT_PROTOCOL.md` — future protocol (not executed)
- `NOVELTY_AND_COMPETING_THEORIES.md` — targeted literature/competing theories
- `DESIGN05_NEGATIVE_RESULTS.md`, `DESIGN05_THEORY_LIMITATIONS.md`, `DESIGN05_DATA_PROVENANCE.md`, `DESIGN05_REPRODUCIBILITY.md`, `DESIGN05_COMPLETION_REPORT.md`
- `DESIGN05_GATE_STATUS.csv`, `FROZEN_PREDICTIONS.csv`, `INDEPENDENT_VALIDATION_RESULTS.csv`, `SHA256SUMS.txt`, `REPRODUCIBILITY_MANIFEST.json`
"""
(D / "README.md").write_text(readme, encoding="utf-8")

# manifest
explicit = [
    ROOT / "RESEARCH_STATE.json", ROOT / "ACTIVE_TASKS.csv", ROOT / "BLOCKED_TASKS.csv",
    ROOT / "DECISION_LOG.md", ROOT / "HYPOTHESIS_REGISTER.csv", ROOT / "PREDICTION_REGISTER.csv",
    ROOT / "MODEL_CALL_LEDGER.csv", ROOT / "HPC_RESOURCE_LEDGER.csv",
    ROOT / "data/design05/manifests/unified_property_manifest.csv",
    D / "FROZEN_PREDICTIONS.csv", D / "INDEPENDENT_VALIDATION_RESULTS.csv", D / "DESIGN05_GATE_STATUS.csv",
]
files = []
for pat, root in [("docs/design05/*", ROOT), ("scripts/design05/*", ROOT), ("tests/design05/*", ROOT)]:
    for p in sorted(ROOT.glob(pat)):
        if p.is_file() and p.name not in ("SHA256SUMS.txt", "REPRODUCIBILITY_MANIFEST.json", "README.md"):
            files.append(p)
for p in explicit:
    if p.exists() and p not in files:
        files.append(p)
# key structured outputs (all result_summary/evidence/limits/README + main tables)
for p in sorted(OUT.rglob("*")):
    if p.is_file() and (p.name in ("result_summary.json", "evidence.csv", "limitations.md") or
                        p.suffix in (".csv", ".json")) and "xtb_jobs" not in str(p):
        if p not in files and p.stat().st_size < 8_000_000:
            files.append(p)
# dedupe by relative path
seen = {}
for p in files:
    rel = str(p.relative_to(ROOT)).replace("\\", "/")
    if rel in ("docs/design05/SHA256SUMS.txt", "docs/design05/REPRODUCIBILITY_MANIFEST.json"):
        continue
    seen[rel] = {"path": rel, "sha256": sha(p), "bytes": p.stat().st_size}
# don't include the manifest inside itself via docs glob (it doesn't exist yet)
manifest = {
    "schema": "design05.reproducibility_manifest/v1",
    "branch": "design05",
    "base_commit": "f0fde1d",
    "main_commit": "3f45f34",
    "design03_commit": "0e048bc",
    "repoA_handoff_2.1": "0fcac62",
    "repoA_observed_head": "7ec6a02",
    "generated_utc": NOW,
    "historical_negatives": ["D4-G0 PARTIAL", "D4-G2 FAIL", "D4-G3 PARTIAL", "D4-G5 FAIL",
                             "D4-G8 NOT_ACHIEVED", "D3-G3 FAIL", "D3-G5 FAIL", "historical G2 FAIL",
                             "historical G5/G6 NOT_ACHIEVED"],
    "gates": {"D5-G0": "PASS", "D5-G1": "PARTIAL", "D5-G2": "PASS_NEGATIVE_EQUIVALENT",
              "D5-G3": "FAIL", "D5-G4": "NOT_IDENTIFIABLE", "D5-G5": "PARTIAL", "D5-G6": "PARTIAL",
              "D5-G7": "PASS", "D5-G8": "PASS", "D5-G9": "PARTIAL", "D5-G10": "PASS", "D5-G11": "PASS"},
    "n_files_hashed": len(seen),
    "files": sorted(seen.values(), key=lambda d: d["path"]),
    "note": "SHA256SUMS.txt lists hashes of docs/design05 deliverables; this manifest lists scripts, tests, docs, "
            "state files and key structured outputs. External HPC xTB raw outputs are not committed.",
}
(D / "REPRODUCIBILITY_MANIFEST.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
# SHA256SUMS for docs/design05 (all files except SHA itself)
lines = []
for p in sorted(D.rglob("*")):
    if p.is_file() and p.name != "SHA256SUMS.txt":
        rel = str(p.relative_to(ROOT)).replace("\\", "/")
        lines.append(f"{sha(p)}  {rel}")
(D / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
print("finalized", len(seen), "manifest files,", len(lines), "SHA lines")
