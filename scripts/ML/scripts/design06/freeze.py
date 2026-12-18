#!/usr/bin/env python
"""DESIGN-06 preregistration freeze: hashes, initial registry and lineage tables."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
from pathlib import Path

import pandas as pd
import yaml

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design06"
DOC = ROOT / "docs/design06"; DOC.mkdir(parents=True, exist_ok=True)
CFG = ROOT / "configs/design06"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    files = []
    for pat in ["configs/design06/*", "outputs/design06/data/*", "outputs/design06/folds/*",
                "scripts/design06/*.py", "scripts/design06/models/*.py"]:
        for p in sorted(ROOT.glob(pat)):
            if p.is_file():
                files.append({"path": str(p.relative_to(ROOT)).replace("\\", "/"), "sha256": sha(p),
                              "bytes": p.stat().st_size})
    freeze = {
        "schema": "design06.prereg_freeze/v1",
        "freeze_id": "design06-20261218",
        "created_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "base_branch": "design05", "base_commit": "cdf8f7eb1f600240edf0e7b17d5a137f13cb59ac",
        "branch": "design06",
        "note": "frozen before full confirmatory runs; smoke fold 0 was used only for code-path validation and is disclosed; no test-set model selection",
        "files": files,
    }
    (OUT / "prereg_freeze.json").write_text(json.dumps(freeze, indent=2, ensure_ascii=False), encoding="utf-8")
    models = yaml.safe_load((CFG / "models.yaml").read_text(encoding="utf-8"))["models"]
    pd.DataFrame(models).to_csv(DOC / "MODEL_REGISTRY.csv", index=False)
    # data lineage
    lin = [
        {"item": "dev_mixture", "source": "outputs/design04/common/dev_mixture.csv", "sha256": sha(ROOT / "outputs/design04/common/dev_mixture.csv"),
         "role": "development (D01-D05 viewed; retrospective only)", "n_rows": len(pd.read_csv(ROOT / "outputs/design04/common/dev_mixture.csv")),
         "notes": "13 DOI; measured mixture phi not passed to zero-point models"},
        {"item": "test_mixture", "source": "outputs/design04/common/test_mixture.csv", "sha256": sha(ROOT / "outputs/design04/common/test_mixture.csv"),
         "role": "historical test (viewed in D01-D05; stress only)", "n_rows": len(pd.read_csv(ROOT / "outputs/design04/common/test_mixture.csv")),
         "notes": "22 DOI; not independent blind"},
        {"item": "external_curves", "source": "outputs/design05/wp0504/external_curves.csv", "sha256": sha(ROOT / "outputs/design05/wp0504/external_curves.csv"),
         "role": "new-external DOI (used in D05; retrospective stress)", "n_rows": len(pd.read_csv(ROOT / "outputs/design05/wp0504/external_curves.csv")),
         "notes": "13 systems/5 pairs/2 DOI; mixed endpoint provenance; not untouched for D06 blind"},
        {"item": "joint_property_dataset", "source": "outputs/design04/viscosity/joint_property_dataset.csv", "sha256": sha(ROOT / "outputs/design04/viscosity/joint_property_dataset.csv"),
         "role": "matched dielectric+viscosity", "n_rows": len(pd.read_csv(ROOT / "outputs/design04/viscosity/joint_property_dataset.csv")),
         "notes": "41 systems/17 pairs/9 DOI; 24 strict Tier A/B systems; viscosity auxiliary"},
        {"item": "unified_points", "source": "outputs/design06/data/points.csv.gz", "sha256": sha(OUT / "data/points.csv.gz"),
         "role": "assembled points", "n_rows": 5190, "notes": "deduplicated; 368 curves with >=4 interior points"},
        {"item": "main_folds", "source": "outputs/design06/folds/main_folds.csv", "sha256": sha(OUT / "folds/main_folds.csv"),
         "role": "frozen main splits", "n_rows": 368, "notes": "5 folds by DOI--pair graph component; 36 components; pair/DOI disjoint"},
    ]
    pd.DataFrame(lin).to_csv(DOC / "DATA_LINEAGE.csv", index=False)
    hashes_md = "\n".join(f"- `{f['path']}`: `{f['sha256']}`" for f in files if f["path"].startswith("configs/") or f["path"].startswith("outputs/design06/folds") or f["path"].startswith("outputs/design06/data"))
    md = f"""# DESIGN-06 PREREGISTRATION (frozen {freeze['created_utc']})

## 0. Handoff and scope

- Base: `origin/design05` commit `cdf8f7eb1f600240edf0e7b17d5a137f13cb59ac`; branch `design06` created from it. No merge to main; Repo A untouched (read-only optional reference; 802bb9a noted, not required).
- Historical D01–D05 labels are ALL treated as already viewed: only retrospective development / stress testing. No new untouched DOI was available in this batch (local 165-XML archive parsed in D05); therefore blind new-DOI validation is **NOT_TESTED** (`--stage blind` verifies the frozen manifest and does not unblind). Nothing seen is renamed blind.
- No prospective experiment, no new wet-lab measurements, no new HPC MD jobs are part of this preregistration. Existing xTB geometries with high repulsion are not used for mechanism inference.

## 1. Questions

1. Given pure endpoints and **zero mixture measurement** (b=0), which information predicts non-ideal response across sources? Endpoint-only models are ranked separately from any model using paid mixture points.
2. Given **one mixture measurement** (b=1), can any model beat "nearest midpoint + single-parameter RK1", especially off-midpoint, strongly asymmetric, and unseen chemical families? When is a second point worth paying for?
3. Under pre-specified target and tolerance, which method gives a reliable composition with the fewest measurements? When must we abstain? Electrolyte-relevant aprotic family coverage (carbonate, ether, nitrile, sulfone) is reported; missing data are gaps. Neutral binary results do not extrapolate to salted electrolytes or battery performance.

## 2. Frozen data and splits

- Assembled from `outputs/design04/common/dev_mixture.csv`, `test_mixture.csv`, `outputs/design05/wp0504/external_curves.csv`, `outputs/design05/wp0504/external_test_manifest.csv`, `outputs/design04/viscosity/joint_property_dataset.csv`; hashes in `prereg_freeze.json` and `DATA_LINEAGE.csv`.
- 368 curves / 124 pairs / 37 DOIs / 5,190 deduplicated points; 4,323 raw interior points form the common main task set (curves with >=4 interior points); all models share tasks and calibration points.
- Main split: connected components of the DOI--unordered-pair bipartite graph (36 components), greedily balanced into 5 folds (75/73/73/74/73 curves); no DOI or pair shared between train and test. Secondary: LODO (34 folds), leave-pair (88), leave-family (9), leave-single-component (15), same-pair-cross-temperature (330; diagnostic only); secondary splits evaluated only for pre-registered finalists {{M02,M04,M09,M11,M41,M47}} with pair-disjoint training except cross-temperature (other T of same pair retained by design).
- Measured mixture density/phi is NOT an input to zero-point models; phi = x V_a /(x V_a + (1-x)V_b) with pure molar volumes; dphi/dx = V_a V_b / denom^2. Endpoint provenance and volume/mass-fraction conversions remain as recorded in D05 data lineage.

## 3. Frozen inputs, budgets, costs, seeds

- Input levels: I0 structure+T; I1 +pure endpoints & molar volume; I2 +independent pure density/viscosity; I3 +computed molecular/pair features (GFN2/ORCA/charges/H-bond complements; legal Li only); I4 +independent mixture auxiliary (RI, viscosity, H^E, V^E, activity; availability flags); I5 paid mixture measurements, explicitly layered on I1 for physical models and on I0-I4 for ML models; I6 full-curve oracle upper bound only (not deployable).
- Budgets b=0,1,2,3 = distinct mixture compositions with measured epsilon per (pair,T); sequential design points nearest 0.5, then nearest 0.25, then nearest 0.75; target query point excluded; nearest unused measured point used; deviations dx recorded; insufficient points are failures, not dropped silently.
- Costs (relative units): epsilon point 1.0, eta point 1.0, joint epsilon+eta 1.5; no monetary vendor service.
- Seeds: headline 20261218; random-model 3-seed stability {{20261218,20261219,20261220}}; finalist expansion to 10 seeds {{20261218..20261227}}. Seeds are replicate runs, not samples.
- Models: 50 registered configurations in `configs/design06/models.yaml`; no duplicate algorithm under another name; M49/M50 reported separately as strategies; model-specific max inner hyperparameter settings <=12 (fixed headline settings here; no test tuning).

## 4. Frozen gates (see `configs/design06/gates.yaml`)

- **D6-G1 (main)**: at b=1, M47 vs RK1 (M09) paired RMSE relative reduction >=10% and 95% cluster-bootstrap CI upper bound <0; cluster = graph component (36 >=10); if <10 clusters descriptive only. Common tasks; failed predictions imputed with M02 fallback for RMSE and failure rate reported.
- **D6-G2**: M47 vs inner-fold-selected strongest same-budget baseline from shortlist {{M01..M16,M41 available at b=1}}; same 10%/CI criterion.
- **D6-G3**: calibration per budget: Brier<=0.20 AND ECE<=0.10 AND slope in [0.7,1.3]; primary b=1; PASS if b=1 meets all and no budget Brier>0.25; PARTIAL if some; FAIL otherwise.
- **D6-G4**: abstention/reliability: at b>=1 accepted coverage>=50% and observed hit>=90%; PASS only with calibrated probabilities; PARTIAL if uncalibrated but reliability criterion met.
- **D6-G5**: sequential next-measurement/cost policy improves hit per cost or reduces cost at same reliability vs fixed b=1 by >=10% with cluster CI excluding 0; else report cost upper bound.
- **D6-G6**: real-grid inverse replay at primary tolerance 1.0, b=1, M47: acceptance rate>=0.50 and accepted hit>=0.80 (CI lower>=0.70 for PASS; PARTIAL if coverage<0.50 or hit 0.70-0.80; FAIL otherwise).
- **D6-G7**: continuous replay (no extrapolation), b=1, M47: same acceptance/hit/CI rule as D6-G6.
- **D6-G8**: independent new DOI: PASS only untouched DOI data frozen before unblinding; local archive is already viewed → expected NOT_TESTED; no renaming.
- **D6-G9**: prospective experiment grade 1-2: PASS only timestamped prediction before real new measurement; otherwise NOT_TESTED/NOT_ACHIEVED.
- **D6-G10**: parity identity, Jacobian rank/condition/profile/synthetic recovery and identifiability statuses for M08/M17-M24, negative results preserved.
- **D6-G11**: CLI stages smoke/all/audit/blind, deterministic tests, cross-process reproducibility, hashes; tests/design05 + tests/design06 pass (record any timeouts/unrun).
- Multiple secondary superiority tests (M47 vs pre-registered secondary baselines at b=1) use Holm correction within family; non-significance is NOT equivalence; no best-of-50 selection on test with ordinary CI.

## 5. Identifiability and model status policy

- M19, M21, M24 run only where calibration makes the parameter identifiable (M19 b>=1; M21, M24 b>=2; M24 has zero derivative at x=0.5 so b=1 midpoint NOT_IDENTIFIABLE).
- M20 (PSD g matrix), M22 (AB equilibrium), M23 (self-association competition) are run through Jacobian rank/condition/profile/synthetic recovery diagnostics at b<=3; rank deficiency/noisy recovery -> NOT_IDENTIFIABLE and excluded from point leaderboard with reason recorded.
- M25-M27 thermodynamic auxiliary: strict same DOI/pair/T matches absent in local archive (0 for H^E/V^E/activity) -> NOT_IDENTIFIABLE, not fitted across conditions. M28-M30 RI/viscosity/multi-aux use only available strict matches with missing indicators and M02 fallback, reported with availability coverage.
- PSD is a constraint only, not extra observations; total epsilon alone cannot invert AA/AB/BB at b=1/2 (rank deficiency), and noisy recovery fails at b=3 in diagnostics.

## 6. Evaluation protocol

- Main task: b=1 prediction of epsilon at an unmeasured original interior point; target is the original measured point not used in calibration. Per-curve MSE over its target points; hierarchical equal-weight average over temperature, pair and DOI, then sqrt. Micro RMSE, MAE, failure rate, interval coverage/width reported. Failed predictions use M02 fallback in primary RMSE (no hard-case deletion) and are also reported success-only/failure-rate.
- Inverse design: targets eps_b + frac*(eps_a-eps_b), frac in {{0.25,0.50,0.75}}; primary tolerance 1.0, secondary 0.5; feasible x in [0.05,0.95]. Real-grid replay selects from unmeasured measured-composition grid after locking; continuous replay evaluated by PCHIP of held-out measured points excluding calibration, no extrapolation; multi-root/unreachable/boundary/flat/abstention checked; <1 remaining point -> NOT_EVALUABLE.
- Eta in Pa.s and natural log; joint hit requires measured epsilon and measured viscosity at the same condition; old strict matched systems reported alongside pairs and DOIs; 24 Tier A/B vs 41 total joint systems both reported; no extrapolation to salted electrolytes.
- Blind stage validates frozen manifest; default `--stage all` does not unblind; no prospective experiment.

## 7. Frozen file hashes

{hashes_md}

Full file list with SHA256 is in `outputs/design06/prereg_freeze.json`.
"""
    (DOC / "PREREGISTRATION.md").write_text(md, encoding="utf-8")
    print("freeze written", len(files), "files")


if __name__ == "__main__":
    main()
