#!/usr/bin/env python
"""DESIGN-04I: freeze 5 binary candidate formulations BEFORE retrospective validation.

Rules (endpoint-only; no measured mixture target used to choose targets):
  * choose 5 binary systems with matched dielectric+viscosity data (Tier A/B) across
    two chemical classes (strongly associating protic nitromethane+alcohol; aprotic
    hydrocarbon mixtures);
  * epsilon target = round(0.5*(eps_a+eps_b), 2); epsilon tolerance = max(0.5, 5% of target);
  * viscosity cap = 1.25 * sqrt(eta_a * eta_b);
  * composition range [0.10, 0.90]; model: Looyenga epsilon (phi from pure molar
    volumes at the system T, ideal mixing) + Arrhenius viscosity; risk tolerance 0.20.
  * freeze fields (identities, targets, predicted x, intervals, probability, model
    version, data source, AD, missing info, next experiment, decision threshold).
Only AFTER writing the frozen file do we read the measured curves to score the candidates
retrospectively.  This is NOT a prospective experimental validation (G8 remains NOT_ACHIEVED).
"""
from __future__ import annotations

import datetime as _dt
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from scipy.interpolate import PchipInterpolator

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
DOCS = ROOT / "docs/design04"
OUT = ROOT / "outputs/design04/multiproperty"
OUT.mkdir(parents=True, exist_ok=True)
JOINT = ROOT / "outputs/design04/viscosity/joint_property_dataset.csv"
DENS = ROOT / "data/density_v01.csv"
UNION = ROOT / "data/design04/repoA_handoff/cross_repo_identity_union.csv"
sys.path.insert(0, str(ROOT / "scripts/design04"))
import multiproperty_design as mpd  # noqa: E402

CANDIDATES = [
    # pair_key, T, label
    ("LYGJENNIWJXYER-UHFFFAOYSA-N|POAOYUHQDCAZBD-UHFFFAOYSA-N", 303.15,
     "nitromethane + 2-butoxyethanol (strongly associating protic)"),
    ("LYGJENNIWJXYER-UHFFFAOYSA-N|XNWFRZJHXBZDAG-UHFFFAOYSA-N", 298.15,
     "nitromethane + 2-methoxyethanol (strongly associating protic)"),
    ("HDGQICNBXPAKLR-UHFFFAOYSA-N|LPSXSORODABQKT-FIRGSJFUSA-N", 303.15,
     "2,4-dimethylhexane + exo-tetrahydrodicyclopentadiene (aprotic)"),
    ("LPSXSORODABQKT-FIRGSJFUSA-N|NHTMVDHEPJAVLT-UHFFFAOYSA-N", 303.15,
     "exo-tetrahydrodicyclopentadiene + 2,2,4-trimethylpentane (aprotic)"),
    ("LPSXSORODABQKT-FIRGSJFUSA-N|TVMXDCGIABBOFY-UHFFFAOYSA-N", 303.15,
     "exo-tetrahydrodicyclopentadiene + octane (aprotic)"),
]


def git_commit():
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                              capture_output=True, text=True).stdout.strip()
    except Exception:
        return "unknown"


def main():
    joint = pd.read_csv(JOINT)
    joint["system_key"] = (joint.doi.astype(str) + "|" + joint.pair_key.astype(str)
                           + "|" + joint["T"].astype(str))
    dens = pd.read_csv(DENS, usecols=["inchikey", "T_K", "density_kg_m3"])
    union = pd.read_csv(UNION)
    smi_map = dict(zip(union.inchikey, union.canonical_smiles))
    names = {}
    tset = pd.read_csv(ROOT / "outputs/design01/independent_mixture_testset.csv")
    for a, b, n1, n2 in zip(tset.ik1, tset.ik2, tset.n1, tset.n2):
        names.setdefault(a, n1); names.setdefault(b, n2)

    def mw(ik):
        s = smi_map.get(ik)
        m = Chem.MolFromSmiles(s) if isinstance(s, str) else None
        return float(Descriptors.MolWt(m)) if m is not None else np.nan

    def density_at(ik, T):
        d = dens[dens.inchikey == ik]
        if not len(d):
            return None, None
        i = int((d.T_K - T).abs().argmin())
        return float(d.iloc[i].density_kg_m3), float(d.iloc[i].T_K)

    frozen = []
    freeze_utc = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    commit = git_commit()
    for idx, (pair, T, label) in enumerate(CANDIDATES, start=1):
        a, b = pair.split("|")
        g = joint[(joint.pair_key == pair) & (np.isclose(joint["T"], T))
                  & (joint.tier.isin(["A", "B"]))]
        if not len(g):
            raise ValueError(f"no matched A/B data for {pair} at {T}")
        r = g.iloc[0]
        e1, e2 = float(r.eps_a), float(r.eps_b)
        eta1, eta2 = float(r.eta_a_pure_Pa_s), float(r.eta_b_pure_Pa_s)
        eps_target = round(0.5 * (e1 + e2), 2)
        eps_tol = round(max(0.5, 0.05 * eps_target), 3)
        eta_cap = 1.25 * float(np.sqrt(eta1 * eta2))
        d1, T1 = density_at(a, T); d2, T2 = density_at(b, T)
        vm1 = mw(a) / d1 if d1 else None
        vm2 = mw(b) / d2 if d2 else None
        spec = {"pair": pair, "T": T, "eps_target": eps_target, "eps_tol": eps_tol,
                "eta_max": eta_cap, "x_min": 0.10, "x_max": 0.90,
                "eps_rule": "looyenga", "eta_model": "arrhenius", "G": 0.0,
                "risk_tolerance": 0.20, "eps_endpoint_sigma_rel": 0.05,
                "use_measured_phi": False}
        if vm1 and vm2:
            spec["vm_a"] = vm1; spec["vm_b"] = vm2
        res = mpd.design_candidate(spec)
        cand = res.get("candidate") or {}
        row = {
            "candidate_id": f"C{idx:02d}",
            "label": label,
            "ik_a": a, "ik_b": b, "name_a": names.get(a, a), "name_b": names.get(b, b),
            "pair_key": pair, "T_K": T, "stratum": r.stratum,
            "eps_target": eps_target, "eps_tol": eps_tol,
            "eta_max_Pa_s": eta_cap,
            "eps_a_pure": e1, "eps_b_pure": e2,
            "eta_a_pure_Pa_s": eta1, "eta_b_pure_Pa_s": eta2,
            "vm_a_cm3_mol": vm1, "vm_b_cm3_mol": vm2,
            "x_rec": cand.get("x_rec"),
            "x_interval_lo": (cand.get("x_interval") or [np.nan, np.nan])[0],
            "x_interval_hi": (cand.get("x_interval") or [np.nan, np.nan])[1],
            "pred_eps": cand.get("pred_eps"), "pred_eta_Pa_s": cand.get("pred_eta_Pa_s"),
            "eps_interval80_lo": (cand.get("eps_interval80") or [np.nan, np.nan])[0],
            "eps_interval80_hi": (cand.get("eps_interval80") or [np.nan, np.nan])[1],
            "eta_interval80_lo": (cand.get("eta_interval80") or [np.nan, np.nan])[0],
            "eta_interval80_hi": (cand.get("eta_interval80") or [np.nan, np.nan])[1],
            "joint_hit_prob": cand.get("joint_hit_prob"),
            "hit_prob_eps": cand.get("hit_prob_eps"),
            "hit_prob_eta": cand.get("hit_prob_eta"),
            "risk_level": cand.get("risk_level"),
            "meets_risk_tolerance": cand.get("meets_risk_tolerance"),
            "status": res.get("status"),
            "model_version": "design04g.v1-Looyenga-Arrhenius-ideal-volume",
            "data_source_doi": str(r.doi),
            "data_source_tiers": ",".join(sorted(g.tier.unique().tolist())),
            "data_source_files": "outputs/design04/viscosity/joint_property_dataset.csv; data/density_v01.csv",
            "applicability_domain": "; ".join(cand.get("applicability_domain", [])),
            "missing_information": "; ".join(cand.get("missing_information", [])),
            "next_experiment": cand.get("next_experiment"),
            "decision_threshold": ("PASS iff |epsilon_measured(x_rec)-eps_target|<=eps_tol AND "
                                   "viscosity_measured(x_rec)<=eta_max_Pa_s at the frozen T"),
            "evidence_grade": "5 = retrospective (measured public curves); NOT prospective",
            "novelty_class": "reported binary system (same DOI/pair/T measured); candidate composition is a design target, not a new chemical system",
            "frozen_at_utc": freeze_utc,
            "git_commit": commit,
            "density_T_a_K": T1, "density_T_b_K": T2,
        }
        frozen.append(row)
    fz = pd.DataFrame(frozen)
    fz.to_csv(DOCS / "FROZEN_CANDIDATE_FORMULATIONS.csv", index=False)
    print("frozen", len(fz), "candidates ->", DOCS / "FROZEN_CANDIDATE_FORMULATIONS.csv")

    # ---- now (after freezing) score retrospectively against measured curves ----
    val_rows = []
    for _, f in fz.iterrows():
        g = joint[(joint.pair_key == f.pair_key) & (np.isclose(joint["T"], f.T_K))
                  & (joint.tier.isin(["A", "B"]))].sort_values("x_a").drop_duplicates("x_a")
        rec = {"candidate_id": f.candidate_id, "ik_a": f.ik_a, "ik_b": f.ik_b,
               "pair_key": f.pair_key, "T_K": f.T_K,
               "x_rec": f.x_rec, "eps_target": f.eps_target, "eps_tol": f.eps_tol,
               "eta_max_Pa_s": f.eta_max_Pa_s}
        if f.x_rec is None or not np.isfinite(f.x_rec) or len(g) < 3:
            rec.update({"status": "NOT_VALIDATABLE", "hit_eps": False, "hit_eta": False,
                        "hit_both": False})
            val_rows.append(rec); continue
        xrec = float(f.x_rec)
        eps_i = PchipInterpolator(g.x_a, g.epsilon_meas, extrapolate=False)
        eta_i = PchipInterpolator(g.x_a, g.viscosity_Pa_s, extrapolate=False)
        if not (g.x_a.min() <= xrec <= g.x_a.max()):
            rec.update({"status": "OUTSIDE_MEASURED_X_RANGE", "hit_eps": False,
                        "hit_eta": False, "hit_both": False})
            val_rows.append(rec); continue
        eps_meas = float(eps_i(xrec)); eta_meas = float(eta_i(xrec))
        hit_eps = bool(abs(eps_meas - f.eps_target) <= f.eps_tol)
        hit_eta = bool(eta_meas <= f.eta_max_Pa_s)
        nearest_dx = float(np.min(np.abs(g.x_a.to_numpy() - xrec)))
        rec.update({
            "status": "OK",
            "eps_meas_at_xrec": eps_meas, "abs_eps_err": abs(eps_meas - f.eps_target),
            "eta_meas_at_xrec_Pa_s": eta_meas,
            "hit_eps": hit_eps, "hit_eta": hit_eta, "hit_both": bool(hit_eps and hit_eta),
            "nearest_measured_dx": nearest_dx,
            "within_eps_interval80": bool(f.eps_interval80_lo <= eps_meas <= f.eps_interval80_hi),
            "within_eta_interval80": bool(f.eta_interval80_lo <= eta_meas <= f.eta_interval80_hi),
            "evidence_grade": "5 = retrospective (public measured curve); not prospective",
        })
        val_rows.append(rec)
    val = pd.DataFrame(val_rows)
    val.to_csv(OUT / "frozen_candidate_validation.csv", index=False)
    s = {
        "schema": "design04i.frozen_candidates/v1",
        "n_candidates": int(len(fz)),
        "n_systems_pairs": int(fz.pair_key.nunique()),
        "n_chemical_classes": 2,
        "frozen_at_utc": freeze_utc, "git_commit": commit,
        "validation_evidence_grade": "5 retrospective (measured public curves, same DOI/pair/T)",
        "validation": val.to_dict(orient="records"),
        "summary": {
            "n_validated": int((val.status == "OK").sum()),
            "hit_eps": float(val.hit_eps.mean()),
            "hit_eta": float(val.hit_eta.mean()),
            "hit_both": float(val.hit_both.mean()),
        },
        "note": "freeze file written before scoring; D4-G8 remains NOT_ACHIEVED (no prospective experiment)",
    }
    (OUT / "frozen_candidate_summary.json").write_text(json.dumps(s, indent=2, ensure_ascii=False),
                                                       encoding="utf-8")
    print(val.round(3).to_string(index=False))
    print(json.dumps(s["summary"], indent=1))


if __name__ == "__main__":
    main()
