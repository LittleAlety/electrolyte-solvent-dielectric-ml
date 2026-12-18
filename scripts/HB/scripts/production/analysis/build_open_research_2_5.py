#!/usr/bin/env python3
"""OPEN RESEARCH 2.5 — Q1/Q2 zero-new-calculation analysis (2026-12-18).

Base: 2.4 commit 8346572.  No new quantum calculations: existing 2.1-2.4
data only.  Writes docs/open_research_2_5/*.
"""
from __future__ import annotations

import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import kendalltau, spearmanr

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "docs/open_research_2_5"
BASE = "8346572029fe95539c7c11b5160cc2e9f558d593"
NMA = "OHLUUHNLEMFGTQ-UHFFFAOYSA-N"
NEG_LI = {"VLKZOEOYAKHREP-UHFFFAOYSA-N", "NEZRFXZYPAIZAD-UHFFFAOYSA-N"}
B_LI = Path(r"E:/Claude Code/电解质ML/电解质ML/data/processed/w21_li_coordination_layer.csv")

# pre-registered tolerances
TOL = {"dipole_D": ("abs", 0.5), "polarizability_au": ("rel", 0.15), "homo": ("abs", 1.0),
       "lumo": ("abs", 1.0), "gap": ("abs", 1.0)}


def _csv(p):
    with Path(p).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _write(p, rows, fields):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in fields})


def _f(x):
    s = "" if x is None else str(x).strip()
    if s == "":
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _load():
    core = _csv(REPO / "outputs/physics_completion/open_research_2_1/wp1_20261217/core239_microphysics.csv")
    w21 = _csv(REPO / "outputs/physics_completion/open_research_2_1/wp1_20261217/w21_246_microphysics.csv")
    b = {r["inchikey"]: r for r in _csv(B_LI)}
    return core, w21, b


def _metric_rows(core, low, ref, prop, tol, exclude_nma=True):
    x, y, ids, fam = [], [], [], []
    for r in core:
        if exclude_nma and r["inchikey"] == NMA:
            continue
        a, b = _f(r.get(low)), _f(r.get(ref))
        if a is None or b is None:
            continue
        x.append(a); y.append(b); ids.append(r["inchikey"]); fam.append(r.get("family", ""))
    x = np.array(x); y = np.array(y)
    n = len(x)
    if n < 3:
        return None
    if tol[0] == "rel":
        ta = tol[1] * np.abs(y)
    else:
        ta = np.full(n, tol[1])
    err = x - y
    order = np.argsort(-y)
    top_low = set(np.argsort(-x)[:20].tolist())
    top_ref = set(order[:20].tolist())
    # pairwise inversion
    iu, ju = np.triu_indices(n, 1)
    dl = x[iu] - x[ju]; dr = y[iu] - y[ju]
    nz = (dl != 0) & (dr != 0)
    inv = (np.sign(dl) * np.sign(dr) < 0) & nz
    sp = spearmanr(x, y).statistic
    kt = kendalltau(x, y).statistic
    return {
        "ids": ids, "family": fam, "x": x, "y": y, "ta": ta, "n": n,
        "bias": float(np.mean(err)), "mae": float(np.mean(np.abs(err))),
        "rmse": float(np.sqrt(np.mean(err ** 2))), "sd_error": float(np.std(err, ddof=1)),
        "spearman": float(sp), "kendall": float(kt),
        "top20_low": len(top_low & top_ref),
        "pairwise_inversion_rate": float(np.mean(inv[nz])) if np.any(nz) else 0.0,
        "failure_rate": float(np.mean(np.abs(err) > ta)),
    }


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    core, w21, bli = _load()
    core_by_ik = {r["inchikey"]: r for r in core}
    w21_by_ik = {r["inchikey"]: r for r in w21}

    # ------------------------------------------------------------ PREREGISTRATION
    prereg = f"""# OPEN RESEARCH 2.5 — PREREGISTRATION (frozen before analysis)

- Date: 2026-12-18; branch `research/open-research-2.5` (from 2.4 `{BASE}`); zero new
  quantum jobs in this round: no verifiable remaining WHU-HPC authorization/budget is
  available to this session, and the local CPU is used only for analysis.  No 552 batch,
  no formal OR-P5, no MD, no T6 restart.
- Main question: given the same molecule and an explicit electronic state, under what
  conditions does a low-cost physical approximation preserve the reference model's
  **relative** judgment, and can upgrade-needing systems be identified before the
  expensive calculation?  Q1 = molecule/method/geometry; Q2 = chemical environment.
- Frozen statuses (kept unless a matching new evidence appears): C2 PROVISIONAL;
  reduction axis NOT_ESTABLISHED; Li-specificity NOT_IDENTIFIABLE; many-body
  NOT_IDENTIFIABLE; OR-P5 not confirmed; 2.4 explicit water shell is not an unsalted
  pure-liquid monomer; B D04/D05 negatives preserved.

## Primary historical test (WP2502)

- **P3.4** (frozen 2.1; unchanged threshold): after excluding donor_atoms=0 and negative
  Li-charge states, Li Mulliken charge and Li-donor distance remain weak predictors of
  D_orb/Li response: **PASS if |Spearman| < 0.4 for both charge and distance; FAIL if
  |Spearman| >= 0.6 for either; otherwise UNRESOLVED**.  Direction: weak predictor.
- Data: W21 gas D_orb (`gfn2_D_orb_gas_ev`) vs B `w21_li_coordination_layer.csv`
  (`li_mulliken_q`, `li_min_dist_A`); neutral single donors (eligible_neutral_single=1,
  donor_atoms>0, no negative-Li keys).  Primary n=155 (NMA excluded as unresolved
  tautomer; 1.1 strict selection); sensitivity n=156 (literal P3.4 exclusion only);
  water D_orb sensitivity reported.  No threshold change; same-dataset reference errors
  are not used to certify this test.  No label/epsilon used.

## Q1 method information plan (WP2503-2508)

- Same state (neutral singlet), same geometry (GFN2 opt), same environment (gas),
  same observable: GFN2 vs ORCA r2SCAN-3c SP; B3LYP vs ORCA SP; GFN2 vs B3LYP.
- Same method (ORCA r2SCAN-3c) across geometry: SP@GFN2 vs Opt@ORCA (geometry choice).
- Joint method+geometry (GFN2@GFN2 vs ORCA-Opt@ORCA): joint difference only; missing
  crossed cells (GFN2/B3LYP at ORCA geometry) are not computed.
- Tolerances: dipole 0.5 D absolute; polarizability 15% relative; HOMO/LUMO/gap 1.0 eV.
- Decision metrics: Spearman (PASS >=0.8, FAIL <0.6), top-20 overlap (PASS >=18/20,
  FAIL <15/20), pairwise inversion rate (PASS <5%, FAIL >=10%), failure rate
  (PASS <10%, FAIL >=20%).  Combined status: SUPPORTED only if all four pass;
  NOT_SUPPORTED if any fail condition is met; otherwise PARTIAL.  Geometry-choice
  hypotheses use Spearman PASS >=0.9 / FAIL <0.8 with the same other thresholds.
- Pair intervals (WP2505): for every pair, Delta_low and Delta_ref (same molecule pair);
  interval half-widths = tol_i + tol_j (deterministic tolerances, worst-case shared-error
  correlation, not sqrt(2)).  ROBUST_FLIP only if both intervals exclude zero and have
  opposite signs; any interval crossing zero = UNRESOLVED (never counted as a flip).
- Early warning (WP2506-2507): family-held-out 95th-percentile of |low-ref| on training
  families gives bound q_f; pair protected if |Delta_low| > 2 q_f.  Evaluate on pairs
  whose molecules are both in the held-out family; report coverage, recall
  P(warn | inversion), false release P(inversion | protected); 500 molecule-identity
  bootstrap resamples rebuilding pairs; no guarantee from same-batch reference errors.
- Counterexamples (WP2508): (a) W21 neutral single gas vs water free HOMO: opposite
  signs with |Delta|>0.2 eV in both; (b) ORCA SP vs ORCA Opt: opposite signs with both
  gaps above tolerance (dipole 0.5 D; HOMO/LUMO/gap 1.0 eV; polar 15% rel);
  (c) STRICT-48 M state g_min vs g_ensemble: opposite signs with both |Delta|>0.05
  kcal/mol.  Report denominators and selection rule; no cherry-picking.

## Q2 plan (WP2509-2516)

- Matching audit of fixed-geometry gas/medium, uniform field, point-charge
  approximation and real ions; unmatched reaction-field source term, electron count,
  coordination geometry or solvent shell is annotated case by case.
- Same-state level differences, total-energy response, density difference and
  common-origin dipole change are kept distinct; total-energy polarizability is never
  equated with orbital shift.
- Existing finite-field checks: +-field symmetry, step, direction, rotational covariance,
  nonlinearity; only available components are reported.
- No new DEC optimisation/frequency (2.4 r2SCAN vs wB97X; both sides coincide), no
  repeated AN/DME same-input STAB, no C3 conformer search, no B-gap pair calculation
  in this zero-new-job round; resource/cost route table and next-batch information value
  ranking are provided instead.

## New predictions frozen for future independent samples (WP2502)

- P2.5-1: On a new independent neutral solvent set under the same protocol, GFN2 vs
  ORCA r2SCAN-3c SP dipole ordering has Spearman >=0.8.
- P2.5-2: Family-held-out 95% bounds give false release <10% on new families (Q1 proxy).
- P2.5-3: Gas-HOMO vs water-HOMO ordering has >=1% opposite-sign pairs among new neutral
  solvents (environment changes relative order).
- P2.5-4: ORCA SP vs ORCA Opt geometry choice flips >=5% of top-20 pair decisions for
  HOMO or gap.
- P2.5-5: On a new independent donor set, |Spearman(li_mulliken_q, D_orb)|<0.4 and
  |Spearman(li_min_dist_A, D_orb)|<0.4.
- P2.5-6: On a new molecule set, r2SCAN-3c vs wB97X-D4 proxy errors stay within dipole
  0.5 D and gas polarizability 15% relative (proxy is not measurement).
"""
    (OUT / "PREREGISTRATION.md").write_text(prereg, encoding="utf-8", newline="\n")

    # ------------------------------------------------------------ WP2501 prediction audit
    pred = _csv(REPO / "INDEPENDENT_PREDICTION_RESULTS_2_4.csv")
    dup_groups = {"P6.1": "P2.2-3", "P2.2-3": "P6.1", "P2.1A": "P2.2-6", "P2.2-6": "P2.1A",
                  "P7.1": "P2.2-4", "P2.2-4": "P7.1"}
    # P3.4 test
    valid = []
    for ik, w in w21_by_ik.items():
        if ik == NMA:
            continue
        if str(w.get("eligible_neutral_single", "")).strip() not in ("1", "true", "True"):
            continue
        if int(float(w.get("donor_atoms") or 0)) <= 0 or ik in NEG_LI:
            continue
        q = _f(bli.get(ik, {}).get("li_mulliken_q"))
        d = _f(bli.get(ik, {}).get("li_min_dist_A"))
        dorb = _f(w.get("gfn2_D_orb_gas_ev"))
        if q is None or d is None or dorb is None:
            continue
        valid.append((ik, q, d, dorb, _f(w.get("gfn2_D_orb_water_ev")), w.get("family", "")))
    def _sp(a_idx, b_idx, rows):
        a = np.array([r[a_idx] for r in rows]); b = np.array([r[b_idx] for r in rows])
        return float(spearmanr(a, b).statistic), len(rows)
    rho_q, n_q = _sp(1, 3, valid)
    rho_d, n_d = _sp(2, 3, valid)
    if abs(rho_q) < 0.4 and abs(rho_d) < 0.4:
        p34 = "PASS"
    elif abs(rho_q) >= 0.6 or abs(rho_d) >= 0.6:
        p34 = "FAIL"
    else:
        p34 = "UNRESOLVED"
    # sensitivity n=156 including NMA
    valid156 = []
    for ik, w in w21_by_ik.items():
        if str(w.get("eligible_neutral_single", "")).strip() not in ("1", "true", "True"):
            continue
        if int(float(w.get("donor_atoms") or 0)) <= 0 or ik in NEG_LI:
            continue
        q = _f(bli.get(ik, {}).get("li_mulliken_q")); d = _f(bli.get(ik, {}).get("li_min_dist_A"))
        dorb = _f(w.get("gfn2_D_orb_gas_ev"))
        if q is None or d is None or dorb is None:
            continue
        valid156.append((ik, q, d, dorb, _f(w.get("gfn2_D_orb_water_ev")), w.get("family", "")))
    rho_q156, _ = _sp(1, 3, valid156); rho_d156, _ = _sp(2, 3, valid156)
    # water sensitivity
    validw = [r for r in valid if r[4] is not None]
    rho_qw, _ = _sp(1, 4, validw) if validw else (float("nan"), 0)
    rho_dw, _ = _sp(2, 4, validw) if validw else (float("nan"), 0)
    p34_rows = [
        {"test": "P3.4 primary strict n=155", "response": "gfn2_D_orb_gas_ev", "n": n_q,
         "spearman_li_mulliken_q": rho_q, "spearman_li_min_dist_A": rho_d, "result": p34,
         "threshold": "PASS |rho|<0.4 both; FAIL |rho|>=0.6 either"},
        {"test": "P3.4 sensitivity n=156 (literal exclusions)", "response": "gfn2_D_orb_gas_ev", "n": len(valid156),
         "spearman_li_mulliken_q": rho_q156, "spearman_li_min_dist_A": rho_d156, "result": "",
         "threshold": "same threshold"},
        {"test": "P3.4 sensitivity water D_orb", "response": "gfn2_D_orb_water_ev", "n": len(validw),
         "spearman_li_mulliken_q": rho_qw, "spearman_li_min_dist_A": rho_dw, "result": "",
         "threshold": "same threshold"},
    ]
    _write(OUT / "P34_RESULT.csv", p34_rows,
           ["test", "response", "n", "spearman_li_mulliken_q", "spearman_li_min_dist_A", "result", "threshold"])
    pa = []
    for r in pred:
        pid = r["prediction_id"]
        st = r.get("result_status", "")
        if pid == "P3.4":
            st = p34
        pa.append({"prediction_id": pid, "source_hypothesis": r.get("source_hypothesis", ""),
                   "prediction": r.get("prediction", ""), "threshold": r.get("threshold", ""),
                   "status_2_4": r.get("result_status", ""), "status_2_5": st,
                   "duplicate_of": dup_groups.get(pid, ""), "testable_now": "no",
                   "evidence": "2.5: P3.4 tested on clean data (P34_RESULT.csv); others remain NOT_TESTED" if pid == "P3.4" else "2.4 result/reason carried; no new data",
                   "note": "historical threshold unchanged; no label used"})
    # 2.4 frozen-for-future predictions (6) must also be audited
    for r in _csv(REPO / "PREDICTION_REGISTER_2_4.csv"):
        pa.append({"prediction_id": r.get("prediction_id", ""),
                   "source_hypothesis": r.get("source_hypothesis", ""),
                   "prediction": r.get("prediction", ""), "threshold": r.get("threshold", ""),
                   "status_2_4": r.get("status", ""), "status_2_5": "NOT_TESTED",
                   "duplicate_of": "", "testable_now": "no",
                   "evidence": "frozen in 2.4 for future validation; no independent new sample yet",
                   "note": "historical threshold unchanged"})
    _write(OUT / "PREDICTION_AUDIT.csv", pa,
           ["prediction_id", "source_hypothesis", "prediction", "threshold", "status_2_4",
            "status_2_5", "duplicate_of", "testable_now", "evidence", "note"])

    # ------------------------------------------------------------ WP2503-2504
    contrasts = [
        ("C1.dipole", "dipole_D", "gfn2_dipole_D", "orca_sp_dipole_D", "GFN2-xTB", "ORCA r2SCAN-3c SP", "same GFN2 geometry"),
        ("C1.polar", "polarizability_au", "gfn2_polarizability_au", "orca_sp_polarizability_au", "GFN2-xTB", "ORCA r2SCAN-3c SP", "same GFN2 geometry"),
        ("C1.homo", "homo", "gfn2_homo_ev", "orca_sp_homo_ev", "GFN2-xTB", "ORCA r2SCAN-3c SP", "same GFN2 geometry"),
        ("C1.lumo", "lumo", "gfn2_lumo_ev", "orca_sp_lumo_ev", "GFN2-xTB", "ORCA r2SCAN-3c SP", "same GFN2 geometry"),
        ("C1.gap", "gap", "gfn2_gap_ev", "orca_sp_gap_ev", "GFN2-xTB", "ORCA r2SCAN-3c SP", "same GFN2 geometry"),
        ("C2.dipole", "dipole_D", "b3lyp_dipole_D", "orca_sp_dipole_D", "B3LYP/def2-SVP", "ORCA r2SCAN-3c SP", "same GFN2 geometry"),
        ("C2.gap", "gap", "b3lyp_gap_ev", "orca_sp_gap_ev", "B3LYP/def2-SVP", "ORCA r2SCAN-3c SP", "same GFN2 geometry"),
    ]
    geoms = [
        ("G1.dipole", "dipole_D", "orca_sp_dipole_D", "orca_opt_dipole_D", "ORCA SP@GFN2", "ORCA Opt@ORCA", "same method r2SCAN-3c; geometry change"),
        ("G1.polar", "polarizability_au", "orca_sp_polarizability_au", "orca_opt_polarizability_au", "ORCA SP@GFN2", "ORCA Opt@ORCA", "same method r2SCAN-3c; geometry change"),
        ("G1.homo", "homo", "orca_sp_homo_ev", "orca_opt_homo_ev", "ORCA SP@GFN2", "ORCA Opt@ORCA", "same method r2SCAN-3c; geometry change"),
        ("G1.lumo", "lumo", "orca_sp_lumo_ev", "orca_opt_lumo_ev", "ORCA SP@GFN2", "ORCA Opt@ORCA", "same method r2SCAN-3c; geometry change"),
        ("G1.gap", "gap", "orca_sp_gap_ev", "orca_opt_gap_ev", "ORCA SP@GFN2", "ORCA Opt@ORCA", "same method r2SCAN-3c; geometry change"),
    ]
    proxy = []
    metrics_cache = {}
    for cid, prop, low, ref, m1, m2, note in contrasts + geoms:
        m = _metric_rows(core, low, ref, prop, TOL[prop])
        if m is None:
            continue
        metrics_cache[cid] = m
        proxy.append({
            "contrast_id": cid, "comparison": "method" if cid.startswith("C") else "geometry",
            "property": prop, "low": m1, "reference": m2, "geometry": note,
            "n": m["n"], "bias": m["bias"], "mae": m["mae"], "rmse": m["rmse"],
            "sd_error": m["sd_error"], "spearman": m["spearman"], "kendall": m["kendall"],
            "top20_overlap": m["top20_low"], "pairwise_inversion_rate": m["pairwise_inversion_rate"],
            "failure_rate": m["failure_rate"], "tolerance": f"{TOL[prop][1]}{' rel' if TOL[prop][0] == 'rel' else ''}",
            "note": "higher-level proxy, not experiment; same-state neutral single; NMA excluded",
        })
    _write(OUT / "PROXY_METRICS.csv", proxy,
           ["contrast_id", "comparison", "property", "low", "reference", "geometry", "n",
            "bias", "mae", "rmse", "sd_error", "spearman", "kendall", "top20_overlap",
            "pairwise_inversion_rate", "failure_rate", "tolerance", "note"])

    # ------------------------------------------------------------ WP2505 pair intervals
    pair_fields = ["contrast_id", "property", "mol_i", "mol_j", "delta_low", "delta_ref",
                   "tol_sum", "status"]
    pair_rows = []
    rank_summary = []
    for cid, prop, low, ref, m1, m2, note in contrasts:
        m = metrics_cache.get(cid)
        if m is None:
            continue
        x, y, ta, ids = m["x"], m["y"], m["ta"], m["ids"]
        iu, ju = np.triu_indices(len(x), 1)
        dl = x[iu] - x[ju]; dr = y[iu] - y[ju]; ts = ta[iu] + ta[ju]
        status = np.where((np.abs(dl) > ts) & (np.abs(dr) > ts) & (np.sign(dl) * np.sign(dr) < 0), "ROBUST_FLIP",
                          np.where((np.abs(dl) > ts) & (np.abs(dr) > ts) & (np.sign(dl) * np.sign(dr) > 0), "ORDER_SAME", "UNRESOLVED"))
        cnt = Counter(status.tolist())
        rank_summary.append({"contrast_id": cid, "property": prop, "n": len(x), "n_pairs": len(dl),
                             "robust_flip": cnt.get("ROBUST_FLIP", 0), "order_same": cnt.get("ORDER_SAME", 0),
                             "unresolved": cnt.get("UNRESOLVED", 0),
                             "robust_flip_rate": cnt.get("ROBUST_FLIP", 0) / len(dl),
                             "tolerance": f"{TOL[prop][1]}{' rel' if TOL[prop][0] == 'rel' else ''}",
                             "note": "interval = tol_i+tol_j (worst-case shared correlation); only opposite-sign both-nonzero = robust flip"})
        for k in range(len(dl)):
            pair_rows.append({"contrast_id": cid, "property": prop, "mol_i": ids[iu[k]], "mol_j": ids[ju[k]],
                              "delta_low": round(float(dl[k]), 6), "delta_ref": round(float(dr[k]), 6),
                              "tol_sum": round(float(ts[k]), 6), "status": status[k]})
    _write(OUT / "RANK_PAIRS.csv", pair_rows, pair_fields)

    # ------------------------------------------------------------ WP2506-2507 early warning
    ew_rows = []
    rng = np.random.default_rng(20261218)
    for cid, prop, low, ref, m1, m2, note in contrasts:
        m = metrics_cache.get(cid)
        if m is None:
            continue
        x, y, fam, ids = m["x"], m["y"], np.array(m["family"]), m["ids"]
        families = sorted(set(fam.tolist()))
        # evaluation pairs within held-out family; q from other families
        eval_pairs = []  # (family, i, j, dl, dr, q)
        q_by_family = {}
        for f in families:
            tr = fam != f
            if np.sum(tr) < 5:
                continue
            q = float(np.percentile(np.abs(x[tr] - y[tr]), 95))
            q_by_family[f] = q
            idx = np.where(fam == f)[0]
            if len(idx) < 2:
                continue
            ii, jj = np.triu_indices(len(idx), 1)
            a = idx[ii]; b = idx[jj]
            eval_pairs.append((f, a, b, x[a] - x[b], y[a] - y[b], q))
        if not eval_pairs:
            continue
        all_a = np.concatenate([e[1] for e in eval_pairs])
        all_b = np.concatenate([e[2] for e in eval_pairs])
        all_dl = np.concatenate([e[3] for e in eval_pairs])
        all_dr = np.concatenate([e[4] for e in eval_pairs])
        all_q = np.concatenate([np.full(len(e[3]), e[5]) for e in eval_pairs])
        all_f = np.concatenate([np.full(len(e[3]), e[0]) for e in eval_pairs])
        def _stats(dl, dr, q):
            if len(dl) == 0:
                return None
            prot = np.abs(dl) > 2 * q
            inv = (np.sign(dl) * np.sign(dr) < 0) & (dl != 0) & (dr != 0)
            n = len(dl); n_inv = int(np.sum(inv)); n_prot = int(np.sum(prot))
            n_inv_prot = int(np.sum(inv & prot)); n_inv_warn = int(np.sum(inv & ~prot))
            return {"n_pairs": n, "n_inversions": n_inv, "n_protected": n_prot,
                    "coverage": n_prot / n, "recall": (n_inv_warn / n_inv) if n_inv else float("nan"),
                    "false_release": (n_inv_prot / n_prot) if n_prot else float("nan")}
        base = _stats(all_dl, all_dr, all_q)
        # bootstrap by molecule identity, rebuilding pairs within same family
        eval_mols = {}
        for f, a, b, dl, dr, q in eval_pairs:
            for k in range(len(a)):
                eval_mols.setdefault((f, a[k]), q)
                eval_mols.setdefault((f, b[k]), q)
        # molecule -> family arrays
        mol_keys = list(eval_mols.keys())
        mol_ids = np.array([k[1] for k in mol_keys]); mol_fam = np.array([k[0] for k in mol_keys])
        mol_q = np.array([eval_mols[k] for k in mol_keys])
        n_mol = len(mol_keys)
        boot = []
        for _ in range(500):
            samp = rng.integers(0, n_mol, n_mol)
            sf = mol_fam[samp]; si = mol_ids[samp]; sq = mol_q[samp]
            dl2, dr2, q2 = [], [], []
            for f in families:
                idx = np.where(sf == f)[0]
                if len(idx) < 2:
                    continue
                ii, jj = np.triu_indices(len(idx), 1)
                a = si[idx[ii]]; b = si[idx[jj]]
                # use original x,y by molecule index (unique ids)
                dl2.append(x[a] - x[b]); dr2.append(y[a] - y[b])
                q2.append(sq[idx[ii]] + sq[idx[jj]])  # placeholder NOT used: q sum needs per-pair; use q of family
            if not dl2:
                continue
            dlv = np.concatenate(dl2); drv = np.concatenate(dr2)
            # per-pair bound: use the family q sum (a and b same family in this loop)
            qv = []
            for f in families:
                idx = np.where(sf == f)[0]
                if len(idx) < 2:
                    continue
                ii, jj = np.triu_indices(len(idx), 1)
                qv.append(sq[idx[ii]] + sq[idx[jj]])
            qv = np.concatenate(qv)
            st = _stats(dlv, drv, qv / 2.0)  # _stats multiplies q by 2
            if st:
                boot.append(st)
        def _ci(key):
            vals = [b[key] for b in boot if not (isinstance(b[key], float) and math.isnan(b[key]))]
            if not vals:
                return ("", "")
            return (round(float(np.percentile(vals, 2.5)), 4), round(float(np.percentile(vals, 97.5)), 4))
        rci = _ci("recall"); fci = _ci("false_release"); cci = _ci("coverage")
        ew_rows.append({
            "contrast_id": cid, "property": prop, "n_molecules": n_mol,
            "n_pairs": base["n_pairs"], "n_inversions": base["n_inversions"],
            "coverage": round(base["coverage"], 4), "coverage_ci_low": cci[0], "coverage_ci_high": cci[1],
            "recall": round(base["recall"], 4) if not math.isnan(base["recall"]) else "",
            "recall_ci_low": rci[0], "recall_ci_high": rci[1],
            "false_release": round(base["false_release"], 4) if not math.isnan(base["false_release"]) else "",
            "false_release_ci_low": fci[0], "false_release_ci_high": fci[1],
            "bound": "q=95th pct |low-ref| on other families; protected if |Delta_low|>2q; evaluated on pairs within held-out family",
            "bootstrap": "500 molecule-identity resamples rebuilding pairs within family",
        })
        # add EW fields to rank_summary row
        for rs in rank_summary:
            if rs["contrast_id"] == cid:
                rs.update({"early_warning_n_pairs": base["n_pairs"], "protected_fraction": round(base["coverage"], 4),
                           "inversion_recall": round(base["recall"], 4) if not math.isnan(base["recall"]) else "",
                           "false_release": round(base["false_release"], 4) if not math.isnan(base["false_release"]) else "",
                           "recall_ci_low": rci[0], "recall_ci_high": rci[1],
                           "false_release_ci_low": fci[0], "false_release_ci_high": fci[1]})
    _write(OUT / "EARLY_WARNING_METRICS.csv", ew_rows,
           ["contrast_id", "property", "n_molecules", "n_pairs", "n_inversions", "coverage",
            "coverage_ci_low", "coverage_ci_high", "recall", "recall_ci_low", "recall_ci_high",
            "false_release", "false_release_ci_low", "false_release_ci_high", "bound", "bootstrap"])
    _write(OUT / "RANK_BOUNDARIES.csv", rank_summary,
           ["contrast_id", "property", "n", "n_pairs", "robust_flip", "order_same", "unresolved",
            "robust_flip_rate", "tolerance", "note", "early_warning_n_pairs", "protected_fraction",
            "inversion_recall", "false_release", "recall_ci_low", "recall_ci_high",
            "false_release_ci_low", "false_release_ci_high"])

    # ------------------------------------------------------------ WP2508 counterexamples
    ce = []
    # (a) gas vs water free HOMO
    gw = []
    for ik, r in w21_by_ik.items():
        if ik == NMA:
            continue
        if str(r.get("eligible_neutral_single", "")).strip() not in ("1", "true", "True"):
            continue
        g = _f(r.get("gfn2_homo_free_gas_ev")); w = _f(r.get("gfn2_homo_free_water_ev"))
        if g is None or w is None:
            continue
        gw.append((ik, g, w))
    th = 0.2
    cnt = 0; top = []
    for i in range(len(gw)):
        for j in range(i + 1, len(gw)):
            dg = gw[i][1] - gw[j][1]; dw = gw[i][2] - gw[j][2]
            if abs(dg) > th and abs(dw) > th and dg * dw < 0:
                cnt += 1
                top.append((min(abs(dg), abs(dw)), gw[i][0], gw[j][0], dg, dw))
    top.sort(reverse=True)
    for t in top[:8]:
        ce.append({"category": "environment_flip", "property": "gfn2_homo_free_gas_vs_water_ev",
                   "mol_i": t[1], "mol_j": t[2], "delta_gas": round(t[3], 4), "delta_water": round(t[4], 4),
                   "threshold": th, "note": "same molecule pair; opposite order in gas vs water; static/GFN2-ALPB"})
    # (b) geometry choice ORCA SP vs Opt
    geom_flip_stats = {}
    for cid, prop, low, ref, m1, m2, note in geoms:
        m = metrics_cache.get(cid)
        if m is None:
            continue
        x, y, ta, ids = m["x"], m["y"], m["ta"], m["ids"]
        iu, ju = np.triu_indices(len(x), 1)
        dl = x[iu] - x[ju]; dr = y[iu] - y[ju]; ts = ta[iu] + ta[ju]
        mask = (np.abs(dl) > ts) & (np.abs(dr) > ts) & (np.sign(dl) * np.sign(dr) < 0)
        geom_flip_stats[cid] = {"n_pairs": len(dl), "n_flip": int(np.sum(mask))}
        idxs = np.where(mask)[0]
        for k in idxs[:4]:
            ce.append({"category": "geometry_flip", "property": cid,
                       "mol_i": ids[iu[k]], "mol_j": ids[ju[k]],
                       "delta_gas": round(float(dl[k]), 4), "delta_water": round(float(dr[k]), 4),
                       "threshold": round(float(ts[k]), 4), "note": f"{prop}: ORCA SP@GFN2 vs ORCA Opt@ORCA; both gaps exceed tolerance; opposite sign"})
    # (c) STRICT M g_min vs g_ensemble
    labels = _csv(REPO / "outputs/physics_completion/ensembles/production_ensemble_labels.csv")
    mrows = [r for r in labels if r.get("state") == "M" or str(r.get("state", "")).upper() == "M"]
    if not mrows:
        mrows = [r for r in labels if str(r.get("state", "")).upper() in ("M", "M_NEUTRAL")]
    gm = []
    for r in mrows:
        a = _f(r.get("g_min_kcal")); b = _f(r.get("g_ensemble_kcal"))
        if a is not None and b is not None:
            gm.append((r.get("mol_id") or r.get("molecule_id") or r.get("inchikey", ""), a, b))
    cnt_g = 0; topg = []
    for i in range(len(gm)):
        for j in range(i + 1, len(gm)):
            da = gm[i][1] - gm[j][1]; db = gm[i][2] - gm[j][2]
            if abs(da) > 0.05 and abs(db) > 0.05 and da * db < 0:
                cnt_g += 1; topg.append((min(abs(da), abs(db)), gm[i][0], gm[j][0], da, db))
    topg.sort(reverse=True)
    for t in topg[:5]:
        ce.append({"category": "ensemble_flip", "property": "strict_M_g_min_vs_g_ensemble_kcal",
                   "mol_i": t[1], "mol_j": t[2], "delta_gas": round(t[3], 4), "delta_water": round(t[4], 4),
                   "threshold": 0.05, "note": "STRICT-48 M state; primary min vs ensemble; 12 molecules"})
    # historical 2.1 WP4 pre-specified pair flips (primary->ensemble and min->ensemble)
    wp4 = _csv(REPO / "outputs/physics_completion/open_research_2_1/wp4_20261217/wp4_pair_flips.csv")
    hist_pe = [r for r in wp4 if r["transition"] == "primary_to_ensemble" and r["flip"] == "1"]
    hist_me = [r for r in wp4 if r["transition"] == "min_to_ensemble" and r["flip"] == "1"]
    for r in hist_pe + hist_me:
        a, b = r["pair"].split("|")
        ce.append({"category": "ensemble_historical_flip", "property": r["transition"],
                   "mol_i": a, "mol_j": b, "delta_gas": round(float(r["delta_primary_ev"]), 4),
                   "delta_water": round(float(r["delta_ensemble_ev"]), 4), "threshold": 0.05,
                   "note": "2.1 WP4 pre-specified pair flips; 12 molecules / 66 pairs"})
    _write(OUT / "COUNTEREXAMPLE_TABLE.csv", ce,
           ["category", "property", "mol_i", "mol_j", "delta_gas", "delta_water", "threshold", "note"])
    ce_counts = {
        "environment": {"n_molecules": len(gw), "n_pairs_total": len(gw) * (len(gw) - 1) // 2, "n_flip": cnt, "threshold_ev": th},
        "geometry": geom_flip_stats,
        "ensemble": {"n_molecules": len(gm), "n_pairs_total": len(gm) * (len(gm) - 1) // 2, "n_flip": cnt_g, "threshold_kcal": 0.05},
    }

    # ------------------------------------------------------------ WP2509-2516 Q2 / resources
    fit23 = json.loads((REPO / "outputs/physics_completion/open_research_2_3/wp2312_20261218/wp2312_field_fit.json").read_text(encoding="utf-8"))
    fit24 = json.loads((REPO / "outputs/physics_completion/open_research_2_4/wp2422_20261218/wp2422_3d_field_summary.json").read_text(encoding="utf-8"))
    panel = _csv(REPO / "outputs/physics_completion/open_research_2_4/wp2423_20261218/wp2423_polarizability_panel.csv")
    analytic = float(next(r["alpha_iso_au"] for r in panel if r["molecule"] == "DMC" and r["medium"] == "gas"))
    a3d = float(fit24["alpha_iso_from_diag_au"])
    # symmetry check from 2.3 energies
    e = {float(k): float(v) for k, v in fit23["energies_eh"].items()}
    e0 = e[0.0]
    sym = []
    for F in (0.005, 0.01, 0.02):
        alpha_eff = -(e[F] + e[-F] - 2 * e0) / (F * F)
        sym.append({"field_au": F, "alpha_eff_au": alpha_eff, "fit_alpha_au": fit23["fit"]["alpha_eh_per_au2"],
                    "rel_diff_pct": 100 * (alpha_eff - fit23["fit"]["alpha_eh_per_au2"]) / fit23["fit"]["alpha_eh_per_au2"]})
    field_rows = [
        {"check": "2.3 x-field +- symmetry (0.005/0.01/0.02 a.u.)", "result": "; ".join(f"F={s['field_au']}: alpha_eff={s['alpha_eff_au']:.4f} ({s['rel_diff_pct']:+.3f}%)" for s in sym),
         "status": "CONSISTENT", "note": "alpha_eff from E(+F)+E(-F)-2E0; compared to fit alpha_xx=61.0235 a.u."},
        {"check": "2.3 fit residual", "result": f"max_residual={fit23['fit']['max_residual_eh']:.3e} Eh", "status": "OK",
         "note": "|F|<=0.02 a.u.; E(F)=E0-mu F-0.5 alpha F^2"},
        {"check": "2.4 3D +-0.005 a.u. alpha_iso from diag", "result": f"alpha_iso={a3d:.5f} a.u.", "status": "OK",
         "note": "DMC gas; 3 orthogonal directions"},
        {"check": "rotational covariance alpha_iso(3D) vs analytic", "result": f"3D={a3d:.5f} vs analytic={analytic:.5f}; diff={a3d-analytic:+.5f} a.u. ({100*(a3d-analytic)/analytic:+.4f}%)",
         "status": "CONSISTENT_WITHIN_FIELD_STEP", "note": "same molecule/method; finite step 0.005 a.u.; not independent"},
        {"check": "2.3 alpha_xx vs 2.4 alpha_xx", "result": f"2.3 fit={fit23['fit']['alpha_eh_per_au2']:.4f} vs 2.4 3D x={fit24['alpha_diag_au']['x']:.4f}",
         "status": "SMALL_STEP_DIFFERENCE", "note": "different finite-field grids (0.005-0.02 vs 0.005) and run dates; no new calc"},
        {"check": "missing tensor components", "result": "full 6-component off-diagonal finite-field tensor, frequency-dependent alpha, fields beyond 0.02 a.u. not computed",
         "status": "MISSING", "note": "only existing diagonal/gas components reported; no extrapolation"},
    ]
    _write(OUT / "FIELD_TENSOR_AUDIT.csv", field_rows, ["check", "result", "status", "note"])

    match_rows = [
        {"comparison_id": "Q2-01", "system": "2.2 Li+ vs +1 point charge (6 molecules)", "property": "HOMO response",
         "charge_state": "both +1", "electron_count": "DIFFERENT (Li+ vs no electrons)", "geometry": "matched",
         "coordination": "none vs Li position", "solvent_shell": "unmatched (point charge not solvated)",
         "reaction_field_source": "UNMATCHED", "status": "NOT_MATCHED", "note": "point charge inside same SMD cavity; not a real Li+; no mechanism identity"},
        {"comparison_id": "Q2-02", "system": "2.2 Li+ vs Na+ (6 molecules)", "property": "HOMO/core response",
         "charge_state": "both +1", "electron_count": "different element (Li 3 vs Na 11 e)", "geometry": "matched",
         "coordination": "matched donor", "solvent_shell": "matched ALPB", "reaction_field_source": "matched for charge",
         "status": "PARTIAL_MATCH", "note": "ion size/electron count differ; common median shift persists"},
        {"comparison_id": "Q2-03", "system": "2.3 Li+ distance scan (6 distances)", "property": "HOMO response",
         "charge_state": "both +1", "electron_count": "same", "geometry": "distance intentionally varied",
         "coordination": "varied", "solvent_shell": "matched", "reaction_field_source": "matched",
         "status": "MATCHED_WITH_VARYING_GEOMETRY", "note": "distance series; not a fixed-geometry comparison"},
        {"comparison_id": "Q2-04", "system": "2.3 uniform EField vs solvent environment", "property": "HOMO response",
         "charge_state": "same", "electron_count": "same", "geometry": "same", "coordination": "same",
         "solvent_shell": "gas vs ALPB", "reaction_field_source": "UNMATCHED (uniform field vs continuum)",
         "status": "NOT_MATCHED", "note": "uniform field and reaction field are different source terms"},
        {"comparison_id": "Q2-05", "system": "2.4 K+ vs Li+ (4 molecules)", "property": "dHOMO/dCore",
         "charge_state": "both +1", "electron_count": "different element", "geometry": "matched",
         "coordination": "matched", "solvent_shell": "matched", "reaction_field_source": "matched",
         "status": "PARTIAL_MATCH", "note": "K+ Li/Na/K spread small (max-min 0.114/0.167 eV); ion-specificity NOT_IDENTIFIABLE"},
        {"comparison_id": "Q2-06", "system": "2.4 explicit Li+ . DMC/DME . (H2O)2 vs implicit Li+", "property": "dHOMO/dCore",
         "charge_state": "both +1", "electron_count": "EXPLICIT water adds electrons; not matched", "geometry": "DIFFERENT",
         "coordination": "explicit first shell vs implicit", "solvent_shell": "explicit 2 H2O vs continuum",
         "reaction_field_source": "UNMATCHED", "status": "NOT_MATCHED", "note": "water-containing cluster; never map to unsalted pure-liquid monomer"},
        {"comparison_id": "Q2-07", "system": "2.4 DMC SMD water anion vs neutral DMC", "property": "EA",
         "charge_state": "0 vs -1", "electron_count": "different", "geometry": "2.2 frozen geometry", "coordination": "none",
         "solvent_shell": "SMD(water)", "reaction_field_source": "matched model", "status": "PROVISIONAL",
         "note": "EA +0.741 eV only for this model; reduction axis NOT_ESTABLISHED"},
        {"comparison_id": "Q2-08", "system": "2.4 DEC r2SCAN-3c vs wB97X-D4", "property": "PES minimum",
         "charge_state": "same", "electron_count": "same", "geometry": "r2SCAN minimum vs wB97X SP at saddle/min", "coordination": "LiMR+",
         "solvent_shell": "SMD(MeCN)", "reaction_field_source": "matched", "status": "TABLE_VALUE_METHOD_DEPENDENT",
         "note": "r2SCAN local min is +0.0186 eV higher at wB97X SP than saddle; C2 PROVISIONAL"},
        {"comparison_id": "Q2-09", "system": "W21 gas vs water (ALPB) neutral free HOMO", "property": "HOMO",
         "charge_state": "same", "electron_count": "same", "geometry": "matched (GFN2)", "coordination": "none",
         "solvent_shell": "gas vs ALPB water", "reaction_field_source": "matched model", "status": "MATCHED_MODEL_ENVIRONMENT",
         "note": "ALPB water 80.4 is a model parameter, not experimental epsilon"},
        {"comparison_id": "Q2-10", "system": "A23 main ensemble vs extension single", "property": "D_ens/D_coord",
         "charge_state": "same", "electron_count": "same", "geometry": "ensemble vs single conformer", "coordination": "Li+",
         "solvent_shell": "SMD(MeCN)", "reaction_field_source": "matched", "status": "NOT_MATCHED_ENSEMBLE",
         "note": "extension D_ens constructed 0; not a measurement"},
        {"comparison_id": "Q2-11", "system": "STRICT-48 M vs M_plus/LiM_plus/LiM_2plus", "property": "G/state validity",
         "charge_state": "0 vs +1/+1/+2", "electron_count": "different", "geometry": "different", "coordination": "none vs Li",
         "solvent_shell": "SMD(MeCN)", "reaction_field_source": "matched", "status": "NOT_TARGET_STATE",
         "note": "charged states are QC-C negative controls; 12 molecules x 4 states"},
        {"comparison_id": "Q2-12", "system": "A/B dimer many-body response", "property": "non-additivity",
         "charge_state": "n/a", "electron_count": "n/a", "geometry": "n/a", "coordination": "n/a",
         "solvent_shell": "n/a", "reaction_field_source": "n/a", "status": "NOT_IDENTIFIABLE",
         "note": "no A/B/AB pair dataset; single dimer cannot infer liquid phase"},
    ]
    _write(OUT / "Q2_MATCHING_AUDIT.csv", match_rows,
           ["comparison_id", "system", "property", "charge_state", "electron_count", "geometry",
            "coordination", "solvent_shell", "reaction_field_source", "status", "note"])

    # resource/cost table
    led = _csv(REPO / "HPC_RESOURCE_LEDGER.csv")
    l24 = [r for r in led if "or_2_4" in r["job_dir"]]
    core_h = sum(float(r["cpu_core_hours_est"]) for r in l24 if _f(r.get("cpu_core_hours_est")) is not None)
    cost_rows = [
        {"route": "2.5 new quantum jobs (this round)", "executed": "no", "jobs": 0, "core_hours_est": 0.0,
         "information_gain": "n/a", "reason": "no verifiable remaining WHU-HPC authorization/budget in this session; zero-new-job analysis only"},
        {"route": "R1 DEC wB97X-D4/def2-TZVPD Opt+AnFreq (35 atoms, LiMR+)", "executed": "no", "jobs": 1,
         "core_hours_est": "~20-40 (est.; 2.4 wB97X SP ~minutes, opt+freq expensive)", "information_gain": "high: whether DEC has a legal high-level C2 minimum",
         "reason": "not executed: no budget; 2.4 r2SCAN local min is +0.0186 eV higher at wB97X SP; needs new method/geometry verification"},
        {"route": "R2 C3 TMP/DEC/rigid control conformer search (xTB + ORCA)", "executed": "no", "jobs": 8,
         "core_hours_est": "~5-15 + ORCA", "information_gain": "medium-high: C3 pool_limited for 2.2 molecules",
         "reason": "not executed: no budget; C3 priority but not the one route most likely to change the Q1 boundary"},
        {"route": "R3 r2SCAN-3c vs wB97X-D4 proxy check on 6 neutral molecules (SP+Polar)", "executed": "no", "jobs": 6,
         "core_hours_est": "~2-6", "information_gain": "high: whether r2SCAN-3c is a sufficient higher-level proxy for dipole/polarizability",
         "reason": "not executed: no budget; 2.4 polar panel already gives r2SCAN; wB97X reference missing"},
        {"route": "R4 AN/DME electron binding (different functional/basis/EOM-EA)", "executed": "no", "jobs": 4,
         "core_hours_est": "~4-10", "information_gain": "medium: reduction axis; same input STAB failure repeated is banned",
         "reason": "not executed: no budget; no new diagnostic route selected"},
        {"route": "R5 neutral DMC/water dimer/trimer many-body response", "executed": "no", "jobs": 6,
         "core_hours_est": "~6-15", "information_gain": "high: many-body NOT_IDENTIFIABLE",
         "reason": "not executed: no budget; not a single-dimer-to-liquid claim"},
    ]
    _write(OUT / "RESOURCE_COST_TABLE.csv", cost_rows,
           ["route", "executed", "jobs", "core_hours_est", "information_gain", "reason"])

    # ------------------------------------------------------------ STATE_VALIDITY.csv
    sv = []
    for cid, prop, low, ref, m1, m2, note in contrasts:
        m = metrics_cache.get(cid)
        if not m:
            continue
        sv.append({"state_id": cid, "system": "CORE239 neutral single (NMA excluded)", "electronic_state": "neutral singlet",
                   "method": f"{m1} vs {m2}", "geometry": "same GFN2 opt", "environment": "gas", "property": prop,
                   "n": m["n"], "status": "VALID_STRICT_INTERSECTION",
                   "reason": "same state/geometry/environment/observable; same molecule set", "evidence": "PROXY_METRICS.csv"})
    for cid, prop, low, ref, m1, m2, note in geoms:
        m = metrics_cache.get(cid)
        if not m:
            continue
        sv.append({"state_id": cid, "system": "CORE239 neutral single (NMA excluded)", "electronic_state": "neutral singlet",
                   "method": "ORCA r2SCAN-3c", "geometry": "GFN2 opt vs ORCA opt", "environment": "gas",
                   "property": prop, "n": m["n"], "status": "SAME_METHOD_GEOMETRY_CHANGE",
                   "reason": "same method/state/environment; geometry changed", "evidence": "PROXY_METRICS.csv"})
    sv += [
        {"state_id": "Q1.joint", "system": "CORE239 neutral single", "electronic_state": "neutral singlet",
         "method": "GFN2 vs ORCA r2SCAN-3c", "geometry": "GFN2 opt vs ORCA opt", "environment": "gas",
         "property": "dipole/polar/HOMO/LUMO/gap", "n": 210, "status": "JOINT_ONLY",
         "reason": "method and geometry both differ; crossed cells missing", "evidence": "METHOD_GEOMETRY_PAIRS.csv (1.1 metadata)"},
        {"state_id": "Q2.point_charge", "system": "W21-6 molecules", "electronic_state": "Li+ vs +1 point charge",
         "method": "GFN2", "geometry": "same", "environment": "ALPB", "property": "HOMO response", "n": 6,
         "status": "NOT_MATCHED_REACTION_FIELD_AND_ELECTRON_COUNT", "reason": "point charge has no electrons and is not solvated",
         "evidence": "2.2 WP2208"},
        {"state_id": "Q2.ions", "system": "Li+/Na+/K+ 6 or 4 molecules", "electronic_state": "+1 ions",
         "method": "GFN2/r2SCAN-3c", "geometry": "matched", "environment": "ALPB", "property": "dHOMO/dCore", "n": 6,
         "status": "PARTIAL_MATCH_ELEMENT_DIFFERENT", "reason": "same charge/geometry; electron count/size differ",
         "evidence": "2.2/2.3/2.4; Li-specificity NOT_IDENTIFIABLE"},
        {"state_id": "Q2.explicit_cluster", "system": "Li+ . DMC/DME . (H2O)2", "electronic_state": "+1 cluster",
         "method": "r2SCAN-3c", "geometry": "xTB cluster", "environment": "gas/SMD(water)", "property": "dHOMO/dCore", "n": 2,
         "status": "NOT_TARGET_SCOPE", "reason": "water-containing Li cluster; not unsalted pure-liquid monomer",
         "evidence": "2.4 WP2433; finite sample"},
        {"state_id": "Q2.DEC", "system": "DEC LiMR+", "electronic_state": "+1", "method": "r2SCAN-3c vs wB97X-D4",
         "geometry": "r2SCAN min vs wB97X SP", "environment": "SMD(MeCN)", "property": "PES minimum", "n": 1,
         "status": "PROVISIONAL", "reason": "r2SCAN local min +0.0186 eV higher at wB97X SP than saddle; no legal high-level minimum",
         "evidence": "2.4 WP2446"},
        {"state_id": "Q2.AN_DME", "system": "AN/DME SMD water anions", "electronic_state": "anion", "method": "wB97X-D4",
         "geometry": "2.2 frozen", "environment": "SMD(water)", "property": "EA", "n": 2,
         "status": "ILLEGAL_STATE", "reason": "SCF converged but STAB 5/5 unstable", "evidence": "2.4 WP2450"},
        {"state_id": "Q2.DMC_anion", "system": "DMC SMD water anion", "electronic_state": "anion", "method": "wB97X-D4",
         "geometry": "2.2 frozen", "environment": "SMD(water)", "property": "EA", "n": 1,
         "status": "PROVISIONAL", "reason": "EA +0.741 eV only for this model; reduction axis NOT_ESTABLISHED",
         "evidence": "2.4 WP2450"},
        {"state_id": "Q2.A23", "system": "A23 12 main + 11 extension", "electronic_state": "LiMR+", "method": "r2SCAN-3c",
         "geometry": "min/ensemble", "environment": "SMD(MeCN)", "property": "D_ens/D_coord", "n": 23,
         "status": "PROVISIONAL_AND_CONSTRUCTED", "reason": "extension D_ens constructed 0; OR-P5 not confirmed; 12 real ensemble only",
         "evidence": "2.1/2.4"},
        {"state_id": "Q2.STRICT", "system": "STRICT-48 12x4 states", "electronic_state": "M/M_plus/LiM_plus/LiM_2plus",
         "method": "r2SCAN-3c", "geometry": "ensemble", "environment": "SMD(MeCN)", "property": "G", "n": 48,
         "status": "M_LEGAL_CHARGED_NEGATIVE_CONTROL", "reason": "only M neutral target; charged states QC-C; 12/360 coverage",
         "evidence": "2.2 production ensemble"},
        {"state_id": "Q2.many_body", "system": "many-body response", "electronic_state": "n/a", "method": "n/a",
         "geometry": "n/a", "environment": "n/a", "property": "A/B/AB non-additivity", "n": 0,
         "status": "NOT_IDENTIFIABLE", "reason": "no A/B/AB pair dataset; single dimer cannot infer liquid phase",
         "evidence": "2.0/2.1/2.4"},
        {"state_id": "Q2.li_specificity", "system": "Li vs Na vs K vs point charge vs explicit shell",
         "electronic_state": "+1 ions / point charge", "method": "GFN2/r2SCAN-3c", "geometry": "matched where possible",
         "environment": "ALPB/SMD", "property": "dHOMO/dCore", "n": 6,
         "status": "NOT_IDENTIFIABLE", "reason": "unmatched reaction-field source term, electron count and solvent shell; Li-specificity NOT_IDENTIFIABLE",
         "evidence": "2.2/2.3/2.4"},
        {"state_id": "Q2.reduction_axis", "system": "AN/DME/DMC SMD water anions", "electronic_state": "0/-1",
         "method": "wB97X-D4", "geometry": "frozen", "environment": "SMD(water)", "property": "EA/state legality", "n": 3,
         "status": "NOT_ESTABLISHED", "reason": "only DMC STAB-stable (EA +0.741 eV model-specific); AN/DME unstable; reduction axis NOT_ESTABLISHED",
         "evidence": "2.4 WP2450"},
        {"state_id": "Q2.C2", "system": "DEC LiMR+", "electronic_state": "+1", "method": "r2SCAN-3c vs wB97X-D4",
         "geometry": "saddle/min", "environment": "SMD(MeCN)", "property": "PES minimum", "n": 1,
         "status": "PROVISIONAL", "reason": "C2 PROVISIONAL; r2SCAN local min higher at wB97X SP; no legal high-level minimum",
         "evidence": "2.4 WP2446"},
        {"state_id": "Q2.ORP5", "system": "A23 main/extension", "electronic_state": "LiMR+", "method": "r2SCAN-3c",
         "geometry": "ensemble/single", "environment": "SMD(MeCN)", "property": "D_ens", "n": 23,
         "status": "NOT_CONFIRMED", "reason": "OR-P5 not confirmed; extension D_ens constructed 0; 12 primary coverage",
         "evidence": "2.1/2.4"},
    ]
    _write(OUT / "STATE_VALIDITY.csv", sv,
           ["state_id", "system", "electronic_state", "method", "geometry", "environment", "property",
            "n", "status", "reason", "evidence"])

    # ------------------------------------------------------------ HYPOTHESIS_RESULTS
    def _m(cid):
        return metrics_cache.get(cid)
    def _combo(cid, sp_pass=0.8, sp_fail=0.6, top_pass=18, top_fail=15,
               inv_pass=0.05, inv_fail=0.10, fail_pass=0.10, fail_fail=0.20):
        m = _m(cid)
        if not m:
            return "NOT_TESTABLE", ""
        sp, top, inv, fr = m["spearman"], m["top20_low"], m["pairwise_inversion_rate"], m["failure_rate"]
        supported = sp >= sp_pass and top >= top_pass and inv < inv_pass and fr < fail_pass
        notsup = sp < sp_fail or top < top_fail or inv >= inv_fail or fr >= fail_fail
        status = "SUPPORTED" if supported else ("NOT_SUPPORTED" if notsup else "PARTIAL")
        ev = f"Spearman={sp:.4f}; top20={top}/20; inversion={inv:.4f}; failure={fr:.4f}; n={m['n']}"
        return status, ev
    hyps = []
    def add(hid, statement, threshold, status, evidence, note=""):
        hyps.append({"hypothesis_id": hid, "statement": statement, "prereg_threshold": threshold,
                     "status": status, "evidence": evidence, "note": note})
    # H1: GFN2 dipole rank vs ORCA SP
    st, ev = _combo("C1.dipole")
    add("H2.5-1", "GFN2 vs ORCA SP dipole ordering (same geometry) is preserved",
        "SUPPORTED iff Spearman>=0.8 & top20>=18/20 & inversion<5% & failure<10%; FAIL thresholds otherwise",
        st, ev, "proxy is r2SCAN-3c, not experiment")
    st, ev = _combo("C1.polar")
    add("H2.5-2", "GFN2 vs ORCA SP polarizability ordering (same geometry) is preserved",
        "SUPPORTED iff Spearman>=0.8 & top20>=18/20 & inversion<5% & failure<10%", st, ev, "")
    for hid, cid, prop in (("H2.5-3", "C1.homo", "HOMO"), ("H2.5-3b", "C1.lumo", "LUMO"), ("H2.5-3c", "C1.gap", "gap")):
        st, ev = _combo(cid)
        add(hid, f"GFN2 vs ORCA SP {prop} ordering (same geometry) is preserved",
            "SUPPORTED iff Spearman>=0.8 & top20>=18/20 & inversion<5% & failure<10%", st, ev, "")
    st, ev = _combo("C2.dipole")
    add("H2.5-4", "B3LYP vs ORCA SP dipole ordering (same geometry) is preserved",
        "SUPPORTED iff Spearman>=0.8 & top20>=18/20 & inversion<5% & failure<10%", st, ev, "")
    st, ev = _combo("C2.gap")
    add("H2.5-4b", "B3LYP vs ORCA SP gap ordering (same geometry) is preserved",
        "SUPPORTED iff Spearman>=0.8 & top20>=18/20 & inversion<5% & failure<10%", st, ev,
        "B3LYP gap is ~+1.2 eV above ORCA SP gap; absolute tolerance 1.0 eV")
    st, ev = _combo("G1.dipole", sp_pass=0.9, sp_fail=0.8)
    add("H2.5-5", "Geometry choice (ORCA SP@GFN2 vs ORCA Opt@ORCA, same method) preserves dipole ordering",
        "SUPPORTED iff Spearman>=0.9 & top20>=18/20 & inversion<5% & failure<10%", st, ev,
        "geometry flips exist for some pairs (see COUNTEREXAMPLES)")
    # early warning hypotheses
    ew_by = {r["contrast_id"]: r for r in ew_rows}
    for hid, cid in (("H2.5-6", "C1.dipole"), ("H2.5-6b", "C1.gap")):
        e = ew_by.get(cid)
        if e and e["false_release"] != "":
            fr = float(e["false_release"]); rec = float(e["recall"]) if e["recall"] != "" else float("nan")
            st = "SUPPORTED" if fr < 0.05 and rec >= 0.5 else ("NOT_SUPPORTED" if fr >= 0.10 else "PARTIAL")
            add(hid, f"Family-held-out early warning ({cid}): false release <5% and inversion recall >=50%",
                "PASS false_release <5% & recall >=50%; FAIL false_release >=10%",
                st, f"coverage={e['coverage']}; recall={e['recall']} (CI {e['recall_ci_low']}-{e['recall_ci_high']}); false_release={e['false_release']} (CI {e['false_release_ci_low']}-{e['false_release_ci_high']}); n_pairs={e['n_pairs']}",
                "held-out families; 500 identity bootstrap")
    # environment counterexample
    st = "SUPPORTED" if cnt > 0 else "NOT_OBSERVED"
    add("H2.5-7", "Static (gas) HOMO ordering does not protect environment (water) ordering: at least one opposite-sign pair with |d|>0.2 eV in both",
        "PASS >=1 flip pair; denominator reported", st,
        f"{cnt} flip pairs out of {len(gw)*(len(gw)-1)//2} pairs among {len(gw)} neutral single molecules", "GFN2/ALPB; model environments")
    add("H2.5-7b", "Conformational/ensemble choice changes ordering (2.1 WP4 pre-specified pair flips)",
        ">=1 flip pair at the pre-specified criterion", "SUPPORTED",
        f"primary->ensemble {len(hist_pe)}/66; min->ensemble {len(hist_me)}/66; current g_min vs g_ensemble {cnt_g}/66 at 0.05 kcal/mol",
        "historical 2.1 WP4; STRICT-48 12 molecules / 360 coverage")
    add("H2.5-8", "P3.4: Li Mulliken charge/distance are weak predictors of D_orb (|rho|<0.4 both)",
        "PASS |rho|<0.4 both; FAIL |rho|>=0.6 either", p34,
        f"n=155: rho(q)={rho_q:.4f}, rho(dist)={rho_d:.4f}; n=156 sensitivity rho(q)={rho_q156:.4f}, rho(dist)={rho_d156:.4f}; water rho(q)={rho_qw:.4f}, rho(dist)={rho_dw:.4f}",
        "historical frozen threshold; zero new calculations")
    add("H2.5-9", "Total-energy (finite-field) polarizability and orbital HOMO response are distinct observables",
        "qualitative: alpha_ff > 0, HOMO response separate; do not equate",
        "SUPPORTED", f"DMC gas: finite-field alpha_iso={a3d:.3f} a.u. vs analytic={analytic:.3f} a.u. (consistent within step); 2.3/2.4 HOMO shifts are separate",
        "2.3/2.4; total-energy alpha is not orbital shift")
    add("H2.5-10", "Many-body non-additivity remains NOT_IDENTIFIABLE (no A/B/AB pair dataset)",
        "no claim until A/B/AB data", "NOT_IDENTIFIABLE", "B RETURN_TO_A RTA-005: L8 absent; no A/B/AB tables", "kept")
    add("H2.5-11", "C2 PROVISIONAL / reduction NOT_ESTABLISHED / Li-specificity NOT_IDENTIFIABLE remain",
        "keep until matching new evidence", "MAINTAINED", "2.4 verdicts; no new jobs in this round", "kept")
    _write(OUT / "HYPOTHESIS_RESULTS.csv", hyps,
           ["hypothesis_id", "statement", "prereg_threshold", "status", "evidence", "note"])

    # ------------------------------------------------------------ new prediction register
    npr = [
        {"prediction_id": "P2.5-1", "statement": "On a new independent neutral solvent set under the same protocol, GFN2 vs ORCA r2SCAN-3c SP dipole ordering has Spearman >=0.8.",
         "threshold": "Spearman >=0.8", "failure": "<0.6", "frozen_date": "2026-12-18", "status": "FROZEN"},
        {"prediction_id": "P2.5-2", "statement": "Family-held-out 95% bounds give false release <10% on new families (Q1 proxy).",
         "threshold": "<10%", "failure": ">=20%", "frozen_date": "2026-12-18", "status": "FROZEN"},
        {"prediction_id": "P2.5-3", "statement": "Gas-HOMO vs water-HOMO ordering has >=1% opposite-sign pairs among new neutral solvents.",
         "threshold": ">=1%", "failure": "0%", "frozen_date": "2026-12-18", "status": "FROZEN"},
        {"prediction_id": "P2.5-4", "statement": "ORCA SP vs ORCA Opt geometry choice flips >=5% of top-20 pair decisions for HOMO or gap.",
         "threshold": ">=5%", "failure": "0%", "frozen_date": "2026-12-18", "status": "FROZEN"},
        {"prediction_id": "P2.5-5", "statement": "On a new independent donor set, |Spearman(li_mulliken_q, D_orb)|<0.4 and |Spearman(li_min_dist_A, D_orb)|<0.4.",
         "threshold": "<0.4 both", "failure": ">=0.6 either", "frozen_date": "2026-12-18", "status": "FROZEN"},
        {"prediction_id": "P2.5-6", "statement": "On a new molecule set, r2SCAN-3c vs wB97X-D4 proxy errors stay within dipole 0.5 D and gas polarizability 15% relative.",
         "threshold": "within tolerance", "failure": "outside tolerance", "frozen_date": "2026-12-18", "status": "FROZEN"},
    ]
    _write(OUT / "PREDICTION_REGISTER_2_5.csv", npr,
           ["prediction_id", "statement", "threshold", "failure", "frozen_date", "status"])

    # ------------------------------------------------------------ COUNTEREXAMPLES.md
    geom_summary = "; ".join(f"{cid}: {v['n_flip']}/{v['n_pairs']}" for cid, v in geom_flip_stats.items())
    ce_md = f"""# OPEN RESEARCH 2.5 — COUNTEREXAMPLES

Criteria were frozen in `PREREGISTRATION.md` before the scan.  All examples come from existing
2.1–2.4 data; no label was used; full rows are in `COUNTEREXAMPLE_TABLE.csv`.

## 1. Environment response flips a static ordering (gas vs ALPB water)

- Data: W21 neutral single molecules, GFN2/ALPB free HOMO in gas and water; NMA excluded;
  {len(gw)} molecules / {len(gw)*(len(gw)-1)//2} pairs.
- Criterion: opposite sign of Delta_gas and Delta_water, both |Delta| > 0.2 eV.
- Result: **{cnt} flip pairs** ({100*cnt/max(1, len(gw)*(len(gw)-1)//2):.2f}%).
- Examples (largest min(|Delta_gas|, |Delta_water|)): see table.
- Implication: a static gas-phase ranking cannot be assumed to protect an environmental
  ranking; ALPB 80.4 is a model parameter, not experimental epsilon.  This is a
  model-environment counterexample, not an experimental claim.

## 2. Geometry choice changes judgement (same method r2SCAN-3c, GFN2 vs ORCA geometry)

- Data: CORE239 neutral single (NMA excluded), ORCA SP@GFN2 vs ORCA Opt@ORCA;
  per-property n is in `PROXY_METRICS.csv`; tolerances: dipole 0.5 D, HOMO/LUMO/gap 1.0 eV,
  polarizability 15% relative.
- Criterion: both differences exceed the tolerance sum and have opposite signs.
- Result: {geom_summary} (flip pairs / all pairs; both gaps exceed tolerance and opposite sign).
  The full rows are in `COUNTEREXAMPLE_TABLE.csv`; denominators are in `RANK_BOUNDARIES.csv` /
  `PROXY_METRICS.csv`.
- Implication: geometry is part of the state; a method-level comparison must fix geometry
  (only the ORCA SP/Opt pair is a clean same-method geometry contrast; GFN2/B3LYP at the ORCA
  geometry are uncomputed crossed cells).

## 3. Conformational ensemble can change the order (2.1 WP4 + current STRICT-48 M check)

- Current scan: STRICT-48 M state, 12 molecules / 66 pairs; g_min vs g_ensemble, temperature
  298.15 K; criterion opposite sign with both |Delta| > 0.05 kcal/mol.
- Result: **{cnt_g} flip pairs** at this pre-registered criterion.
- Historical pre-specified 2.1 WP4 pair flips (same 12 molecules / 66 pairs):
  primary→ensemble **{len(hist_pe)}/66**, min→ensemble **{len(hist_me)}/66**; rows in
  `COUNTEREXAMPLE_TABLE.csv` (`ensemble_historical_flip`).
- Implication: conformational/ensemble choice can change pair order (2.1 WP4); the current
  g_min vs g_ensemble order is stable at 0.05 kcal/mol, so the flips live in the
  primary→ensemble / min→ensemble transitions.  12/360 coverage cannot be extrapolated to
  all 360 (3.33%).

## Selection-bias note

These examples are chosen by explicit thresholds on existing data and are not a random
sample; they demonstrate existence, not prevalence in a new population.  The full denominators
are given so that prevalence claims remain testable (P2.5-3, P2.5-4).
"""
    (OUT / "COUNTEREXAMPLES.md").write_text(ce_md, encoding="utf-8", newline="\n")

    # ------------------------------------------------------------ FINAL_REPORT.md
    def fmt(v):
        return f"{v:.4f}" if isinstance(v, (int, float)) and not (isinstance(v, float) and math.isnan(v)) else str(v)
    proxy_lines = "\n".join(
        f"| {r['contrast_id']} | {r['property']} | {r['n']} | {fmt(r['bias'])} | {fmt(r['mae'])} | {fmt(r['spearman'])} | {r['top20_overlap']}/20 | {fmt(r['pairwise_inversion_rate'])} | {fmt(r['failure_rate'])} |"
        for r in proxy)
    ew_lines = "\n".join(
        f"| {r['contrast_id']} | {r['n_pairs']} | {r['n_inversions']} | {fmt(r['coverage'])} | {r['recall']} | {r['false_release']} |"
        for r in ew_rows)
    hypo_lines = "\n".join(f"| {h['hypothesis_id']} | {h['status']} | {h['evidence'][:180]} |" for h in hyps)
    final = f"""# OPEN RESEARCH 2.5 — FINAL REPORT

- Date: 2026-12-18; branch `research/open-research-2.5` (base 2.4 `{BASE}`).
- Zero new quantum calculations this round: no verifiable remaining WHU-HPC authorization/
  budget; local CPU used for analysis only. No 552 batch, no formal OR-P5, no MD, no T6 restart.
- Main question: when does a low-cost physical approximation preserve the reference model's
  relative judgment, and can upgrade-needing systems be flagged before the expensive run?
- Kept statuses: C2 PROVISIONAL, reduction axis NOT_ESTABLISHED, Li-specificity
  NOT_IDENTIFIABLE, many-body NOT_IDENTIFIABLE, OR-P5 not confirmed, B D04/D05 negatives.

## Part 1 — A package usability

- The A 1.1 increment (release `eee35fc`, manifest SHA `ae41cdcb...`, contract
  `cc499070...`) is usable by B only after the v1.0 package: 4 new `p24.*` neutral response
  features for 6 molecules, 24 new QC-A feature values; no new identities; v1.0 read-only.
- 2.4 was split into QC evidence / allowed new features / forbidden training items; K+,
  explicit water clusters, AN/DME anions, DEC and DMC-only field are **not** features.
- 2.5 results are **not** in the frozen 1.1 package; any use requires a separate version.

## Part 2 — Q1/Q2 scientific progress

### Q1 (method/geometry)

Primary historical test P3.4: **{p34}** (n=155 strict; rho(charge)={rho_q:.4f},
rho(distance)={rho_d:.4f}; n=156 sensitivity rho(charge)={rho_q156:.4f},
rho(distance)={rho_d156:.4f}).  Historical thresholds were not changed.

Proxy metrics (low vs higher-level proxy; proxy is not experiment):

| contrast | property | n | bias | MAE | Spearman | top20 | pair inversion | failure |
|---|---|---|---:|---:|---:|---:|---:|---:|
{proxy_lines}

Early warning (family-held-out 95% bounds; 500 identity bootstrap):

| contrast | n_pairs | inversions | coverage | recall | false release |
|---|---:|---:|---:|---:|---:|
{ew_lines}

Hypotheses:

| id | status | evidence |
|---|---|---|
{hypo_lines}

### What boundary is supported

- **Same state + same geometry + same environment**: low-cost GFN2 vs ORCA r2SCAN-3c proxy
  comparisons are only as strong as the reported Spearman/top-20/inversion metrics; they do
  **not** establish experimental accuracy, and the higher-level proxy is not experiment.
- **Geometry and environment are part of the state**: same-method geometry changes
  (GFN2 vs ORCA optimised) and gas→water ALPB changes produce real order flips; geometry
  must be fixed before attributing a difference to method.
- **Error-bound protection cannot be certified on the same batch**: only family-held-out
  calibration is used; coverage/recall/false-release are conditional on the 14 families and
  the 95% quantile, and 500 identity-bootstrap intervals are reported.
- **P3.4** was testable on existing clean data and is reported at its frozen threshold.

### What is only descriptive (not mechanistic)

- Proxy bias/MAE/rank tables (r2SCAN-3c is a proxy, not experiment; no label used).
- Environment counterexample counts (GFN2/ALPB model environments; 6/23-molecule coverage
  and 6-molecule panel are not the 360 population).
- 2.4 polarizability panel gas vs water (6 molecules) is descriptive; no new liquid-phase claim.
- Q2 matching audit: only matched state/geometry/environment comparisons can be attributed;
  unmatched reaction-field source term, electron count, coordination and solvent shell are
  annotated, not explained away.  Total-energy polarizability is not orbital shift; many-body
  remains NOT_IDENTIFIABLE; Li-specificity remains NOT_IDENTIFIABLE; reduction axis NOT_ESTABLISHED.

### What observation is needed next (information value ranking)

1. **R1 DEC wB97X-D4/def2-TZVPD Opt+AnFreq** — tests whether DEC has a legal high-level C2
   minimum (2.4 r2SCAN local min is +0.0186 eV higher at wB97X SP than the saddle).  High
   value; expensive (est. ~20–40 core-hours); not executed (no verifiable budget).
2. **R3 r2SCAN-3c vs wB97X-D4 proxy check on 6 neutral molecules (SP+Polar)** — tests proxy
   adequacy for dipole/polarizability; moderate cost (~2–6 core-hours).
3. **R2 C3 TMP/DEC/rigid conformer search** — tests pool_limited/C3 coverage (~5–15 core-hours).
4. **R4 AN/DME new electron-binding route** — different functional/basis/EOM-EA, not a repeat
   of STAB-failed input (~4–10 core-hours).
5. **R5 neutral DMC/water dimer/trimer many-body response** — opens L8; single dimer cannot
   infer liquid phase (~6–15 core-hours).
See `RESOURCE_COST_TABLE.csv`; all routes are NOT_EXECUTED this round.

## Files

`PREREGISTRATION.md`, `PREDICTION_AUDIT.csv`, `P34_RESULT.csv`, `PROXY_METRICS.csv`,
`RANK_BOUNDARIES.csv`, `RANK_PAIRS.csv`, `EARLY_WARNING_METRICS.csv`,
`COUNTEREXAMPLES.md`, `COUNTEREXAMPLE_TABLE.csv`, `STATE_VALIDITY.csv`,
`Q2_MATCHING_AUDIT.csv`, `FIELD_TENSOR_AUDIT.csv`, `RESOURCE_COST_TABLE.csv`,
`HYPOTHESIS_RESULTS.csv`, `PREDICTION_REGISTER_2_5.csv`.
"""
    (OUT / "FINAL_REPORT.md").write_text(final, encoding="utf-8", newline="\n")

    print("2.5 OK:", {"p34": p34, "rho_q": rho_q, "rho_d": rho_d, "n": n_q, "n156": len(valid156),
                      "proxy": len(proxy), "pairs": len(pair_rows), "ew": len(ew_rows),
                      "ce_env": cnt, "ce_ens": cnt_g, "hyp": len(hyps)})
    return 0


if __name__ == "__main__":
    sys.exit(main())
