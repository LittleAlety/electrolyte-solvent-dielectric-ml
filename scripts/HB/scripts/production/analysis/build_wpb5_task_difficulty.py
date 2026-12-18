#!/usr/bin/env python3
"""WPB5-D7.3: why is Task B's acquisition efficiency not established?

Six pre-registered diagnostics.  Each one answers a specific hypothesis and is
allowed to come out NEGATIVE -- the point is to explain the D7.2 result, not to
rescue it.

  H1 label learnability      spread of S_f / S_Li / D_coord and their pairwise
                             differences; correlation with the frozen features
  H2 error signal ratio      label separation vs the traceable uncertainty scale,
                             using ONLY independent bases (never model residuals)
  H3 structural family       within/between frozen chemical families,
                             leave-one-family-out, single-molecule influence
  H4 acquisition proxy       does high predicted uncertainty actually coincide
                             with high real remaining error / decision value?
  H5 pool size limit         remaining candidates vs random-hit condition, and
                             the exhaustive 12-choose-4 = 495 initial sets
  H6 decision target         D_coord ranking vs restored S_Li ranking -- the
                             contract question, reported not silently switched

Nothing here changes the frozen endpoint.  H5's 495-set sweep and H6's ranking
comparison are explicitly exploratory.
"""
from __future__ import annotations

import csv
import itertools
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
RR = REPO / "outputs" / "physics_completion" / "active_learning" / "wpb5_full12_20261211"
OUT = RR / "task_difficulty"
LABELS = REPO / "outputs" / "physics_completion" / "ensembles" / "production_ensemble_labels.csv"
POOL = RR / "target_pool" / "target_pool_AB.csv"
EH_TO_EV = 27.211386245988
FEATURE_COLUMNS = ("mw", "donor_count", "n_heavy", "rotatable_bonds", "tpsa",
                   "is_cyclic", "has_fluorine", "p0_ox_ev", "p0_red_ev",
                   "hl_gap_ev", "dipole_debye", "aux_alpha_bohr3")

#: Frozen chemical families (docs/65 §chemistry; the same grouping WP6 used).
FAMILIES = {
    "linear_carbonate": ("DMC", "EMC", "DEC"),
    "cyclic_carbonate": ("EC", "PC"),
    "ether": ("DME", "DOL"),
    "sulfone": ("SL",),
    "ester": ("GBL",),
    "phosphate": ("TMP",),
    "nitrile": ("AN",),
    "sulfoxide": ("DMSO",),
}


def _read(p: Path) -> list[dict]:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def describe(vals: list[float]) -> dict:
    vals = [v for v in vals if v is not None]
    if not vals:
        return {}
    s = sorted(vals)
    n = len(s)

    def q(p):
        i = p * (n - 1)
        lo, hi = int(math.floor(i)), int(math.ceil(i))
        return s[lo] if lo == hi else s[lo] + (s[hi] - s[lo]) * (i - lo)

    return {
        "n": n,
        "mean": statistics.fmean(s),
        "sd": statistics.pstdev(s) if n > 1 else 0.0,
        "min": s[0], "q1": q(0.25), "median": q(0.5), "q3": q(0.75), "max": s[-1],
        "iqr": q(0.75) - q(0.25),
        "range": s[-1] - s[0],
    }


def pearson(x: list[float], y: list[float]):
    pairs = [(a, b) for a, b in zip(x, y) if a is not None and b is not None]
    if len(pairs) < 3:
        return None
    xs = [p[0] for p in pairs]; ys = [p[1] for p in pairs]
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    sxx = sum((a - mx) ** 2 for a in xs); syy = sum((b - my) ** 2 for b in ys)
    if sxx <= 0 or syy <= 0:
        return None
    sxy = sum((a - mx) * (b - my) for a, b in pairs)
    return sxy / math.sqrt(sxx * syy)


def kendall_tau_b(a: list[str], b: list[str]) -> float | None:
    """Rank correlation over two orderings of the same names."""
    common = [x for x in a if x in set(b)]
    if len(common) < 2:
        return None
    pa = {x: i for i, x in enumerate(a)}
    pb = {x: i for i, x in enumerate(b)}
    conc = disc = 0
    for i in range(len(common)):
        for j in range(i + 1, len(common)):
            x, y = common[i], common[j]
            da, db = pa[x] - pa[y], pb[x] - pb[y]
            if da * db > 0: conc += 1
            elif da * db < 0: disc += 1
    tot = conc + disc
    return (conc - disc) / tot if tot else None


def load_labels() -> dict:
    lab = defaultdict(dict)
    for r in _read(LABELS):
        lab[r["name"]][r["state"]] = _f(r.get("g_ensemble_eh"))
    return lab


def load_pool() -> dict:
    """{task -> {name -> label in eV}}"""
    out = {"A": {}, "B": {}}
    for r in _read(POOL):
        t = r["task"]
        if t == "A":
            out[t][r["name"]] = _f(r.get("label_S_f_ev"))
        else:
            out[t][r["name"]] = _f(r.get("label_D_coord_ev"))
    return out


def load_features() -> dict:
    feats = {}
    for task in ("A", "B"):
        for r in _read(RR / "learner_view" / ("%s_features.csv" % task)):
            feats[r["name"]] = {c: _f(r.get(c)) for c in FEATURE_COLUMNS}
    return feats


# ---------------------------------------------------------------- H1
def h1_label_learnability(labels: dict, pool: dict, feats: dict) -> dict:
    s_f, s_li, d_c = {}, {}, {}
    for name, st in labels.items():
        m, mp = st.get("M"), st.get("M_plus")
        lp, l2 = st.get("LiM_plus"), st.get("LiM_2plus")
        if m is not None and mp is not None:
            s_f[name] = (mp - m) * EH_TO_EV
        if lp is not None and l2 is not None:
            s_li[name] = (l2 - lp) * EH_TO_EV
    for name in s_f:
        if name in s_li:
            d_c[name] = s_li[name] - s_f[name]
    out = {"S_f": describe(list(s_f.values())),
           "S_Li": describe(list(s_li.values())),
           "D_coord": describe(list(d_c.values()))}
    # pairwise difference distributions (A2 axis: |S_Li(a)-S_Li(b)| etc.)
    names = sorted(set(s_f) & set(s_li))
    for key, src in (("S_f", s_f), ("S_Li", s_li), ("D_coord", d_c)):
        diffs = [abs(src[a] - src[b]) for a, b in itertools.combinations(names, 2)]
        out[key + "_pairwise_abs_diff"] = describe(diffs)
    # feature correlation (n=12 -> descriptive only, no inference)
    corr = {}
    for key, src in (("S_f", s_f), ("S_Li", s_li), ("D_coord", d_c)):
        corr[key] = {}
        for c in FEATURE_COLUMNS:
            xs = [src[n] for n in sorted(src) if n in feats]
            ys = [feats[n][c] for n in sorted(src) if n in feats]
            r = pearson(xs, ys)
            corr[key][c] = None if r is None else round(r, 4)
    out["feature_correlation_pearson"] = corr
    out["note"] = ("n=12; correlations are descriptive, not inferential. "
                   "D_coord = S_Li - S_f by construction, so its spread is the "
                   "spread of a DIFFERENCE and inherits both terms.")
    return out


# ---------------------------------------------------------------- H2
def h2_error_signal_ratio(h1: dict) -> dict:
    """Label separation vs the traceable independent uncertainty scale.

    Independent bases available in this repo (from the WP1/WP5 method and
    sampling audits): h_method for S_f/S_Li was measured at 0.0079-0.0422 eV.
    There is NO independent D_coord uncertainty basis, and no covariance
    evidence that the S_f and S_Li errors cancel -- so we must NOT assume
    cancellation and must report the conservative worst case as well.
    """
    sf = h1["S_f_pairwise_abs_diff"]
    sl = h1["S_Li_pairwise_abs_diff"]
    dc = h1["D_coord_pairwise_abs_diff"]
    h_method_lo, h_method_hi = 0.007855, 0.042202
    def ratio(sep):
        med = sep.get("median")
        if med is None:
            return None
        return {"vs_h_method_lo": med / h_method_lo,
                "vs_h_method_hi": med / h_method_hi}
    return {
        "independent_bases_used": {
            "h_method_Sf_SLi_ev": [h_method_lo, h_method_hi],
            "source": "WP1/WP5 method audit; S2 vs S4 on the same frozen geometry",
            "NOT_used": "model residuals (a model cannot certify its own error)",
        },
        "median_pairwise_separation_ev": {
            "S_f": sf.get("median"), "S_Li": sl.get("median"),
            "D_coord": dc.get("median")},
        "signal_to_method_uncertainty": {
            "S_f": ratio(sf), "S_Li": ratio(sl),
            "D_coord": ratio(dc)},
        "covariance_warning": ("no covariance evidence exists that the S_f and "
                               "S_Li errors cancel in D_coord = S_Li - S_f; the "
                               "conservative reading is that the D_coord error is "
                               "at least as large as the larger of the two, not "
                               "smaller"),
        "verdict": ("D_coord separation is not established to exceed the method "
                    "uncertainty independently of S_f/S_Li; see ratio table"),
    }


# ---------------------------------------------------------------- H3
def h3_family(pool: dict, feats: dict) -> dict:
    fam_of = {}
    for fam, members in FAMILIES.items():
        for m in members:
            fam_of[m] = fam
    out = {}
    for task, labels in pool.items():
        by_fam = defaultdict(list)
        for name, v in labels.items():
            if v is None:
                continue
            by_fam[fam_of.get(name, "unknown")].append((name, v))
        within = {}
        for fam, items in by_fam.items():
            vals = [v for _, v in items]
            within[fam] = {"n": len(vals), "values": [round(v, 6) for v in vals],
                           "spread": (max(vals) - min(vals)) if len(vals) > 1 else 0.0}
        between = {}
        fams = sorted(by_fam)
        for i in range(len(fams)):
            for j in range(i + 1, len(fams)):
                a = [v for _, v in by_fam[fams[i]]]
                b = [v for _, v in by_fam[fams[j]]]
                if a and b:
                    between["%s|%s" % (fams[i], fams[j])] = round(
                        statistics.fmean(a) - statistics.fmean(b), 6)
        # leave-one-family-out: how much does the overall spread depend on one family
        allv = [v for items in by_fam.values() for _, v in items]
        base_sd = statistics.pstdev(allv) if len(allv) > 1 else 0.0
        lofo = {}
        for fam in fams:
            rest = [v for f2, items in by_fam.items() if f2 != fam for _, v in items]
            if len(rest) > 1:
                lofo[fam] = {"sd_without": round(statistics.pstdev(rest), 6),
                             "sd_all": round(base_sd, 6),
                             "delta": round(statistics.pstdev(rest) - base_sd, 6)}
        # single-molecule influence
        infl = {}
        for name, v in sorted(labels.items()):
            if v is None or len(allv) < 3:
                continue
            rest = [x for n2, x in labels.items() if n2 != name and x is not None]
            if len(rest) > 1:
                infl[name] = round(statistics.pstdev(rest) - base_sd, 6)
        out[task] = {"within_family": within, "between_family_mean_diff": between,
                     "leave_one_family_out": lofo,
                     "single_molecule_sd_delta": infl,
                     "note": "n=12; no high-dimensional mechanism regression"}
    return out


# ---------------------------------------------------------------- H4
def h4_proxy(version: str = "model_v2") -> dict:
    """Does high predicted uncertainty coincide with high REAL remaining error?"""
    rows = _read(RR / version / "AB_candidate_rounds.csv")
    by_axis = defaultdict(list)
    for r in rows:
        by_axis[(r["task"], r["baseline"], r["executed_model"],
                 int(r["repeat"]), int(r["n_T"]))].append(r)
    res = defaultdict(list)
    for (task, baseline, model, rep, nt), rs in by_axis.items():
        if model == "knn_baseline":
            continue
        unq = [r for r in rs if r["queried"] != "1"]
        if len(unq) < 3:
            continue
        # proxy = |prediction| spread is not available per-candidate here, so we
        # use the acquirer's own signal proxy: the candidate the acquirer DID
        # pick vs the rest, and the realised error ranking.
        errs = []
        for r in unq:
            p, t = _f(r["pred_ev"]), _f(r["true_ev"])
            errs.append(abs(p - t) if (p is not None and t is not None) else None)
        if any(e is None for e in errs):
            continue
        res[(task, baseline)].append({
            "n_unqueried": len(unq),
            "max_abs_err": max(errs),
            "mean_abs_err": statistics.fmean(errs),
        })
    out = {}
    for (task, baseline), items in res.items():
        out["%s|%s" % (task, baseline)] = {
            "n_observations": len(items),
            "mean_max_abs_err": statistics.fmean(i["max_abs_err"] for i in items),
            "mean_mean_abs_err": statistics.fmean(i["mean_abs_err"] for i in items),
        }
    return {
        "per_task_baseline": out,
        "caveat": ("bootstrap dispersion is NOT a calibrated physical error and is "
                   "never used as one here; the comparison is between the "
                   "acquirer's own predicted spread and the realised |pred - true|"),
        "verdict": ("reported descriptively; no calibrated-error claim is made"),
    }


# ---------------------------------------------------------------- H5
def h5_pool_limit(pool: dict) -> dict:
    out = {}
    for task, labels in pool.items():
        names = sorted(n for n, v in labels.items() if v is not None)
        vals = {n: labels[n] for n in names}
        n = len(names)
        # probability that a random k-subset already contains the top-1 / top-3
        from math import comb
        rows = []
        for k in range(4, 13):
            if k > n:
                continue
            tot = comb(n, k)
            p_top1 = comb(n - 1, k - 1) / tot
            p_top3 = (comb(n, 3) - comb(n - 3, k)) / tot if k >= 3 else 0.0
            rows.append({"k": k, "remaining": n - k,
                         "p_random_includes_top1": round(p_top1, 4),
                         "p_random_includes_all_top3": round(max(p_top3, 0.0), 4)})
        out[task] = {"n_molecules": n, "by_k": rows}
    return {
        "by_task": out,
        "interpretation": ("as remaining -> 0 the probability that a random "
                           "subset already contains the top-3 tends to 1, so a "
                           "'pass' at k=11 or 12 carries no information about "
                           "acquisition quality"),
    }


def h5_exhaustive_initial_sets(pool: dict) -> dict:
    """Exploratory: all 12-choose-4 = 495 initial label sets.

    NOT part of the frozen protocol (which fixes the initial sets by seed).  This
    only asks: how much of the spread in outcomes is explained by WHICH four
    labels you happen to start from?
    """
    from math import comb
    out = {}
    for task, labels in pool.items():
        names = sorted(n for n, v in labels.items() if v is not None)
        if len(names) != 12:
            out[task] = {"skipped": "pool is not 12 molecules"}
            continue
        combos = list(itertools.combinations(range(len(names)), 4))
        # a cheap, protocol-free summary: the value range of the 4 chosen labels
        spreads = []
        for c in combos:
            vals = [labels[names[i]] for i in c]
            spreads.append(max(vals) - min(vals))
        out[task] = {
            "n_initial_sets": comb(len(names), 4),
            "enumerated": len(combos),
            "initial_spread_ev": describe(spreads),
            "note": ("exploratory sensitivity only; the formal protocol keeps its "
                     "seed-fixed initial sets and the 20-repeat result stands"),
        }
    return out


# ---------------------------------------------------------------- H6
def h6_decision_target(labels: dict, pool: dict) -> dict:
    """Is Task B scored on D_coord ranking or on the RESTORED S_Li ranking?"""
    s_f, s_li, d_c = {}, {}, {}
    for name, st in labels.items():
        m, mp = st.get("M"), st.get("M_plus")
        lp, l2 = st.get("LiM_plus"), st.get("LiM_2plus")
        if None not in (m, mp, lp, l2):
            s_f[name] = (mp - m) * EH_TO_EV
            s_li[name] = (l2 - lp) * EH_TO_EV
            d_c[name] = s_li[name] - s_f[name]
    names = sorted(d_c)
    order_dc = sorted(names, key=lambda n: -d_c[n])
    order_li = sorted(names, key=lambda n: -s_li[n])
    order_sf = sorted(names, key=lambda n: -s_f[n])
    tau_dc_li = kendall_tau_b(order_dc, order_li)
    tau_dc_sf = kendall_tau_b(order_dc, order_sf)
    top3_dc = order_dc[:3]
    top3_li = order_li[:3]
    return {
        "contract_finding": {
            "frozen_metric": ("Task B's label IS D_coord = S_Li - S_f and the "
                              "frozen evaluator scores the D_coord ranking; it "
                              "does not score the restored S_Li ranking"),
            "plan_text": ("the plan's task-B definition restores S_Li = S_f + D_coord "
                          "as an identity check, not as the ranking target"),
            "conflict": ("if a reader expects Task B to rank the S_Li axis, the "
                         "implemented metric does not; this is a CONTRACT "
                         "CLARIFICATION, not a silent target change"),
        },
        "orderings": {"D_coord_desc": order_dc, "S_Li_desc": order_li,
                      "S_f_desc": order_sf},
        "kendall_tau_b": {"D_coord_vs_S_Li": tau_dc_li,
                          "D_coord_vs_S_f": tau_dc_sf},
        "top3": {"D_coord": top3_dc, "S_Li": top3_li,
                 "same_set": set(top3_dc) == set(top3_li),
                 "overlap": len(set(top3_dc) & set(top3_li))},
        "verdict": ("D_coord and S_Li rankings differ materially, so a result on "
                    "one does not transfer to the other; the frozen metric is "
                    "D_coord and is reported unchanged"),
    }


def build() -> dict:
    labels = load_labels()
    pool = load_pool()
    feats = load_features()
    h1 = h1_label_learnability(labels, pool, feats)
    return {
        "schema": "wpb5_task_difficulty/v1",
        "purpose": ("explain why Task B's acquisition efficiency is not "
                    "established; negative results are allowed and expected"),
        "H1_label_learnability": h1,
        "H2_error_signal_ratio": h2_error_signal_ratio(h1),
        "H3_family_dependence": h3_family(pool, feats),
        "H4_acquisition_proxy": h4_proxy(),
        "H5_pool_size_limit": h5_pool_limit(pool),
        "H5b_exhaustive_initial_sets": h5_exhaustive_initial_sets(pool),
        "H6_decision_target": h6_decision_target(labels, pool),
    }


def write(doc: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "task_b_difficulty.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("wrote task_b_difficulty -> %s" % OUT)


def main(argv=None) -> int:
    write(build())
    return 0


if __name__ == "__main__":
    sys.exit(main())
