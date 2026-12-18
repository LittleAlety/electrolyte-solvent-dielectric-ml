"""WP5 v3 -- independent-source uncertainty, robust inversion, decision metrics.

WHY THIS REPLACES THE FROZEN THREE-STATE TABLE
----------------------------------------------
The frozen table (``pair_evidence/pair_evidence.csv``, built from
``phase2_p1a/p1v_vs_p1a.json``) sizes its tolerance from
``displacement.population_std_ev`` -- the population standard deviation of
``d = IP_a - IP_v``, i.e. the spread of THE VERY QUANTITY being tested, applied
to BOTH models.  That is the estimator circularity the project already proved as
theorem T7 (``scripts/audit_estimator_circularity.py``): the resolved mask
collapses to a pure ratio rule on ``|D_ij| / |d_ip|`` and carries no absolute
noise scale.  Its ``ROBUST_INVERSION`` count is therefore a property of the
convention, not an observation.

This module builds the interval from INDEPENDENT sources instead, keeps them
separated by origin, and NEVER reads the two-model difference to size its own
error:

    source          | what it is                                  | data
    ----------------|---------------------------------------------|--------------------
    method          | pre-accepted functional/basis settings      | method_audit/pair_gap_sensitivity.csv
                    |                                             | (+ pair_evidence/targeted_recheck/recheck_results.csv)
    numerical       | AnFreq-vs-NumFreq Hessian discrepancy       | method_audit/anfreq_paired_audit.md
    conformational  | production conformer/motif ensemble drop    | ensembles/production_ensemble_labels.csv
    coordination    | lowest-motif vs ensemble Li shift           | ensembles/production_ensemble_labels.csv
    geometry        | frozen vs production-optimised geometry     | pair_evidence/targeted_recheck/recheck_pair_gaps.csv
    external        | curated experimental IP by source group     | data/anchors/gas_phase_anchors.csv

Two analyses share one engine:

* ``A1_rung`` -- the frozen gas-phase P1v -> P1a rung (12 molecules, 66 pairs,
  cohort R includes SN and excludes DEC).  This rung carries the frozen
  ``ROBUST_INVERSION = 2`` label, so re-certifying it is the direct test of the
  known error.  Applicable sources: method (both legs), numerical (both legs),
  geometry (adiabatic leg only, sign-consistency veto).
* ``A2_li`` -- the production labels ``S_f = G_ens(M_plus) - G_ens(M)`` versus
  ``S_Li = G_ens(LiM_2plus) - G_ens(LiM_plus)`` (12 molecules, 66 pairs, cohort P
  includes DEC and excludes SN).  This is the axis where conformer/motif sampling
  and Li coordination genuinely enter.  Applicable sources: method (S_f only --
  see the gap note), numerical, conformational, coordination.

FROZEN DECISIONS (made before any number in this file was computed)
-------------------------------------------------------------------
``DELTA_EV = 0.05``: numerical resolution floor.  Justified by the largest paired
Hessian-method discrepancy actually observed (4.11 kJ/mol = 0.0426 eV in the
AnFreq audit) rounded up.  It is a *practical resolution*, not a confidence
level (v3.0 §11.1 item 3).

Three verdict layers, kept apart because merging them is the error this module
exists to prevent:

* ``provisional``: interval over the sources that ARE measured;
* ``certified``: additionally requires the BASIS (method + numerical) present on
  BOTH models -- "no independent source" is not "no uncertainty", so a pair that
  merely lacks a source may never be called STABLE;
* ``VETOED_SIGN_CONFLICT``: an available source contradicts the sign the label
  implies (a 4-setting method disagreement, or the production-geometry
  replication disagreeing with the frozen sign).  A veto is stronger than any
  interval: it says the pair's order is not a well-defined quantity yet.

External reference uncertainty is deliberately NOT an interval term: an
experimental anchor error does not propagate into a computed-vs-computed
difference, it bounds the *validity* of the absolute quantity.  It is reported
as its own axis, and a ``with_external`` variant state is also emitted so the
reader can see what requiring it would do.

Outputs (new directory, nothing existing is touched):
    active_learning/wp5_v3/independent_uncertainty_pairs.csv
    active_learning/wp5_v3/independent_uncertainty_sources.csv
    active_learning/wp5_v3/ranking_metrics.csv
    active_learning/wp5_v3/uncertainty_index.json

``--check`` recomputes in memory and byte-compares (read-only).
"""
from __future__ import annotations

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (仓库根 + scripts/production/* 注册到 sys.path)

import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = _paths.REPO_ROOT

PC = REPO / "outputs" / "physics_completion"
PAIR_EVIDENCE = PC / "pair_evidence" / "pair_evidence.csv"
RUNG_JSON = REPO / "outputs" / "phase2_p1a" / "p1v_vs_p1a.json"
PAIR_GAP = PC / "method_audit" / "pair_gap_sensitivity.csv"
ANFREQ_MD = PC / "method_audit" / "anfreq_paired_audit.md"
ENSEMBLE_LABELS = PC / "ensembles" / "production_ensemble_labels.csv"
TARGET_POOL = PC / "active_learning" / "blind_replay" / "target_pool_AB.csv"
GAS_ANCHORS = REPO / "data" / "anchors" / "gas_phase_anchors.csv"
RECHECK_RESULTS = PC / "pair_evidence" / "targeted_recheck" / "recheck_results.csv"
RECHECK_GAPS = PC / "pair_evidence" / "targeted_recheck" / "recheck_pair_gaps.csv"

OUTDIR = PC / "active_learning" / "wp5_v3"
OUT_PAIRS = OUTDIR / "independent_uncertainty_pairs.csv"
OUT_SOURCES = OUTDIR / "independent_uncertainty_sources.csv"
OUT_METRICS = OUTDIR / "ranking_metrics.csv"
OUT_INDEX = OUTDIR / "uncertainty_index.json"

EH_TO_EV = 27.211386245988
KCAL_TO_EV = 0.043364122  # 1 kcal/mol = 4.184 kJ/mol; 1 kJ/mol = 0.01036427 eV
KJ_TO_EV = 0.01036427

#: FROZEN before any classification (v3.0 §11.1 item 3).
DELTA_EV = 0.05
K_VALUES = (2, 3, 4)

#: The six independent source families, in reporting order.
SOURCES = ("method", "numerical", "conformational", "coordination",
           "geometry", "external")

#: Per analysis, per model: which sources enter the interval and which can VETO.
#: ``basis`` is the minimum a pair must have before any certification claim.
ANALYSIS = {
    "A1_rung": {
        "models": ("P1v", "P1a"),
        "interval": {"P1v": ("method", "numerical"),
                     "P1a": ("method", "numerical")},
        "veto": {"P1v": ("method",),
                 "P1a": ("method", "geometry")},
        "basis": ("method", "numerical"),
        "external_legs": ("P1v",),
        "reference_model": "P1a",
    },
    "A2_li": {
        "models": ("S_f", "S_Li"),
        "interval": {"S_f": ("method", "numerical", "conformational"),
                     "S_Li": ("method", "numerical", "conformational",
                              "coordination")},
        "veto": {"S_f": ("method",), "S_Li": ("method",)},
        "basis": ("method", "numerical"),
        "external_legs": (),
        "reference_model": "S_Li",
        "leg_specific": {"coordination": "S_Li"},
    },
}

APPLICABILITY_NOTE = {
    "A1_rung": {
        "conformational": ("not_applicable: the frozen P1v/P1a rung is a "
                           "gas-phase single-conformer quantity; the production "
                           "ensemble layer is a different label definition"),
        "coordination": ("not_applicable: no Li+ in P1v/P1a; coordination "
                         "enters only at C1"),
        "geometry": ("adiabatic leg only: recheck re-optimised the cation at the "
                     "production level, so it can contradict the frozen sign "
                     "even when method+basis agree"),
        "external": ("vertical leg only, and NOT an interval term: an "
                     "experimental anchor error bounds validity, not the "
                     "computed-vs-computed gap"),
    },
    "A2_li": {
        "method": ("S_f only, and only for the 3 molecules the recheck measured "
                   "at two settings (EMC/GBL/SL); no method audit of S_Li "
                   "exists -- that is the main certification gap"),
        "conformational": "production ensemble lowering per molecule",
        "coordination": "available only on the S_Li leg (no Li in S_f)",
        "external": ("not_applicable: the curated anchors are gas-phase IP/EA, "
                     "not the SMD solution-phase ensemble target; using them "
                     "here would be a category error (v3.0 §12)"),
    },
}


# ---------------------------------------------------------------------------
# numeric helpers (pure, so tests can pin them)
# ---------------------------------------------------------------------------
def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def kendall_tau_b(x, y) -> float:
    n = len(x)
    if n < 2:
        return float("nan")
    conc = disc = tie_x = tie_y = 0
    for a, b in itertools.combinations(range(n), 2):
        dx, dy = x[a] - x[b], y[a] - y[b]
        if dx == 0 and dy == 0:
            tie_x += 1
            tie_y += 1
        elif dx == 0:
            tie_x += 1
        elif dy == 0:
            tie_y += 1
        elif (dx > 0) == (dy > 0):
            conc += 1
        else:
            disc += 1
    n0 = n * (n - 1) / 2
    den = math.sqrt((n0 - tie_x) * (n0 - tie_y))
    return (conc - disc) / den if den else float("nan")


def _ranks(values) -> list[float]:
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def spearman_rho(x, y) -> float:
    rx, ry = _ranks(x), _ranks(y)
    n = len(rx)
    if n < 2:
        return float("nan")
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else float("nan")


def topk(scores, k) -> list[int]:
    """k highest scores; ties broken by ascending index (pre-registered)."""
    return sorted(range(len(scores)), key=lambda i: (-scores[i], i))[:k]


def overlap_metrics(true_scores, pred_scores, k):
    st, sm = set(topk(true_scores, k)), set(topk(pred_scores, k))
    inter = len(st & sm)
    union = len(st | sm)
    return inter / k, (inter / union if union else float("nan"))


def set_mean_regret(true_scores, pred_scores, k) -> float:
    st, sm = topk(true_scores, k), topk(pred_scores, k)
    return (sum(true_scores[i] for i in st) / k
            - sum(true_scores[i] for i in sm) / k)


def best_selected_regret(true_scores, pred_scores) -> float:
    best = max(true_scores)
    got = max(true_scores[i] for i in topk(pred_scores, 1))
    return max(best - got, 0.0)


def classify(d: float, half: float, conflicts, basis_ok: bool) -> str:
    """One leg's verdict.  Order matters: a veto outranks any interval."""
    if conflicts:
        return "VETOED_SIGN_CONFLICT"
    if d - half > DELTA_EV:
        return "RESOLVED_POS"
    if d + half < -DELTA_EV:
        return "RESOLVED_NEG"
    return "UNRESOLVED"


def three_state(sa: str, sb: str) -> str:
    """Combine the two legs.  A veto anywhere outranks any resolution."""
    if any("VETOED" in s for s in (sa, sb)):
        return "VETOED"
    if sa.startswith("RESOLVED") and sb.startswith("RESOLVED"):
        return "STABLE" if (sa == "RESOLVED_POS") == (sb == "RESOLVED_POS") \
            else "ROBUST_INVERSION"
    return "UNRESOLVED"


# ---------------------------------------------------------------------------
# independent-source tables
# ---------------------------------------------------------------------------
def load_anfreq() -> dict[tuple[str, str], float]:
    """(molecule, state) -> |AnFreq - NumFreq| Gibbs correction, eV.

    The audit markdown is the only place these 60 paired values live; parsing it
    keeps the provenance chain and the row count is asserted so a truncated file
    fails loudly instead of silently shrinking the numerical source.
    """
    text = ANFREQ_MD.read_text(encoding="utf-8")
    out: dict[tuple[str, str], float] = {}
    for line in text.splitlines():
        if not line.startswith("|"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if not cells:
            continue
        m = re.match(r"^([A-Za-z0-9]+)/([A-Za-z0-9_+]+)$", cells[0])
        if not m:
            continue
        dg = None
        for c in reversed(cells):
            v = _f(c)
            if v is not None:
                dg = v
                break
        if dg is None:
            continue
        out[(m.group(1), m.group(2))] = abs(dg) * KJ_TO_EV
    if len(out) != 60:
        raise SystemExit("anfreq audit parse: expected 60 paired legs, got %d"
                         % len(out))
    return out


def load_method_pairs() -> dict[tuple[str, str], dict]:
    """(i, j) -> per-leg method range over the 4 pre-accepted settings.

    The pair-gap table already holds difference-of-differences per setting, so
    its range is a genuine method half-width for a PAIR -- no reference to the
    two-model disagreement.
    """
    out = {}
    for r in _read(PAIR_GAP):
        out[(r["i"], r["j"])] = {
            "vertical": _f(r["vertical_range_ev"]),
            "adiabatic": _f(r["adiabatic_range_ev"]),
            "vertical_consistent": r["vertical_sign_consistent"] == "true",
            "adiabatic_consistent": r["adiabatic_sign_consistent"] == "true",
        }
    return out


def load_recheck_method() -> tuple[dict[str, float], dict[tuple[str, str], bool]]:
    """Method axis on the PRODUCTION label, plus geometry-source sign tests.

    Returns
    -------
    sf_method : molecule -> half-width of S_f over the two recheck settings
                (S3/S4), eV.  Only the molecules the recheck actually covers.
    geometry : (i, j) -> does the production-geometry replication agree with
               the frozen sign?  ``False`` is a VETO.
    """
    e: dict[tuple[str, str, str], float] = {}
    for r in _read(RECHECK_RESULTS):
        if r.get("status") != "computed":
            continue
        v = _f(r["energy_ev"])
        if v is not None:
            e[(r["name"], r["state"], r["setting_id"])] = v
    sf: dict[str, list[float]] = {}
    for (name, state, setting), val in e.items():
        if state not in ("M", "M_plus"):
            continue
        other = e.get((name, "M" if state == "M_plus" else "M_plus", setting))
        if other is None:
            continue
        sf.setdefault(name, []).append(val - other)
    sf_method = {n: (max(v) - min(v)) for n, v in sf.items() if len(v) > 1}
    geometry = {}
    for r in _read(RECHECK_GAPS):
        if r.get("status") != "computed":
            continue
        ok = r.get("matches_frozen_r1b_sign") == "true"
        key = (r["i"], r["j"])
        geometry[key] = geometry.get(key, True) and ok
        geometry[(r["j"], r["i"])] = geometry[key]
    return sf_method, geometry


def load_ensembles() -> dict[str, dict[str, dict]]:
    out: dict[str, dict[str, dict]] = {}
    for r in _read(ENSEMBLE_LABELS):
        out.setdefault(r["name"], {})[r["state"]] = {
            "g_min_kcal": _f(r["g_min_kcal"]),
            "g_ens_kcal": _f(r["g_ensemble_kcal"]),
            "g_ens_eh": _f(r["g_ensemble_eh"]),
            "lowering_kcal": _f(r["lowering_kcal"]),
            "rtlnN_kcal": _f(r["lowering_bound_rt_ln_n_kcal"]),
            "n_members": int(_f(r["n_members"]) or 0),
            "acceptance_status": r["acceptance_status"],
            "sampling_status": r["sampling_status"],
            "numerical_status": r["numerical_status"],
        }
    return out


def load_external_ip() -> dict[str, dict]:
    """molecule -> curated gas-phase IP envelope, grouped by source_type."""
    groups: dict[str, dict[str, list[tuple[float, float]]]] = {}
    for r in _read(GAS_ANCHORS):
        if r["property"] != "IP":
            continue
        val, unc = _f(r["value_eV"]), _f(r["uncertainty_eV"])
        if val is None:
            continue
        groups.setdefault(r["species"], {}).setdefault(
            r["source_type"], []).append((val, unc if unc is not None else 0.0))
    out = {}
    for species, by_group in groups.items():
        vals = [v for entries in by_group.values() for v, _ in entries]
        uncs = [u for entries in by_group.values() for _, u in entries]
        half = max(uncs) if uncs else 0.0
        if len(vals) > 1:
            half = max(half, (max(vals) - min(vals)) / 2.0)
        out[species] = {"half_width_ev": half,
                        "n_source_groups": len(by_group),
                        "groups": sorted(by_group),
                        "values_ev": sorted(vals)}
    return out


# ---------------------------------------------------------------------------
# cohort scores
# ---------------------------------------------------------------------------
def load_rung():
    doc = json.loads(RUNG_JSON.read_text(encoding="utf-8"))
    names = list(doc["members"])
    scores = {m["name"]: {"P1v": m["ip_p1v_ev"], "P1a": m["ip_p1a_ev"]}
              for m in doc["per_molecule"]}
    if sorted(scores) != sorted(names):
        raise SystemExit("rung json: members and per_molecule disagree")
    return names, scores


def load_production_scores() -> dict[str, dict]:
    ens = load_ensembles()
    out = {}
    for name, states in ens.items():
        if not {"M", "M_plus", "LiM_plus", "LiM_2plus"} <= set(states):
            continue
        g = {s: states[s]["g_ens_eh"] for s in states}
        out[name] = {
            "S_f": (g["M_plus"] - g["M"]) * EH_TO_EV,
            "S_Li": (g["LiM_2plus"] - g["LiM_plus"]) * EH_TO_EV,
        }
    return out


def check_production_against_pool(scores) -> None:
    """Ledger cross-check: recomputed labels must equal the frozen target pool."""
    for r in _read(TARGET_POOL):
        name = r["name"]
        if name not in scores:
            continue
        for col, key in (("label_S_f_ev", "S_f"), ("label_S_Li_ev", "S_Li")):
            v = _f(r.get(col))
            if v is None:
                continue
            got = scores[name][key]
            if abs(got - v) > 1e-6:
                raise SystemExit("label drift for %s %s: %.9f vs %.9f"
                                 % (name, col, got, v))


def check_rung_against_pair_evidence(rung_scores) -> None:
    """The frozen d_lower/d_upper must BE the P1v/P1a IP gaps."""
    for r in _read(PAIR_EVIDENCE):
        i, j = r["i"], r["j"]
        if i not in rung_scores or j not in rung_scores:
            raise SystemExit("pair_evidence cohort mismatch at %s|%s" % (i, j))
        dv = rung_scores[i]["P1v"] - rung_scores[j]["P1v"]
        da = rung_scores[i]["P1a"] - rung_scores[j]["P1a"]
        if abs(dv - float(r["d_lower_ev"])) > 1e-6:
            raise SystemExit("vertical gap drift for %s|%s" % (i, j))
        if abs(da - float(r["d_upper_ev"])) > 1e-6:
            raise SystemExit("adiabatic gap drift for %s|%s" % (i, j))


# ---------------------------------------------------------------------------
# per-molecule source resolution
# ---------------------------------------------------------------------------
def _numerical(ens, anfreq, mol: str, legs) -> float | None:
    """Frequency/Hessian axis.

    ``legs is None`` = electronic single point: the axis cannot enter, and the
    SCF audit found every audited row converged, so the measured value is 0 eV
    (a measured zero on a named axis, not a missing value).
    """
    if legs is None:
        return 0.0
    if mol not in ens or not all(s in ens[mol] for s in legs):
        return None
    vals = [anfreq.get((mol, s)) for s in legs]
    if any(v is None for v in vals):
        return None
    return sum(vals)


def _conformational(ens, mol: str, legs) -> float | None:
    if legs is None or mol not in ens or not all(s in ens[mol] for s in legs):
        return None
    downs = [ens[mol][s]["lowering_kcal"] for s in legs]
    if any(v is None for v in downs):
        return None
    return sum(abs(v) for v in downs) * KCAL_TO_EV


def _coordination(ens, mol: str) -> float | None:
    """|ensemble Li shift - lowest-motif Li shift| for one molecule, eV."""
    st = ens.get(mol)
    if not st or not all(s in st for s in ("LiM_plus", "LiM_2plus")):
        return None
    a = st["LiM_2plus"]["g_ens_kcal"] - st["LiM_plus"]["g_ens_kcal"]
    b = st["LiM_2plus"]["g_min_kcal"] - st["LiM_plus"]["g_min_kcal"]
    if a is None or b is None:
        return None
    return abs(a - b) * KCAL_TO_EV


def leg_definition(analysis: str) -> dict:
    """Which state legs each model's label is built from."""
    if analysis == "A1_rung":
        # vertical leg is an electronic single point; adiabatic leg is a
        # relaxed-cation difference
        return {"P1v": None, "P1a": ("M", "M_plus")}
    return {"S_f": ("M", "M_plus"), "S_Li": ("LiM_plus", "LiM_2plus")}


def molecule_sources(analysis, model, mol, ens, anfreq, external, legs,
                     sf_method) -> dict[str, float | None]:
    """All per-molecule source half-widths for one label; None = not available."""
    src = {s: None for s in SOURCES}
    src["numerical"] = _numerical(ens, anfreq, mol, legs)
    if analysis == "A2_li":
        src["conformational"] = _conformational(ens, mol, legs)
        if model == "S_Li":
            src["coordination"] = _coordination(ens, mol)
    if model in ("S_f",):
        src["method"] = sf_method.get(mol)
    src["external"] = external.get(mol, {}).get("half_width_ev")
    return src


# ---------------------------------------------------------------------------
# analysis driver
# ---------------------------------------------------------------------------
def analyse(analysis: str, names, scores_a, scores_b, method_pairs, geometry,
            anfreq, external, ens, sf_method):
    cfg = ANALYSIS[analysis]
    ma, mb = cfg["models"]
    legs = leg_definition(analysis)
    per_mol = {}
    for mol in names:
        per_mol[mol] = {
            ma: molecule_sources(analysis, ma, mol, ens, anfreq, external,
                                 legs[ma], sf_method),
            mb: molecule_sources(analysis, mb, mol, ens, anfreq, external,
                                 legs[mb], sf_method),
        }

    def method_half(model, i, j):
        """(half_width, conflict) for the method axis of one pair, or (None, ...)."""
        if analysis == "A1_rung":
            mp = method_pairs.get((i, j)) or method_pairs.get((j, i))
            if mp is None:
                return None, False
            key = "vertical" if model == "P1v" else "adiabatic"
            cons = "vertical_consistent" if key == "vertical" else "adiabatic_consistent"
            half = mp[key]
            if half is None:
                return None, False
            return half, (not mp[cons])
        # A2_li: only S_f has a method measurement (per molecule)
        if model != "S_f":
            return None, False
        a = per_mol[i][model]["method"]
        b = per_mol[j][model]["method"]
        if a is None or b is None:
            return None, False
        return a + b, False

    pair_rows, source_rows = [], []
    for i, j in itertools.combinations(names, 2):
        row = {"analysis": analysis, "i": i, "j": j,
               "n_pairs_cohort": len(names) * (len(names) - 1) // 2}
        state = {}
        for model, scores in ((ma, scores_a), (mb, scores_b)):
            d = scores[i] - scores[j]
            half = 0.0
            present, missing, conflicts = [], [], []
            for src in cfg["interval"][model]:
                if src == "method":
                    h, conflict = method_half(model, i, j)
                    if h is None:
                        missing.append("method")
                        continue
                    half += h
                    present.append(f"method({h:.4f})")
                    if conflict:
                        conflicts.append("method_sign_inconsistent")
                    source_rows.append({
                        "analysis": analysis, "i": i, "j": j, "model": model,
                        "source": "method", "half_width_pair_ev": "%.6f" % h,
                        "half_width_i_ev": "", "half_width_j_ev": "",
                        "sign_conflict": str(conflict),
                    })
                    continue
                va = per_mol[i][model][src]
                vb = per_mol[j][model][src]
                if va is None or vb is None:
                    missing.append(src)
                    continue
                h = va + vb
                half += h
                present.append(f"{src}({h:.4f})")
                source_rows.append({
                    "analysis": analysis, "i": i, "j": j, "model": model,
                    "source": src, "half_width_pair_ev": "%.6f" % h,
                    "half_width_i_ev": "%.6f" % va,
                    "half_width_j_ev": "%.6f" % vb, "sign_conflict": "False",
                })
            for src in cfg["veto"][model]:
                if src == "geometry":
                    g = geometry.get((i, j))
                    if g is None:
                        missing.append("geometry")
                    elif not g:
                        conflicts.append("production_geometry_replication_mismatch")
                        present.append("geometry(mismatch)")
                    else:
                        present.append("geometry(agree)")
            # the external axis is disclosed on its leg but never enters `half`
            if model in cfg["external_legs"]:
                ea = per_mol[i][model]["external"]
                eb = per_mol[j][model]["external"]
                if ea is None or eb is None:
                    missing.append("external")
                else:
                    present.append("external(%.4f)" % (ea + eb))
            basis_ok = all(any(p.startswith(s) for p in present)
                           for s in cfg["basis"])
            st = classify(d, half, conflicts, basis_ok)
            state[model] = st
            row["D_%s" % model] = d
            row["h_%s" % model] = half
            row["state_%s" % model] = st
            row["present_%s" % model] = ";".join(present)
            row["missing_%s" % model] = ";".join(missing)
            row["basis_ok_%s" % model] = basis_ok
            row["conflicts_%s" % model] = ";".join(conflicts)
            # external variant: add the curated anchor envelope to the leg it
            # applies to (vertical only), to show what requiring it would do
            if model in cfg["external_legs"]:
                ea = per_mol[i][model]["external"]
                eb = per_mol[j][model]["external"]
                if ea is not None and eb is not None:
                    row["state_%s_with_external" % model] = classify(
                        d, half + ea + eb, conflicts, basis_ok)
                    row["h_%s_external" % model] = ea + eb
                else:
                    row["state_%s_with_external" % model] = "MISSING_EXTERNAL"
                    row["h_%s_external" % model] = ""
            else:
                row["state_%s_with_external" % model] = st
                row["h_%s_external" % model] = ""
        prov = three_state(state[ma], state[mb])
        basis_both = all(row["basis_ok_%s" % m] for m in (ma, mb))
        row["three_state_provisional"] = prov
        row["basis_both"] = basis_both
        row["three_state_certified"] = prov if (basis_both and prov != "VETOED") \
            else ("NOT_CERTIFIABLE" if prov != "VETOED" else "VETOED")
        if "with_external" in row:
            we_a = row["state_%s_with_external" % ma]
            we_b = row["state_%s_with_external" % mb]
            row["three_state_with_external"] = three_state(we_a, we_b)
        else:
            row["three_state_with_external"] = prov
        row["delta_ev"] = DELTA_EV
        pair_rows.append(row)
    return pair_rows, source_rows


def _count(pairs, key, value) -> int:
    return sum(1 for p in pairs if p.get(key) == value)


def summarise(analysis, names, pairs, scores_a, scores_b) -> list[dict]:
    cfg = ANALYSIS[analysis]
    ma, mb = cfg["models"]
    rows = []

    def add(scope, metric, value, denominator, note):
        rows.append({"analysis": analysis, "scope": scope, "metric": metric,
                     "value": value, "denominator": denominator, "note": note})

    n_all = len(pairs)
    # ---- provisional scope: every pair, available sources only --------------
    inv = _count(pairs, "three_state_provisional", "ROBUST_INVERSION")
    stab = _count(pairs, "three_state_provisional", "STABLE")
    unres = _count(pairs, "three_state_provisional", "UNRESOLVED")
    vetoed = _count(pairs, "three_state_provisional", "VETOED")
    both = inv + stab
    add("provisional_all_pairs", "n_pairs_all", n_all, "cohort", "66 for n=12")
    add("provisional_all_pairs", "n_resolved_both", both, "n_pairs_all",
        "both models resolved on measured sources (no veto)")
    add("provisional_all_pairs", "n_stable", stab, "n_pairs_all", "same sign")
    add("provisional_all_pairs", "n_robust_inversion", inv, "n_resolved_both",
        "opposite signs; primary denominator = both-resolved pairs")
    add("provisional_all_pairs", "n_vetoed_sign_conflict", vetoed, "n_pairs_all",
        "an available source contradicts the sign; not a well-defined order")
    add("provisional_all_pairs", "n_unresolved", unres, "n_pairs_all",
        "interval straddles the resolution floor")
    add("provisional_all_pairs", "f_unresolved_pair_fraction",
        unres / n_all if n_all else None, "n_pairs_all",
        "unresolved / all pairs; unresolved pairs are NEVER ties")
    add("provisional_all_pairs", "f_robust_inversion_all_pairs",
        inv / n_all if n_all else None, "n_pairs_all",
        "secondary denominator, always reported next to the primary one")
    add("provisional_all_pairs", "f_robust_inversion_resolved_both",
        inv / both if both else None, "n_resolved_both",
        "primary ratio; NA when the denominator is zero")
    n_we = _count(pairs, "three_state_with_external", "ROBUST_INVERSION")
    add("provisional_all_pairs", "n_robust_inversion_with_external_axis", n_we,
        "n_pairs_all",
        "variant: curated experimental anchor envelope also subtracted "
        "(external as an interval term, which the method statement rejects)")
    add("provisional_all_pairs", "n_provisional_resolved_without_basis",
        sum(1 for p in pairs
            if p["three_state_provisional"] in ("STABLE", "ROBUST_INVERSION")
            and not p["basis_both"]), "n_resolved_both",
        "resolved only because a source is MISSING -- reported, never certified")

    # ---- certified scope: basis (method + numerical) on BOTH models --------
    cb = [p for p in pairs if p["basis_both"]]
    add("certified_only", "n_pairs_with_basis", len(cb), "n_pairs_all",
        "pairs where method+numerical are measured on BOTH models")
    add("certified_only", "n_pairs_excluded_for_missing_basis",
        n_all - len(cb), "n_pairs_all",
        "excluded from the certified scope, never counted as stable")
    c_inv = _count(cb, "three_state_certified", "ROBUST_INVERSION")
    c_stab = _count(cb, "three_state_certified", "STABLE")
    c_veto = _count(cb, "three_state_certified", "VETOED")
    c_ok = c_inv + c_stab
    add("certified_only", "n_certified_resolved", c_ok, "n_pairs_with_basis",
        "certified resolved pairs")
    add("certified_only", "n_certified_robust_inversion", c_inv,
        "n_certified_resolved",
        "THE ONLY COUNT that may be called a certified robust inversion")
    add("certified_only", "n_certified_vetoed", c_veto, "n_pairs_with_basis",
        "basis complete but an available source vetoes the sign")
    add("certified_only", "f_robust_inversion_certified",
        c_inv / c_ok if c_ok else None, "n_certified_resolved",
        "NA when no pair is both certified and resolved")

    # ---- point ordering (independent of any interval) ----------------------
    va = [scores_a[m] for m in names]
    vb = [scores_b[m] for m in names]
    add("point_ordering", "kendall_tau_b", kendall_tau_b(va, vb), "n_molecules",
        "standard tau-b on the two point-score vectors; real ties only")
    add("point_ordering", "spearman_rho", spearman_rho(va, vb), "n_molecules",
        "rank correlation of the two point-score vectors")
    add("point_ordering", "gamma_resolved_pairs_provisional",
        ((stab - inv) / (stab + inv)) if (stab + inv) else None,
        "n_resolved_both",
        "resolved-only concordance; unresolved pairs excluded, never tied")
    for k in K_VALUES:
        o, jac = overlap_metrics(va, vb, k)
        add("point_ordering", "top_k_overlap_O_%d" % k, o, "k=%d" % k,
            "|S_T(k) cap S_M(k)| / k between the two model rankings")
        add("point_ordering", "jaccard_J_%d" % k, jac, "k=%d" % k,
            "|intersection| / |union| at k=%d" % k)
        # regret is direction-dependent: report both readings explicitly
        add("point_ordering", "selection_regret_R_%d_mean_ev_target_%s"
            % (k, cfg["reference_model"]),
            set_mean_regret(vb, va, k), "k=%d" % k,
            "set-mean loss when %s is treated as the target"
            % cfg["reference_model"])
        add("point_ordering", "selection_regret_R_%d_mean_ev_target_%s"
            % (k, ma), set_mean_regret(va, vb, k), "k=%d" % k,
            "set-mean loss when %s is treated as the target" % ma)
        add("point_ordering", "best_selected_regret_ev_k%d" % k,
            best_selected_regret(vb, va), "k=%d" % k,
            "SECONDARY max(y_all)-max(y_selected); never shares the R_k name")
        top = set(topk(vb, k))
        top_names = {names[i] for i in top}
        boundary = [p for p in pairs
                    if (p["i"] in top_names) != (p["j"] in top_names)]
        add("point_ordering", "top_k_boundary_pairs_%d" % k, len(boundary),
            "k=%d" % k, "pairs crossing the reference top-%d boundary" % k)
        add("point_ordering", "top_k_boundary_unresolved_%d" % k,
            sum(1 for p in boundary
                if p["three_state_provisional"] in ("UNRESOLVED", "VETOED")),
            "k=%d" % k,
            "boundary pairs the evidence cannot order (selection evidence "
            "insufficient when > 0)")
    return rows


def coverage_counts(analysis, pairs) -> dict:
    """How many pairs carry each source (leg-appropriate denominators)."""
    cfg = ANALYSIS[analysis]
    ma, mb = cfg["models"]

    def present(model, src, p):
        return any(x.startswith(src) for x in
                   (p["present_%s" % model] or "").split(";"))

    out = {}
    leg_specific = cfg.get("leg_specific", {})
    for src in SOURCES:
        if src in leg_specific:
            out[src] = sum(1 for p in pairs if present(leg_specific[src], src, p))
        elif src == "external":
            out[src] = sum(1 for p in pairs if present(ma, src, p))
        elif src in cfg["veto"].get(mb, ()):
            out[src] = sum(1 for p in pairs if present(mb, src, p))
        else:
            out[src] = sum(1 for p in pairs
                           if present(ma, src, p) and present(mb, src, p))
    return out


def build():
    anfreq = load_anfreq()
    method_pairs = load_method_pairs()
    external = load_external_ip()
    ens = load_ensembles()
    sf_method, geometry = load_recheck_method()

    rung_names, rung = load_rung()
    check_rung_against_pair_evidence(rung)
    rung_pairs, rung_sources = analyse(
        "A1_rung", rung_names,
        {m: rung[m]["P1v"] for m in rung_names},
        {m: rung[m]["P1a"] for m in rung_names},
        method_pairs, geometry, anfreq, external, ens, sf_method)

    prod = load_production_scores()
    check_production_against_pool(prod)
    prod_names = sorted(prod)
    li_pairs, li_sources = analyse(
        "A2_li", prod_names,
        {m: prod[m]["S_f"] for m in prod_names},
        {m: prod[m]["S_Li"] for m in prod_names},
        method_pairs, geometry, anfreq, external, ens, sf_method)

    metrics = summarise("A1_rung", rung_names, rung_pairs,
                        {m: rung[m]["P1v"] for m in rung_names},
                        {m: rung[m]["P1a"] for m in rung_names})
    metrics += summarise("A2_li", prod_names, li_pairs,
                         {m: prod[m]["S_f"] for m in prod_names},
                         {m: prod[m]["S_Li"] for m in prod_names})
    return {
        "pairs": rung_pairs + li_pairs,
        "sources": rung_sources + li_sources,
        "metrics": metrics,
        "cohorts": {"A1_rung": rung_names, "A2_li": prod_names},
        "coverage": {"A1_rung": coverage_counts("A1_rung", rung_pairs),
                     "A2_li": coverage_counts("A2_li", li_pairs)},
    }


def _fields(rows) -> list[str]:
    out = []
    for r in rows:
        for k in r:
            if k not in out:
                out.append(k)
    return out


def _csv_text(rows) -> str:
    if not rows:
        return ""
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=_fields(rows), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def write_outputs(data) -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    OUT_PAIRS.write_text(_csv_text(data["pairs"]), encoding="utf-8", newline="\n")
    OUT_SOURCES.write_text(_csv_text(data["sources"]), encoding="utf-8", newline="\n")
    OUT_METRICS.write_text(_csv_text(data["metrics"]), encoding="utf-8", newline="\n")
    index = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "inputs": {str(p.relative_to(REPO)): _sha256(p) for p in (
            PAIR_EVIDENCE, RUNG_JSON, PAIR_GAP, ANFREQ_MD, ENSEMBLE_LABELS,
            TARGET_POOL, GAS_ANCHORS, RECHECK_RESULTS, RECHECK_GAPS)},
        "frozen_decisions": {
            "delta_ev": DELTA_EV,
            "delta_rule": ("practical resolution floor from the largest observed "
                           "paired Hessian discrepancy (4.11 kJ/mol = 0.0426 eV), "
                           "rounded up; declared before any classification"),
            "interval": "I = [D - sum(h_sources), D + sum(h_sources)]",
            "combination": ("ADDITIVE envelope; no quadrature and no probability "
                            "interpretation (v3.0 §11.1)"),
            "leg_state": ("VETOED_SIGN_CONFLICT > RESOLVED_POS/NEG (|D| - h > "
                          "DELTA) > UNRESOLVED"),
            "three_state": ("STABLE = both resolved same sign; ROBUST_INVERSION "
                            "= both resolved opposite signs; VETOED if any "
                            "available source contradicts the sign"),
            "certification": ("a third_state is CERTIFIED only when the BASIS "
                              "(method + numerical) is present on BOTH models; "
                              "a pair that merely lacks a source is NOT_CERTIFIABLE, "
                              "never STABLE"),
        },
        "independence_statement": (
            "No source reads the difference between the two models being "
            "compared. method = spread over pre-accepted settings; numerical = "
            "paired AnFreq/NumFreq discrepancy; conformational = registered "
            "ensemble lowering; coordination = lowest-motif vs ensemble Li "
            "shift; geometry = production-geometry replication sign test; "
            "external = curated experimental IP by source group (validity axis, "
            "not an interval term).  The frozen table's single sigma (population "
            "std of d = IP_a - IP_v, applied to both models) is NOT used here."),
        "cohorts": data["cohorts"],
        "source_coverage_pairs": data["coverage"],
        "applicability": APPLICABILITY_NOTE,
        "rows": {"pairs": len(data["pairs"]), "sources": len(data["sources"]),
                 "metrics": len(data["metrics"])},
    }
    OUT_INDEX.write_text(json.dumps(index, ensure_ascii=False, indent=2) + "\n",
                         encoding="utf-8", newline="\n")


def check() -> int:
    data = build()
    bad = []
    for path, rows in ((OUT_PAIRS, data["pairs"]),
                       (OUT_SOURCES, data["sources"]),
                       (OUT_METRICS, data["metrics"])):
        want = _csv_text(rows)
        disk = path.read_text(encoding="utf-8") if path.is_file() else ""
        if disk != want:
            bad.append(path.name)
    if bad:
        print("CHECK FAILED -- drifted: %s" % ", ".join(bad))
        return 1
    print("CHECK OK -- independent-uncertainty tables match recomputation")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="READ-ONLY: recompute in memory and byte-compare")
    args = ap.parse_args(argv)
    if args.check:
        return check()
    data = build()
    write_outputs(data)
    inv = sum(1 for p in data["pairs"]
              if p["three_state_provisional"] == "ROBUST_INVERSION")
    cert = sum(1 for p in data["pairs"]
               if p["three_state_certified"] == "ROBUST_INVERSION")
    veto = sum(1 for p in data["pairs"]
               if p["three_state_provisional"] == "VETOED")
    print("wrote wp5_v3: pairs=%d provisional_inversion=%d certified_inversion=%d vetoed=%d"
          % (len(data["pairs"]), inv, cert, veto))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
