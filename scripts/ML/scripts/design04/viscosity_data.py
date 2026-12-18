#!/usr/bin/env python
"""DESIGN-04 WP04D: recover matched dielectric-viscosity data and provenance tiers.

Strict, quality-first tier definitions (dynamic viscosity only, Pa*s):
  Tier A: same DOI, pair, T and x; viscosity measured at the dielectric x.
  Tier B: same DOI, pair, T; viscosity measured at other x and PCHIP-interpolated
          within the measured x range to the dielectric x.
  Tier C: same pair and T but a different DOI supplies the viscosity curve;
          interpolated within that source curve.
  Tier D: pair-level match only (viscosity exists for the pair at another T).

Kinematic viscosity (m2/s) in outputs/design02/binary_viscosity_candidates.csv is
excluded from all dynamic-viscosity matches: no same-temperature mixture density is
available for a provenance-controlled conversion.  Counts of excluded kinematic
rows are written to the report/summary by viscosity_models.py.

Outputs (owned by WP04D):
  outputs/design04/viscosity/matched_systems.csv
  outputs/design04/viscosity/joint_property_dataset.csv
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design04/viscosity"
TEST = ROOT / "outputs/design04/common/test_mixture.csv"
BINV = ROOT / "outputs/design02/binary_viscosity_candidates.csv"

X_TOL = 1e-6          # strict "same x" tolerance
DYNAMIC_PROP = "Viscosity, Pa*s"


def _canonical_viscosity(b: pd.DataFrame) -> pd.DataFrame:
    """Canonical orientation (ik_a < ik_b) for binary viscosity rows."""
    ik1 = b["ik1"].astype(str)
    ik2 = b["ik2"].astype(str)
    swap = ik1.to_numpy() > ik2.to_numpy()
    out = b.copy()
    out["ik_a"] = np.where(swap, ik2, ik1)
    out["ik_b"] = np.where(swap, ik1, ik2)
    out["pair_key"] = out["ik_a"] + "|" + out["ik_b"]
    x = b["x1"].astype(float).to_numpy()
    out["x_a"] = np.where(swap, 1.0 - x, x)
    out["T"] = b["T_K"].astype(float)
    return out


def load_dynamic_viscosity():
    """Return cleaned dynamic-viscosity rows and audit counts."""
    raw = pd.read_csv(BINV)
    audit = {
        "input_rows": int(len(raw)),
        "input_pairs": int(raw[["ik1", "ik2"]].drop_duplicates().shape[0]),
        "input_dois": int(raw["doi"].nunique()),
        "prop_name_counts": {str(k): int(v) for k, v in raw["prop_name"].value_counts().items()},
    }
    raw = _canonical_viscosity(raw)
    kin = raw[raw["prop_name"].astype(str).str.contains("Kinematic", case=False, na=False)].copy()
    audit["kinematic_rows"] = int(len(kin))
    audit["kinematic_pairs"] = int(kin["pair_key"].nunique())
    audit["kinematic_dois"] = int(kin["doi"].nunique())

    dyn = raw[raw["prop_name"] == DYNAMIC_PROP].copy()
    audit["dynamic_rows_raw"] = int(len(dyn))
    before = len(dyn)
    dyn = dyn.groupby(["doi", "pair_key", "T", "x_a"], as_index=False).agg(
        viscosity_Pa_s=("viscosity_Pa_s", "median"),
        n_rows=("viscosity_Pa_s", "size"),
        ik_a=("ik_a", "first"),
        ik_b=("ik_b", "first"),
        prop_name=("prop_name", "first"),
    )
    audit["dynamic_rows_after_x_dedup"] = int(len(dyn))
    audit["duplicate_x_rows_merged"] = int(before - len(dyn))
    audit["dynamic_pairs"] = int(dyn["pair_key"].nunique())
    audit["dynamic_dois"] = int(dyn["doi"].nunique())
    audit["dynamic_T_min"] = float(dyn["T"].min())
    audit["dynamic_T_max"] = float(dyn["T"].max())
    return dyn, audit, kin


def _curve(g: pd.DataFrame) -> pd.DataFrame:
    return g.sort_values("x_a").reset_index(drop=True)


def _interp(curve: pd.DataFrame, x: float):
    """Exact or PCHIP-in-ln(eta) interpolation inside the measured x range."""
    xs = curve["x_a"].to_numpy(float)
    lv = np.log(curve["viscosity_Pa_s"].to_numpy(float))
    d = np.abs(xs - x)
    i = int(np.argmin(d))
    dx = float(d[i])
    if dx <= X_TOL:
        return float(np.exp(lv[i])), "measured", dx
    if xs.min() - 1e-12 <= x <= xs.max() + 1e-12:
        return float(np.exp(PchipInterpolator(xs, lv)(x))), "interpolated", dx
    return np.nan, "out_of_range", dx


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(TEST).copy()
    # test_mixture.csv is already canonical (ik_a < ik_b, x_a, pair_key).
    t["T"] = t["T"].astype(float)
    t["x_a"] = t["x_a"].astype(float)
    t["pair_key"] = t["pair_key"].astype(str)
    if not np.all(t["ik_a"] < t["ik_b"]):
        raise AssertionError("canonical test_mixture.csv orientation violated")

    dyn, audit, kin = load_dynamic_viscosity()
    curves = {k: _curve(g) for k, g in dyn.groupby(["doi", "pair_key", "T"])}
    sources_by_pair_T: dict[tuple[str, float], list[str]] = {}
    for (doi, pk, T) in curves:
        sources_by_pair_T.setdefault((pk, T), []).append(doi)
    pair_counts = dyn.groupby(["pair_key", "T"]).size().to_dict()
    dynamic_pairs = set(dyn["pair_key"])

    # Lookup maps for pure endpoints / ranges.
    endpoint = {}
    ranges = {}
    npoints = {}
    for k, c in curves.items():
        xs = c["x_a"].to_numpy(float)
        ranges[k] = (float(xs.min()), float(xs.max()))
        npoints[k] = int(len(c))
        ea = c.loc[np.isclose(xs, 1.0, atol=X_TOL), "viscosity_Pa_s"]
        eb = c.loc[np.isclose(xs, 0.0, atol=X_TOL), "viscosity_Pa_s"]
        endpoint[k] = (float(ea.median()) if len(ea) else np.nan,
                       float(eb.median()) if len(eb) else np.nan)

    rows = []
    for r in t.itertuples(index=False):
        key = (r.doi, r.pair_key, r.T)
        tier = None
        eta = np.nan
        src_doi = ""
        interp_method = ""
        dx = np.nan
        eta_a = eta_b = np.nan
        src_n = 0
        xlo = xhi = np.nan
        src_prop = ""
        if key in curves:
            c = curves[key]
            eta, interp_method, dx = _interp(c, r.x_a)
            if interp_method == "measured":
                tier = "A"
            elif interp_method == "interpolated":
                tier = "B"
            # out_of_range with same DOI -> not matched
            if tier is not None:
                src_doi = r.doi
                eta_a, eta_b = endpoint[key]
                src_n = npoints[key]
                xlo, xhi = ranges[key]
                src_prop = DYNAMIC_PROP
        elif (r.pair_key, r.T) in sources_by_pair_T:
            # Tier C: different source DOI, same pair/T, interpolate in source curve.
            best = None
            for sdoi in sorted(sources_by_pair_T[(r.pair_key, r.T)]):
                if sdoi == r.doi:
                    continue
                c = curves[(sdoi, r.pair_key, r.T)]
                xs = c["x_a"].to_numpy(float)
                if not (xs.min() - 1e-12 <= r.x_a <= xs.max() + 1e-12):
                    continue
                dist = float(np.min(np.abs(xs - r.x_a)))
                if best is None or dist < best[0] - 1e-15:
                    best = (dist, sdoi, c)
            if best is not None:
                dist, sdoi, c = best
                e, method, d = _interp(c, r.x_a)
                if method in ("measured", "interpolated"):
                    tier = "C"
                    eta = e
                    src_doi = sdoi
                    # a different source DOI that happens to measure the same x is
                    # still Tier C (cross-DOI), flagged separately from interpolation
                    interp_method = "measured_other_DOI" if method == "measured" else method
                    dx = d
                    eta_a, eta_b = endpoint[(sdoi, r.pair_key, r.T)]
                    src_n = npoints[(sdoi, r.pair_key, r.T)]
                    xlo, xhi = ranges[(sdoi, r.pair_key, r.T)]
                    src_prop = DYNAMIC_PROP
        else:
            if r.pair_key in dynamic_pairs:
                # Tier D: pair matched at some T but no viscosity at this T.
                tier = "D"

        if tier is None:
            continue
        rows.append({
            "tier": tier,
            "system_key": f"{r.doi}|{r.pair_key}|{r.T}",
            "doi": r.doi,
            "pair_key": r.pair_key,
            "T": float(r.T),
            "x_a": float(r.x_a),
            "epsilon_meas": float(r.epsilon_meas),
            "phi_a": float(r.phi_a),
            "eps_a": float(r.eps_a),
            "eps_b": float(r.eps_b),
            "stratum": r.stratum,
            "viscosity_Pa_s": float(eta) if np.isfinite(eta) else np.nan,
            "viscosity_source_doi": src_doi if src_doi else None,
            "viscosity_interpolation": interp_method if interp_method else ("none_tier_D" if tier == "D" else None),
            "viscosity_nearest_measured_dx": dx,
            "viscosity_source_n_points": int(src_n) if tier != "D" else np.nan,
            "viscosity_source_x_min": xlo,
            "viscosity_source_x_max": xhi,
            "viscosity_source_prop_name": src_prop if src_prop else None,
            "eta_a_pure_Pa_s": eta_a,
            "eta_b_pure_Pa_s": eta_b,
        })
    jd = pd.DataFrame(rows)

    # Derived excess quantities with an explicitly declared reference.
    # Dielectric reference: Lichtenecker with measured (frozen test-set) phi_a.
    jd["eps_lichtenecker_ref"] = np.exp(
        jd["phi_a"] * np.log(jd["eps_a"]) + (1.0 - jd["phi_a"]) * np.log(jd["eps_b"])
    )
    jd["dielectric_excess"] = jd["epsilon_meas"] - jd["eps_lichtenecker_ref"]
    # Viscosity log-linear baseline from pure endpoints of the viscosity source.
    jd["viscosity_loglin_baseline"] = (
        jd["x_a"] * np.log(jd["eta_a_pure_Pa_s"])
        + (1.0 - jd["x_a"]) * np.log(jd["eta_b_pure_Pa_s"])
    )
    jd["viscosity_excess"] = np.log(jd["viscosity_Pa_s"]) - jd["viscosity_loglin_baseline"]
    jd["pure_endpoints_available"] = jd["eta_a_pure_Pa_s"].notna() & jd["eta_b_pure_Pa_s"].notna()
    # keep only matched points; unmatched test points are intentionally absent
    jd = jd.sort_values(["tier", "doi", "pair_key", "T", "x_a"]).reset_index(drop=True)
    jd.to_csv(OUT / "joint_property_dataset.csv", index=False)

    # Per-system summary as one row, plus explicit tier-level summary rows.
    rec = []
    all_systems = t.assign(system_key=t["doi"] + "|" + t["pair_key"] + "|" + t["T"].astype(str))
    sys_meta = all_systems.groupby("system_key").agg(
        doi=("doi", "first"), pair_key=("pair_key", "first"), T=("T", "first"),
        stratum=("stratum", "first"), n_points_total=("x_a", "size"),
    ).reset_index()
    tier_counts = {tier: {k: 0 for k in ("n_points", "n_systems")} for tier in ("A", "B", "C", "D")}
    for tier in ("A", "B", "C", "D"):
        sub = jd[jd["tier"] == tier]
        tier_counts[tier]["n_points"] = int(len(sub))
        tier_counts[tier]["n_systems"] = int(sub["system_key"].nunique()) if len(sub) else 0

    # one row per matched system with per-tier point counts
    pv = jd.pivot_table(index="system_key", columns="tier", values="x_a", aggfunc="size", fill_value=0)
    pv = pv.reindex(columns=[c for c in ("A", "B", "C", "D") if c in pv.columns], fill_value=0).reset_index()
    for c in ("A", "B", "C", "D"):
        if c not in pv.columns:
            pv[c] = 0
    src = jd.groupby("system_key").agg(
        viscosity_source_dois=("viscosity_source_doi", lambda s: ";".join(sorted({str(v) for v in s.dropna()}))),
        tiers_present=("tier", lambda s: "|".join([x for x in ("A", "B", "C", "D") if x in set(s)])),
    ).reset_index()
    sys_out = sys_meta.merge(pv, on="system_key", how="inner").merge(src, on="system_key", how="left")
    sys_out = sys_out.rename(columns={"n_points_total": "n_points_total_dielectric",
                                      "A": "n_A", "B": "n_B", "C": "n_C", "D": "n_D"})
    sys_out["record_type"] = "system"
    sys_out["tier"] = ""
    sys_out["n_systems"] = np.nan
    sys_out["n_pairs"] = np.nan
    sys_out["n_dois"] = np.nan
    sys_out["n_points"] = np.nan
    sys_out["n_interior_points"] = np.nan

    def _summary(tier, sub):
        dose = sub["doi"].nunique() if len(sub) else 0
        pairs = sub["pair_key"].nunique() if len(sub) else 0
        systems = sub["system_key"].nunique() if len(sub) else 0
        interior = int(((sub["x_a"] > 0.05 + 1e-9) & (sub["x_a"] < 0.95 - 1e-9)).sum()) if len(sub) else 0
        endpoints = int(((sub["x_a"] <= 1e-9) | (sub["x_a"] >= 1 - 1e-9)).sum()) if len(sub) else 0
        return {
            "record_type": "tier_summary", "tier": tier, "system_key": "",
            "doi": "", "pair_key": "", "T": np.nan, "stratum": "",
            "n_points_total_dielectric": np.nan,
            "n_A": np.nan, "n_B": np.nan, "n_C": np.nan, "n_D": np.nan,
            "viscosity_source_dois": "", "tiers_present": tier,
            "n_points": int(len(sub)), "n_systems": int(systems),
            "n_pairs": int(pairs), "n_dois": int(dose),
            "n_interior_points": interior, "n_endpoint_points": endpoints,
        }

    summaries = [_summary(tier, jd[jd["tier"] == tier]) for tier in ("A", "B", "C", "D")]
    union_ab = jd[jd["tier"].isin(["A", "B"])]
    s = _summary("A_or_B_union", union_ab)
    summaries.append(s)
    any_matched = jd
    s2 = _summary("A_B_C_D_union", any_matched)
    summaries.append(s2)
    sum_df = pd.DataFrame(summaries)
    # align columns
    sys_out = sys_out.reindex(columns=list(sum_df.columns), fill_value=np.nan)
    matched = pd.concat([sum_df, sys_out], ignore_index=True)
    matched.to_csv(OUT / "matched_systems.csv", index=False)

    print("Wrote", OUT / "joint_property_dataset.csv", jd.shape)
    print("Wrote", OUT / "matched_systems.csv", matched.shape)
    print("Tier counts:", {k: v for k, v in tier_counts.items()})
    print("Audit:", audit)


if __name__ == "__main__":
    main()
