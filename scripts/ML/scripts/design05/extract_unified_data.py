#!/usr/bin/env python
"""DESIGN-05 WP0503/WP0504/WP0513: parse local ThermoML archive, build unified property
catalog, mixture dielectric table, excess-thermodynamics table and external manifests.

Reads only local files (165 extracted ThermoML XMLs + curated repo tables); no network.
Deterministic. Writes structured outputs under outputs/design05/wp0503, wp0504, wp0513.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "src"))
from electrolyte_ml.thermoml import parse_thermoml_bytes  # noqa: E402

WORK = ROOT / "data/raw/thermoml_full/_work"
W3 = ROOT / "outputs/design05/wp0503"
W4 = ROOT / "outputs/design05/wp0504"
W13 = ROOT / "outputs/design05/wp0513"
for d in (W3, W4, W13, ROOT / "data/design05/manifests"):
    d.mkdir(parents=True, exist_ok=True)

SELECTED_PROPS = [
    "Relative permittivity at zero frequency", "Relative permittivity at various frequencies",
    "Mass density, kg/m3", "Viscosity, Pa*s", "Kinematic viscosity, m2/s",
    "Refractive index (Na D-line)", "Refractive index (other wavelength)",
    "Excess molar enthalpy (molar enthalpy of mixing), kJ/mol", "Excess molar volume, m3/mol",
    "Mean ionic activity coefficient", "Speed of sound, m/s", "Surface tension liquid-gas, N/m",
    "Molar heat capacity at constant pressure, J/K/mol", "Normal melting temperature, K",
    "Triple point temperature, K", "Normal boiling temperature, K",
    "Solid-liquid equilibrium temperature, K", "Vapor or sublimation pressure, kPa",
    "Electrical conductivity, S/m", "Molar conductivity, S*m2/mol",
    "Molar enthalpy of solution, kJ/mol", "Molar enthalpy of transition or fusion, kJ/mol",
]
GAS_NAMES = {"carbon dioxide", "argon", "methane", "propane", "carbon monoxide", "nitrogen",
             "oxygen", "hydrogen", "helium", "neon", "krypton", "xenon", "ethane", "ethene",
             "butane", "isobutane", "carbon dioxide"}
WATER_IK = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
SALT_TOKENS = ["chloride", "bromide", "iodide", "nitrate", "sulfate", "sulphate", "acetate",
               "lithium", "sodium", "potassium", "ammonium", "calcium", "magnesium", "zinc",
               "copper", "iron", "aluminum", "aluminium", "tetrafluoroborate", "hexafluorophosphate",
               "triflate", "bis(trifluoromethylsulfonyl)imide", "amino acid", "proline", "glycine",
               "alanine", "urea", "phosphate", "carbonate", "hydroxide", "acid"]


def _json(s):
    try:
        return json.loads(s) if isinstance(s, str) and s else []
    except Exception:
        return []


def _to_float(v):
    try:
        return float(v)
    except Exception:
        return np.nan


def _molwt_from_inchi(inchi):
    if not isinstance(inchi, str) or not inchi:
        return np.nan
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors
        m = Chem.MolFromInchi(inchi)
        return float(Descriptors.MolWt(m)) if m is not None else np.nan
    except Exception:
        return np.nan


def _nearest_density(ik, T, dens_cache):
    if ik not in dens_cache or not np.isfinite(T):
        return np.nan
    d = dens_cache[ik]
    if not len(d):
        return np.nan
    i = int((d.T_K - T).abs().argmin())
    if abs(d.iloc[i].T_K - T) > 5.0:
        return np.nan
    return float(d.iloc[i].density_kg_m3)


def parse_binary_row(row, dens_cache, mw_cache):
    """Return (ik1, ik2, name1, name2, x1_mole, basis, converted) for a binary row."""
    cs = _json(row.get("components_json",))
    if len(cs) != 2:
        return None
    names = [c.get("common_name", "") for c in cs]
    iks = [c.get("standard_inchi_key") for c in cs]
    inchis = [c.get("standard_inchi", "") for c in cs]
    if not iks[0] or not iks[1]:
        return None
    # composition: prefer variables_json (composition variable), fallback components composition
    vs = _json(row.get("variables_json",))
    comp_vars = [v for v in vs if str(v.get("kind", "")).lower() == "composition"]
    basis = None
    x1 = np.nan
    if comp_vars:
        v = comp_vars[0]
        nm = str(v.get("name", ""))
        cname = str(v.get("component_name", ""))
        val = _to_float(v.get("value"))
        idx = 0
        if cname and cname in names:
            idx = names.index(cname)
        if "Mole fraction" in nm:
            basis = "mole_fraction"
            x1 = val if idx == 0 else 1 - val
        elif "Mass fraction" in nm:
            basis = "mass_fraction"
            m1 = mw_cache.get(iks[0], np.nan); m2 = mw_cache.get(iks[1], np.nan)
            if np.isfinite(m1) and np.isfinite(m2) and np.isfinite(val) and 0 <= val <= 1:
                w1 = val if idx == 0 else 1 - val
                n1 = w1 / m1; n2 = (1 - w1) / m2
                x1 = n1 / (n1 + n2) if (n1 + n2) > 0 else np.nan
            basis = "mass_fraction_converted"
        elif "Volume fraction" in nm:
            basis = "volume_fraction"
            T = _to_float(row.get("temperature_value"))
            r1 = _nearest_density(iks[0], T, dens_cache); r2 = _nearest_density(iks[1], T, dens_cache)
            m1 = mw_cache.get(iks[0], np.nan); m2 = mw_cache.get(iks[1], np.nan)
            if all(np.isfinite(v) for v in (r1, r2, m1, m2, val)) and 0 <= val <= 1:
                f1 = val if idx == 0 else 1 - val
                n1 = f1 * r1 / m1; n2 = (1 - f1) * r2 / m2
                x1 = n1 / (n1 + n2) if (n1 + n2) > 0 else np.nan
            basis = "volume_fraction_converted"
        elif "Molality" in nm:
            basis = "molality"
    if basis is None:
        for c, nm in zip(cs, names):
            for cc in (c.get("composition") or []):
                if "Mole fraction" in str(cc.get("name", "")):
                    val = _to_float(cc.get("value"))
                    x1 = val if nm == names[0] else 1 - val
                    basis = "mole_fraction"
                    break
            if basis:
                break
    # canonical order by InChIKey
    if iks[0] <= iks[1]:
        return iks[0], iks[1], names[0], names[1], x1, basis, inchis[0], inchis[1]
    return iks[1], iks[0], names[1], names[0], (1 - x1) if np.isfinite(x1) else np.nan, basis, inchis[1], inchis[0]


def main():
    scan = json.loads((WORK / "archive_scan.json").read_text(encoding="utf-8"))
    rows = []
    for entry in scan["files"]:
        p = WORK / "xml" / entry["file"]
        data = p.read_bytes()
        rr = parse_thermoml_bytes(
            data, source_name=entry["file"], source_url="https://doi.org/" + entry["doi"],
            source_sha256=entry["sha256"], retrieved_at="2026-09-27T00:00:00Z")
        rows.extend(rr)
    df = pd.DataFrame(rows)
    print("parsed rows", len(df), "files", len(scan["files"]), "DOIs", df.doi.nunique())

    cols = ["source_file", "source_url", "source_sha256", "doi", "title", "data_number",
            "component_count", "primary_compound_name", "primary_compound_inchi_key",
            "components_json", "property_number", "property_name", "property_value",
            "property_unit", "property_uncertainty", "property_uncertainty_kind",
            "temperature_value", "temperature_unit", "frequency_value", "frequency_unit",
            "phase", "method_name", "is_dielectric", "dielectric_kind",
            "variables_json", "source_row_index"]
    cols = [c for c in cols if c in df.columns]
    sel = df[df.property_name.isin(SELECTED_PROPS)][cols].copy()
    with gzip.open(W3 / "thermoml_rows_selected.csv.gz", "wt", encoding="utf-8", newline="") as fh:
        sel.to_csv(fh, index=False)
    print("selected rows", len(sel), "size gz MB",
          round((W3 / "thermoml_rows_selected.csv.gz").stat().st_size / 1e6, 2))

    dens = pd.read_csv(ROOT / "data/density_v01.csv", usecols=["inchikey", "T_K", "density_kg_m3"])
    dens_cache = {k: g[["T_K", "density_kg_m3"]] for k, g in dens.groupby("inchikey")}
    mw_cache = {}
    for ik, inchi in df[["primary_compound_inchi_key", "primary_compound_inchi"]].drop_duplicates().itertuples(index=False):
        if ik not in mw_cache:
            mw_cache[ik] = _molwt_from_inchi(inchi)

    # ---- binary zero-frequency dielectric table (all DOIs) ----
    di = df[(df.property_name == "Relative permittivity at zero frequency")
            & (df.component_count.astype(str) == "2")].copy()
    recs = []
    for _, r in di.iterrows():
        b = parse_binary_row(r, dens_cache, mw_cache)
        if b is None:
            continue
        ik1, ik2, n1, n2, x1, basis, in1, in2 = b
        recs.append({
            "doi": r["doi"], "title": r["title"], "ik1": ik1, "ik2": ik2, "name1": n1, "name2": n2,
            "inchi1": in1, "inchi2": in2, "T_K": _to_float(r["temperature_value"]),
            "x1_mole": x1, "composition_basis": basis,
            "epsilon": _to_float(r["property_value"]),
            "phase": r["phase"], "frequency_unit": r["frequency_unit"],
            "method_name": r["method_name"], "source_file": r["source_file"],
        })
    mix = pd.DataFrame(recs)
    mix["pair_key"] = mix.ik1 + "|" + mix.ik2
    mix["is_water"] = (mix.ik1 == WATER_IK) | (mix.ik2 == WATER_IK)
    names = (mix.name1.fillna("") + " " + mix.name2.fillna("")).str.lower()
    mix["is_gas"] = names.apply(lambda s: any(g in s for g in GAS_NAMES))
    mix["is_salt_like"] = names.apply(lambda s: any(t in s for t in SALT_TOKENS))
    mix["inchi_has_charge"] = (mix.inchi1.fillna("") + " " + mix.inchi2.fillna("")).str.contains("/q", regex=False)
    mix.to_csv(W3 / "dielectric_mixture_binary_rows.csv", index=False)

    # overlap
    dev = pd.read_csv(ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv")
    test = pd.read_csv(ROOT / "outputs/design01/independent_mixture_testset.csv")
    new = pd.read_csv(ROOT / "outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv")
    used = set(dev.doi) | set(test.doi) | set(new.doi)
    mix["in_used_dois"] = mix.doi.isin(used)
    ext = mix[(~mix.in_used_dois) & mix.x1_mole.notna() & mix.epsilon.notna()
              & (~mix.is_gas) & (~mix.is_salt_like) & (~mix.inchi_has_charge)].copy()
    ext_summary = []
    for (doi, pair), g in ext.groupby(["doi", "pair_key"]):
        for T, gt in g.groupby("T_K"):
            xs = gt.x1_mole.to_numpy(); ys = gt.epsilon.to_numpy()
            order = np.argsort(xs); xs = xs[order]; ys = ys[order]
            interior = ((xs > 0.05) & (xs < 0.95)).sum()
            has_lo = bool((xs <= 0.02).any()); has_hi = bool((xs >= 0.98).any())
            ext_summary.append({
                "doi": doi, "pair_key": pair, "name1": gt.name1.iloc[0], "name2": gt.name2.iloc[0],
                "T_K": T, "stratum": "water" if gt.is_water.iloc[0] else "unknown",
                "n_points": len(gt), "n_interior": int(interior), "has_x0": has_lo, "has_x1": has_hi,
                "x_min": float(xs.min()), "x_max": float(xs.max()),
                "basis": ",".join(sorted(gt.composition_basis.dropna().unique().tolist())),
                "complete_curve": bool(has_lo and has_hi and interior >= 4),
            })
    ext_sum = pd.DataFrame(ext_summary)
    ext_sum.to_csv(W4 / "external_candidate_systems.csv", index=False)
    print("external candidate systems", len(ext_sum),
          "complete_curves", int(ext_sum.complete_curve.sum()) if len(ext_sum) else 0)
    if len(ext_sum):
        print(ext_sum[ext_sum.complete_curve].to_string(index=False))

    # ---- excess thermodynamics / refractive index / transport binary rows ----
    therm_props = ["Excess molar enthalpy (molar enthalpy of mixing), kJ/mol",
                   "Excess molar volume, m3/mol", "Mean ionic activity coefficient",
                   "Refractive index (Na D-line)", "Refractive index (other wavelength)"]
    th = df[df.property_name.isin(therm_props) & (df.component_count.astype(str) == "2")].copy()
    th_recs = []
    for _, r in th.iterrows():
        b = parse_binary_row(r, dens_cache, mw_cache)
        if b is None:
            continue
        ik1, ik2, n1, n2, x1, basis, in1, in2 = b
        th_recs.append({
            "doi": r["doi"], "property_name": r["property_name"], "ik1": ik1, "ik2": ik2,
            "name1": n1, "name2": n2, "T_K": _to_float(r["temperature_value"]),
            "x1_mole": x1, "composition_basis": basis,
            "value": _to_float(r["property_value"]), "unit": r["property_unit"],
            "phase": r["phase"], "method_name": r["method_name"], "source_file": r["source_file"],
            "inchi_has_charge": ("/q" in str(in1)) or ("/q" in str(in2)),
        })
    th = pd.DataFrame(th_recs)
    th["pair_key"] = th.ik1 + "|" + th.ik2
    th["is_water"] = (th.ik1 == WATER_IK) | (th.ik2 == WATER_IK)
    names = (th.name1.fillna("") + " " + th.name2.fillna("")).str.lower()
    th["is_salt_like"] = names.apply(lambda s: any(t in s for t in SALT_TOKENS))
    th.to_csv(W13 / "excess_and_thermo_binary_rows.csv", index=False)
    print("thermo binary rows", len(th), th.property_name.value_counts().to_dict())

    # match thermo to dielectric pairs: same DOI+pair+T (exact), same pair+T diff DOI, pair-level
    mix_valid = mix[mix.x1_mole.notna() & mix.epsilon.notna() & (~mix.is_gas)].copy()
    matches = []
    for (doi, pair, T), g in th.groupby(["doi", "pair_key", "T_K"]):
        same = mix_valid[(mix_valid.doi == doi) & (mix_valid.pair_key == pair)
                         & (np.isclose(mix_valid.T_K, T))]
        pairT = mix_valid[(mix_valid.pair_key == pair) & (np.isclose(mix_valid.T_K, T))]
        paironly = mix_valid[mix_valid.pair_key == pair]
        if len(same):
            tier = "A_same_doi_pair_T"
        elif len(pairT):
            tier = "B_same_pair_T_diff_doi"
        elif len(paironly):
            tier = "C_same_pair"
        else:
            tier = "D_no_dielectric_match"
        matches.append({"thermo_property": g.property_name.iloc[0], "doi": doi, "pair_key": pair,
                        "T_K": T, "n_thermo_points": len(g), "match_tier": tier,
                        "n_dielectric_points_same": len(same), "n_dielectric_points_pairT": len(pairT)})
    matches = pd.DataFrame(matches)
    matches.to_csv(W13 / "thermo_dielectric_matches.csv", index=False)
    print("thermo matches", len(matches), matches.match_tier.value_counts().to_dict())

    # ---- unified property catalog ----
    cat = []
    def addcat(prop, source, file, n, extra=None):
        cat.append({"property": prop, "source": source, "file": str(file), "n_rows": int(n),
                    "role": "measured_or_parsed", "extra": json.dumps(extra or {}, ensure_ascii=False)})
    for p, g in sel.groupby("property_name"):
        addcat(p, "ThermoML local 165 XML", "outputs/design05/wp0503/thermoml_rows_selected.csv.gz",
               len(g), {"dois": int(g.doi.nunique()), "T_min": _to_float(g.temperature_value.min()),
                        "T_max": _to_float(g.temperature_value.max()),
                        "units": sorted(g.property_unit.dropna().unique().tolist())[:5]})
    for prop, sup, src in [
        ("relative permittivity (pure curated)", "data/dielectric_v04.csv", "design01/02 curated"),
        ("viscosity (pure curated)", "data/viscosity_v02.csv", "design02 curated"),
        ("density (curated)", "data/density_v01.csv", "curated"),
        ("mixture dielectric (dev)", "outputs/b750_completion/mixtures/mixture_cm_corrected.csv", "design01 dev"),
        ("mixture dielectric (test)", "outputs/design01/independent_mixture_testset.csv", "design01 test"),
        ("mixture dielectric (innov3 new)", "outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv", "design01 new"),
        ("binary mixture viscosity", "outputs/design02/binary_viscosity_candidates.csv", "design02 scan"),
    ]:
        p = ROOT / sup
        d = pd.read_csv(p, nrows=0) if p.suffix == ".csv" else None
        n = sum(1 for _ in open(p, encoding="utf-8", errors="ignore")) - 1
        addcat(prop, src, sup, n, {"sha256": hashlib.sha256(p.read_bytes()).hexdigest()[:16]})
    cat = pd.DataFrame(cat)
    cat.to_csv(W3 / "unified_property_catalog.csv", index=False)

    # manifest of files
    man = []
    def addman(path, role, notes, rows=None):
        p = ROOT / path if not os.path.isabs(str(path)) else Path(path)
        h = hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None
        man.append({"file": str(path), "sha256": h, "role": role, "rows": rows, "notes": notes})
    addman("data/raw/thermoml_full/_work/ThermoML.v2020-09-30.tgz", "raw_archive",
           "local ThermoML archive; parsed 165 XMLs; retrieved 2026-09-27", None)
    addman("data/raw/thermoml_full/_work/parsed_dielectric_rows.csv", "parsed_dielectric_prior",
           "design01 parsed dielectric rows (11,694 rows)", 11694)
    addman("outputs/design05/wp0503/thermoml_rows_selected.csv.gz", "parsed_selected_properties",
           "selected properties from 165 XMLs", len(sel))
    addman("data/dielectric_v04.csv", "curated_pure_epsilon", "248 rows / 247 IK", 248)
    addman("data/viscosity_v02.csv", "curated_pure_viscosity", "42,941 rows / 1,228 IK", 42941)
    addman("data/density_v01.csv", "curated_density", "182,154 rows", 182154)
    addman("outputs/design01/independent_mixture_testset.csv", "mixture_dielectric_test",
           "22 DOI / 2,788 pts; historical test, NOT new external", 2788)
    addman("outputs/b750_completion/mixtures/mixture_cm_corrected.csv", "mixture_dielectric_dev",
           "13 DOI / 2,278 pts", 2278)
    addman("outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv", "mixture_dielectric_new",
           "6 DOI / 294 pts", 294)
    addman("data/design04/repoA_handoff/cross_repo_identity_union.csv", "repoA_identity_union",
           "360 molecules (read-only copy)", 360)
    pd.DataFrame(man).to_csv(ROOT / "data/design05/manifests/unified_property_manifest.csv", index=False)

    summary = {
        "schema": "design05.wp0503/v1",
        "thermoml_xml_files": len(scan["files"]),
        "thermoml_all_rows": int(len(df)),
        "thermoml_selected_rows": int(len(sel)),
        "thermoml_properties_present": {k: int(v) for k, v in df.property_name.value_counts().items()},
        "binary_dielectric_rows": int(len(mix)),
        "binary_dielectric_rows_mole_fraction": int((mix.composition_basis == "mole_fraction").sum()),
        "binary_dielectric_rows_other_basis": int((~mix.composition_basis.isin(["mole_fraction", None])).sum()),
        "dielectric_dois": int(mix.doi.nunique()),
        "used_dois": sorted(used),
        "unused_dois": int(mix.loc[~mix.in_used_dois, "doi"].nunique()),
        "external_candidate_systems": int(len(ext_sum)),
        "external_complete_curves": int(ext_sum.complete_curve.sum()) if len(ext_sum) else 0,
        "thermo_binary_rows": int(len(th)),
        "thermo_matches_by_tier": {k: int(v) for k, v in matches.match_tier.value_counts().items()},
        "missing_curated_properties": ["excess molar volume (curated mixture table)",
                                       "excess molar enthalpy (curated mixture table)",
                                       "activity coefficients (non-ionic binary)",
                                       "refractive index (curated mixture table)"],
        "note": "ThermoML XMLs contain H^E/V^E/activity/refractive-index rows; curated design01-04 mixture tables do not. External DOIs are new relative to design01-04 dev/test/new and are the only fresh external source in this repo.",
    }
    (W3 / "unified_property_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                       encoding="utf-8")
    print(json.dumps({k: summary[k] for k in ("binary_dielectric_rows", "unused_dois",
                                               "external_candidate_systems", "external_complete_curves",
                                               "thermo_binary_rows", "thermo_matches_by_tier")}, indent=1))


if __name__ == "__main__":
    main()
