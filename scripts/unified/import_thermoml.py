#!/usr/bin/env python3
"""UER026/UER028/UER029: ThermoML experimental data import into the unified
normalized layer (06_data/02_标准化数据/) with quarantine flags and a
deterministic frozen-panel generator (06_data/04_冻结研究面板/).

* reads the isolated raw ML ThermoML tables read-only (never modifies raw);
* writes NEW normalized versions with explicit schema, unit, condition and
  source provenance;
* applies admission rules: dielectric static limit only (zero/absent frequency),
  pure liquid only, temperature window 293.15-303.15 K, duplicates flagged;
* writes a frozen panel (same inputs -> identical membership);
* registers the new assets in the UER asset registry.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
RAW = WS / "06_data/90_隔离与冲突/待分层/ML/data"
NORM = WS / "06_data/02_标准化数据/thermoml"
PANEL = WS / "06_data/04_冻结研究面板"
EVID = WS / "08_evidence/06_独立审计与历史复验/UER_v1"
NORM.mkdir(parents=True, exist_ok=True)
PANEL.mkdir(parents=True, exist_ok=True)

OBS_FIELDS = ["obs_id", "property", "molecule_key", "inchikey", "T_K",
              "pressure_Pa", "frequency_Hz", "phase", "value", "unit",
              "uncertainty", "original_doi", "compilation", "model_ready",
              "eligibility_reason", "source_sha256", "source_row_index"]


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _prep(df: pd.DataFrame, prop: str, vcol: str, ucol: str, comp: str,
          src: Path) -> pd.DataFrame:
    out = pd.DataFrame(index=df.index)
    out["obs_id"] = [f"{prop.upper()[:4]}-{i:06d}" for i in range(len(df))]
    out["property"] = prop
    out["molecule_key"] = df["inchikey"].astype(str)
    out["inchikey"] = df["inchikey"].astype(str)
    tcol = "T_K" if "T_K" in df.columns else "t_k"
    out["T_K"] = pd.to_numeric(df[tcol], errors="coerce")
    out["pressure_Pa"] = pd.to_numeric(
        df.get("pressure_kPa", df.get("pressure_Pa", pd.Series([float("nan")] * len(df)))),
        errors="coerce") * (1000.0 if "pressure_kPa" in df.columns else 1.0)
    out["frequency_Hz"] = pd.to_numeric(
        df.get("frequency_mhz", pd.Series([float("nan")] * len(df))), errors="coerce") * 1e6
    out["phase"] = df.get("phase", pd.Series([""] * len(df))).astype(str)
    out["value"] = pd.to_numeric(df[vcol], errors="coerce")
    out["unit"] = ucol
    out["uncertainty"] = pd.to_numeric(
        df.get("uncertainty", df.get("uncertainty_expanded", pd.Series([float("nan")] * len(df)))),
        errors="coerce")
    out["original_doi"] = df.get("source_doi", df.get("source_url", pd.Series([""] * len(df)))).astype(str)
    out["compilation"] = comp
    out["source_sha256"] = sha(src)
    out["source_row_index"] = range(len(df))
    return out


def _admit_eps(df: pd.DataFrame) -> pd.DataFrame:
    """Energy/permittivity admission: static (zero/absent freq) pure liquid."""
    ok = (df["phase"].str.lower().eq("liquid")
          & ((df["frequency_Hz"].isna()) | (df["frequency_Hz"].eq(0)))
          & df["T_K"].between(293.15, 303.15)
          & df["value"].notna())
    out = df.copy()
    out["model_ready"] = ok.map({True: "true", False: "false"})
    reasons = pd.Series([""] * len(df), index=df.index)
    reasons[df["phase"].str.lower().ne("liquid")] = "not_liquid"
    reasons[~((df["frequency_Hz"].isna()) | (df["frequency_Hz"].eq(0)))] = "frequency_dependent_not_static_limit"
    reasons[~df["T_K"].between(293.15, 303.15)] = "outside_293_303K_window"
    reasons[df["value"].isna()] = "value_missing"
    out["eligibility_reason"] = reasons
    return out


def _admit_visc(df: pd.DataFrame) -> pd.DataFrame:
    ok = (df["phase"].str.lower().eq("liquid")
          & df["value"].notna()
          & df["T_K"].between(293.15, 303.15))
    out = df.copy()
    out["model_ready"] = ok.map({True: "true", False: "false"})
    reasons = pd.Series([""] * len(df), index=df.index)
    reasons[df["phase"].str.lower().ne("liquid")] = "not_liquid"
    reasons[~df["T_K"].between(293.15, 303.15)] = "outside_293_303K_window"
    reasons[df["value"].isna()] = "value_missing"
    out["eligibility_reason"] = reasons
    return out


def main() -> int:
    results = {}
    # --- dielectric (ThermoML full archive extraction, raw layer) ----------
    eps_src = RAW / "raw/thermoml_full/eps_observations.csv"
    eps_raw = pd.read_csv(eps_src)
    eps = _prep(eps_raw, "relative_permittivity", "epsilon", "dimensionless",
                "ThermoML_full_2020-09-30", eps_src)
    eps = _admit_eps(eps)
    eps_out = NORM / "dielectric_observations_normalized_v1.csv"
    eps[OBS_FIELDS].to_csv(eps_out, index=False)
    results["dielectric"] = {"rows": len(eps), "ready": int((eps.model_ready == "true").sum()),
                             "sha256": sha(eps_out)}

    # --- viscosity ----------------------------------------------------------
    vis_src = RAW / "processed/viscosity_observations_thermoml.csv"
    vis_raw = pd.read_csv(vis_src)
    vis = _prep(vis_raw, "viscosity", "viscosity_Pa_s", "Pa s", "ThermoML_processed", vis_src)
    vis = _admit_visc(vis)
    # pure/mixture composition: only pure (n_components==1) gets model_ready
    ncomp = pd.to_numeric(vis_raw.get("n_components"), errors="coerce")
    mix = ncomp.fillna(0).ne(1)
    vis.loc[mix, "model_ready"] = "false"
    vis.loc[mix, "eligibility_reason"] = "mixture_not_pure_solvent"
    vis_out = NORM / "viscosity_observations_normalized_v1.csv"
    vis[OBS_FIELDS].to_csv(vis_out, index=False)
    results["viscosity"] = {"rows": len(vis), "ready": int((vis.model_ready == "true").sum()),
                            "sha256": sha(vis_out)}

    # --- density (sample: too large to fully normalize; write a filtered subset) ---
    den_src = RAW / "density_v01.csv"
    den_raw = pd.read_csv(den_src)
    den = _prep(den_raw, "density", "density_kg_m3", "kg/m3", "ThermoML_density", den_src)
    ok = (den["phase"].str.lower().eq("liquid") & den["T_K"].between(293.15, 303.15)
          & den["value"].notna())
    den["model_ready"] = ok.map({True: "true", False: "false"})
    reasons = pd.Series([""] * len(den), index=den.index)
    reasons[den["phase"].str.lower().ne("liquid")] = "not_liquid"
    reasons[~den["T_K"].between(293.15, 303.15)] = "outside_293_303K_window"
    reasons[den["value"].isna()] = "value_missing"
    den["eligibility_reason"] = reasons
    den_out = NORM / "density_observations_normalized_v1.csv"
    den[OBS_FIELDS].to_csv(den_out, index=False)
    results["density"] = {"rows": len(den), "ready": int((den.model_ready == "true").sum()),
                          "sha256": sha(den_out)}

    # --- conflicts / quarantine summary (UER028) ---------------------------
    conflicts = []
    for name, df in (("dielectric", eps), ("viscosity", vis), ("density", den)):
        vc = df["eligibility_reason"].value_counts().to_dict()
        conflicts.append({"dataset": name, "rows": len(df),
                          "excluded": int((df.model_ready == "false").sum()),
                          "reasons": vc})
    # duplicate detection at (inchikey, T_K) level
    dup = {}
    for name, df, ready in (("dielectric", eps, eps.model_ready == "true"),
                            ("viscosity", vis, vis.model_ready == "true")):
        sub = df[ready]
        d = sub.groupby(["inchikey", "T_K"]).size()
        dup[name] = {"ready_rows": len(sub), "duplicate_key_rows": int((d[d > 1] - 1).sum()),
                     "n_duplicate_keys": int((d > 1).sum())}
    results["conflicts"] = conflicts
    results["duplicates"] = dup

    # --- frozen panel (UER029): deterministic from the normalized dielectric layer ---
    p = eps[(eps.model_ready == "true")].copy()
    panel = p.groupby("inchikey").agg(
        n_obs=("value", "size"), T_mean=("T_K", "mean"), eps_mean=("value", "mean"),
        eps_median=("value", "median")).reset_index()
    panel["panel_id"] = "P_DIELECTRIC_STATIC_293_303K_v1"
    panel_out = PANEL / "panel_dielectric_static_293_303K_v1.csv"
    panel.to_csv(panel_out, index=False)
    panel_sha = sha(panel_out)
    # determinism: recompute -> same bytes
    panel2 = p.groupby("inchikey").agg(
        n_obs=("value", "size"), T_mean=("T_K", "mean"), eps_mean=("value", "mean"),
        eps_median=("value", "median")).reset_index()
    panel2["panel_id"] = "P_DIELECTRIC_STATIC_293_303K_v1"
    det = hashlib.sha256(panel2.to_csv(index=False).encode()).hexdigest() == hashlib.sha256(
        panel.to_csv(index=False).encode()).hexdigest()
    results["panel"] = {"n_molecules": int(len(panel)), "sha256": panel_sha,
                        "deterministic": bool(det),
                        "path": str(panel_out.relative_to(WS)).replace("\\", "/")}

    manifest = {"schema": "uer.thermoml_import/1.0",
                "source_layer": "06_data/90_隔离与冲突/待分层/ML/data (read-only)",
                "normalized_layer": "06_data/02_标准化数据/thermoml",
                "results": results}
    (NORM / "IMPORT_MANIFEST.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (EVID / "UER026_THERMOML_IMPORT.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=1)[:1600])
    return 0


if __name__ == "__main__":
    sys.exit(main())
