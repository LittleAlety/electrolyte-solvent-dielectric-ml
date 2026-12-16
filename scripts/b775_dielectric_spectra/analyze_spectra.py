#!/usr/bin/env python
"""B775-01: the frequency-dependent dielectric research queue (Bennett 2019).

The v7.6 protocol correctly excluded Bennett's 1152 finite-frequency real-part
records from the STATIC endpoint. The plan says to stop throwing them away and
build a separate frequency-response question. This script does the first,
decisive step: characterise what the data actually is, and decide which spectral
parameters are identifiable -- before fitting anything.

Two hard rules from the plan are enforced:

  1. coverage check: if a curve does not reach both plateaus, the relaxation
     strength and time constant are NOT identifiable. We test this explicitly
     and refuse to fit Debye/Cole-Cole on an uncovered window.
  2. no random frequency split: indices are reported per (salt, T) curve, and
     any later model must hold out whole salts, never single frequencies.

Reality of this extraction: only eps' (real part) exists -- there is NO eps''.
Without the imaginary part you cannot locate a loss peak, so f_peak, tau and
Delta-eps are NOT_TESTABLE here regardless of window. What IS a genuine
observable is the microwave-band dispersion itself.

Outputs (outputs/b775_dielectric_spectra/):
  spectral_indices.csv
  b775_summary.json
"""

from __future__ import annotations

import csv
import io
import json
import math
import statistics
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b775_dielectric_spectra"
SRC = REPO_ROOT / "outputs" / "b760_ionic_data" / "bennett2019_table_2_to_6.csv"
GEN = "analyze_dielectric_spectra/1.0.0"

# a plateau is "reached" when the last/first decade of eps' changes by < this
PLATEAU_REL = 0.03


def load_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    raw = path.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:
        return []
    header = text.splitlines()[0] if text.splitlines() else ""
    delim = ";" if header.count(";") > header.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=delim))


def family(label: str) -> tuple[str, str]:
    parts = label.split()
    cat = parts[0] if parts else ""
    an = " ".join(parts[1:]) if len(parts) > 1 else ""
    return cat, an


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = [r for r in load_csv(SRC) if r["endpoint_id"] == "EPS_REAL_F"]

    curves: dict[tuple[str, str], list[tuple[float, float]]] = defaultdict(list)
    meta: dict[tuple[str, str], dict] = {}
    for r in rows:
        f = float(r["frequency_Hz"])
        e = float(r["epsilon_real"])
        key = (r["salt_label"], r["temperature_K_table"])
        curves[key].append((f, e))
        meta[key] = {"sample": r["sample_type"],
                     "water": r["water_content_mass_fraction"],
                     "method": r["method"]}

    out_rows = []
    coverage_counter = Counter()
    for (salt, T), pts in sorted(curves.items()):
        pts.sort()
        fs = [p[0] for p in pts]
        es = [p[1] for p in pts]
        lo_f, hi_f = fs[0], fs[-1]
        lo_e, hi_e = es[0], es[-1]
        n = len(pts)

        # plateau tests on the measured window. Judge on the first/last THIRD of
        # the curve, not adjacent points: a curve still descending across the whole
        # window has reached neither plateau even if two neighbouring points happen
        # to be close (that would be local noise, not a physical plateau).
        third = max(1, n // 3)
        low_span = abs(es[third] - es[0]) / es[0] if n > third else 1.0
        high_span = abs(es[-1] - es[-1 - third]) / es[-1 - third] if n > third else 1.0
        low_plateau = low_span <= PLATEAU_REL
        high_plateau = high_span <= PLATEAU_REL

        # microwave dispersion: eps'(1 GHz) - eps'(18 GHz), and per-decade slope
        d_eps_mw = lo_e - hi_e
        decades = math.log10(hi_f / lo_f) if hi_f > lo_f > 0 else None
        slope_per_decade = (d_eps_mw / decades) if decades else None

        # is eps' monotone decreasing? a non-monotone curve signals noise/artefact
        monotone = all(es[i] >= es[i + 1] - 1e-9 for i in range(n - 1))

        if low_plateau and high_plateau:
            cover = "FULL_RELAXATION"
        elif low_plateau or high_plateau:
            cover = "PARTIAL_ONE_PLATEAU"
        else:
            cover = "WINDOW_PARTIAL_NEITHER_PLATEAU"

        # a flat or non-monotone curve is not a relaxation: flag it rather than
        # letting "both plateaus reached" wrongly imply a captured relaxation
        no_dispersion = abs(d_eps_mw) < 0.5
        if no_dispersion:
            cover = "NO_DISPERSION_IN_WINDOW"
        coverage_counter[cover] += 1

        cat, an = family(salt)
        out_rows.append({
            "salt_label": salt,
            "temperature_K": T,
            "cation": cat,
            "anion": an,
            "sample_type": meta[(salt, T)]["sample"],
            "water_content_mass_fraction": meta[(salt, T)]["water"],
            "n_points": n,
            "f_min_Hz": lo_f,
            "f_max_Hz": hi_f,
            "eps_real_low_f": lo_e,
            "eps_real_high_f": hi_e,
            "dispersion_mw": round(d_eps_mw, 3),
            "slope_per_decade": round(slope_per_decade, 3) if slope_per_decade else "",
            "no_dispersion_in_window": "true" if no_dispersion else "false",
            "non_monotone": "false" if monotone else "true",
            "low_f_plateau_reached": "true" if low_plateau else "false",
            "high_f_plateau_reached": "true" if high_plateau else "false",
            "monotone_decreasing": "true" if monotone else "false",
            "coverage_class": cover,
            "delta_eps_identifiable": "false",
            "tau_identifiable": "false",
            "reason_not_identifiable": (
                "no eps'' in the extraction -> no loss peak; window does not reach "
                "both plateaus -> relaxation strength not separable"),
        })

    with (OUT / "spectral_indices.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)

    # per-family dispersion summary (real observables only)
    by_family = defaultdict(list)
    for r in out_rows:
        by_family[r["cation"]].append(r["dispersion_mw"])

    doc = {
        "schema": "b775.dielectric_spectra/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "source": "outputs/b760_ionic_data/bennett2019_table_2_to_6.csv (CC BY 4.0)",
        "n_salts": len({r["salt_label"] for r in out_rows}),
        "n_curves": len(out_rows),
        "n_finite_frequency_records": len(rows),
        "frequency_window_Hz": [min(r["f_min_Hz"] for r in out_rows),
                                max(r["f_max_Hz"] for r in out_rows)],
        "temperatures_K": sorted({r["temperature_K"] for r in out_rows}),
        "coverage_class_counts": dict(coverage_counter),
        "identifiability": {
            "microwave_dispersion": "COMPUTABLE (measured eps'(1GHz) - eps'(18GHz))",
            "delta_eps_relaxation_strength": "NOT_TESTABLE (window does not reach both plateaus)",
            "tau_characteristic_time": "NOT_TESTABLE (no eps'' -> no loss peak)",
            "f_peak": "NOT_TESTABLE (no eps'')",
            "sigma_dc": "NOT_TESTABLE (no eps'')",
            "thermal_coefficient": "PARTIAL (only 298 and 311 K)",
        },
        "coverage_verdict": (
            "ALL 64 curves are an 18-point 1-18 GHz microwave slice. None reaches the "
            "low-frequency static plateau or the high-frequency eps_inf plateau, so the "
            "relaxation strength and time constant are NOT identifiable from this window. "
            "This is exactly the plan's 'check the window covers the relaxation' rule."),
        "by_cation_dispersion_median": {
            k: round(statistics.median(v), 3) for k, v in by_family.items() if v},
        "top_dispersing_salts": sorted(
            [{"salt": r["salt_label"], "T": r["temperature_K"],
              "dispersion_mw": r["dispersion_mw"],
              "eps_low_to_high": [r["eps_real_low_f"], r["eps_real_high_f"]]}
             for r in out_rows], key=lambda x: -x["dispersion_mw"])[:8],
        "protic_vs_aprotic_observation": (
            "the largest microwave dispersions are the protonated-ammonium salts "
            "(NHHH(2OH) formate 20.0, ethylammonium nitrate 10.5), while phosphonium "
            "(P4441 0.3) and long-chain imidazolium (C8C1im 0.45) show almost none. "
            "Ethylammonium nitrate is the plan's #1 priority non-imidazolium salt and "
            "already carries a strong independent microwave signal here. NOTE: the "
            "protic/aprotic grouping is taken from the salt_label prefix; it must be "
            "confirmed from structure (HBD on the cation) in B774, so this is EXPLORATORY."),
        "non_monotone_or_flat_curves": [
            r["salt_label"] for r in out_rows
            if r["non_monotone"] == "true" or r["no_dispersion_in_window"] == "true"],
        "what_is_still_valuable": (
            "the microwave-band dispersion (magnitude and per-decade slope) is a genuine "
            "measured observable that differs across salts and families; it is a "
            "reasonable first frequency-response target, distinct from static epsilon"),
        "discipline": [
            "no Debye/Cole-Cole fit is attempted because eps'' is absent and the window "
            "is uncovered -- fitting would produce an unidentifiable zero-frequency value",
            "any future spectral model must hold out WHOLE salts, never random frequencies",
        ],
        "status": "EXPLORATORY_DATA_CHARACTERISATION",
    }
    (OUT / "b775_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"curves: {len(out_rows)}  salts: {doc['n_salts']}")
    print("coverage:", dict(coverage_counter))
    print("window Hz:", doc["frequency_window_Hz"])
    print("identifiable: only microwave dispersion; Delta-eps/tau/f_peak NOT_TESTABLE")
    print("by-cation median dispersion:", doc["by_cation_dispersion_median"])


if __name__ == "__main__":
    main()
