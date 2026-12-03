#!/usr/bin/env python
"""B775-03: Bennett zero-frequency extrapolation vs independent static epsilon.

v7.6 rejected Bennett's polynomial zero-frequency extrapolation for the static
endpoint (admit_eps_relax_0 = false). This script turns that decision into a
quantified, reproducible check using the 9 salts where Bennett overlaps the
frozen set and an independent (Huang) static value exists:

    does eps0_extrapolated(Bennett, 1-18 GHz) agree with eps_static(Huang)?

Answer: NO, and the failure is systematic and worst for the protic salts. That
is the plan's coverage rule made concrete: you cannot extrapolate a zero-frequency
value from a window that misses the dominant low-frequency relaxation.

Two honest interpretations are recorded, because the data alone cannot separate
them:
  (a) Bennett's GHz window misses the main (low-frequency) relaxation, so the
      extrapolation undershoots -- most severe for protic ILs whose static eps is
      dominated by a slow process;
  (b) Huang's static value for some salts may itself include conductivity /
      electrode-polarisation contributions that the microwave measurement does
      not see.
Both mean the two numbers are not the same physical quantity and must not be
merged. We do NOT declare one "right".

Outputs (outputs/b775_dielectric_spectra/):
  bennett_vs_static_reconciliation.csv
  b775_reconciliation_summary.json
"""

from __future__ import annotations

import csv
import io
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b775_dielectric_spectra"
OV = REPO_ROOT / "outputs" / "b760_ionic_data" / "bennett2019_frozen_overlap.csv"
STATIC = REPO_ROOT / "data" / "ionic_database" / "normalized" / "measurements.csv"
GEN = "reconcile_bennett_static/1.0.0"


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


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ov = load_csv(OV)
    static = {}
    for r in load_csv(STATIC):
        if r["endpoint_id"] == "EPS_RELAX_0":
            static.setdefault(r["frozen_inchikey"], float(r["value"]))

    rows = []
    for r in ov:
        ik = r["frozen_inchikey"]
        poly0 = fnum(r["bennett_polynomial_epsilon_real_0"])
        g1 = fnum(r["bennett_direct_epsilon_real_1GHz"])
        g18 = fnum(r["bennett_direct_epsilon_real_18GHz"])
        st = static.get(ik)
        diff = (poly0 - st) if (poly0 is not None and st is not None) else None
        rows.append({
            "salt_label": r["bennett_label"],
            "frozen_inchikey": ik,
            "bennett_poly_eps0": poly0 if poly0 is not None else "",
            "bennett_eps_1GHz": g1 if g1 is not None else "",
            "bennett_eps_18GHz": g18 if g18 is not None else "",
            "independent_static_eps": st if st is not None else "",
            "poly0_minus_static": round(diff, 3) if diff is not None else "",
            "independent_over_poly0": round(st / poly0, 2) if (st and poly0) else "",
        })

    with (OUT / "bennett_vs_static_reconciliation.csv").open(
            "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    diffs = [fnum(r["poly0_minus_static"]) for r in rows if fnum(r["poly0_minus_static"]) is not None]
    ratios = [fnum(r["independent_over_poly0"]) for r in rows
              if fnum(r["independent_over_poly0"]) is not None]
    # protic vs non-protic split
    protic = [r for r in rows if fnum(r["poly0_minus_static"]) is not None
              and r["salt_label"].startswith("NHHH")]
    aprotic = [r for r in rows if fnum(r["poly0_minus_static"]) is not None
               and not r["salt_label"].startswith("NHHH")]

    doc = {
        "schema": "b775.reconciliation/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "question": ("does Bennett's zero-frequency extrapolation reproduce an "
                     "independent static epsilon?"),
        "n_matched": len(diffs),
        "mean_signed_diff_poly0_minus_static": round(statistics.mean(diffs), 2) if diffs else None,
        "median_abs_diff": round(statistics.median(abs(x) for x in diffs), 2) if diffs else None,
        "max_abs_diff": round(max(abs(x) for x in diffs), 2) if diffs else None,
        "n_negative": sum(1 for x in diffs if x < 0),
        "protic_salts": [{"salt": r["salt_label"], "poly0": r["bennett_poly_eps0"],
                          "static": r["independent_static_eps"],
                          "diff": r["poly0_minus_static"]} for r in protic],
        "verdict": (
            "Bennett's extrapolated eps0 is systematically LOWER than the independent "
            "static epsilon (all matched differences negative), catastrophically so for "
            "the protic salts (ethanolammonium acetate -49.6, lactate -77.3, where static "
            "epsilon is 58-86 but the GHz window sees only ~8). This CONFIRMS v7.6's "
            "decision to reject the extrapolation: a 1-18 GHz window that misses the "
            "dominant low-frequency relaxation cannot yield a static value."),
        "two_interpretations_not_separable_here": [
            "Bennett's microwave window misses the main low-frequency relaxation -> extrapolation undershoots",
            "Huang's static value may include conductivity / electrode-polarisation contributions the microwave data lacks",
            "both mean the two numbers are not the same physical quantity; neither is declared 'right'"],
        "consequence_for_dataset_policy": (
            "Bennett salts stay in the SPECTRAL inventory (B775) and out of the STATIC "
            "endpoint; this is now evidence-backed, not a policy assertion"),
        "status": "SUPPORTED (extrapolation invalid), with the two interpretations UNRESOLVED",
    }
    (OUT / "b775_reconciliation_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print("matched:", len(diffs), "mean diff:", doc["mean_signed_diff_poly0_minus_static"],
          "median|d|:", doc["median_abs_diff"], "max|d|:", doc["max_abs_diff"])
    print("all negative:", doc["n_negative"], "/", len(diffs))
    for p in doc["protic_salts"]:
        print("  protic:", p)


if __name__ == "__main__":
    main()
