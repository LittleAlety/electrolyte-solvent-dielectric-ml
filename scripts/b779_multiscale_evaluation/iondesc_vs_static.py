#!/usr/bin/env python
"""B779-06: ion-descriptor vs static-epsilon univariate correlations (21 salts).

The plan's descriptor motivation for cation/anion SIZE ASYMMETRY A_V is: "does the
size difference between cation and anion relate to liquid packing and response?".
B779b tested this at the MODEL level (L0 vs L0+ion-level, gain 0.217, CI straddling
zero). This adds the CORRELATION level: for the 21 explicit-ion salts that have both
B774 descriptors and a static epsilon, correlate each ion-level descriptor with the
static permittivity, and also report the partial correlation controlling for MW (a
size confound), so a spurious "bigger molecule" trend is not read as a packing effect.

n=21 -> EXPLORATORY; univariate only; no causal claim.

Outputs (outputs/b779_multiscale_evaluation/):
  iondesc_vs_static_eps.csv
  b779_iondesc_corr.json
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
OUT = REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
DESC = REPO_ROOT / "outputs" / "b774_ionic_descriptors" / "ionic_multiscale_descriptors_v77.csv"
LAB = REPO_ROOT / "data" / "ionic_database" / "normalized" / "measurements.csv"
GEN = "iondesc_corr/1.0.0"

FEATURES = ["size_asymmetry_AV", "cat_vol_vdw_A3", "an_vol_vdw_A3", "vol_ratio_cat_over_an",
            "mw_ratio_cat_over_an", "charge_density_cat", "charge_density_an",
            "total_hbd", "total_hba", "total_rot", "cat_tpsa", "an_tpsa"]


def load_csv(p: Path) -> list[dict]:
    if not p.exists():
        return []
    raw = p.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc); break
        except UnicodeDecodeError:
            continue
    else:
        return []
    h = text.splitlines()[0] if text.splitlines() else ""
    d = ";" if h.count(";") > h.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=d))


def fnum(v):
    try:
        f = float(v); return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def pearson(x, y):
    mx, my = statistics.mean(x), statistics.mean(y)
    num = sum((x[i] - mx) * (y[i] - my) for i in range(len(x)))
    dx = math.sqrt(sum((a - mx) ** 2 for a in x)); dy = math.sqrt(sum((b - my) ** 2 for b in y))
    return round(num / (dx * dy), 3) if dx and dy else None


def partial(x, y, z):
    def resid(a, b):
        mb, ma = statistics.mean(b), statistics.mean(a)
        den = sum((b[i] - mb) ** 2 for i in range(len(b)))
        s = sum((b[i] - mb) * (a[i] - ma) for i in range(len(a))) / den if den else 0
        return [a[i] - (ma + s * (b[i] - mb)) for i in range(len(a))]
    return pearson(resid(x, z), resid(y, z))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    desc = {r["inchikey"]: r for r in load_csv(DESC)}
    labs = {}
    for r in load_csv(LAB):
        if r["endpoint_id"] == "EPS_RELAX_0":
            labs.setdefault(r["frozen_inchikey"], float(r["value"]))

    rows = []
    for ik, d in desc.items():
        if ik not in labs:
            continue
        rec = {"inchikey": ik, "name": d["name"], "eps_static": labs[ik],
               "mw": fnum(d.get("cat_mw")) or 0}
        ok = True
        for f in FEATURES:
            v = fnum(d.get(f))
            if v is None:
                ok = False; break
            rec[f] = v
        if ok:
            rows.append(rec)
    if len(rows) < 8:
        print("too few rows", len(rows)); return

    eps = [r["eps_static"] for r in rows]
    mw = [r["mw"] for r in rows]
    corr = {}
    for f in FEATURES:
        x = [r[f] for r in rows]
        corr[f] = {"r": pearson(x, eps), "partial_r_controlling_mw": partial(x, eps, mw)}

    with (OUT / "iondesc_vs_static_eps.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["inchikey", "name", "eps_static"] + FEATURES)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in w.fieldnames})

    # strongest features
    ranked = sorted([(f, v["r"]) for f, v in corr.items() if v["r"] is not None],
                    key=lambda t: -abs(t[1]))
    doc = {
        "schema": "b779.iondesc_corr/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_salts": len(rows),
        "correlations": corr,
        "ranked_by_abs_r": ranked,
        "A_V_question": ("size asymmetry A_V vs static eps: r=%s, partial(controlling MW)=%s. "
                         "This is the plan's explicit A_V hypothesis at correlation level."
                         % (corr["size_asymmetry_AV"]["r"], corr["size_asymmetry_AV"]["partial_r_controlling_mw"])),
        "caveats": ["n=21; univariate; no causal claim",
                    "many features co-vary with size (MW); partial correlation shown to control it",
                    "static eps is one number per salt; ~1 unit cross-team spread (B779c) limits precision"],
        "status": "EXPLORATORY",
    }
    (OUT / "b779_iondesc_corr.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"n_salts={len(rows)}")
    print("A_V vs eps: r=%s partial=%s" % (corr["size_asymmetry_AV"]["r"],
                                            corr["size_asymmetry_AV"]["partial_r_controlling_mw"]))
    print("top |r|:", ranked[:6])


if __name__ == "__main__":
    main()
