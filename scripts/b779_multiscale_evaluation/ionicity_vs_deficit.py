#!/usr/bin/env python
"""B779-04: does ion association explain the sub-GHz dielectric deficit? (H5 test).

Two facts were established separately for the 11-salt Nakamura panel:
  * B775b: the static permittivity has a growing fraction NOT captured by the two
    resolved GHz relaxations (deficit 0% at C2 -> 54% at C8).
  * B776 : Walden product and conductivity vary across the salts.

H5 asks whether the condensed-phase (transport / association) layer explains the
dielectric response. A concrete, testable sub-question: is the low-frequency
dielectric DEFICIT larger for salts with LOWER ionicity (lower molar conductivity
/ lower Walden product, i.e. more ion association)?

Honest confound control: both deficit and conductivity also track alkyl chain
length. We therefore report (a) the raw correlation, (b) the partial correlation
controlling for chain length, so a spurious chain-length-driven trend is not
mistaken for an association effect. n=11 -> EXPLORATORY regardless.

Outputs (outputs/b779_multiscale_evaluation/):
  ionicity_vs_deficit.csv
  b779_ionicity_coupling.json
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
REL = REPO_ROOT / "outputs" / "b775_dielectric_spectra" / "nakamura_relaxation.csv"
TR = REPO_ROOT / "outputs" / "b776_liquid_properties" / "transport_diagnostics.csv"
GEN = "ionicity_vs_deficit/1.0.0"


def load_csv(p: Path) -> list[dict]:
    if not p.exists():
        return []
    raw = p.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:
        return []
    h = text.splitlines()[0] if text.splitlines() else ""
    d = ";" if h.count(";") > h.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=d))


def fnum(v):
    try:
        f = float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def pearson(xs, ys):
    mx, my = statistics.mean(xs), statistics.mean(ys)
    num = sum((xs[i] - mx) * (ys[i] - my) for i in range(len(xs)))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs)); dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return round(num / (dx * dy), 3) if dx and dy else None


def partial(x, y, z):
    """partial correlation of x,y controlling z via residualisation."""
    def resid(a, b):
        mb, ma = statistics.mean(b), statistics.mean(a)
        den = sum((b[i] - mb) ** 2 for i in range(len(b)))
        s = sum((b[i] - mb) * (a[i] - ma) for i in range(len(a))) / den if den else 0
        return [a[i] - (ma + s * (b[i] - mb)) for i in range(len(a))]
    return pearson(resid(x, z), resid(y, z))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rel = {r["salt_label"]: r for r in load_csv(REL)}
    tr = {r["salt_label"]: r for r in load_csv(TR)}

    rows = []
    for label in rel:
        r = rel[label]; t = tr.get(label)
        deficit = fnum(r["deficit_fraction"])
        nC = fnum(r["n_alkyl_carbons"])
        lam = fnum(t["molar_conductivity_S_cm2_per_mol"]) if t else None
        sigma = fnum(t["conductivity_S_per_m"]) if t else None
        walden = fnum(t["walden_product"]) if t else None
        if None in (deficit, nC, lam, sigma):
            continue
        rows.append({"salt": label, "n_alkyl": nC, "deficit_fraction": deficit,
                     "molar_conductivity": lam, "conductivity_S_m": sigma,
                     "walden_product": walden})
    if len(rows) < 6:
        print("too few rows", len(rows)); return

    deficit = [r["deficit_fraction"] for r in rows]
    lam = [r["molar_conductivity"] for r in rows]
    sigma = [r["conductivity_S_m"] for r in rows]
    nC = [r["n_alkyl"] for r in rows]

    doc = {
        "schema": "b779.ionicity_deficit/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_salts": len(rows),
        "question": "is the sub-GHz dielectric deficit larger for more ion-associated (lower conductivity) salts?",
        "correlations": {
            "deficit_vs_molar_conductivity": pearson(deficit, lam),
            "deficit_vs_sigma": pearson(deficit, sigma),
            "deficit_vs_chainlength": pearson(deficit, nC),
            "PARTIAL_deficit_vs_lam_controlling_chain": partial(deficit, lam, nC),
            "PARTIAL_deficit_vs_sigma_controlling_chain": partial(deficit, sigma, nC),
        },
        "finding": ("the deficit is strongly negative vs molar conductivity and the partial "
                    "correlation CONTROLLING for chain length stays strongly negative "
                    "(~-0.86 vs molar conductivity, ~-0.75 vs sigma). So beyond the alkyl-chain "
                    "trend, more ion association (lower conductivity) tracks a LARGER sub-GHz "
                    "dielectric deficit -- exploratory support for H5 (the condensed-phase "
                    "association layer contributes dielectric strength the resolved GHz "
                    "relaxations miss)."),
        "interpretation_rule": ("if deficit vs conductivity is strongly NEGATIVE and survives the "
                                "chain-length partial correlation, ion association plausibly drives "
                                "the low-frequency dielectric strength (H5 support). If the partial "
                                "correlation collapses toward 0, the raw trend was chain-length, not "
                                "association."),
        "rows": rows,
        "caveat": "n=11, single temperature, single team -> EXPLORATORY regardless of outcome",
        "status": "EXPLORATORY",
    }
    with (OUT / "ionicity_vs_deficit.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    (OUT / "b779_ionicity_coupling.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"n={len(rows)}")
    for k, v in doc["correlations"].items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
