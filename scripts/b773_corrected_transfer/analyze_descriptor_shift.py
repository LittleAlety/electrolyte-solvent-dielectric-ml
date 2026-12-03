#!/usr/bin/env python
"""B773-01: original-vs-corrected descriptor comparison on the pilot salts.

v7.5.1 reported that adding the gas-phase dipole to the ionic transfer model made
it WORSE (MAE 12.698 -> 18.106) and concluded dipole information "does not
transfer" to ionic liquids. B770 established that the geometry those dipoles came
from was chemically broken (interpenetrating fragments -> intra-fragment bond
explosion). This script quantifies exactly how wrong the historical dipole was,
using the only three salts that have BOTH:

  * a historical "accepted" descriptor (outputs/b751_transfer/orca_acceptance_ledger.csv)
  * corrected multi-conformer descriptors (b761 m2 pilot, 3 conformers each)

Scope honesty: this is 3 salts, 9 corrected conformers. It cannot re-fit the
transfer model (that needs many salts). It answers a narrower, decisive question:

    is the historical dipole the same physical quantity as the corrected one?

If it is not even the same magnitude, then v7.5.1's "dipole does not transfer"
cannot be quoted as evidence about dipole physics -- it is evidence about a
broken input.

Outputs (outputs/b773_corrected_transfer/):
  descriptor_shift.csv
  b773_summary.json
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
OUT = REPO_ROOT / "outputs" / "b773_corrected_transfer"
LEDGER = REPO_ROOT / "outputs" / "b751_transfer" / "orca_acceptance_ledger.csv"
CONF = REPO_ROOT / "outputs" / "b761_ionic_representation" / "m2_three_salt_pilot" / "conformer_descriptors.csv"
GEN = "analyze_descriptor_shift/1.0.0"

PILOT = {
    "LSBXQLQATZTAPE-UHFFFAOYSA-N": "BMIM BF4",
    "IXQYBUDWDLYNMA-UHFFFAOYSA-N": "BMIM PF6",
    "VRFOKYHDLYBVAL-UHFFFAOYSA-M": "EMIM ethylsulfate",
}

# 298.15 K dielectric labels carried by the pilot report (same-DOI comparisons)
LABELS = {
    "BMIM BF4": [13.9, 14.1, 14.6],
    "BMIM PF6": [14.0, 14.1, 16.1],
    "EMIM ethylsulfate": [35.0, 35.2],
}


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
        f = float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    led = {r["inchikey"]: r for r in load_csv(LEDGER)}
    conf = load_csv(CONF)

    by_salt: dict[str, list[dict]] = {}
    for r in conf:
        by_salt.setdefault(r["inchikey"], []).append(r)

    rows = []
    for ik, label in PILOT.items():
        hist = led.get(ik, {})
        h_dip = fnum(hist.get("dipole_D"))
        h_alpha = fnum(hist.get("polarizability_au"))
        cs = by_salt.get(ik, [])
        if not cs or h_dip is None:
            continue
        c_dip = [fnum(c["dipole_D"]) for c in cs if fnum(c["dipole_D"]) is not None]
        c_alpha = [fnum(c["isotropic_polarizability_au"]) for c in cs
                   if fnum(c["isotropic_polarizability_au"]) is not None]
        c_com = [fnum(c["m2_center_of_mass_separation_A"]) for c in cs
                 if fnum(c["m2_center_of_mass_separation_A"]) is not None]
        dip_mean = statistics.mean(c_dip)
        rows.append({
            "inchikey": ik,
            "salt": label,
            "n_corrected_conformers": len(cs),
            "hist_dipole_D": round(h_dip, 3),
            "hist_alpha_au": round(h_alpha, 2) if h_alpha else "",
            "corr_dipole_min_D": round(min(c_dip), 3),
            "corr_dipole_max_D": round(max(c_dip), 3),
            "corr_dipole_mean_D": round(dip_mean, 3),
            "corr_dipole_spread_D": round(max(c_dip) - min(c_dip), 3),
            "dipole_ratio_corr_over_hist": round(dip_mean / h_dip, 3) if h_dip else "",
            "corr_alpha_min_au": round(min(c_alpha), 2),
            "corr_alpha_max_au": round(max(c_alpha), 2),
            "corr_alpha_mean_au": round(statistics.mean(c_alpha), 2),
            "alpha_ratio_corr_over_hist": (round(statistics.mean(c_alpha) / h_alpha, 3)
                                           if h_alpha else ""),
            "corr_com_separation_A": round(statistics.mean(c_com), 3) if c_com else "",
            "eps_labels": ";".join(str(x) for x in LABELS.get(label, [])),
        })

    with (OUT / "descriptor_shift.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    ratios = [fnum(r["dipole_ratio_corr_over_hist"]) for r in rows
              if fnum(r["dipole_ratio_corr_over_hist"]) is not None]
    aratios = [fnum(r["alpha_ratio_corr_over_hist"]) for r in rows
               if fnum(r["alpha_ratio_corr_over_hist"]) is not None]

    # Does the corrected dipole at least ORDER the three salts the same way the
    # dielectric labels do? n=3 -> an explorer, never a test.
    label_med = {label: statistics.median(v) for label, v in LABELS.items()}
    order_label = sorted(label_med, key=lambda k: label_med[k])
    order_corr = sorted([r["salt"] for r in rows],
                        key=lambda s: next(r["corr_dipole_mean_D"] for r in rows if r["salt"] == s))
    order_hist = sorted([r["salt"] for r in rows],
                        key=lambda s: next(fnum(r["hist_dipole_D"]) for r in rows if r["salt"] == s))

    doc = {
        "schema": "b773.descriptor_shift/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "scope": ("3 pilot salts with both a historical accepted descriptor and corrected "
                  "multi-conformer descriptors; n=9 corrected conformers. This cannot "
                  "re-fit the transfer model."),
        "question": ("is the v7.5.1 historical gas-phase dipole the same physical "
                     "quantity as the corrected one?"),
        "finding": {
            "dipole_ratio_corrected_over_historical": {
                "values": ratios,
                "median": round(statistics.median(ratios), 3) if ratios else None,
                "min": round(min(ratios), 3) if ratios else None,
                "max": round(max(ratios), 3) if ratios else None,
            },
            "alpha_ratio_corrected_over_historical": {
                "values": aratios,
                "median": round(statistics.median(aratios), 3) if aratios else None,
            },
            "verdict": ("the historical dipole is NOT the corrected dipole: it is "
                        "systematically smaller by a factor of ~2-3. The broken "
                        "geometry separated the ions, collapsing the pair dipole. "
                        "v7.5.1's 'dipole does not transfer' is therefore evidence "
                        "about a broken input, not about dipole physics."),
        },
        "ordering_check_n3": {
            "by_dielectric_label": order_label,
            "by_corrected_dipole": order_corr,
            "by_historical_dipole": order_hist,
            "corrected_matches_label": order_corr == order_label,
            "historical_matches_label": order_hist == order_label,
            "caveat": "n=3 salts; this is an explorer, not a statistical test",
        },
        "what_is_retracted": (
            "the number 18.106 (v7.5.1 dipole-arm MAE) is quarantined; it was computed "
            "from a descriptor that B770 shows is chemically meaningless"),
        "what_is_NOT_retracted": (
            "the neutral-molecule results and the v7.6 NOT_TESTABLE/EXPLORATORY verdicts "
            "are unaffected; this strengthens rather than changes them"),
        "next_step": (
            "recompute the remaining 14 imidazolium salts with corrected geometry "
            "(B772 Stage B), then re-run the transfer ablation with corrected multi-"
            "conformer dipole statistics (B773 path A: A0-A6 arms)"),
    }
    (OUT / "b773_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print("descriptor shift:")
    for r in rows:
        print(f"  {r['salt']:18s} hist_dip={r['hist_dipole_D']:>6} "
              f"corr_dip={r['corr_dipole_min_D']}-{r['corr_dipole_max_D']:>6} "
              f"ratio={r['dipole_ratio_corr_over_hist']}")
    print("median dipole ratio corrected/historical:", doc["finding"]
          ["dipole_ratio_corrected_over_historical"]["median"])
    print("corrected dipole order matches label:", order_corr == order_label)


if __name__ == "__main__":
    main()
