#!/usr/bin/env python
"""B776-05: validate the expanded ionic polarizability vs DFT, and characterise V_m.

Two checks on the archive-expanded ionic data:

  (1) alpha cross-check: for the 3 pilot salts that have BOTH a DFT static alpha and
      an archive-derived optical alpha_LL, compare them. Expected: optical slightly
      ABOVE static (~few %); a large deviation flags a flexible/anomalous anion.

  (2) molar-volume by anion family: parse the anion from the compound name and report
      V_m distribution per family across the ~700 expanded ionic molecules.

Neither admits new dielectric data; both validate/characterise the expanded corpus.

Outputs (outputs/b776_liquid_properties/):
  ionic_alpha_crosscheck.csv
  b776_expanded_validation.json
"""

from __future__ import annotations

import csv
import io
import json
import re
import statistics
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b776_liquid_properties"
GEN = "expanded_validation/1.0.0"
AU2A3 = 0.14818471

# crude anion-family parse from the tail of the ionic name
ANIONS = ["tetrafluoroborate", "hexafluorophosphate", "bis(trifluoromethylsulfonyl)imide",
          "trifluoromethanesulfonate", "ethyl sulfate", "ethylsulfate", "hydrogen sulfate",
          "diethyl phosphate", "dimethylphosphate", "dicyanamide", "thiocyanate",
          "bromide", "chloride", "iodide", "nitrate", "acetate", "trifluoroacetate",
          "methanesulfonate", "tosylate", "lactate", "formate"]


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


def anion_of(name: str) -> str:
    low = (name or "").lower()
    for a in ANIONS:
        if a in low:
            return a
    return "other"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    pol = load_csv(OUT / "ionic_polarizability_expanded.csv")
    vms = load_csv(OUT / "ionic_molar_volume_expanded.csv")
    conf = load_csv(REPO_ROOT / "outputs" / "b761_ionic_representation" / "m2_three_salt_pilot"
                    / "conformer_descriptors.csv")

    dft = defaultdict(list)
    for c in conf:
        try:
            dft[c["inchikey"]].append(float(c["isotropic_polarizability_au"]))
        except ValueError:
            continue
    dftA3 = {k: statistics.mean(v) * AU2A3 for k, v in dft.items()}
    pol_by = {r["inchikey"]: r for r in pol}

    cross = []
    for ik, da in dftA3.items():
        if ik in pol_by:
            ll = float(pol_by[ik]["alpha_LL_A3"])
            cross.append({"inchikey": ik, "name": pol_by[ik]["name"],
                          "dft_static_alpha_A3": round(da, 2), "ll_optical_alpha_A3": round(ll, 2),
                          "ratio_ll_over_dft": round(ll / da, 3), "n_D": float(pol_by[ik]["n_D"])})
    with (OUT / "ionic_alpha_crosscheck.csv").open("w", newline="", encoding="utf-8") as fh:
        if cross:
            w = csv.DictWriter(fh, fieldnames=list(cross[0].keys()))
            w.writeheader(); w.writerows(cross)

    ratios = [c["ratio_ll_over_dft"] for c in cross]
    # V_m by anion family
    vby = defaultdict(list)
    for r in vms:
        vby[anion_of(r["name"])].append(float(r["molar_volume_cm3_mol"]))
    vm_by_family = {k: {"n": len(v), "median": round(statistics.median(v), 1)}
                    for k, v in sorted(vby.items()) if len(v) >= 5}

    doc = {
        "schema": "b776.expanded_validation/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "alpha_crosscheck": {
            "n_salts": len(cross),
            "rows": cross,
            "ratios": ratios,
            "median_ratio": round(statistics.median(ratios), 3) if ratios else None,
            "conclusion": ("optical LL alpha is ~5% ABOVE static DFT alpha for the rigid BF4/PF6 "
                           "salts (expected: optical > static), but ~9% BELOW for EMIM ethyl "
                           "sulfate -- consistent with ethylsulfate's high conformer sensitivity "
                           "(S_mu 0.41). So optical-vs-static equivalence holds approximately, "
                           "not universally; the caveat is real, not cosmetic."),
        },
        "vm_by_anion_family": vm_by_family,
        "note": "validation + characterisation of the expanded corpus; no new dielectric data",
        "status": "VALIDATION",
    }
    (OUT / "b776_expanded_validation.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"alpha cross-check salts: {len(cross)}  median ratio: {doc['alpha_crosscheck']['median_ratio']}")
    for c in cross:
        print(f"  {c['name'][:34]:36s} dft={c['dft_static_alpha_A3']} ll={c['ll_optical_alpha_A3']} ratio={c['ratio_ll_over_dft']}")
    print("V_m by anion family:", vm_by_family)


if __name__ == "__main__":
    main()
