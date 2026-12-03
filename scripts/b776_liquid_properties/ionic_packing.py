#!/usr/bin/env python
"""B776-06: ionic-liquid PACKING characterisation from the expanded V_m corpus.

Uses the 700 archive-derived ionic molar volumes (+ their formulas) to characterise
liquid packing at scale: heavy-atom count, molar volume per heavy atom (a compactness
proxy), and density distribution overall and by anion family. This turns the archive
V_m asset into a usable physical characterisation of ~700 ionic liquids, well beyond
the ~33 in the local subset.

Outputs (outputs/b776_liquid_properties/):
  ionic_packing_characterisation.json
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
GEN = "ionic_packing/1.0.0"
TOK = re.compile(r"([A-Z][a-z]?)(\d*)")
ANIONS = ["tetrafluoroborate", "hexafluorophosphate", "bis(trifluoromethylsulfonyl)imide",
          "trifluoromethanesulfonate", "ethyl sulfate", "ethylsulfate", "hydrogen sulfate",
          "diethyl phosphate", "dimethylphosphate", "dicyanamide", "thiocyanate",
          "bromide", "chloride", "iodide", "nitrate", "acetate", "methanesulfonate", "lactate"]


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
        return float(v)
    except (TypeError, ValueError):
        return None


def heavy_atoms(formula: str) -> int | None:
    if not formula:
        return None
    total = 0; pos = 0; n = 0
    for m in TOK.finditer(formula):
        if m.start() != pos and pos != 0:
            return None
        sym, cnt = m.group(1), m.group(2)
        if sym == "H":
            pos = m.end(); n += 1; continue
        total += (int(cnt) if cnt else 1)
        pos = m.end(); n += 1
    return total if n and total > 0 else None


def anion_of(name: str) -> str:
    low = (name or "").lower()
    for a in ANIONS:
        if a in low:
            return a
    return "other"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = load_csv(OUT / "ionic_molar_volume_expanded.csv")
    recs = []
    for r in rows:
        vm = fnum(r["molar_volume_cm3_mol"]); rho = fnum(r["density_kg_m3"])
        ha = heavy_atoms(r.get("formula", ""))
        if vm is None or rho is None or not ha:
            continue
        recs.append({"name": r["name"], "vm": vm, "rho": rho, "heavy": ha,
                     "vm_per_heavy": vm / ha, "family": anion_of(r["name"])})
    if not recs:
        print("no records"); return

    vm = [r["vm"] for r in recs]
    rho = [r["rho"] for r in recs]
    vph = [r["vm_per_heavy"] for r in recs]
    by_fam = defaultdict(list)
    for r in recs:
        by_fam[r["family"]].append(r["vm_per_heavy"])
    fam_summary = {k: {"n": len(v), "median_Vm_per_heavy": round(statistics.median(v), 2)}
                   for k, v in sorted(by_fam.items()) if len(v) >= 5}

    doc = {
        "schema": "b776.packing/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_molecules": len(recs),
        "molar_volume_cm3_mol": {"median": round(statistics.median(vm), 1),
                                 "min": round(min(vm), 1), "max": round(max(vm), 1)},
        "density_kg_m3": {"median": round(statistics.median(rho), 1),
                          "p10": round(sorted(rho)[int(0.1 * (len(rho) - 1))], 1),
                          "p90": round(sorted(rho)[int(0.9 * (len(rho) - 1))], 1)},
        "Vm_per_heavy_atom": {"median": round(statistics.median(vph), 2),
                              "min": round(min(vph), 2), "max": round(max(vph), 2)},
        "Vm_per_heavy_by_anion_family": fam_summary,
        "characterisation": ("across ~%d ionic liquids, density clusters near %.0f kg/m3 "
                             "(10-90%% span %.0f-%.0f) and V_m per heavy atom clusters near "
                             "%.1f cm3/mol/atom -- i.e. ionic liquids occupy a fairly narrow "
                             "packing range despite very different compositions, a useful "
                             "baseline for later packing-based descriptors"
                             % (len(recs), statistics.median(rho),
                                sorted(rho)[int(0.1 * (len(rho) - 1))],
                                sorted(rho)[int(0.9 * (len(rho) - 1))],
                                statistics.median(vph))),
        "caveats": ["formula-parsed heavy atom count; unusual formulas skipped",
                    "density/V_m at ~298 K; single temperature",
                    "expanded corpus is property (density/RI), NOT dielectric"],
        "status": "CHARACTERISATION",
    }
    (OUT / "ionic_packing_characterisation.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"n={doc['n_molecules']} Vm_med={doc['molar_volume_cm3_mol']['median']} "
          f"rho_med={doc['density_kg_m3']['median']} Vm/heavy_med={doc['Vm_per_heavy_atom']['median']}")
    print("Vm/heavy by family:", fam_summary)


if __name__ == "__main__":
    main()
