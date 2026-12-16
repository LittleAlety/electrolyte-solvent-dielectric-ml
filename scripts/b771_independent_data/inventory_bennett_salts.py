#!/usr/bin/env python
"""B771-01: independent ionic-data inventory from Bennett 2019 (non-imidazolium).

v7.6 mapped only the 9 Bennett salts that overlap the frozen 27. The plan's actual
need is the OPPOSITE: the many non-imidazolium salts that are NOT in the frozen set.
Bennett 2019 measures 64 salts across phosphonium, pyrrolidinium, pyridinium,
ammonium, choline, sulfonium and protic-ammonium families -- exactly the
"fix the anion, vary the cation" design the plan asks for.

This script builds an honest inventory:
  * every Bennett salt classified into a cation/anion family
  * which overlap the frozen set (9) vs which are NEW independent salts
  * how many of the NEW ones are non-imidazolium
  * the NTf2 fixed-anion cross-family series (the controlled comparison)
  * the availability probe results, so no expansion is overstated

It does NOT claim static epsilon: Bennett's zero-frequency values are polynomial
extrapolations that v7.6 rejected (admit_eps_relax_0 = false), and this inventory
keeps them out of the static endpoint. These salts are an INDEPENDENT SPECTRAL
inventory for B775, not a static-label expansion.

Outputs (outputs/b771_independent_data/):
  bennett_salt_inventory.csv
  b771_inventory_summary.json
"""

from __future__ import annotations

import csv
import io
import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b771_independent_data"
BEN = REPO_ROOT / "outputs" / "b760_ionic_data" / "bennett2019_table_2_to_6.csv"
OVERLAP = REPO_ROOT / "outputs" / "b760_ionic_data" / "bennett2019_frozen_overlap.csv"
GEN = "inventory_bennett_salts/1.0.0"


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


def classify(label: str) -> tuple[str, str]:
    parts = label.split()
    cat = parts[0] if parts else ""
    low = cat.lower()
    if low.endswith("im"):
        fam = "imidazolium"
    elif "pyrr" in low:
        fam = "pyrrolidinium"
    elif low.endswith("pip"):
        fam = "piperidinium"
    elif low.endswith("py") or "mepy" in low:
        fam = "pyridinium"
    elif low.startswith("ap") or (low.startswith("p") and any(ch.isdigit() for ch in low)):
        fam = "phosphonium"
    elif low.startswith("nhhh"):
        fam = "protic_ammonium"
    elif low.startswith("n") and any(ch.isdigit() for ch in low):
        fam = "ammonium"
    elif low.startswith("[ch]") or low.startswith("[ach]"):
        fam = "choline"
    elif low.startswith("s") and any(ch.isdigit() for ch in low):
        fam = "sulfonium"
    elif "dimcarb" in low:
        fam = "other"
    else:
        fam = "other"
    anion = " ".join(parts[1:]) if len(parts) > 1 else ""
    return fam, anion


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = [r for r in load_csv(BEN) if r["endpoint_id"] == "EPS_REAL_F"]
    salts = sorted({r["salt_label"] for r in rows})
    overlap_labels = {r["bennett_label"] for r in load_csv(OVERLAP)}

    inv = []
    for s in salts:
        fam, an = classify(s)
        inv.append({
            "salt_label": s,
            "cation_family": fam,
            "anion_family": an,
            "n_freq_points": sum(1 for r in rows if r["salt_label"] == s),
            "overlaps_frozen_27": "true" if s in overlap_labels else "false",
            "source_doi": "10.1016/j.molliq.2019.111571",
            "licence": "CC BY 4.0",
            "endpoint": "EPS_REAL_F (frequency-dependent real permittivity)",
        })

    with (OUT / "bennett_salt_inventory.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(inv[0].keys()))
        w.writeheader()
        w.writerows(inv)

    fam_counts = Counter(r["cation_family"] for r in inv)
    new_salts = [r for r in inv if r["overlaps_frozen_27"] == "false"]
    new_nonimid = [r for r in new_salts if r["cation_family"] != "imidazolium"]

    # fixed-anion cross-family series
    ntff2 = [r["salt_label"] for r in inv if r["anion_family"].upper() == "NTF2"]
    ntff2_fams = sorted({r["cation_family"] for r in inv if r["anion_family"].upper() == "NTF2"})

    doc = {
        "schema": "b771.bennett_inventory/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "source": "Bennett et al. 2019, 10.1016/j.molliq.2019.111571 (CC BY 4.0)",
        "n_bennett_salts": len(inv),
        "cation_family_counts": dict(fam_counts),
        "n_non_imidazolium": sum(1 for r in inv if r["cation_family"] != "imidazolium"),
        "n_overlap_frozen_27": sum(1 for r in inv if r["overlaps_frozen_27"] == "true"),
        "n_new_independent_salts": len(new_salts),
        "n_new_independent_non_imidazolium": len(new_nonimid),
        "new_non_imidazolium_by_family": dict(Counter(r["cation_family"] for r in new_nonimid)),
        "fixed_anion_ntf2_series": {
            "n_salts": len(ntff2),
            "cation_families_spanned": ntff2_fams,
            "salts": ntff2,
            "why_it_matters": ("one anion (NTf2) across phosphonium / pyrrolidinium / pyridinium / "
                               "ammonium / sulfonium / choline isolates the CATION contribution -- "
                               "the plan's 'fix anion, vary cation' controlled comparison"),
        },
        "static_epsilon_status": {
            "usable_as_static_labels": False,
            "why": ("Bennett's zero-frequency values are polynomial extrapolations that v7.6 "
                    "rejected for the static endpoint (admit_eps_relax_0 = false on all rows); "
                    "these salts are an INDEPENDENT SPECTRAL inventory for B775, not a static "
                    "label expansion. Claiming them as static epsilon would be re-labelling."),
        },
        "availability_probe": {
            "thermoml_per_doi_xml": {
                "10.1021/jp0114586": 404, "10.1021/jp0671188": 404,
                "10.1016/j.molliq.2019.111571": 404, "10.1021/jp502935t": 404,
                "10.1021/acs.jpcb.9b07914": 404, "10.1021/je101184s": 200,
                "conclusion": "only the already-used je101184s is in ThermoML; the plan's other DOIs are not"},
            "ilthermo_ilsearch": "reachable (200 JSON) but cmp=name returns cnt=0 for real ILs -- param format unresolved",
            "acs_wiley_fulltext": 403,
            "net": "no new static ionic measurement captured this round; Bennett's 64 salts are the real independent inventory, in spectral form",
        },
        "status": "EXPLORATORY",
    }
    (OUT / "b771_inventory_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"Bennett salts: {len(inv)}  non-imidazolium: {doc['n_non_imidazolium']}")
    print(f"overlap frozen 27: {doc['n_overlap_frozen_27']}  new independent: {len(new_salts)}")
    print(f"new non-imidazolium: {len(new_nonimid)}  by family: {doc['new_non_imidazolium_by_family']}")
    print(f"NTf2 fixed-anion series: {len(ntff2)} salts across {ntff2_fams}")


if __name__ == "__main__":
    main()
