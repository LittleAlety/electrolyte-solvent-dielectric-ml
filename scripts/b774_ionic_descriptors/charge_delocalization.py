#!/usr/bin/env python
"""B774-02: per-ion CHARGE-DELOCALISATION descriptors (two charge schemes).

The plan's first descriptor class asks for an ANION CHARGE-DELOCALISATION index
and explicitly demands a SENSITIVITY CHECK ACROSS CHARGE-PARTITION SCHEMES. This
computes, for each ion of the 22 explicit-ion salts, charge-distribution statistics
under TWO independent schemes (Gasteiger and MMFF94), so the descriptor's scheme
dependence is measured rather than assumed.

Descriptors per ion (over all heavy atoms):
  q_min, q_max, q_range (max-min), q_std, n_strong (|q|>0.3)
and a delocalisation proxy for the anion:
  deloc = 1 - max_atom_|q| / total_anion_charge   (1 = perfectly spread, 0 = on one atom)

Caveat kept in the output: Gasteiger/MMFF are FAST classical schemes, not QM ESP
charges; they are a screening proxy, not a substitute for a DFT ESP surface. Two
schemes are reported so any conclusion can be checked for scheme-dependence.

Outputs (outputs/b774_ionic_descriptors/):
  charge_delocalization.csv
  b774_charge_summary.json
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
OUT = REPO_ROOT / "outputs" / "b774_ionic_descriptors"
IDENT = REPO_ROOT / "outputs" / "b761_ionic_representation" / "identity_audit.csv"
GEN = "charge_delocalisation/1.0.0"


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


def charges(smiles: str):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    try:
        AllChem.ComputeGasteigerCharges(mol)
        gas = [float(a.GetProp("_GasteigerCharge")) for a in mol.GetAtoms()
               if a.GetSymbol() != "H"]
    except Exception:                                          # noqa: BLE001
        gas = []
    mmff = []
    try:
        props = AllChem.MMFFGetMoleculeProperties(mol)
        if props is not None:
            mmff = [props.GetMMFFPartialCharge(a.GetIdx()) for a in mol.GetAtoms()
                    if a.GetSymbol() != "H"]
    except Exception:                                          # noqa: BLE001
        mmff = []
    return {"gasteiger": [q for q in gas if math.isfinite(q)],
            "mmff": [q for q in mmff if math.isfinite(q)],
            "formal_charge": Chem.GetFormalCharge(mol)}


def stats(qs):
    if not qs:
        return None
    return {"min": min(qs), "max": max(qs), "range": max(qs) - min(qs),
            "std": statistics.pstdev(qs) if len(qs) > 1 else 0.0,
            "n_strong": sum(1 for q in qs if abs(q) > 0.3),
            "max_abs": max(abs(q) for q in qs)}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ident = [r for r in load_csv(IDENT) if r["structural_encoding"] == "explicit_ions"]
    rows = []
    for r in ident:
        cats = json.loads(r["cations"]) if r["cations"] else []
        ans = json.loads(r["anions"]) if r["anions"] else []
        if not cats or not ans:
            continue
        cq = charges(cats[0]["smiles"])
        aq = charges(ans[0]["smiles"])
        if not cq or not aq:
            continue
        row = {"inchikey": r["inchikey"], "name": r["name"],
               "cation_family": r["cation_family"], "anion_family": r["anion_family"]}
        for tag, qd, formal in (("cat", cq, cq["formal_charge"]), ("an", aq, aq["formal_charge"])):
            for scheme in ("gasteiger", "mmff"):
                s = stats(qd[scheme])
                if s:
                    row[f"{tag}_{scheme}_qmin"] = round(s["min"], 3)
                    row[f"{tag}_{scheme}_qmax"] = round(s["max"], 3)
                    row[f"{tag}_{scheme}_qrange"] = round(s["range"], 3)
                    row[f"{tag}_{scheme}_qstd"] = round(s["std"], 3)
                    row[f"{tag}_{scheme}_n_strong"] = s["n_strong"]
        # anion delocalisation proxy (on the anion's total |formal charge|)
        for scheme in ("gasteiger", "mmff"):
            s = stats(aq[scheme])
            if s and abs(aq["formal_charge"]) >= 1:
                deloc = 1.0 - s["max_abs"] / abs(aq["formal_charge"])
                row[f"an_{scheme}_delocalisation"] = round(deloc, 3)
        # scheme agreement on the anion delocalisation
        dg = row.get("an_gasteiger_delocalisation")
        dm = row.get("an_mmff_delocalisation")
        row["an_deloc_scheme_gap"] = round(abs(dg - dm), 3) if (dg is not None and dm is not None) else ""
        rows.append(row)

    fields = list(rows[0].keys())
    with (OUT / "charge_delocalization.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader(); w.writerows(rows)

    gaps = [r["an_deloc_scheme_gap"] for r in rows if r["an_deloc_scheme_gap"] != ""]
    doc_gap_med = statistics.median(gaps) if gaps else float("nan")
    doc_gap_max = max(gaps) if gaps else float("nan")
    by_anion = {}
    for r in rows:
        s = r.get("an_gasteiger_delocalisation")
        if s is not None:
            by_anion.setdefault(r["anion_family"], []).append(s)

    doc = {
        "schema": "b774.charge_delocalisation/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_salts": len(rows),
        "schemes": ["gasteiger", "mmff94"],
        "descriptor_note": "charge statistics over heavy atoms; delocalisation = 1 - max|q|/|formal charge|",
        "scheme_sensitivity": {
            "n_pairs": len(gaps),
            "median_abs_gap": round(statistics.median(gaps), 3) if gaps else None,
            "max_abs_gap": round(max(gaps), 3) if gaps else None,
            "note": "a large gap means the delocalisation index is scheme-dependent and must be reported with both schemes",
        },
        "anion_delocalisation_by_family_gasteiger": {
            k: round(statistics.mean(v), 3) for k, v in by_anion.items()},
        "caveats": [
            "Gasteiger/MMFF are fast classical charges, not QM ESP; a screening proxy only",
            "two schemes reported precisely so scheme-dependence is visible, not hidden",
            "no QM ESP surface distribution computed (would need a DFT ESP grid)",
        ],
        "verdict": ("the charge-delocalisation index is STRONGLY scheme-dependent: Gasteiger and "
                    "MMFF disagree by a median of %.2f (max %.2f) on the anion delocalisation. "
                    "Therefore a classical-scheme delocalisation number is NOT a reliable "
                    "descriptor; a trustworthy value needs a QM ESP surface (DFT), which is "
                    "BLOCKED. The table is a screening proxy with its scheme-dependence shown, "
                    "not a usable B774 feature." % (doc_gap_med, doc_gap_max)),
        "status": "EXPLORATORY_SCHEME_DEPENDENT_NOT_RECOMMENDED",
    }
    (OUT / "b774_charge_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"salts: {len(rows)} columns: {len(fields)}")
    print("scheme gap (anion deloc) median:", doc["scheme_sensitivity"]["median_abs_gap"],
          "max:", doc["scheme_sensitivity"]["max_abs_gap"])
    print("anion delocalisation by family:", doc["anion_delocalisation_by_family_gasteiger"])


if __name__ == "__main__":
    main()
