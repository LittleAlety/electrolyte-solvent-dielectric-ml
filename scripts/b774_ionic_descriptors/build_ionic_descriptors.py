#!/usr/bin/env python
"""B774-01: ion-level physical descriptors for the 22 explicit-ion salts.

The plan asks for 20-40 physically-defined ionic descriptors, then a low-dimensional
pre-screen so a small sample does not get a high-dimensional overfit. This script
builds the ion-level block that is computable from structure alone, and it is
explicit about which interaction descriptors are NOT yet testable.

Computable now (structure only, no new DFT):
  * per-ion vdW volume, MW, heavy atoms, HBD/HBA, TPSA, rotatable bonds, fsp3
  * salt-level size asymmetry  A_V = |V+ - V-| / (V+ + V-)
  * formal-charge density proxy 1/V per ion and its ratio
  * the DFT ion-pair geometry descriptors already accepted for the 3 pilot salts
    (COM separation, nearest interionic contact, dipole spread, alpha spread)

NOT testable this round (needs monomer calculations at the same level):
  * interaction energy E_int = E_AB - E_A - E_B
  * deformation energy E_def
  * non-additive polarizability Delta-alpha_pair

Caveat kept in the output: the vdW volume is a structural volume, NOT a liquid
molar volume. No liquid-phase conclusion may be drawn from it.
"""

from __future__ import annotations

import csv
import io
import json
import logging
import math
import statistics
from datetime import UTC, datetime
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b774_ionic_descriptors"
B761 = REPO_ROOT / "outputs" / "b761_ionic_representation"
CONF = B761 / "m2_three_salt_pilot" / "conformer_descriptors.csv"
GEN = "build_ionic_descriptors/2.0.0"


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


def ion_props(smiles: str) -> dict | None:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    vol = None
    mh = Chem.AddHs(mol)
    if (
        AllChem.EmbedMolecule(mh, randomSeed=42) == 0
        or AllChem.EmbedMolecule(mh, randomSeed=7, useRandomCoords=True) == 0
    ):
        try:
            AllChem.MMFFOptimizeMolecule(mh, maxIters=500)
        except Exception as exc:  # noqa: BLE001
            logging.getLogger(__name__).warning("MMFF optimization failed for %s: %s", smiles, exc)
        try:
            vol = AllChem.ComputeMolVolume(mh, gridSpacing=0.3)
        except Exception:  # noqa: BLE001
            vol = None
    return {
        "mw": round(Descriptors.MolWt(mol), 2),
        "heavy": mol.GetNumHeavyAtoms(),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 2),
        "rot": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "fsp3": round(rdMolDescriptors.CalcFractionCSP3(mol), 3),
        "vol_vdw_A3": round(vol, 2) if vol else "",
        "formal_charge": Chem.GetFormalCharge(mol),
    }


def conformer_values(conformers, key):
    return [float(row[key]) for row in conformers if row.get(key) not in ("", None)]


def dipole_statistics(values):
    """Separate population coefficient of variation from relative range."""
    if any(not math.isfinite(value) or value < 0 for value in values):
        raise ValueError("Dipoles must be finite nonnegative magnitudes")
    mean = statistics.mean(values) if values else None
    return {
        "dipole_sensitivity_S_mu": (
            round(statistics.pstdev(values) / mean, 4) if len(values) > 1 and mean > 0 else ""
        ),
        "dipole_range_over_mean": (
            round((max(values) - min(values)) / mean, 4) if values and mean > 0 else ""
        ),
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ident = [
        r
        for r in load_csv(B761 / "identity_audit.csv")
        if r["structural_encoding"] == "explicit_ions"
    ]
    print(f"explicit-ion salts: {len(ident)}")

    # pilot corrected DFT descriptors by salt inchikey
    pilot = {}
    for r in load_csv(CONF):
        pilot.setdefault(r["inchikey"], []).append(r)

    rows = []
    for r in ident:
        ik = r["inchikey"]
        cats = json.loads(r["cations"]) if r["cations"] else []
        ans = json.loads(r["anions"]) if r["anions"] else []
        if not cats or not ans:
            continue
        cp = ion_props(cats[0]["smiles"])
        ap = ion_props(ans[0]["smiles"])
        if not cp or not ap:
            continue

        def ratio(a, b):
            return round(a / b, 4) if b else ""

        av = ""
        if cp["vol_vdw_A3"] and ap["vol_vdw_A3"]:
            vc, va = cp["vol_vdw_A3"], ap["vol_vdw_A3"]
            av = round(abs(vc - va) / (vc + va), 4)
        # formal charge density proxy: |q| / V
        rq_c = round(1.0 / cp["vol_vdw_A3"], 5) if cp["vol_vdw_A3"] else ""
        rq_a = round(1.0 / ap["vol_vdw_A3"], 5) if ap["vol_vdw_A3"] else ""

        row = {
            "inchikey": ik,
            "descriptor_schema": "b774.ionic_descriptors/v2",
            "name": r["name"],
            "cation_family": r["cation_family"],
            "anion_family": r["anion_family"],
            # cation
            "cat_mw": cp["mw"],
            "cat_heavy": cp["heavy"],
            "cat_hbd": cp["hbd"],
            "cat_hba": cp["hba"],
            "cat_tpsa": cp["tpsa"],
            "cat_rot": cp["rot"],
            "cat_fsp3": cp["fsp3"],
            "cat_vol_vdw_A3": cp["vol_vdw_A3"],
            # anion
            "an_mw": ap["mw"],
            "an_heavy": ap["heavy"],
            "an_hbd": ap["hbd"],
            "an_hba": ap["hba"],
            "an_tpsa": ap["tpsa"],
            "an_rot": ap["rot"],
            "an_fsp3": ap["fsp3"],
            "an_vol_vdw_A3": ap["vol_vdw_A3"],
            # salt-level derived
            "size_asymmetry_AV": av,
            "mw_ratio_cat_over_an": ratio(cp["mw"], ap["mw"]),
            "vol_ratio_cat_over_an": ratio(cp["vol_vdw_A3"], ap["vol_vdw_A3"]),
            "charge_density_cat": rq_c,
            "charge_density_an": rq_a,
            "total_hbd": cp["hbd"] + ap["hbd"],
            "total_hba": cp["hba"] + ap["hba"],
            "total_rot": cp["rot"] + ap["rot"],
        }
        # DFT ion-pair geometry (only pilot salts have corrected values)
        if ik in pilot:
            cs = pilot[ik]
            com = conformer_values(cs, "m2_center_of_mass_separation_A")
            near = conformer_values(cs, "m2_nearest_interionic_heavy_atom_A")
            dip = conformer_values(cs, "dipole_D")
            alp = conformer_values(cs, "isotropic_polarizability_au")
            row["n_corrected_conformers"] = len(cs)
            row["com_separation_mean_A"] = round(statistics.mean(com), 3) if com else ""
            row["nearest_contact_mean_A"] = round(statistics.mean(near), 3) if near else ""
            row["dipole_mean_D"] = round(statistics.mean(dip), 3) if dip else ""
            row["dipole_spread_D"] = round(max(dip) - min(dip), 3) if dip else ""
            row.update(dipole_statistics(dip))
            row["alpha_mean_au"] = round(statistics.mean(alp), 2) if alp else ""
            row["alpha_spread_au"] = round(max(alp) - min(alp), 3) if alp else ""
        else:
            for k in (
                "n_corrected_conformers",
                "com_separation_mean_A",
                "nearest_contact_mean_A",
                "dipole_mean_D",
                "dipole_spread_D",
                "dipole_sensitivity_S_mu",
                "dipole_range_over_mean",
                "alpha_mean_au",
                "alpha_spread_au",
            ):
                row[k] = ""
        rows.append(row)

    with (OUT / "ionic_multiscale_descriptors_v77.csv").open(
        "w", newline="", encoding="utf-8"
    ) as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # family-level size asymmetry summary
    by_fam = {}
    for r in rows:
        if r["size_asymmetry_AV"] != "":
            by_fam.setdefault(r["cation_family"], []).append(float(r["size_asymmetry_AV"]))

    doc = {
        "schema": "b774.ionic_descriptors/v2",
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "generator": GEN,
        "n_salts": len(rows),
        "n_descriptor_columns": len(rows[0]) - 5,
        "metadata_columns": [
            "inchikey",
            "descriptor_schema",
            "name",
            "cation_family",
            "anion_family",
        ],
        "descriptor_definitions": {
            "dipole_sensitivity_S_mu": "population standard deviation (ddof=0) / mean dipole; at least two conformers and positive mean required",
            "dipole_range_over_mean": "(maximum dipole - minimum dipole) / mean dipole; positive mean required",
        },
        "migration_from_v1": "The v1 dipole_sensitivity_S_mu stored relative range. The v2 field follows the preregistered coefficient of variation, while dipole_range_over_mean preserves the old statistic.",
        "computed_blocks": {
            "ion_level_structure": [
                "vol_vdw",
                "mw",
                "heavy",
                "hbd",
                "hba",
                "tpsa",
                "rot",
                "fsp3",
                "formal_charge",
            ],
            "salt_level_derived": [
                "size_asymmetry_AV",
                "mw_ratio",
                "vol_ratio",
                "charge_density_cat/an",
                "total_hbd/hba/rot",
            ],
            "ion_pair_dft_pilot_only": [
                "com_separation",
                "nearest_contact",
                "dipole_mean/spread/S_mu/range_over_mean",
                "alpha_mean/spread",
            ],
        },
        "NOT_TESTABLE_this_round": {
            "interaction_energy_E_int": "needs isolated-ion energies at the same level",
            "deformation_energy_E_def": "needs isolated-ion optimised energies",
            "non_additive_polarizability_delta_alpha": "needs isolated-ion alpha at the same geometry/method",
            "why": (
                "the frozen ion-pair geometries are chemically broken (B770) and no "
                "isolated-ion calculations exist yet; computing these would fabricate "
                "a comparison. They wait for B772 Stage B monomer runs."
            ),
        },
        "size_asymmetry_by_cation_family": {
            k: {"n": len(v), "median_AV": round(statistics.median(v), 4)} for k, v in by_fam.items()
        },
        "caveats": [
            "vdW volume is a STRUCTURAL volume, NOT a liquid molar volume",
            "charge_density is a |q|/V proxy, not a real partial-charge density",
            "dipole/alpha interaction descriptors exist only for the 3 corrected pilot salts",
            "no descriptor here is yet screened into a model; B779 does the low-dimensional pre-screen",
        ],
        "status": "EXPLORATORY_DESCRIPTOR_TABLE",
    }
    (OUT / "b774_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    print(f"descriptor rows: {len(rows)}  columns: {doc['n_descriptor_columns']}")
    print("size asymmetry A_V by cation family:")
    for k, v in doc["size_asymmetry_by_cation_family"].items():
        print(f"  {k:18s} n={v['n']:2d} median_AV={v['median_AV']}")


if __name__ == "__main__":
    main()
