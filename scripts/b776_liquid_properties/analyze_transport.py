#!/usr/bin/env python
"""B776-01: transport diagnostics on the Nakamura 11-salt panel.

The plan asks for Walden and Nernst-Einstein diagnostics, then explicitly warns
that the Nernst-Einstein ratio H_sigma must NOT be read as a free-ion fraction.
This script computes what the data actually supports:

  * molar conductivity  Lambda = sigma / c   (c = rho / MW, ion-pair molarity)
  * Walden product      W = Lambda * eta
  * the tau2 (slow relaxation) vs viscosity scaling: does the slow dielectric
    process track the same microscopic friction as viscous flow?

Nernst-Einstein H_sigma needs SELF-DIFFUSION COEFFICIENTS D_i. This file has an
NMR ROTATIONAL correlation time, not translational D_i, so H_sigma is
NOT_TESTABLE here and is declared as such rather than approximated with the wrong
quantity.

Units:
  sigma [S/m], c [mol/L] = rho[g/cm3]/MW[g/mol]*1000 -> mol/m^3 = c*1000
  Lambda [S*m^2/mol] = sigma / (c*1000) ... we keep Sigma in S/m and c in mol/L
  so Lambda = sigma / c  gives S/m per mol/L = S*m^2/mol * 1e-3; we report
  Lambda in S*cm^2/mol (multiply by 1e3) for readability against literature.

Outputs (outputs/b776_liquid_properties/):
  transport_diagnostics.csv
  b776_summary.json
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
OUT = REPO_ROOT / "outputs" / "b776_liquid_properties"
NAKA = REPO_ROOT / "outputs" / "b760_ionic_data" / "nakamura_measurements.csv"
GEN = "analyze_transport/1.0.0"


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


def ion_pair_mw(cat_smiles: str, an_smiles: str, cat_stoich: str, an_stoich: str) -> float | None:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors
    RDLogger.DisableLog("rdApp.*")
    try:
        cm = Chem.MolFromSmiles(cat_smiles)
        am = Chem.MolFromSmiles(an_smiles)
        if cm is None or am is None:
            return None
        nc = int(float(cat_stoich)) if cat_stoich else 1
        na = int(float(an_stoich)) if an_stoich else 1
        return nc * Descriptors.MolWt(cm) + na * Descriptors.MolWt(am)
    except Exception:                                          # noqa: BLE001
        return None


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    naka = load_csv(NAKA)

    rows = []
    for r in naka:
        mw = ion_pair_mw(r["cation_smiles"], r["anion_smiles"],
                         r.get("cation_stoichiometry", ""), r.get("anion_stoichiometry", ""))
        rho = fnum(r["density_g_per_cm3"])            # g/cm3
        sigma = fnum(r["conductivity_S_per_m"])       # S/m
        eta = fnum(r["zero_shear_viscosity_Pa_s"])    # Pa.s
        tau2 = fnum(r["tau2_ps"])
        lam = None            # S*cm^2/mol
        walden = None
        if mw and rho and sigma:
            c_mol_per_L = rho / mw * 1000.0            # mol/L
            lam_S_m2_per_mol = sigma / (c_mol_per_L * 1000.0)
            lam = lam_S_m2_per_mol * 1e4               # S*cm^2/mol
        if lam is not None and eta:
            # Walden product in S*cm^2*Pa*s/mol (literature convention ~ S cm^2 / (mol * poise))
            walden = lam * eta * 10.0                  # Pa.s -> poise (x10)
        rows.append({
            "salt_label": r["source_name"].strip(),
            "T_K": r["T_K"],
            "mw_g_mol": round(mw, 2) if mw else "",
            "density_g_cm3": rho,
            "viscosity_Pa_s": eta,
            "conductivity_S_per_m": sigma,
            "molar_conductivity_S_cm2_per_mol": round(lam, 2) if lam else "",
            "walden_product": round(walden, 4) if walden else "",
            "fluidity_1_per_Pa_s": round(1.0 / eta, 2) if eta else "",
            "tau2_ps": tau2,
            "tau2_times_sigma_over_eta": (round(tau2 * sigma / eta, 4)
                                          if (tau2 and sigma and eta) else ""),
        })

    with (OUT / "transport_diagnostics.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Walden product spread: a spread of >1 order of magnitude signals strong
    # ion association differences (qualitative, not a free-ion fraction)
    wp = [r["walden_product"] for r in rows if r["walden_product"] not in ("", None)]
    lam = [r["molar_conductivity_S_cm2_per_mol"] for r in rows
           if r["molar_conductivity_S_cm2_per_mol"] not in ("", None)]
    # correlation tau2 vs viscosity (does slow relaxation track friction?)
    pairs = [(r["tau2_ps"], r["viscosity_Pa_s"]) for r in rows
             if r["tau2_ps"] and r["viscosity_Pa_s"]]
    corr = None
    if len(pairs) >= 4:
        xs = [p[0] for p in pairs]
        ys = [p[1] for p in pairs]
        mx, my = statistics.mean(xs), statistics.mean(ys)
        num = sum((xs[i] - mx) * (ys[i] - my) for i in range(len(xs)))
        dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
        dy = math.sqrt(sum((y - my) ** 2 for y in ys))
        corr = round(num / (dx * dy), 3) if dx and dy else None

    doc = {
        "schema": "b776.transport/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "source": "outputs/b760_ionic_data/nakamura_measurements.csv (11 salts, 298.15 K)",
        "n_salts": len(rows),
        "walden": {
            "n": len(wp),
            "min": round(min(wp), 4) if wp else None,
            "max": round(max(wp), 4) if wp else None,
            "ratio_max_over_min": round(max(wp) / min(wp), 3) if wp and min(wp) else None,
            "interpretation": ("a Walden product that varies by more than an order of "
                               "magnitude across a homologous series is the classic "
                               "signature of differing ion association; it is qualitative, "
                               "NOT a free-ion fraction"),
        },
        "molar_conductivity_range": {
            "min": min(lam) if lam else None, "max": max(lam) if lam else None},
        "nernst_einstein": {
            "status": "NOT_TESTABLE",
            "why": ("H_sigma = sigma_exp / sigma_NE needs ionic self-diffusion D_i; this "
                    "file has an NMR ROTATIONAL time, not translational D_i. Using the "
                    "rotational time as if it were D_i would fabricate the ratio."),
        },
        "tau2_vs_viscosity": {
            "pearson_r": corr,
            "n": len(pairs),
            "finding": ("if positive and strong, the slow dielectric relaxation tracks the "
                        "same friction as viscous flow (both are structural relaxation); "
                        "EXPLORATORY at n=11, one temperature"),
        },
        "caveats": [
            "single temperature (298.15 K); no Arrhenius/temperature trend here",
            "molar concentration uses ion-pair MW, so Lambda is an apparent (ion-pair) value",
            "Walden ideal reference is calibration-dependent; only relative spread is used",
        ],
        "status": "EXPLORATORY",
    }
    (OUT / "b776_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"salts: {len(rows)}")
    print("Walden product range:", doc["walden"]["min"], "-", doc["walden"]["max"],
          "ratio", doc["walden"]["ratio_max_over_min"])
    print("molar conductivity S cm2/mol:", doc["molar_conductivity_range"])
    print("tau2 vs eta pearson r:", corr, "(n=%d)" % len(pairs))
    print("Nernst-Einstein:", doc["nernst_einstein"]["status"])


if __name__ == "__main__":
    main()
