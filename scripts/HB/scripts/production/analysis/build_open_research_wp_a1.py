#!/usr/bin/env python3
"""WP-A1: unified physical-response database (zero new calculations).

Joins the already-produced, frozen evidence for the 23 accepted neutral solvents
(12 main + 11 extension) into one table with explicit provenance and an
"identity / direct / derived / independent-predictor / post-hoc" classification
of every quantity:

  * oxidation: S_f = G(M_plus) - G(M)        (adiabatic, SMD, ensemble G for the
    main 12, single-conformer for the extension)
  * coordination: S_Li = G(LiM_2plus) - G(LiM_plus), D_coord = S_Li - S_f
  * binding: dG_bind(neutral) = G(LiM_plus) - G(M),
             dG_bind(cation)  = G(LiM_2plus) - G(M_plus)
  * decomposition (exact): D_coord = D_electronic + D_thermal  (from G = E_el + thermal)
  * geometry: Li..donor minimum distance, donor count within 2.6 A, closest donor
    element, in both Li states (from the WPB7 T1 extraction of the same logs)
  * electronic: HOMO/LUMO/gap per state (WPB7 T1)
  * descriptors: donor_count, rotatable_bonds, family, MW/TPSA/HBD/HBA/LogP
    (RDKit; independent of the response target)
  * xTB: dipole_debye, aux_alpha_bohr3, p0_ox_ev, p0_red_ev, hl_gap_ev
    (wp2_p0_pool; independent xTB layer)
  * uncertainty anchors: method/geometry/ensemble bands where available
  * protocol/QC flags per source table

Classification tags (written per column in response_catalog.json):
  direct          -- computed electronic structure value (E, G, HOMO, ...)
  derived         -- exact identity from direct values (S_f, S_Li, D_coord, ...)
  predictor       -- independent input feature (xTB dipole, alpha, RDKit desc.)
  posthoc         -- explanatory quantity not used for prediction (correlations)

Outputs (new directory, nothing frozen is touched):
  outputs/physics_completion/open_research/wp_a1_20261217/
    unified_physical_response.csv
    response_catalog.json
    error_propagation.json
    build_manifest.json
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
PC = REPO / "outputs" / "physics_completion"
OUT = PC / "open_research" / "wp_a1_20261217"
EH_TO_EV = 27.211386245988

MAIN = ["DMC", "EMC", "DEC", "EC", "PC", "DME", "DOL", "GBL", "SL", "DMSO", "AN", "TMP"]
EXT = ["ES", "PS", "HMDSO", "FEC", "VC", "EA", "TEGDME", "SN", "MA", "THTO", "DEE"]
STATES = ("M", "M_plus", "LiM_plus", "LiM_2plus")


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def main() -> int:
    ext = {r["molecule"]: r for r in _read(PC / "wpb5_extension_23_molecules_20261216.csv")}
    feat = {(r["molecule"], r["state"]): r
            for r in _read(PC / "wpb7_20261216" / "electronic_features.csv")}
    decomp = {r["molecule"]: r
              for r in _read(PC / "wpb7_20261216" / "coordination_decomposition.csv")}
    ens = {(r["name"], r["state"]): r
           for r in _read(PC / "ensembles" / "production_ensemble_labels.csv")}
    c1 = {r["name"]: r for r in _read(PC / "li_coordination" / "c1_redox_labels.csv")}
    leg = {(r["name"], r["state"]): r
           for r in _read(PC / "li_coordination" / "c1_leg_evidence.csv")}
    esp = {}
    for r in _read(PC / "li_coordination" / "esp_site_basicity.csv"):
        esp.setdefault(r["name"], []).append(r)
    pool = {r["name"]: r
            for r in _read(PC / "candidates" / "wp2_p0_pool.csv")}
    meta = {r["name"]: r
            for r in _read(REPO / "data" / "metadata" / "physics_completion_set.csv")
            if r.get("in_main", "").strip().lower() == "true"}
    band = {r["name"]: r for r in _read(PC / "li_coordination" / "c1_method_band.csv")}

    rows = []
    for name in MAIN + EXT:
        e = ext[name]
        cohort = e["cohort"]
        rec = {
            "molecule": name, "cohort": cohort, "family": e["family"],
            "donor_count": e["donor_count"], "rotatable_bonds": e["rotatable_bonds"],
            "S_f_ev": _f(e["S_f"]), "S_Li_ev": _f(e["S_Li"]),
            "D_coord_ev": _f(e["D_coord"]),
            "ensemble_labeled": "yes" if (name, "M") in ens else "no",
        }
        # --- direct electronic rung from the WPB7 T1 extraction ---
        for st in STATES:
            f = feat.get((name, st))
            if f is None:
                continue
            tag = st.lower()
            rec["E_el_%s_eh" % tag] = _f(f["E_el_eh"])
            rec["G_%s_eh" % tag] = _f(f["G_eh"])
            rec["HOMO_%s_ev" % tag] = _f(f["HOMO_eV"])
            rec["LUMO_%s_ev" % tag] = _f(f["LUMO_eV"])
            rec["gap_%s_ev" % tag] = _f(f["gap_eV"])
        # --- binding energies (exact, from G) ---
        gM, gMp = _f(feat[(name, "M")]["G_eh"]), _f(feat[(name, "M_plus")]["G_eh"])
        gL, gL2 = _f(feat[(name, "LiM_plus")]["G_eh"]), _f(feat[(name, "LiM_2plus")]["G_eh"])
        if None not in (gM, gMp, gL, gL2):
            # Li+ attached G minus free G; the Li+ electron energy cancels in the
            # difference (dG_attach_cation - dG_attach_neutral = D_coord) but NOT in
            # the absolute values, so these are attachment free-energy differences,
            # not ligand-binding energies (ligand exchange vs DME is in c1).
            rec["dG_attach_neutral_ev"] = (gL - gM) * EH_TO_EV
            rec["dG_attach_cation_ev"] = (gL2 - gMp) * EH_TO_EV
            rec["dG_attach_exchange_ev"] = (rec["dG_attach_cation_ev"]
                                            - rec["dG_attach_neutral_ev"])
        c1r = c1.get(name)
        if c1r is not None:
            rec["c1_d_coord_g_ev"] = _f(c1r.get("d_coord_g_ev"))
            rec["c1_d_coord_ens_ev"] = _f(c1r.get("d_coord_ens_ev"))
            rec["c1_d_bind_exchange_DME_ev"] = (
                _f(c1r.get("d_bind_exchange_g_kj")) / 96.48533212
                if _f(c1r.get("d_bind_exchange_g_kj")) is not None else None)
            rec["c1_thermal_step_free_ev"] = _f(c1r.get("thermal_step_free_ev"))
            rec["c1_thermal_step_li_ev"] = _f(c1r.get("thermal_step_li_ev"))
        # --- decomposition (exact identity, SINGLE-conformer rung) ---
        # NOTE: wpb5_extension D_coord is the ENSEMBLE value for the main 12 but
        # the single-conformer value for the extension 11.  The T2 decomposition
        # is single-conformer (G_eh from electronic_features).  Keep the two
        # rungs separate: D_coord_single_ev = T2 value, D_coord_ens_ev = ensemble.
        d = decomp.get(name)
        if d is not None:
            rec["D_coord_single_ev"] = _f(d["D_coord_ev"])
            rec["D_electronic_ev"] = _f(d["D_electronic_ev"])
            rec["D_thermal_ev"] = _f(d["D_thermal_ev"])
            rec["D_ens_ev"] = _f(d["D_ens_ev"])
            rec["closure_identity_ev"] = _f(d["closure_identity_ev"])
            # closure on the single rung
            if None not in (rec["D_coord_single_ev"], rec["D_electronic_ev"],
                            rec["D_thermal_ev"]):
                rec["closure_single_ev"] = abs(rec["D_coord_single_ev"]
                                               - (rec["D_electronic_ev"] + rec["D_thermal_ev"]))
        # --- Li coordination geometry (from T1 extraction) ---
        for st in ("LiM_plus", "LiM_2plus"):
            f = feat.get((name, st))
            if f is None:
                continue
            rec["Li_min_donor_%s_ang" % st] = _f(f["Li_min_donor_A"])
            rec["Li_n_donors_%s" % st] = _f(f["Li_n_donors_2p6"])
            rec["Li_closest_donor_%s" % st] = f["Li_closest_donor"]
        # --- c1 identity / charge / spin (main 12 only) ---
        l1, l2 = leg.get((name, "LiM_plus")), leg.get((name, "LiM_2plus"))
        if l1 and l2:
            rec["Li_charge_Mulliken_plus"] = _f(l1.get("li_charge_mulliken"))
            rec["Li_charge_Mulliken_2plus"] = _f(l2.get("li_charge_mulliken"))
            rec["spin_share_Li_2plus"] = _f(l2.get("spin_share_li_mulliken"))
            rec["denticity_plus"] = _f(l1.get("denticity_3a"))
            rec["denticity_2plus"] = _f(l2.get("denticity_3a"))
        # --- independent predictors: xTB layer + RDKit descriptors ---
        p = pool.get(name, {})
        rec["xtb_dipole_debye"] = _f(p.get("dipole_debye"))
        rec["xtb_alpha_bohr3"] = _f(p.get("aux_alpha_bohr3"))
        rec["xtb_p0_ox_ev"] = _f(p.get("p0_ox_ev"))
        rec["xtb_p0_red_ev"] = _f(p.get("p0_red_ev"))
        rec["xtb_hl_gap_ev"] = _f(p.get("hl_gap_ev"))
        rec["xtb_homo_ev"] = _f(p.get("homo_ev"))
        rec["xtb_lumo_ev"] = _f(p.get("lumo_ev"))
        # --- uncertainty anchors where available ---
        b = band.get(name)
        if b is not None:
            rec["functional_effect_ev"] = _f(b.get("functional_effect_ev"))
        m = meta.get(name)
        if m is not None:
            rec["meta_family"] = m["family"]
            rec["meta_role"] = m["role"]
        rows.append(rec)

    fields = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "unified_physical_response.csv").open("w", encoding="utf-8",
                                                      newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    catalog = {
        "schema": "open_research.wp_a1.catalog/v1",
        "n_molecules": len(rows),
        "columns": {
            "S_f_ev": {"kind": "derived", "definition": "G(M_plus)-G(M) (ensemble G for main 12)"},
            "S_Li_ev": {"kind": "derived", "definition": "G(LiM_2plus)-G(LiM_plus)"},
            "D_coord_ev": {"kind": "derived", "definition": "S_Li - S_f"},
            "E_el_*_eh": {"kind": "direct", "definition": "ORCA FINAL SINGLE POINT ENERGY"},
            "G_*_eh": {"kind": "direct", "definition": "ORCA Final Gibbs free energy (qRRHO)"},
            "HOMO/LUMO/gap_*_ev": {"kind": "direct", "definition": "ORCA ORBITAL ENERGIES"},
            "dG_attach_neutral_ev": {"kind": "derived", "definition": "G(LiM_plus)-G(M); includes Li+ electron energy, Li+ cancels only in differences"},
            "dG_attach_cation_ev": {"kind": "derived", "definition": "G(LiM_2plus)-G(M_plus)"},
            "c1_d_bind_exchange_DME_ev": {"kind": "derived", "definition": "ligand-exchange free energy vs reference DME (Li+ cancels)"},
            "D_coord_single_ev": {"kind": "derived", "definition": "single-conformer D_coord (G_single); closure holds with D_electronic+D_thermal"},
            "D_coord_ev": {"kind": "derived", "definition": "S_Li - S_f from wpb5 extension table: ENSEMBLE for main 12, single for extension 11"},
            "D_electronic_ev": {"kind": "derived", "definition": "D_coord with G replaced by E_el (single rung)"},
            "D_thermal_ev": {"kind": "derived", "definition": "D_coord - D_electronic"},
            "D_ens_ev": {"kind": "derived", "definition": "single-conformer minus ensemble D_coord"},
            "Li_min_donor_*_ang": {"kind": "direct", "definition": "minimum Li..(O,N) distance from the final geometry"},
            "Li_n_donors_*": {"kind": "direct", "definition": "O/N count within 2.6 A of Li"},
            "Li_charge/spin/denticity": {"kind": "direct", "definition": "Mulliken/Lowdin population, 3 A contact count"},
            "xtb_dipole_debye/alpha": {"kind": "predictor", "definition": "GFN2-xTB descriptors (independent layer)"},
            "xtb_p0_ox/red/hl_gap": {"kind": "predictor", "definition": "GFN2-xTB redox proxies"},
            "functional_effect_ev": {"kind": "uncertainty", "definition": "method-audit functional effect"},
        },
        "protocol": {
            "main_12": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO); ensemble G",
            "extension_11": "same protocol; single-conformer G",
            "identity_flag": "ensemble_labeled=yes means the 4 G values come from the accepted ensemble labels",
        },
        "sources": {
            "response": "wpb5_extension_23_molecules_20261216.csv",
            "electronic": "wpb7_20261216/electronic_features.csv",
            "decomposition": "wpb7_20261216/coordination_decomposition.csv",
            "ensemble_labels": "ensembles/production_ensemble_labels.csv",
            "c1_identity": "li_coordination/c1_leg_evidence.csv",
            "method_band": "li_coordination/c1_method_band.csv",
            "xtb": "candidates/wp2_p0_pool.csv",
        },
    }
    (OUT / "response_catalog.json").write_text(
        json.dumps(catalog, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")

    # --- error propagation: what independent bands exist per molecule -------
    ep = {"schema": "open_research.wp_a1.error_propagation/v1", "molecules": {}}
    for r in rows:
        name = r["molecule"]
        b = band.get(name, {})
        e = {"S_f": {"method_band": _f(b.get("functional_effect_ev")),
                     "ensemble_band": _f(decomp.get(name, {}).get("D_ens_ev")),
                     "n_members_available": None}}
        if (name, "M") in ens:
            e["S_f"]["n_members_available"] = _f(ens[(name, "M")]["n_members"])
        e["D_coord"] = {"method_band": _f(b.get("functional_effect_ev")),
                        "decomposition_closure": _f(decomp.get(name, {}).get("closure_identity_ev"))}
        ep["molecules"][name] = e
    (OUT / "error_propagation.json").write_text(
        json.dumps(ep, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")

    manifest = {
        "schema": "open_research.wp_a1.manifest/v1",
        "generator": "scripts/production/analysis/build_open_research_wp_a1.py",
        "n_molecules": len(rows),
        "n_columns": len(fields),
        "new_calculations": "none",
        "note": "all values are read from frozen tables; nothing was recomputed from logs except the existing T1 extraction",
    }
    (OUT / "build_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    print("wrote", OUT / "unified_physical_response.csv", len(rows), "x", len(fields))
    return 0


if __name__ == "__main__":
    sys.exit(main())
