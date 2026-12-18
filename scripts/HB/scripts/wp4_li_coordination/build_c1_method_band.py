"""WP4 method band for the C1 conditional shift -- from the existing 128-point audit.

The frozen method audit (``method_audit/job_matrix.csv``) already contains the
Li states at four settings: 8 molecules x {M, M_plus, LiM_plus, LiM_2plus} x
{S1..S4}.  This module re-uses those finished single points to answer one
question the WP4 report must not guess at:

    how much does the C1 conditional shift d_coord move when the functional
    changes, at fixed geometry?

Limits that are recorded, not hidden:

* the Li states are ``valid_for_decision`` only at the diffuse settings (S2,
  S4), so the BASIS axis of d_coord is **not estimable** from this audit; only
  the functional axis is.
* the audit single points sit on the r2SCAN-3c pilot geometry, not on the
  production geometry.  Therefore the ABSOLUTE d_coord values here are not the
  production numbers; only the S2 -> S4 difference at fixed geometry is used as
  a sensitivity estimate.
* the S2 setting equals the production functional/basis, but the geometry
  differs, so S2 here is still not a production replacement.

No electronic structure is run.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import orca_c1 as oc  # noqa: E402

REPO = HERE.parents[1]
OUT = REPO / "outputs" / "physics_completion" / "li_coordination"
MATRIX = REPO / "outputs" / "physics_completion" / "method_audit" / "job_matrix.csv"
SETTINGS = REPO / "outputs" / "physics_completion" / "method_audit" / "method_settings.csv"
EH_TO_EV = 27.211386245988
COMPARABLE_SETTINGS = ("S2", "S4")  # the only settings where both Li states are valid


def read_csv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def main():
    settings = {r["setting_id"]: r for r in read_csv(SETTINGS)}
    rows = read_csv(MATRIX)
    cell = {(r["mol_id"], r["state"], r["setting_id"]): r for r in rows}
    molecules = sorted({r["mol_id"] for r in rows})
    names = {r["mol_id"]: r["name"] for r in rows}

    out = []
    for mol_id in molecules:
        rec = {"mol_id": mol_id, "name": names.get(mol_id, ""),
               "settings_compared": "|".join(COMPARABLE_SETTINGS)}
        values = {}
        for st in ("S2", "S4"):
            try:
                cells = [cell[(mol_id, state, st)] for state in
                         ("M", "M_plus", "LiM_plus", "LiM_2plus")]
            except KeyError as exc:
                rec["status"] = "audit_cell_missing:%s" % exc
                break
            if any(c.get("valid_for_decision") != "true" for c in cells):
                rec["status"] = "setting_not_valid_for_decision:%s" % st
                break
            e = {k: float(c["final_sp_eh"]) for k, c in
                 zip(("M", "M_plus", "LiM_plus", "LiM_2plus"), cells)}
            s_free = (e["M_plus"] - e["M"]) * EH_TO_EV
            s_li = (e["LiM_2plus"] - e["LiM_plus"]) * EH_TO_EV
            rec["d_coord_%s_ev" % st.lower()] = "%.6f" % (s_li - s_free)
            rec["free_ip_%s_ev" % st.lower()] = "%.6f" % s_free
            rec["li_ip_%s_ev" % st.lower()] = "%.6f" % s_li
            values[st] = s_li - s_free
        else:
            rec["status"] = "computed"
            rec["functional_%s" % settings["S2"]["functional"]] = "%.6f" % values["S2"]
            rec["functional_effect_ev"] = "%.6f" % (values["S4"] - values["S2"])
            rec["basis_effect_ev"] = ""
            rec["basis_effect_note"] = ("not estimable: Li states are invalid_for_decision "
                                        "at S1/S3 (no diffuse functions)")
        out.append(rec)

    fields = ["mol_id", "name", "status", "settings_compared",
              "d_coord_s2_ev", "d_coord_s4_ev", "free_ip_s2_ev", "free_ip_s4_ev",
              "li_ip_s2_ev", "li_ip_s4_ev", "functional_effect_ev",
              "basis_effect_ev", "basis_effect_note"]
    write_csv(OUT / "c1_method_band.csv", out, fields)

    computed = [r for r in out if r.get("status") == "computed"]

    # --- geometry-source term ------------------------------------------------
    # The audit S2 setting IS the production functional/basis; the only thing it
    # differs in is the geometry (r2SCAN-3c pilot minima instead of the
    # wB97X-D4/def2-TZVPD production minima).  Comparing the audit S2
    # conditional shift with the production ELECTRONIC conditional shift
    # therefore isolates a geometry-source term at fixed method -- the missing
    # axis behind the single-frozen-motif C1 legs.
    prod = {}
    labels = REPO / "outputs" / "physics_completion" / "li_coordination" / "c1_redox_labels.csv"
    if labels.is_file():
        for r in read_csv(labels):
            if r.get("d_coord_e_ev"):
                prod[r["mol_id"]] = float(r["d_coord_e_ev"])
    geo_rows = []
    for r in computed:
        p = prod.get(r["mol_id"])
        if p is None:
            continue
        audit = float(r["d_coord_s2_ev"])
        rec = dict(r)
        rec["production_d_coord_e_ev"] = "%.6f" % p
        rec["geometry_effect_ev"] = "%.6f" % (audit - p)
        geo_rows.append(rec)
    write_csv(OUT / "c1_geometry_sensitivity.csv", geo_rows,
              ["mol_id", "name", "d_coord_s2_ev", "production_d_coord_e_ev",
               "geometry_effect_ev", "functional_effect_ev",
               "d_coord_s4_ev", "free_ip_s2_ev", "li_ip_s2_ev"])

    effects = [abs(float(r["functional_effect_ev"])) for r in computed]
    geo_effects = [abs(float(r["geometry_effect_ev"])) for r in geo_rows]
    geo_sorted = sorted(geo_effects)
    summary = {
        "schema_version": "wp4-c1-method-band-1.0",
        "generator": "scripts/wp4_li_coordination/build_c1_method_band.py",
        "new_electronic_structure": "none",
        "source": "outputs/physics_completion/method_audit/job_matrix.csv (128 single points)",
        "settings": {k: {"functional": v["functional"], "basis": v["basis"],
                         "has_diffuse": v["has_diffuse"], "role": v["role"]}
                     for k, v in settings.items()},
        "comparable_settings": list(COMPARABLE_SETTINGS),
        "n_molecules": len(computed),
        "functional_effect_abs_ev": {
            "min": min(effects) if effects else None,
            "max": max(effects) if effects else None,
            "values": sorted(round(e, 4) for e in effects),
        },
        "geometry_effect_abs_ev": {
            "n": len(geo_effects),
            "median": geo_sorted[len(geo_sorted) // 2] if geo_sorted else None,
            "max": max(geo_effects) if geo_effects else None,
            "values": sorted(round(e, 4) for e in geo_effects),
            "definition": ("|audit S2 d_coord (pilot geometry)| - |production electronic d_coord "
                           "(production geometry)| at the SAME functional/basis; signed values "
                           "in c1_geometry_sensitivity.csv"),
        },
        "basis_effect_ev": None,
        "basis_effect_status": "not estimable (Li states invalid at S1/S3)",
        "geometry_caveat": ("audit single points sit on the r2SCAN-3c pilot geometry; only the "
                            "S2->S4 difference at fixed geometry is used as a functional "
                            "sensitivity proxy, and the S2-vs-production gap as a geometry "
                            "sensitivity proxy.  Neither substitutes for a C1 motif ensemble."),
    }
    (OUT / "c1_method_band_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    print("molecules compared:", len(computed))
    for r in geo_rows:
        print("  %-4s %-5s d_coord S2=%+.4f S4=%+.4f  functional=%+.4f  "
              "production(e)=%+.4f  geometry=%+.4f eV"
              % (r["mol_id"], r["name"], float(r["d_coord_s2_ev"]),
                 float(r["d_coord_s4_ev"]), float(r["functional_effect_ev"]),
                 float(r["production_d_coord_e_ev"]), float(r["geometry_effect_ev"])))
    if effects:
        print("|functional effect| max = %.4f eV (functional axis only)" % max(effects))
    if geo_effects:
        print("|geometry effect| median = %.4f  max = %.4f eV"
              % (geo_sorted[len(geo_sorted) // 2], max(geo_effects)))

    # --- tier every inverted pair against the two measured bands ------------
    pairs_csv = OUT / "c1_pair_stability.csv"
    tiers = []
    if pairs_csv.is_file() and geo_effects:
        geo_max = max(geo_effects)
        geo_med = geo_sorted[len(geo_sorted) // 2]
        for p in read_csv(pairs_csv):
            if p.get("flip") != "yes":
                continue
            gap = abs(float(p["d_coord_a"]) - float(p["d_coord_b"]))
            if gap > geo_max:
                tier = "exceeds_geometry_source_band"
            elif gap > geo_med:
                tier = "inside_geometry_band_above_median"
            else:
                tier = "inside_geometry_source_band"
            tiers.append({"a": p["a"], "b": p["b"], "flip_gap_ev": "%.6f" % gap,
                          "geometry_band_max_ev": "%.4f" % geo_max,
                          "geometry_band_median_ev": "%.4f" % geo_med,
                          "tier": tier})
        write_csv(OUT / "c1_flip_tiers.csv", tiers,
                  ["a", "b", "flip_gap_ev", "geometry_band_max_ev",
                   "geometry_band_median_ev", "tier"])
        counts = {}
        for t in tiers:
            counts[t["tier"]] = counts.get(t["tier"], 0) + 1
        summary["flip_tiers"] = {"n_flipped": len(tiers), "counts": counts,
                                 "criterion": ("a flipped pair is called resolvable only when its "
                                               "conditional-shift gap exceeds the largest measured "
                                               "geometry-source effect (same S2 method).  This is a "
                                               "measured sensitivity band, NOT a calibrated "
                                               "per-pair error, and it does not include the basis "
                                               "axis or a C1 motif ensemble.")}
        (OUT / "c1_method_band_summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
        for t in tiers:
            print("  FLIP %s-%s gap %.3f -> %s" % (t["a"], t["b"], float(t["flip_gap_ev"]), t["tier"]))


if __name__ == "__main__":
    main()
