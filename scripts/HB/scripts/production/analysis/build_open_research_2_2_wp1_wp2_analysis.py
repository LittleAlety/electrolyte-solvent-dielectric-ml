#!/usr/bin/env python3
"""OPEN RESEARCH 2.2 WP1/WP2: analyze first-batch ORCA controls.

Separates common orbital-potential shift (core-orbital mean) from internal
valence response (HOMO shift minus core shift), compares controls, geometry
relaxation, Li/Na/point-charge and neutral/cation; computes vertical IP shifts.
"""
from __future__ import annotations

import csv
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
WORK = REPO / "work/or_2_2/batch1"
OUT = REPO / "outputs/physics_completion/open_research_2_2/wp2_20261217"
OUT1 = REPO / "outputs/physics_completion/open_research_2_2/wp1_20261217"
DATE_LABEL = "2026-12-17"
EH_TO_EV = 27.211386245988


def _parse_output(path: Path):
    text = path.read_text(encoding="utf-8", errors="ignore")
    # dipole
    dip = None
    m = re.search(r"Magnitude \(Debye\)\s*:\s*(-?\d+\.\d+)", text)
    if m:
        dip = float(m.group(1))
    s2 = None
    m = re.search(r"Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)", text)
    if m:
        s2 = float(m.group(1))
    # orbital energies (last block)
    lines = text.splitlines()
    starts = [i for i, l in enumerate(lines) if l.strip() == "ORBITAL ENERGIES"]
    core = []
    if starts:
        for l in lines[starts[-1] + 1:]:
            s = l.strip()
            if "SPIN DOWN ORBITALS" in s:
                break
            if not s and core:
                break
            p = s.split()
            if len(p) == 4:
                try:
                    occ = float(p[1]); ev = float(p[3])
                except ValueError:
                    continue
                if occ > 0.5 and ev < -200.0:
                    core.append(ev)
    return {
        "dipole_D": dip, "s2": s2,
        "core_mean_ev": float(np.mean(core)) if core else None,
        "core_median_ev": float(np.median(core)) if core else None,
        "core_no_deep_ev": float(np.mean(sorted(core)[1:])) if len(core) >= 2 else None,
        "core_count": len(core),
    }


def main() -> int:
    raw = list(csv.DictReader((OUT / "wp2_orca_controls_raw.csv").open(encoding="utf-8")))
    rows = []
    for r in raw:
        jd = REPO / r["job_dir"]
        extra = _parse_output(jd / "job.out") if (jd / "job.out").exists() else {}
        r.update({k: v for k, v in extra.items() if k not in r})
        r["orbital_label"] = "SOMO_alpha" if r["control"] == "G_cation" else "HOMO"
        r["homo_shift_ev"] = None
        r["core_shift_ev"] = None
        r["internal_shift_ev"] = None
        rows.append(r)
    by = {(r["molecule"], r["control"], r["medium"]): r for r in rows}
    for r in rows:
        g = by.get((r["molecule"], r["control"], "gas"))
        if g is None:
            continue
        if r["homo_ev"] not in ("", None) and g["homo_ev"] not in ("", None):
            hs = float(r["homo_ev"]) - float(g["homo_ev"])
            r["homo_shift_ev"] = hs
            cs = None
            # use core_no_deep to avoid Na 1s dominating cross-system comparisons
            rk = "core_median_ev" if r.get("core_median_ev") not in ("", None) and g.get("core_median_ev") not in ("", None) else "core_mean_ev"
            if r.get(rk) not in ("", None) and g.get(rk) not in ("", None):
                cs = float(r[rk]) - float(g[rk])
                r["core_shift_ev"] = cs
                r["internal_shift_ev"] = hs - cs
    _write = None
    def write_csv(path: Path, data, fields):
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
            w.writeheader(); w.writerows(data)
    fields = ["molecule", "control", "orbital_label", "medium", "charge", "multiplicity",
              "total_energy_eh", "homo_ev", "lumo_ev", "gap_ev", "homo_shift_ev",
              "core_mean_ev", "core_median_ev", "core_no_deep_ev", "core_shift_ev",
              "internal_shift_ev", "core_count", "dipole_D", "s2", "status", "job_dir"]
    write_csv(OUT1 / "wp1_electrostatic_decomposition.csv", rows, fields)

    # aggregate by control (water row)
    control_rows = []
    for control in ("A_neutral", "B_pc", "E_li_frozen", "F_li_relaxed",
                    "D_na_frozen", "G_cation", "H_pc_far"):
        sub = [r for r in rows if r["control"] == control and r["medium"] == "water"]
        hs = [float(r["homo_shift_ev"]) for r in sub if r["homo_shift_ev"] not in ("", None)]
        cs = [float(r["core_shift_ev"]) for r in sub if r["core_shift_ev"] not in ("", None)]
        ins = [float(r["internal_shift_ev"]) for r in sub if r["internal_shift_ev"] not in ("", None)]
        common_dom = sum(1 for h, c, i in zip(hs, cs, ins) if abs(c) > abs(i))
        control_rows.append({
            "control": control, "n": len(sub),
            "median_homo_shift_ev": float(np.median(hs)) if hs else None,
            "median_core_shift_ev": float(np.median(cs)) if cs else None,
            "median_internal_shift_ev": float(np.median(ins)) if ins else None,
            "n_common_dominates": common_dom,
            "n_internal_dominates": len(sub) - common_dom,
            "common_fraction_median": float(np.median([c / h for h, c in zip(hs, cs) if abs(h) > 0.2])) if hs else None,
        })
    write_csv(OUT1 / "wp1_control_summary.csv", control_rows,
              list(control_rows[0].keys()))

    # vertical IP from G_cation - A_neutral
    ip_rows = []
    for mol in sorted(set(r["molecule"] for r in rows)):
        for medium in ("gas", "water"):
            an = by.get((mol, "A_neutral", medium))
            ca = by.get((mol, "G_cation", medium))
            if an and ca:
                ip = (float(ca["total_energy_eh"]) - float(an["total_energy_eh"])) * EH_TO_EV
                ip_rows.append({"molecule": mol, "medium": medium, "vertical_IP_ev": ip,
                                "neutral_homo_ev": float(an["homo_ev"]),
                                "cation_somo_ev": float(ca["homo_ev"]),
                                "dipole_neutral_D": an.get("dipole_D"),
                                "s2_cation": ca.get("s2")})
    write_csv(OUT1 / "wp2_vertical_ip.csv", ip_rows, list(ip_rows[0].keys()))

    # differences: geometry, Na-Li, point charge near/far
    diff_rows = []
    for mol in sorted(set(r["molecule"] for r in rows)):
        def w(control, medium="water"):
            return by.get((mol, control, medium))
        for label, a, b in (
                ("geometry_relaxation_water", "F_li_relaxed", "E_li_frozen"),
                ("geometry_relaxation_gas", "F_li_relaxed", "E_li_frozen"),
                ("Na_vs_Li_water", "D_na_frozen", "E_li_frozen"),
                ("Na_vs_Li_gas", "D_na_frozen", "E_li_frozen"),
                ("pc_near_vs_far_water", "B_pc", "H_pc_far"),
                ("pc_near_vs_far_gas", "B_pc", "H_pc_far")):
            medium = "gas" if label.endswith("gas") else "water"
            ra, rb = w(a, medium), w(b, medium)
            if ra and rb:
                rka = "core_median_ev" if ra.get("core_median_ev") not in ("", None) else "core_mean_ev"
                rkb = "core_median_ev" if rb.get("core_median_ev") not in ("", None) else "core_mean_ev"
                dcore = None
                dinternal = None
                if not label.startswith("Na_vs_Li") and ra.get(rka) not in ("", None) and rb.get(rkb) not in ("", None):
                    dcore = float(ra[rka]) - float(rb[rkb])
                    dinternal = (float(ra["homo_ev"]) - float(rb["homo_ev"])) - dcore
                diff_rows.append({
                    "molecule": mol, "comparison": label,
                    "homo_a_ev": float(ra["homo_ev"]), "homo_b_ev": float(rb["homo_ev"]),
                    "delta_homo_ev": float(ra["homo_ev"]) - float(rb["homo_ev"]),
                    "delta_core_ev": dcore, "delta_internal_ev": dinternal,
                })
    write_csv(OUT1 / "wp2_control_differences.csv", diff_rows, list(diff_rows[0].keys()))

    # Li/cation binding effect (HOMO_control - HOMO_neutral) in gas and water
    li_eff = []
    for mol in sorted(set(r["molecule"] for r in rows)):
        for medium in ("gas", "water"):
            n = by.get((mol, "A_neutral", medium))
            if not n:
                continue
            for control, label in (("E_li_frozen", "Li_frozen"),
                                   ("D_na_frozen", "Na_frozen"),
                                   ("G_cation", "cation"),
                                   ("B_pc", "point_charge")):
                c = by.get((mol, control, medium))
                if c and c.get("homo_ev") not in ("", None):
                    li_eff.append({
                        "molecule": mol, "medium": medium, "effect": label,
                        "neutral_homo_ev": float(n["homo_ev"]),
                        "control_homo_ev": float(c["homo_ev"]),
                        "binding_effect_homo_ev": float(c["homo_ev"]) - float(n["homo_ev"]),
                    })
    write_csv(OUT1 / "wp2_binding_effects.csv", li_eff, list(li_eff[0].keys())) if li_eff else None

    # summary json
    ipd = {r["molecule"]: r for r in ip_rows if r["medium"] == "gas"}
    ipw = {r["molecule"]: r for r in ip_rows if r["medium"] == "water"}
    ip_shift = {m: ipw[m]["vertical_IP_ev"] - ipd[m]["vertical_IP_ev"] for m in ipd if m in ipw}
    # summary json
    bind = {}
    for r in li_eff:
        bind.setdefault(r["molecule"], {})[f"{r['effect']}_{r['medium']}"] = r["binding_effect_homo_ev"]
    li_pc_water = {m: bind[m]["Li_frozen_water"] - bind[m]["point_charge_water"] for m in bind}
    li_pc_gas = {m: bind[m]["Li_frozen_gas"] - bind[m]["point_charge_gas"] for m in bind}
    li_na_water = {m: bind[m]["Li_frozen_water"] - bind[m]["Na_frozen_water"] for m in bind}

    summary = {
        "schema": "open_research_2_2.wp1_wp2.controls/v1",
        "date": DATE_LABEL,
        "n_jobs": len(rows),
        "binding_effects": bind,
        "Li_minus_point_charge_water_ev": li_pc_water,
        "Li_minus_point_charge_gas_ev": li_pc_gas,
        "Li_minus_Na_water_ev": li_na_water,
        "molecules": sorted(set(r["molecule"] for r in rows)),
        "controls": sorted(set(r["control"] for r in rows)),
        "control_summary": control_rows,
        "vertical_IP_shift_gas_to_water_ev": ip_shift,
        "geometry_relaxation_delta_homo_water_ev": {
            r["molecule"]: r["delta_homo_ev"] for r in diff_rows if r["comparison"] == "geometry_relaxation_water"},
        "Na_vs_Li_delta_homo_water_ev": {
            r["molecule"]: r["delta_homo_ev"] for r in diff_rows if r["comparison"] == "Na_vs_Li_water"},
        "point_charge_near_vs_far_water_ev": {
            r["molecule"]: r["delta_homo_ev"] for r in diff_rows if r["comparison"] == "pc_near_vs_far_water"},
        "notes": [
            "Common potential proxy = median of occupied core orbitals < -200 eV (robust to metal 1s); internal = HOMO shift - core shift; mean/no-deep also retained.",
            "This is a model-internal orbital-reference decomposition, not an external absolute potential alignment.",
            "G_cation HOMO is alpha SOMO; neutral/Li/Na/point-charge HOMO is closed-shell HOMO (except radical).",
            "Point-charge model does not include the point charge in the SMD cavity/reaction field; not directly subtractable from real ion.",
        ],
    }
    (OUT1 / "wp1_wp2_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")
    print("WP1/WP2 analysis OK", len(rows), "jobs; control summary:")
    for r in control_rows:
        print(r)
    return 0


if __name__ == "__main__":
    sys.exit(main())
