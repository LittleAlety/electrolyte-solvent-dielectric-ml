"""Wave 1 item B: geometry-axis check for DEC|SL after the SL alternative-motif leg.

What it does
------------
The 16 S4 single points certified DEC|SL on the method+numerical axis **at the
production geometries**.  The open axis is geometry/motif: SL's conditional
shift is known to be geometry-sensitive (0.553 eV at the production geometry vs
1.114 eV at the pilot geometry), so the alternative SL|LiM_2plus motif obtained
from the xTB screen (`C14_LiM_2plus_c03`, +9.09 kJ above the production motif)
is optimised at the frozen S2 level and substituted into the pair difference.

Definitions (unchanged from the frozen criteria, only the geometry source varies)
--------------------------------------------------------------------------------
    S_Li(SL, prod)  = E_S2(LiM_2plus)     - E_S2(LiM_plus)              [existing]
    S_Li(SL, alt)   = E_alt(LiM_2plus)    - E_S2(LiM_plus)              [this leg]
    h_geometry      = |S_Li(SL, alt) - S_Li(SL, prod)| / 2               [half-width]
    D_SLi(alt)      = S_Li(DEC) - S_Li(SL, alt)
    interval        = D_SLi(alt) +- (h_method + h_numerical + h_geometry)
Verdict
-------
GEOMETRY_AXIS_UNRESOLVED  if the sign flips or the interval touches zero.
GEOMETRY_AXIS_STABLE      if the sign is kept and the interval still excludes 0.

Reads the optimised energy from the leg's job.out (FINAL SINGLE POINT ENERGY).
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
OUT = REPO / "outputs" / "physics_completion" / "li_coordination"
RESULT = OUT / "wave1_s4_result.json"


def read_final_energy(job_out: Path) -> tuple[float | None, str]:
    if not job_out.is_file():
        return None, "missing"
    text = job_out.read_text(encoding="utf-8", errors="replace")
    energies = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    if not energies:
        return None, "no FINAL SINGLE POINT ENERGY (not converged / truncated)"
    term = "ORCA TERMINATED NORMALLY" in text
    opt_done = ("OPTIMIZATION RUN DONE" in text) or ("HURRAY" in text)
    return float(energies[-1]), "terminated=%s opt_done=%s" % (term, opt_done)


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print("usage: compute_geometry_axis.py <path to motif job.out>")
        return 2
    res = json.loads(RESULT.read_text(encoding="utf-8"))
    e_alt, note = read_final_energy(Path(argv[1]))
    if e_alt is None:
        print("GEOMETRY_AXIS_UNRESOLVED:", note)
        res["motif_leg"] = {"status": "FAILED", "detail": note}
        RESULT.write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
        return 1

    EH = 27.211386245988
    s4 = res["s4_energies_eh"]
    pair = next(p for p in res["pairs"] if p["pair"] == "DEC|SL")
    # S_Li at the production geometry, S2 electronic rung (same level as this leg)
    s_li_sl_prod = pair["D_SLi_S2"]  # not used directly; kept for clarity
    pm = {row["mol"]: row for row in res["per_molecule"]}
    s_li_dec = pm["C03"]["S_Li_S2_ev"]
    s_li_sl_prod = pm["C14"]["S_Li_S2_ev"]
    e_plus = s4["C14|LiM_plus"] * EH          # S2 level, production geometry
    s_li_sl_alt = e_alt * EH - e_plus
    h_geometry = abs(s_li_sl_alt - s_li_sl_prod) / 2
    d_sf = pair["D_Sf_S2"]
    d_sli_alt = s_li_dec - s_li_sl_alt
    h_total = pair["h_total_SLi"] + h_geometry
    sign_kept = (d_sf * d_sli_alt) < 0
    excludes_zero = abs(d_sli_alt) > h_total
    verdict = "GEOMETRY_AXIS_STABLE" if (sign_kept and excludes_zero) else "GEOMETRY_AXIS_UNRESOLVED"

    block = {
        "status": "COMPUTED",
        "source_job_out": argv[1],
        "note": note,
        "E_opt_alt_eh": e_alt,
        "S_Li_SL_alt_ev": s_li_sl_alt,
        "S_Li_SL_prod_ev": s_li_sl_prod,
        "delta_S_Li_ev": s_li_sl_alt - s_li_sl_prod,
        "h_geometry_ev": h_geometry,
        "D_Sf_S2_ev": d_sf,
        "D_SLi_alt_ev": d_sli_alt,
        "h_total_ev": h_total,
        "sign_kept": sign_kept,
        "interval_excludes_zero": excludes_zero,
        "verdict": verdict,
    }
    res["motif_leg"] = block
    res["geometry_axis"] = {"pair": "DEC|SL", **block}
    if verdict == "GEOMETRY_AXIS_STABLE":
        res["certification_scope"] = "method + numerical + geometry axis"
    else:
        res["certification_scope"] = ("method + numerical axis only; geometry axis "
                                      "GEOMETRY_AXIS_UNRESOLVED")
    RESULT.write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    print("S_Li(SL, alt) = %.4f eV  (prod %.4f, delta %+.4f)"
          % (s_li_sl_alt, s_li_sl_prod, s_li_sl_alt - s_li_sl_prod))
    print("h_geometry = %.4f eV ; D_SLi(alt) = %+.4f ; h_total = %.4f"
          % (h_geometry, d_sli_alt, h_total))
    print("sign_kept = %s ; interval excludes 0 = %s" % (sign_kept, excludes_zero))
    print("VERDICT:", verdict)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
