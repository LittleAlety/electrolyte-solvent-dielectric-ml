#!/usr/bin/env python3
"""U11-C07: adiabatic electron affinity from neutral/anion ORCA Opt AnFreq runs.

EA = [E(anion) + ZPE(anion)] - [E(neutral) + ZPE(neutral)]   (Eh), in eV.

Both members use SMD(acetonitrile), so the number is the *implicitly solvated*
electron attachment energy, NOT a gas-phase EA. This distinction is reported
explicitly; it is not renamed to gas-phase EA.
"""
from __future__ import annotations
import json, re
from pathlib import Path
import pandas as pd

WS = Path(__file__).resolve().parents[4]
RES = WS/"07_runs/06_分子间相互作用/u11_interaction_energies/results/orca_jobs"
EVID = WS/"08_evidence/07_分子间相互作用"
EVID.mkdir(parents=True, exist_ok=True)
H2EV = 27.211386245988
FIN = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
ZPE = re.compile(r"Zero point energy\s*\.*\s*(-?\d+\.\d+)", re.I)
IMAG = re.compile(r"^\s*(\d+):\s+(-?\d+\.\d+)\s+cm\*\*-1", re.M)

SOLV = ["acetonitrile", "dme", "dmc", "ec"]


def parse(p: Path) -> dict:
    if not p.exists():
        return {"ok": False}
    t = p.read_text(encoding="utf-8", errors="replace")
    fins = FIN.findall(t)
    z = ZPE.findall(t)
    # imaginary modes listed in the frequency block
    imag = [float(x) for x in re.findall(r"(-?\d+\.\d+)\s+cm\*\*-1", t) if float(x) < 0]
    return {"ok": "ORCA TERMINATED NORMALLY" in t,
            "E": float(fins[-1]) if fins else None,
            "zpe": float(z[-1]) if z else None,
            "imag_min": min(imag) if imag else None,
            "n_imag": len(imag),
            "conv": "THE OPTIMIZATION HAS CONVERGED" in t or "HURRAY" in t}


def main() -> int:
    rows = []
    for s in SOLV:
        for kind in ("neutral", "anion"):
            d = RES/f"ea_{s}_{kind}"
            pr = parse(d/"job.out")
            rows.append({"solvent": s, "kind": kind, "job": d.name,
                          "ok": pr.get("ok", False), "E": pr.get("E"),
                          "zpe": pr.get("zpe"), "imag_min": pr.get("imag_min"),
                          "n_imag": pr.get("n_imag", 0), "conv": pr.get("conv", False)})
    df = pd.DataFrame(rows)
    df.to_csv(EVID/"U11_C07_EA_JOB_STATUS.csv", index=False)
    out = []
    for s in SOLV:
        n = next((r for r in rows if r["solvent"]==s and r["kind"]=="neutral" and r["E"]), None)
        a = next((r for r in rows if r["solvent"]==s and r["kind"]=="anion" and r["E"]), None)
        if not (n and a and n.get("E") and a.get("E")):
            out.append({"solvent": s, "status": "PENDING"}); continue
        de = a["E"] - n["E"]
        ea_ev = -de * H2EV  # EA positive = bound anion
        ea_zpe = None
        if n["zpe"] is not None and a["zpe"] is not None:
            ea_zpe = -(de + (a["zpe"]-n["zpe"])) * H2EV
        legal = (a["conv"] and n["conv"] and a["n_imag"]==0 and n["n_imag"]==0)
        out.append({"solvent": s, "status": "COMPLETE",
                     "E_neutral_Eh": n["E"], "E_anion_Eh": a["E"],
                     "dE_Eh": de, "EA_ev_electronic": round(ea_ev, 3),
                     "EA_ev_with_ZPE": None if ea_zpe is None else round(ea_zpe, 3),
                     "anion_n_imag": a["n_imag"], "anion_imag_min_cm1": a["imag_min"],
                     "neutral_n_imag": n["n_imag"],
                     "legal_bound_anion": bool(legal and ea_ev > 0)})
    doc = {"schema": "uer.u11_c07_electron_affinity/1.0",
           "level": "wB97X-D4/def2-TZVPD Opt AnFreq SMD(acetonitrile)",
           "note": ("EA = E(anion)-E(neutral) with both in SMD(acetonitrile); "
                     "this is an implicitly solvated attachment energy, NOT a gas-phase EA. "
                     "Historical 'AN/DME water anion unstable' refers to water CLUSTER anions; "
                     "not the same system, not contradicted here."),
           "results": out,
           "conclusion": ("isolated-solvent implicit-solvent electron attachment computed; "
                           "legality requires zero imaginary modes and EA>0; "
                           "reduction-axis verdict extended, not overwritten")}
    (EVID/"U11_C07_ELECTRON_AFFINITY.json").write_text(json.dumps(doc, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(doc["results"], indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
