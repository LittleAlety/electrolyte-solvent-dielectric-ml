#!/usr/bin/env python3
"""U11-C09: analyse solvent-solvent dimer interaction energies from ORCA output.

Reads downloaded results of the r2SCAN-3c Opt jobs (one directory per job with
job.out) and computes  dE = E(dimer) - E(monomer A) - E(monomer B)  in
kcal/mol.  Also records convergence flags and dipole magnitudes.

No fitting and no new compute: this is purely a deterministic parse of the
ORCA outputs that were produced on the WHU HPC cluster.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd

WS = Path(__file__).resolve().parents[4]
RUN = WS / "07_runs" / "06_分子间相互作用" / "u11_interaction_energies"
RES = RUN / "results" / "orca_jobs"
EVID = WS / "08_evidence" / "07_分子间相互作用"
EVID.mkdir(parents=True, exist_ok=True)
HARTREE_TO_KCAL = 627.5094740631

FINAL_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
DIPOLE_RE = re.compile(r"Magnitude \(Debye\)\s*:\s*([0-9.]+)")


def parse_job_out(path: Path) -> dict:
    txt = path.read_text(encoding="utf-8", errors="replace")
    finals = FINAL_RE.findall(txt)
    dipoles = DIPOLE_RE.findall(txt)
    return {
        "final_energy_Eh": float(finals[-1]) if finals else None,
        "n_sp": len(finals),
        "terminated_normally": "ORCA TERMINATED NORMALLY" in txt,
        "opt_converged": ("THE OPTIMIZATION HAS CONVERGED" in txt) or ("HURRAY" in txt),
        "dipole_debye": float(dipoles[-1]) if dipoles else None,
    }


def main() -> int:
    man = json.loads((RUN / "DIMER_GEOMETRY_MANIFEST.json").read_text(encoding="utf-8"))
    recs = {}
    for jobdir in sorted(RES.iterdir()):
        out = jobdir / "job.out"
        if not out.exists():
            continue
        recs[jobdir.name] = parse_job_out(out)

    rows = []
    for name, info in recs.items():
        rows.append({"job": name, **info})
    df = pd.DataFrame(rows)
    df.to_csv(EVID / "U11_C09_ORCA_JOB_STATUS.csv", index=False)
    print(df.to_string())

    # interaction energies
    inter = []
    for d in man["dimers"]:
        name = d["name"]
        dimer = recs.get(f"dimer_{name}")
        ma = recs.get(f"monomer_{d['a']}")
        mb = recs.get(f"monomer_{d['b']}")
        if not (dimer and ma and mb):
            continue
        e_d = dimer["final_energy_Eh"]
        e_a = ma["final_energy_Eh"]
        e_b = mb["final_energy_Eh"]
        if e_d is None or e_a is None or e_b is None:
            continue
        de = e_d - e_a - e_b
        inter.append({
            "dimer": name, "a": d["a"], "b": d["b"], "n_atoms": d["n_atoms"],
            "E_dimer_Eh": e_d, "E_a_Eh": e_a, "E_b_Eh": e_b,
            "dE_Eh": de, "dE_kcal_mol": de * HARTREE_TO_KCAL,
            "opt_converged": dimer["opt_converged"] and ma["opt_converged"] and mb["opt_converged"],
            "terminated_normally": dimer["terminated_normally"] and ma["terminated_normally"] and mb["terminated_normally"],
            "hint_mean_abs_dielectric_dev": d.get("hint_mean_abs_dielectric_dev"),
            "tag": d.get("tag"),
        })

    if inter:
        di = pd.DataFrame(inter)
        di.to_csv(EVID / "U11_C09_INTERACTION_ENERGIES.csv", index=False)
        print("\nInteraction energies (kcal/mol):")
        print(di[["dimer", "dE_kcal_mol", "opt_converged", "tag"]].to_string(index=False))
        summary = {
            "schema": "uer.u11_c09_interaction_energies/1.0",
            "level_of_theory": "r2SCAN-3c (ORCA 7.0.0, includes D4 and gCP BSSE treatment)",
            "definition": "dE = E(dimer) - E(A) - E(B), separate r2SCAN-3c Opt geometries",
            "n_dimer_results": len(di),
            "all_converged": bool(di["opt_converged"].all()),
            "rows": di.to_dict("records"),
            "note": "descriptive; sample size small; not a causal claim",
        }
        (EVID / "U11_C09_INTERACTION_ENERGIES.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
        print("written evidence", EVID)
    else:
        print("\nNo complete dimer+monomer sets yet.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
