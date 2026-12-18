#!/usr/bin/env python
"""DESIGN-05 WP0521: polarizable MD technical feasibility audit (no production MD)."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design05/wp0521"
OUT.mkdir(parents=True, exist_ok=True)
HPC_NOTES = {
    "host": "WHU-HPC 202.114.96.180", "ssh_reachable": True,
    "partitions": ["hpxg (1 day limit, mix/alloc nodes)", "hpib"],
    "software_observed": {"orca": "~/project/soft/orca7 (ORCA 7)", "xtb": "~/project/soft/xtb (xtb 6.7.1)",
                          "gromacs": "module gromacs/2025-cpu and gromacs/2025-gpu",
                          "openmm_local": "E:/conda_md (OpenMM 8.6.1)"},
    "polarizable_force_fields": "not found (no AMOEBA/Drude/fluctuating-charge parameter set installed)",
    "am1bcc": "not available in prior audit (b778); not re-tested on HPC",
    "existing_jobs": "5173006 (opt_La_L) running; no MD job submitted by DESIGN-05",
}


def probe_local_openmm_env():
    py = Path("E:/conda_md/python.exe")
    code = r'''
import json
out={}
for m in ["openmm","openff.toolkit","openff.interchange","openmmforcefields","parmed","mdtraj","rdkit"]:
    try:
        mod=__import__(m); out[m]="OK:"+str(getattr(mod,"__version__",""))
    except Exception as e:
        out[m]="MISSING:"+str(e)[:80]
try:
    from openff.toolkit import Molecule
    mol=Molecule.from_smiles("CO")
    try:
        mol.assign_partial_charges("am1bcc")
        out["am1bcc_test"]="OK"
    except Exception as e:
        out["am1bcc_test"]="FAIL:"+str(e)[:160]
except Exception as e:
    out["am1bcc_test"]="SKIP:"+str(e)[:120]
try:
    from openmm.app import ForceField
    ff=ForceField()
    out["openmm_forcefield_loaded"]=True
except Exception as e:
    out["openmm_forcefield_loaded"]="FAIL:"+str(e)[:100]
try:
    import openmm
    out["openmm_platforms"]=[openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
except Exception as e:
    out["openmm_platforms"]="ERR"
print(json.dumps(out))
'''
    try:
        r = subprocess.run([str(py), "-c", code], capture_output=True, text=True, timeout=120)
        try:
            return json.loads(r.stdout.strip().splitlines()[-1])
        except Exception:
            return {"error": r.stdout[-500:] + r.stderr[-500:]}
    except Exception as e:
        return {"error": str(e)}


def main():
    env = probe_local_openmm_env()
    local_ok = {m: False for m in ["openmm"]}
    audit = {
        "schema": "design05.wp0521/v1",
        "local_conda_md_probe": env,
        "hpc": HPC_NOTES,
        "pre_registered_md_feasibility_criteria": [
            "1. complete validated force-field parameters for one neutral pure liquid (polarizable/Drude/fluctuating-charge if dielectric objective)",
            "2. stable energy/temperature/pressure trajectory; density within 2% of experiment",
            "3. polarization stability (no charge/Drude catastrophe)",
            "4. dielectric response definition appropriate for neutral liquid (dipole fluctuations, conducting boundary conditions documented)",
            "5. independent repeats (>=3) and finite-size check",
            "6. block bootstrap / effective sample size convergence for dielectric AND viscosity separately",
        ],
        "status": "BLOCKED_ENVIRONMENT_INCOMPLETE",
        "blocking_reasons": [
            "no validated polarizable/Drude/fluctuating-charge force field installed locally or on HPC",
            "am1bcc charge generation unavailable; mmff94/gasteiger insufficient for polar solvent dielectric modeling",
            "fixed-charge MD historically failed the dielectric gate (B740: 1/12 pass, 11/12 underestimated; b778 BLOCKED)",
            "no converged pure-liquid benchmark can be produced within this batch; production binary MD not justified",
        ],
        "what_would_unblock": [
            "install AmberTools/sqm or NAGL for am1bcc; provide AMOEBA/Drude/fluctuating-charge FF parameters",
            "or an OpenFF polarizable route with validated parameter coverage",
            "allocate GPU/CPU time for >=3 independent repeats and convergence analysis",
        ],
        "results_claimed": "none; no MD dielectric, viscosity, density or mechanism validation claimed",
        "fallback_work_done": "pair descriptors (WP0509), xTB dimer pilot (WP0510), excess thermo matching (WP0513), "
                              "calibration/abstention (WP0518/0519), experiment-assisted design (WP0520)",
    }
    (OUT / "md_feasibility_audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    (OUT / "result_summary.json").write_text(json.dumps({
        "schema": "design05.wp0521/v1", "status": audit["status"],
        "local_probe": env, "blocking_reasons": audit["blocking_reasons"],
        "D5_G?": "no MD gate; WP0521 is feasibility", "results_claimed": "none"}, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({"status": audit["status"], "local_probe": env}, indent=1)[:1200])


if __name__ == "__main__":
    main()
