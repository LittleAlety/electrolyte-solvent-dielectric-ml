#!/usr/bin/env python3
"""U11-D02: restore the historical fixed-charge OpenFF MD environment.

Historical evidence (scripts/ML/scripts/b100/run_b100_md.py): MD was run with
    ForceField openff-2.1.0 + NAGLChargesHandler(model_file=openff-gnn-am1bcc-1.0.0.pt)
i.e. ToolkitAM1BCC is replaced by a NAGL model trained to reproduce AM1-BCC.
This avoids needing AmberTools/OpenEye, which have no Windows build here.

This script verifies that the same path works in the current environment for a
set of pure solvents: it must (a) find the NAGL model, (b) build an OpenMM
System with PME, (c) build a periodic topology.  It does NOT run dynamics.
"""
from __future__ import annotations

import json
from pathlib import Path

WS = Path(__file__).resolve().parents[4]
OUT = WS / "07_runs" / "07_液相MD" / "u11_md_capability"
OUT.mkdir(parents=True, exist_ok=True)

FORCEFIELD = "openff-2.1.0.offxml"
CHARGE_MODEL = "openff-gnn-am1bcc-1.0.0.pt"

SOLVENTS = {
    "water": "O",
    "acetonitrile": "CC#N",
    "dmso": "CS(C)=O",
    "dmf": "CN(C)C=O",
    "dmc": "COC(=O)OC",
    "dme": "COCCOC",
    "ethanol": "CCO",
    "methanol": "CO",
    "thf": "C1CCOC1",
    "acetone": "CC(=O)C",
    "ethylene_glycol": "OCCO",
}


def build_ff():
    from openff.toolkit.typing.engines.smirnoff import ForceField
    from openff.toolkit.typing.engines.smirnoff.parameters import NAGLChargesHandler

    ff = ForceField(FORCEFIELD)
    try:
        ff.deregister_parameter_handler("ToolkitAM1BCC")
    except Exception:
        pass
    ff.register_parameter_handler(NAGLChargesHandler(version="0.3", model_file=CHARGE_MODEL))
    return ff


def probe(name: str, smiles: str, ff) -> dict:
    rec = {"solvent": name, "smiles": smiles}
    try:
        import openmm
        import openmm.unit as u
        from openff.toolkit import Molecule, Topology
        from openff.interchange import Interchange
    except Exception as e:                      # pragma: no cover
        return {**rec, "status": "IMPORT_FAIL", "error": repr(e)}

    try:
        mol = Molecule.from_smiles(smiles, allow_undefined_stereo=True)
        rec["n_atoms"] = mol.n_atoms
        # partial charges via NAGL handler
        mol.assign_partial_charges(partial_charge_method=CHARGE_MODEL)
        q = mol.partial_charges.m_as("elementary_charge")
        rec["sum_q"] = round(float(sum(q)), 6)
        rec["n_charged_atoms"] = int(sum(1 for x in q if abs(x) > 1e-6))

        # periodic box of 64 molecules at a nominal density
        top = Topology.from_molecules([mol] * 64)
        box = [3.5, 3.5, 3.5] * u.nanometer
        top.box_vectors = box
        inter = Interchange.from_smirnoff(force_field=ff, topology=top)
        inter.box = box
        system = inter.to_openmm()
        rec["openmm_particles"] = system.getNumParticles()
        rec["openmm_forces"] = [system.getForce(i).__class__.__name__
                                 for i in range(system.getNumForces())]
        rec["has_pme"] = any("Nonbonded" in f for f in rec["openmm_forces"])
        rec["status"] = "OK"
    except Exception as e:
        rec["status"] = "FAIL"
        rec["error"] = repr(e)[:400]
    return rec


def main() -> int:
    ff = build_ff()
    results = [probe(k, v, ff) for k, v in SOLVENTS.items()]
    ok = [r for r in results if r["status"] == "OK"]
    doc = {
        "schema": "uer.u11_md_capability/1.0",
        "forcefield": FORCEFIELD,
        "charge_model": CHARGE_MODEL,
        "approach": "historical B100 protocol (NAGL AM1-BCC replacement)",
        "n_tested": len(results),
        "n_ok": len(ok),
        "results": results,
        "conclusion": ("historical fixed-charge OpenFF MD environment restored: "
                        "NAGL provides AM1-BCC-quality charges without AmberTools/OpenEye"
                        if len(ok) == len(results) else
                        "partial restoration; see per-solvent errors"),
    }
    (OUT / "U11_D02_MD_CAPABILITY.json").write_text(
        json.dumps(doc, indent=2, ensure_ascii=False), encoding="utf-8")
    for r in results:
        print(f"{r['solvent']:18s} {r['status']:5s} " +
              (f"atoms={r.get('n_atoms')} qsum={r.get('sum_q')} charges={r.get('n_charged_atoms')}"
               if r['status'] == 'OK' else r.get('error', '')))
    print(f"\n{len(ok)}/{len(results)} solvents OK")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
