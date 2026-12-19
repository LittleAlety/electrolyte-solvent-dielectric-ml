#!/usr/bin/env python3
"""U11-C09 extension: second batch of unlike dimers to widen the synergy test."""
from __future__ import annotations
import json
from pathlib import Path
import importlib.util

spec = importlib.util.spec_from_file_location("bd", Path(__file__).with_name("build_solvent_dimers.py"))
bd = importlib.util.module_from_spec(spec); spec.loader.exec_module(bd)

RUN = Path(__file__).resolve().parents[4] / "07_runs" / "06_分子间相互作用" / "u11_interaction_energies"
PAIRS = [("ethylene_glycol", "dmf", 1.603),
         ("ethanolamine", "ethylene_glycol", 0.553),
         ("ethanolamine", "ethanol", 0.483),
         ("ethanolamine", "dmf", 0.413),
         ("ethanol", "dmf", 0.118)]

def main() -> int:
    bd.MONOMERS.setdefault("ethylene_glycol", "OCCO")
    man = json.loads((RUN / "DIMER_GEOMETRY_MANIFEST.json").read_text(encoding="utf-8"))
    have = {d["name"] for d in man["dimers"]}
    added = []
    for a, b, dev in PAIRS:
        name = f"{a}__{b}"
        if name in have:
            continue
        syms, xyz, info = bd.build_dimer(a, b)
        p = RUN / "dimers" / f"{name}.xyz"
        bd.write_xyz(p, syms, xyz)
        man["dimers"].append({"a": a, "b": b, "name": name, "n_atoms": len(syms),
                              "hint_mean_abs_dielectric_dev": dev, "tag": "batch2",
                              "xyz": str(p.relative_to(p.parents[4])), **info})
        added.append(name)
        print("built", name, len(syms), "atoms")
    (RUN / "DIMER_GEOMETRY_MANIFEST.json").write_text(json.dumps(man, indent=2, ensure_ascii=False), encoding="utf-8")
    print("added", len(added))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
