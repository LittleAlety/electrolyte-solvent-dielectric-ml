#!/usr/bin/env python3
"""P4 screening endpoint analysis for PLAN WP2-STRICT-48.

For each of the three target states, compare the GFN2-relaxed endpoints of its
(screened) candidates against each other and against the production primary
geometry.  This decides the coverage route:

  * endpoints form >1 cluster AND at least one cluster is NOT the production
    minimum  -> `multi_basin_coverage` is available;
  * endpoints collapse onto the production minimum -> only
    `single_basin_verified` is honest.

Read-only: writes only its own JSON under strict48_v2/.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (repo root on sys.path)

import numpy as np

REPO = _paths.REPO_ROOT
sys.path.insert(0, str(REPO / "scripts"))
# The FROZEN dedup primitive -- using the repo's own function instead of a
# re-implementation is what makes this analysis admissible.  kabsch_rmsd is
# explicitly a HEAVY-ATOM, proper-rotation (no reflection) RMSD; an all-atom
# re-implementation would not be comparable to the 0.35 A cutoff.
from build_li_motifs import kabsch_rmsd  # noqa: E402
PKG = REPO / "work" / "hpc_four_state_p4_xtb_screening_v1" / "tasks"
OUT = REPO / "outputs" / "physics_completion" / "recovery" / "strict48_v2"

TARGETS = ["DMC__M_plus", "DMC__LiM_2plus", "EC__LiM_2plus"]
PRIMARY = {
    "DMC__M_plus": "work/hpc_frontier_localization_v1/tasks/DMC__M_plus__primary/geom.xyz",
    "DMC__LiM_2plus": "work/hpc_frontier_localization_v1/tasks/DMC__LiM_2plus__primary/geom.xyz",
    "EC__LiM_2plus": "work/hpc_frontier_localization_v1/tasks/EC__LiM_2plus__primary/geom.xyz",
}
DEDUP_RMSD = 0.35          # the frozen dedup cutoff (Å)


def read_xyz(path: Path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    n = int(lines[0].split()[0])
    syms, xyz = [], []
    for ln in lines[2:2 + n]:
        parts = ln.split()
        syms.append(parts[0])
        xyz.append([float(x) for x in parts[1:4]])
    return syms, np.asarray(xyz)


def heavy_only(syms, xyz):
    """Heavy-atom arrays, exactly the selection the frozen dedup applies."""
    idx = [i for i, s in enumerate(syms) if s != "H"]
    return "".join(syms[i] for i in idx), np.asarray([xyz[i] for i in idx])


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    report = {"schema": "strict48_p4_endpoint_analysis_v1",
              "dedup_rmsd_a": DEDUP_RMSD, "states": {}}

    for state in TARGETS:
        sd = PKG / state
        if not sd.is_dir():
            report["states"][state] = {"error": "task dir missing"}
            continue
        entries = []
        for task in sorted(p for p in sd.iterdir() if p.is_dir()):
            end = task / "xtbopt.xyz"
            start = task / "geom.xyz"
            if not end.is_file():
                entries.append({"task": task.name, "note": "no xtbopt.xyz"})
                continue
            syms_e, xyz_e = read_xyz(end)
            rec = {
                "task": task.name,
                "candidate_id": json.loads((task / "candidate.json").read_text(
                    encoding="utf-8")).get("candidate_id", task.name)
                if (task / "candidate.json").is_file() else task.name,
                "endpoint_sha256": sha256(end),
                "natoms": len(syms_e),
                "elements": "".join(sorted(set(syms_e))),
            }
            if start.is_file():
                syms_s, xyz_s = read_xyz(start)
                if syms_s == syms_e:
                    hs, hv = heavy_only(syms_s, xyz_s)
                    he, ev = heavy_only(syms_e, xyz_e)
                    rec["start_to_endpoint_heavy_rmsd"] = round(kabsch_rmsd(hv, ev), 4)
                    rec["n_heavy"] = len(hs)
            entries.append({**rec, "_heavy": heavy_only(syms_e, xyz_e)[1],
                            "_hsyms": heavy_only(syms_e, xyz_e)[0]})

        # pairwise ENDPOINT (heavy-atom) RMSD -- the frozen dedup quantity
        real = [e for e in entries if "_heavy" in e]
        pairs = []
        for i in range(len(real)):
            for j in range(i + 1, len(real)):
                try:
                    r = kabsch_rmsd(real[i]["_heavy"], real[j]["_heavy"])
                except ValueError as exc:
                    pairs.append({"a": real[i]["task"], "b": real[j]["task"],
                                  "error": str(exc)})
                    continue
                pairs.append({"a": real[i]["task"], "b": real[j]["task"],
                              "heavy_rmsd_a": round(r, 4),
                              "same_basin": r <= DEDUP_RMSD})

        # endpoint vs production primary (heavy atoms, same primitive)
        vs_primary = []
        prim = REPO / PRIMARY[state]
        if prim.is_file():
            syms_p, xyz_p = read_xyz(prim)
            hp, pv = heavy_only(syms_p, xyz_p)
            for e in real:
                if e["_hsyms"] != hp:
                    vs_primary.append({"task": e["task"],
                                       "error": "heavy element order differs"})
                    continue
                r = kabsch_rmsd(e["_heavy"], pv)
                vs_primary.append({"task": e["task"], "heavy_rmsd_a": round(r, 4),
                                   "is_production_minimum": r <= DEDUP_RMSD})

        # cluster count among endpoints
        n_real = len(real)
        merged = sum(1 for p in pairs if p.get("same_basin"))
        n_clusters = n_real - merged if n_real else 0
        new_basins = [v for v in vs_primary if v.get("is_production_minimum") is False]

        route = "UNDETERMINED"
        if n_real:
            if new_basins:
                route = "multi_basin_coverage_possible"
            elif all(v.get("is_production_minimum") for v in vs_primary if "rmsd_a" in v):
                route = "single_basin_verified_only"

        for e in entries:
            for k in ("_heavy", "_hsyms"):
                e.pop(k, None)
        report["states"][state] = {
            "tasks": entries,
            "pairwise_endpoint": pairs,
            "endpoint_vs_production": vs_primary,
            "n_endpoints": n_real,
            "n_endpoint_clusters": n_clusters,
            "route_hint": route,
        }
        print(f"{state}: endpoints={n_real} clusters={n_clusters} route={route}")
        for v in vs_primary:
            print(f"    {v['task']:<40} rmsd_to_production={v.get('heavy_rmsd_a')}"
                  f" production_minimum={v.get('is_production_minimum')}")

    out = OUT / "p4_endpoint_analysis.json"
    out.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n",
                   encoding="utf-8")
    print(f"\nwrote {out.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
