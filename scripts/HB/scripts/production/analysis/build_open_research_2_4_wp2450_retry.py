#!/usr/bin/env python3
"""OPEN RESEARCH 2.4 WP2450: retry AN/DME anion in SMD(water).

The 2.2 "water" anion jobs (`AN_anion_water`, `DME_anion_water`) were labelled
water but their inputs were missing SMD(water) (only gas-like wB97X-D4 with
SlowConv).  They failed SCF.  This retry uses the DMC recipe that did converge:
wB97X-D4/ma-def2-TZVPP TightSCF SMD(water) STAB, MaxIter 500.  DMC is carried
along as the control from the 2.2 successful job.
"""
from __future__ import annotations

import csv
import re
import subprocess
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
BASE = REPO / "work/or_2_4/wp2450"
OUT = REPO / "outputs/physics_completion/open_research_2_4/wp2450_20261218"
ORCA = Path(r"E:/ORCA软件/ORCA/orca_6_1_1/orca.exe")
EH = 27.211386245988
MOLS = ("DMC", "AN", "DME")


def _parse(out: Path):
    t = out.read_text(encoding="utf-8", errors="ignore")
    res = {"terminated": "ORCA TERMINATED NORMALLY" in t,
           "scf_converged": "SCF CONVERGED AFTER" in t}
    es = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t)
    res["energy_eh"] = float(es[-1]) if es else None
    cds = re.findall(r"Total Energy after SMD CDS correction\s*=\s*(-?\d+\.\d+)", t)
    res["energy_after_cds_eh"] = float(cds[-1]) if cds else None
    m = re.search(r"Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)", t)
    res["s2"] = float(m.group(1)) if m else None
    res["stability_stable"] = "The stability analysis shows that the wavefunction is stable" in t
    if res["terminated"]:
        res["note"] = "ok"
    elif "unstable" in t:
        res["note"] = ("SCF converged but wavefunction unstable (STAB attempts failed); no legal anion state; "
                       "energy_after_cds is not a legal EA (no FINAL SINGLE POINT)")
    else:
        res["note"] = "failed"
    return res


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for mol in MOLS:
        src = REPO / f"work/or_2_2/wp5diag/{mol}_anion_water"
        d = BASE / f"{mol}_anion_water"
        d.mkdir(parents=True, exist_ok=True)
        if not (d / "geom.xyz").exists():
            (d / "geom.xyz").write_text((src / "geom.xyz").read_text(encoding="utf-8"), encoding="utf-8")
        inp = d / "job.inp"
        if not inp.exists():
            inp.write_text(
                "! wB97X-D4 ma-def2-TZVPP TightSCF SMD(water) STAB\n"
                "%maxcore 2000\n%pal nprocs 4 end\n%scf MaxIter 500 end\n"
                "* xyzfile -1 2 geom.xyz\n", encoding="utf-8")
        out = d / "job.out"
        done_marker = out.exists() and (
            "ORCA TERMINATED NORMALLY" in out.read_text(encoding="utf-8", errors="ignore")
            or "ORCA finished by error termination" in out.read_text(encoding="utf-8", errors="ignore"))
        if not done_marker:
            with out.open("w", encoding="utf-8") as fh:
                subprocess.run([str(ORCA), "job.inp"], cwd=str(d), stdout=fh, stderr=subprocess.DEVNULL)
        r = _parse(out)
        neutral = _parse(REPO / f"work/or_2_2/wp5diag/{mol}_neutral_water/job.out")
        r.update({"molecule": mol, "medium": "water",
                  "neutral_energy_eh": neutral["energy_eh"], "neutral_ok": neutral["terminated"],
                  "job_dir": str(d.relative_to(REPO))})
        if (r["energy_eh"] is not None and neutral["energy_eh"] is not None
                and r["terminated"] and r["stability_stable"]):
            r["EA_ev"] = (neutral["energy_eh"] - r["energy_eh"]) * EH
            r["EA_positive"] = r["EA_ev"] > 0
        rows.append(r)
        print(mol, r["terminated"], r["scf_converged"], r.get("energy_eh"), r.get("EA_ev"),
              r.get("s2"), r["stability_stable"], flush=True)
    fields = ["molecule", "medium", "terminated", "scf_converged", "anion_energy_eh",
              "anion_energy_after_cds_eh", "neutral_energy_eh", "EA_ev", "EA_positive", "s2",
              "stability_stable", "neutral_ok", "note", "job_dir"]
    for r in rows:
        r["anion_energy_eh"] = r.pop("energy_eh")
        r["anion_energy_after_cds_eh"] = r.pop("energy_after_cds_eh")
    with (OUT / "wp2450_anion_water_retry.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)
    print("WP2450 retry OK", len(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
