#!/usr/bin/env python
"""PUBLICATION_FIGURES/09_md_convergence.png: eps_MD vs production length (120 molecules).

Shows all 120-molecule runs for methanol / bromobenzene with seed and n_eff, plus
the experimental value (dashed line). Sensitive to unconverged sampling - the
figure is meant to show that, not a converged constant.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
FIG = ROOT / "PUBLICATION_FIGURES"
INN4 = ROOT / "outputs/innovation/innov4"


def main():
    d = json.loads((INN4 / "md_long_run_summary.json").read_text(encoding="utf-8"))
    rows = [r for r in d["rows"] if r.get("n_molecules") == 120]
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.0))
    for a, sysname in zip(ax, ["methanol", "Bromobenzene"]):
        sub = [r for r in rows if r["system"] == sysname]
        # jitter seeds slightly for visibility
        seeds = sorted({r["seed"] for r in sub})
        for si, sd in enumerate(seeds):
            rr = [r for r in sub if r["seed"] == sd]
            x = [r["production_ps"] for r in rr]
            y = [r["epsilon_md"] for r in rr]
            a.scatter(x, y, s=30 + 3 * np.array([r["n_eff"] for r in rr]),
                      label=f"seed {sd}", alpha=.8)
            for r in rr:
                a.annotate(f"n_eff {r['n_eff']:.0f}",
                           (r["production_ps"], r["epsilon_md"]),
                           fontsize=6, xytext=(4, 4), textcoords="offset points")
        eexp = sub[0]["epsilon_experimental"]
        a.axhline(eexp, ls="--", color="k", lw=1, label=f"exp {eexp}")
        a.set_xscale("log")
        a.set_xlabel("production length / ps")
        a.set_ylabel("ε_MD")
        a.set_title(sysname)
        a.grid(alpha=.3)
        a.legend(fontsize=7)
    fig.suptitle("MD static permittivity vs production length (120 molecules; fixed-charge force field)")
    fig.tight_layout()
    out = FIG / "09_md_convergence.png"
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
