#!/usr/bin/env python
"""Figure 07: methanol MD structure check (O-O and O-H RDF + MSD).

Reads outputs/innovation/innov4/md_methanol_structure.json and writes
PUBLICATION_FIGURES/07_md_structure.png.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs/innovation/innov4"
FIG = ROOT / "PUBLICATION_FIGURES"


def main():
    d = json.loads((INN4 / "md_methanol_structure.json").read_text(encoding="utf-8"))
    r = np.array(d["rdf_r_nm"]); goo = np.array(d["rdf_OO"]); goh = np.array(d["rdf_OH"])
    msd = np.array(d["msd_nm2"])
    t = np.arange(len(msd)) * d["sample_ps"]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].plot(r, goo, label="O-O")
    ax[0].plot(r, goh, label="O-H (inter)")
    ax[0].set_xlabel("r / nm"); ax[0].set_ylabel("g(r)")
    ax[0].set_title(f"methanol RDF (120 mol, {d['production_ps']:.0f} ps)")
    ax[0].legend(); ax[0].grid(alpha=.3)
    ax[1].plot(t, msd, label="MSD (O center)")
    ax[1].set_xlabel("t / ps"); ax[1].set_ylabel("MSD / nm$^2$")
    ax[1].set_title(f"MSD; D_crude={d['D_crude_m2_s']:.2e} m$^2$/s; H-bonds/mol={d['hbonds_per_molecule']:.2f}")
    ax[1].grid(alpha=.3)
    fig.tight_layout()
    FIG.mkdir(exist_ok=True)
    out = FIG / "07_md_structure.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
