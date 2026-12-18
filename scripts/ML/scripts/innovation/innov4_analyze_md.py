#!/usr/bin/env python
"""INNOVATION-4 analysis: summarise the 200 ps fixed-charge MD preflight for the
dipole-matched pair methanol (exp eps 33.6) vs bromobenzene (exp eps 5.4), and
quantify autocorrelation / effective sample size.

Outputs:
  outputs/innovation/innov4/innov4_md_pair_summary.json
  outputs/innovation/innov4/innov4_md_pair_summary.csv
  PUBLICATION_FIGURES/06_md_pair.png
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs/innovation/innov4"
FIG = ROOT / "PUBLICATION_FIGURES"


def main():
    d = json.loads((INN4 / "md_pair_200ps.json").read_text(encoding="utf-8"))
    z = pd.read_csv(ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv")
    gexp = z.set_index("name")["g_eff"].to_dict()
    rows = []
    for r in d["results"]:
        eps = r["epsilon_md"]; exp = r["epsilon_experimental"]
        # rough relative SE of (eps-1) from the integrated autocorrelation time:
        # Var(var_hat) ~ 2 var^2 / N_eff  =>  SE(eps-1) ~ (eps-1)*sqrt(2/N_eff)
        se_neff = (eps - 1.0) * np.sqrt(2.0 / max(r["n_eff"], 1e-9))
        rows.append({
            "system": r["system"], "epsilon_experimental": exp, "epsilon_md": eps,
            "ratio_md_over_exp": round(eps / exp, 3),
            "epsilon_block_sd": r["epsilon_block_sd"],
            "se_eps_minus_1_from_Neff": round(float(se_neff), 2),
            "kirkwood_g_md": r["kirkwood_g"],
            "g_eff_kirkwood_frohlich": round(float(gexp.get(r["system"], float("nan"))), 3),
            "mu_md_D": r["mu_single_D"], "n_molecules": r["n_molecules"],
            "production_ps": r["production_ps"],
            "tau_int_samples": r["tau_int_samples"], "n_eff": r["n_eff"],
            "wall_seconds": r["wall_seconds"],
        })
    df = pd.DataFrame(rows)
    df.to_csv(INN4 / "innov4_md_pair_summary.csv", index=False)
    summary = {
        "schema": "innov4.md_pair_summary/v1",
        "protocol": "OpenFF 2.1.0 + NAGL am1bcc charges; fixed-density NVT at experimental V_m; "
                    "120 molecules; 30 ps equil; 200 ps production; 20 fs sampling; 2 fs timestep",
        "status": "PREFLIGHT_NOT_CONVERGED",
        "systems": rows,
        "expected_ratio_fixed_charge_B100_reference": 0.6027,
        "conclusion": "Both systems underestimate epsilon with fixed-charge MD (methanol 0.50, "
                      "bromobenzene 0.40; B100 mean 0.60), but the ordering is preserved "
                      "(methanol/bromobenzene ratio 7.8 vs experimental 6.2) despite nearly "
                      "identical DFT dipoles (1.626 vs 1.631 D). The dipole alone is not "
                      "sufficient; H-bonding/local structure matters. Effective sample sizes "
                      "are very small (n_eff 8.5 and 15.1), so neither epsilon is converged; "
                      "block SD underestimates the true uncertainty.",
        "limits": [
            "200 ps production is preflight only; integrated autocorr tau ~ 590 samples (11.8 ps) "
            "for methanol and 331 samples (6.6 ps) for bromobenzene; n_eff 8.5/15.1",
            "fixed-charge (non-polarizable) force field systematically underestimates epsilon",
            "NVT at fixed experimental molar volume (no NPT)",
            "no RDF / H-bond / coordination / diffusion analysis in this run",
            "120 molecules (finite-size check not performed)",
            "single seed per system",
        ],
    }
    (INN4 / "innov4_md_pair_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    # figure
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    x = np.arange(len(df)); w = 0.36
    ax.bar(x - w / 2, df.epsilon_experimental, w, label="experiment", color="#2ca02c")
    ax.bar(x + w / 2, df.epsilon_md, w, label="MD (fixed charge, 200 ps)", color="#d62728")
    ax.set_xticks(x); ax.set_xticklabels(df.system)
    ax.set_ylabel("static relative permittivity")
    ax.set_title("Dipole-matched pair (DFT mu 1.63 D): methanol vs bromobenzene")
    for i, r in df.iterrows():
        ax.text(i + w / 2, r.epsilon_md + 0.8, f"{r.epsilon_md:.1f}", ha="center", fontsize=8)
        ax.text(i - w / 2, r.epsilon_experimental + 0.8, f"{r.epsilon_experimental:.1f}", ha="center", fontsize=8)
    ax.legend()
    fig.tight_layout(); fig.savefig(FIG / "06_md_pair.png", dpi=160); plt.close(fig)
    print(df.to_string())


if __name__ == "__main__":
    main()
