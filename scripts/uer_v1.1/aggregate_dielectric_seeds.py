#!/usr/bin/env python3
"""U11-D03: aggregate independent MD seeds for one solvent and give a verdict.

Reports mean over seeds, the seed-to-seed spread, and an explicit comparison to
the experimental dielectric constant. Verdict rules are pre-registered:
  - CONVERGED            : seed spread < 5% and |mean-experiment|/experiment < 10%
  - SYSTEMATIC_BIAS      : seed spread < 5% but deviation > 10%  (consistent but wrong)
  - NOT_CONVERGED        : seed spread >= 5%
"""
from __future__ import annotations
import json
from pathlib import Path
import statistics as st

WS = Path(__file__).resolve().parents[4]
DIR = WS / "07_runs" / "07_液相MD" / "u11_dielectric"
EVID = WS / "08_evidence" / "07_分子间相互作用"

EXPERIMENT = {  # static dielectric constant near 298 K
    "acetonitrile": 35.9, "dmso": 46.7, "dmf": 36.7, "water": 78.4,
    "methanol": 32.7, "ethanol": 24.5, "acetone": 20.7, "dme": 7.3,
}


def main() -> int:
    docs = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(DIR.glob("U11_D03_*_eps.json"))]
    if not docs:
        print("no dielectric runs found")
        return 1
    by_solv: dict[str, list] = {}
    for d in docs:
        by_solv.setdefault(d["solvent"], []).append(d)

    out = {"schema": "uer.u11_dielectric_summary/1.0", "solvents": {}}
    for solv, runs in by_solv.items():
        # keep only longest production per seed
        best: dict[int, dict] = {}
        for r in runs:
            s = r["seed"]
            if s not in best or r["prod_ps"] > best[s]["prod_ps"]:
                best[s] = r
        eps = [r["epsilon_from_dipole_fluctuation"] for r in best.values()]
        prods = sorted({r["prod_ps"] for r in best.values()})
        mean = st.mean(eps)
        spread = (max(eps) - min(eps)) / mean * 100 if len(eps) > 1 else float("nan")
        exp = EXPERIMENT.get(solv)
        dev_pct = abs(mean - exp) / exp * 100 if exp else None
        if len(eps) < 2:
            verdict = "INSUFFICIENT_SEEDS"
        elif spread >= 5:
            verdict = "NOT_CONVERGED"
        elif dev_pct is not None and dev_pct <= 10:
            verdict = "CONVERGED"
        else:
            verdict = "SYSTEMATIC_BIAS"
        out["solvents"][solv] = {
            "n_seeds": len(eps), "production_ps": prods,
            "epsilon_per_seed": eps, "epsilon_mean": round(mean, 3),
            "seed_spread_pct": None if spread != spread else round(spread, 2),
            "experiment_epsilon": exp,
            "deviation_vs_experiment_pct": None if dev_pct is None else round(dev_pct, 1),
            "verdict": verdict,
            "timing_note": "fixed-charge openff-2.1.0 + NAGL AM1-BCC; NVT at nominal density",
        }

    (EVID / "U11_D03_DIELECTRIC_SEED_SUMMARY.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
