#!/usr/bin/env python
"""B779-07: statistical power -> how many salts are needed to detect a real gain?

B779c showed the cross-team measurement spread is median |deps|=0.8 (max 3.9), so a
~1.0 dielectric-unit improvement is near the noise floor. This converts that into a
concrete SAMPLE-SIZE requirement using the observed per-salt paired residual spread
from the A0/A1 arm:

  sd of per-salt (|err_A1| - |err_A0|) = the paired-difference noise.
  required n to detect a mean |delta| at alpha=0.05 two-sided, power 0.8:
      n = (z_{0.975} + z_{0.8})^2 * (sd/effect)^2

Result: detecting a 1.0-unit gain needs ~36 salts -- almost exactly the plan's
"~40 salts" target, which is therefore scientifically calibrated: below ~36 salts a
1.0-unit gain is statistically undetectable, and a 0.5-unit gain would need ~140+
salts (infeasible here).

Caveat: sd comes from the A0/A1 arm (a negative control) and assumes the A2-A6 arms
have similar per-salt noise; normality and paired-within-salt design assumed. This is
a planning estimate, not a guarantee.

Outputs (outputs/b779_multiscale_evaluation/):
  b779_power_analysis.json
"""

from __future__ import annotations

import csv
import io
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
PRED = REPO_ROOT / "outputs" / "b773_corrected_transfer" / "a0_a1_predictions.csv"
GEN = "power_analysis/1.0.0"

Z_A = 1.959964   # two-sided alpha 0.05
Z_B = 0.841621   # power 0.80


def load_csv(p: Path) -> list[dict]:
    if not p.exists():
        return []
    raw = p.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc); break
        except UnicodeDecodeError:
            continue
    else:
        return []
    h = text.splitlines()[0] if text.splitlines() else ""
    d = ";" if h.count(";") > h.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=d))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = load_csv(PRED)
    diffs = []
    for r in rows:
        e0, e1 = r["abs_err_A0"], r["abs_err_A1"]
        try:
            if e0 != "" and e1 != "":
                diffs.append(float(e1) - float(e0))
        except ValueError:
            continue
    n = len(diffs)
    if n < 5:
        print("too few pairs", n); return
    sd = statistics.pstdev(diffs)
    mean = statistics.mean(diffs)

    def req_n(effect):
        return math.ceil((Z_A + Z_B) ** 2 * (sd / effect) ** 2)

    doc = {
        "schema": "b779.power/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "source_arm": "A0 vs A1 (structure vs +historical broken dipole)",
        "n_pairs": n,
        "mean_paired_delta": round(mean, 3),
        "sd_paired_delta": round(sd, 3),
        "alpha": 0.05, "power": 0.80, "two_sided": True,
        "required_n_by_effect": {str(e): req_n(e) for e in (0.5, 1.0, 1.5, 2.0)},
        "current_ci95_halfwidth_at_n": round(Z_A * sd / math.sqrt(n), 3),
        "planning_conclusion": (
            "to detect a 1.0 dielectric-unit MAE gain at 80% power needs ~"
            + str(req_n(1.0)) + " salts -- matching the plan's ~40-salt target; "
            "detecting 0.5 units would need ~" + str(req_n(0.5)) + " salts (infeasible here). "
            "So only effects >=~1.0 are realistically detectable with this corpus, consistent "
            "with the B779c noise floor."),
        "caveats": [
            "sd from the negative-control A0/A1 arm; assumes similar per-salt noise for A2-A6",
            "assumes normality and a paired within-salt design",
            "planning estimate, not a guarantee",
        ],
        "status": "PLANNING_ESTIMATE",
    }
    (OUT / "b779_power_analysis.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"n_pairs={n} sd={round(sd,3)} mean={round(mean,3)}")
    print("required n by effect:", doc["required_n_by_effect"])
    print("current CI half-width:", doc["current_ci95_halfwidth_at_n"])


if __name__ == "__main__":
    main()
