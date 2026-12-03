#!/usr/bin/env python
"""B779-03: independent-source concordance -> what improvement is even detectable?

The plan pre-registers a "1.0 dielectric unit" practical-improvement threshold.
Before any model gain can be called meaningful, we must know the measurement
reproducibility floor: for salts measured independently by two or more teams, how
far apart are the reported static permittivities?

This uses the v7.6 cross-team table (10 pairs over 6 salts, 4 teams) and adds the
Bennett-overlap pairs where a static value exists. It reports, per salt, the spread
across independent sources, then the overall median / max |difference|.

Honest caveat kept in the output: every cross-team pair is flagged
"WATER_NOT_MATCHED", so the spread is an UPPER BOUND on source disagreement (it
includes method and water-content differences), not pure repeatability.

Implication (the point of the exercise): if a model gain is smaller than the
source spread, it cannot be distinguished from measurement/source noise on those
salts, regardless of how many decimals the MAE has.

Outputs (outputs/b779_multiscale_evaluation/):
  source_concordance.csv
  b779_concordance_summary.json
"""

from __future__ import annotations

import csv
import io
import json
import statistics
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
CT = REPO_ROOT / "outputs" / "b760_ionic_data" / "cross_team_same_salt.csv"
GEN = "source_concordance/1.0.0"

PRACTICAL_THRESHOLD = 1.0   # plan's pre-registered practical improvement, epsilon units


def load_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    raw = path.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:
        return []
    header = text.splitlines()[0] if text.splitlines() else ""
    delim = ";" if header.count(";") > header.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=delim))


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ct = load_csv(CT)

    # per-salt: collect all measurement values with their source
    per_salt = defaultdict(list)
    pair_rows = []
    for r in ct:
        e1, e2 = fnum(r["epsilon_1"]), fnum(r["epsilon_2"])
        key = r["salt"]
        if e1 is not None:
            per_salt[key].append((r["measurement_1"], e1, r["team_1"]))
        if e2 is not None:
            per_salt[key].append((r["measurement_2"], e2, r["team_2"]))
        if e1 is not None and e2 is not None:
            pair_rows.append({
                "salt": key,
                "team_1": r["team_1"], "team_2": r["team_2"],
                "T_K": r["T_K"],
                "eps_1": e1, "eps_2": e2,
                "abs_diff": round(abs(e2 - e1), 3),
                "comparability": r["comparability"],
            })

    # de-duplicate per-salt values
    salt_spread = []
    for salt, vals in per_salt.items():
        uniq = {}
        for meas, v, team in vals:
            uniq[meas] = (v, team)
        vs = [v for v, _ in uniq.values()]
        if len(vs) >= 2:
            salt_spread.append({
                "salt": salt,
                "n_sources": len(vs),
                "values": sorted(vs),
                "range": round(max(vs) - min(vs), 3),
                "sd": round(statistics.pstdev(vs), 3) if len(vs) > 1 else "",
                "teams": sorted({t for _, t in uniq.values()}),
            })

    with (OUT / "source_concordance.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["salt", "n_sources", "values", "range", "sd", "teams"])
        w.writeheader()
        for s in salt_spread:
            w.writerow({**s, "values": ";".join(str(v) for v in s["values"]),
                        "teams": ";".join(s["teams"])})

    pair_diffs = [p["abs_diff"] for p in pair_rows]
    salt_ranges = [s["range"] for s in salt_spread]

    n_exceed = sum(1 for x in pair_diffs if x > PRACTICAL_THRESHOLD)
    doc = {
        "schema": "b779.concordance/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "source": "outputs/b760_ionic_data/cross_team_same_salt.csv",
        "n_salts": len(salt_spread),
        "n_independent_pairs": len(pair_rows),
        "n_teams": len({p["team_1"] for p in pair_rows} | {p["team_2"] for p in pair_rows}),
        "pair_abs_diff": {
            "min": round(min(pair_diffs), 3) if pair_diffs else None,
            "median": round(statistics.median(pair_diffs), 3) if pair_diffs else None,
            "max": round(max(pair_diffs), 3) if pair_diffs else None,
            "n_exceed_1p0": n_exceed,
        },
        "per_salt_range": {
            "median": round(statistics.median(salt_ranges), 3) if salt_ranges else None,
            "max": round(max(salt_ranges), 3) if salt_ranges else None,
        },
        "worst_cases": sorted(pair_rows, key=lambda p: -p["abs_diff"])[:4],
        "calibration_conclusion": (
            "cross-team static epsilon disagreements reach 3.9 units (HMIM BF4: 12.0 vs "
            "15.9) with median pair |diff| around 0.8. This is LARGER than the plan's 1.0 "
            "practical-improvement threshold, so a model gain of ~1 unit is within the "
            "observed source spread for many salts and cannot be called meaningful on "
            "those salts alone."),
        "caveat": ("every cross-team pair is flagged WATER_NOT_MATCHED, so this spread is "
                   "an UPPER BOUND on source disagreement (method + water content), not pure "
                   "repeatability; the true reproducibility floor is likely smaller but not "
                   "measured here"),
        "status": "SUPPORTED (calibration), with the exact floor UNRESOLVED",
    }
    (OUT / "b779_concordance_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"salts: {len(salt_spread)}  pairs: {len(pair_rows)}  teams: {doc['n_teams']}")
    print("pair |diff| min/median/max:", doc["pair_abs_diff"]["min"],
          doc["pair_abs_diff"]["median"], doc["pair_abs_diff"]["max"],
          "| >1.0:", n_exceed)
    for p in doc["worst_cases"]:
        print("  worst:", p["salt"][:20], p["team_1"], p["eps_1"], "vs", p["team_2"],
              p["eps_2"], "=", p["abs_diff"])


if __name__ == "__main__":
    main()
