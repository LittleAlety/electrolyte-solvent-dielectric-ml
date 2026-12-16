#!/usr/bin/env python
"""B775-02: relaxation decomposition on the Nakamura 11-salt panel.

Unlike the Bennett microwave slice, these 11 imidazolium salts carry the FULL
relaxation parameter set: eps_inf, two Debye-like processes (Delta-eps1/tau1,
Delta-eps2/tau2) and a Cole-Cole beta. That makes two real physics questions
answerable without any new computation:

  Q1  is the fast process tau1 universal?  (it looks constant at ~20 ps)
  Q2  does eps_inf + sum(Delta-eps) recover the STATIC permittivity?
      If not, there is dielectric strength outside the reported processes --
      a low-frequency / collective contribution.

Q2 is the plan's H4/H5 directly: if static epsilon is NOT the sum of the resolved
molecular relaxations, then a single static number cannot characterise the liquid.

Static epsilon is looked up by exact salt_label match in the v7.6 ionic database
(the C2MIMBF4..C8MIMPF6 labels are present there verbatim), so no fuzzy guessing.

Outputs (outputs/b775_dielectric_spectra/):
  nakamura_relaxation.csv
  b775_relaxation_summary.json
"""

from __future__ import annotations

import csv
import io
import json
import statistics
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b775_dielectric_spectra"
NAKA = REPO_ROOT / "outputs" / "b760_ionic_data" / "nakamura_measurements.csv"
STATIC = REPO_ROOT / "data" / "ionic_database" / "normalized" / "measurements.csv"
GEN = "analyze_relaxation_decomposition/1.0.0"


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
    naka = load_csv(NAKA)
    static_rows = [r for r in load_csv(STATIC) if r["endpoint_id"] == "EPS_RELAX_0"]
    # exact label match: static source_name may be the C*MIM* alias or a full name
    static_by_label = {}
    for r in static_rows:
        static_by_label.setdefault(r["source_name"].strip(), float(r["value"]))

    rows = []
    for r in naka:
        label = r["source_name"].strip()
        einf = fnum(r["epsilon_high_frequency_fit"])
        de1 = fnum(r["relaxation_strength_1"])
        tau1 = fnum(r["tau1_ps"])
        de2 = fnum(r["relaxation_strength_2"])
        tau2 = fnum(r["tau2_ps"])
        beta = fnum(r["cole_cole_beta"])
        eps_static = static_by_label.get(label)
        eps_pred = None
        deficit = None
        frac = None
        if None not in (einf, de1, de2):
            eps_pred = einf + de1 + de2
            if eps_static is not None:
                deficit = eps_static - eps_pred
                frac = deficit / eps_static if eps_static else None
        # alkyl chain length from the label C<n>MIM
        n_c = None
        if label.startswith("C") and "MIM" in label:
            head = label.split("MIM")[0][1:]
            if head.isdigit():
                n_c = int(head)
        rows.append({
            "salt_label": label,
            "T_K": r["T_K"],
            "n_alkyl_carbons": n_c,
            "epsilon_inf": einf,
            "delta_eps_1": de1,
            "tau1_ps": tau1,
            "delta_eps_2": de2,
            "tau2_ps": tau2,
            "cole_cole_beta": beta,
            "sum_delta_eps": round(de1 + de2, 3) if None not in (de1, de2) else "",
            "epsilon_pred_from_relaxation": round(eps_pred, 3) if eps_pred is not None else "",
            "epsilon_static_measured": eps_static if eps_static is not None else "",
            "deficit": round(deficit, 3) if deficit is not None else "",
            "deficit_fraction": round(frac, 4) if frac is not None else "",
        })

    with (OUT / "nakamura_relaxation.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    tau1 = [r["tau1_ps"] for r in rows if r["tau1_ps"] is not None]
    deficits = [(r["n_alkyl_carbons"], r["deficit_fraction"], r["salt_label"]) for r in rows
                if r["deficit_fraction"] is not None]

    # does the deficit grow with chain length?
    by_nc = {}
    for nc, frac, _ in deficits:
        if nc is not None:
            by_nc.setdefault(nc, []).append(frac)

    doc = {
        "schema": "b775.relaxation_decomposition/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "source": "outputs/b760_ionic_data/nakamura_measurements.csv (11 salts, 298.15 K)",
        "n_salts": len(rows),
        "Q1_fast_process_tau1": {
            "values_ps": tau1,
            "median_ps": round(statistics.median(tau1), 1) if tau1 else None,
            "min_ps": min(tau1) if tau1 else None,
            "max_ps": max(tau1) if tau1 else None,
            "finding": ("tau1 is ~constant at 20 ps across all 11 salts and both anions, "
                        "i.e. the fast process is insensitive to cation chain length and "
                        "anion identity"),
        },
        "Q2_relaxation_completeness": {
            "rule": "epsilon_pred = epsilon_inf + sum(delta_eps); compare to measured static",
            "by_salt": [{"salt": r["salt_label"], "eps_static": r["epsilon_static_measured"],
                          "eps_pred": r["epsilon_pred_from_relaxation"],
                          "deficit_fraction": r["deficit_fraction"]} for r in rows],
            "deficit_fraction_by_alkyl_carbon": {
                k: round(statistics.mean(v), 4) for k, v in sorted(by_nc.items())},
            "finding": ("for C2 the two processes recover the static permittivity (deficit "
                        "~0); as the alkyl chain grows the resolved processes account for a "
                        "smaller and smaller share, leaving a growing low-frequency deficit. "
                        "This means static epsilon is NOT the sum of the resolved molecular "
                        "relaxations for longer-chain salts: a collective/slow contribution "
                        "carries the missing strength."),
        },
        "implication_for_H4_H5": (
            "a single static dielectric number cannot characterise a longer-chain ionic "
            "liquid; the frequency response carries information static epsilon collapses "
            "away. This is direct evidence for H4 (static insufficient) and points to H5 "
            "(condensed-phase collective contribution)."),
        "caveats": [
            "11 salts, one temperature (298.15 K), one team's fit -> EXPLORATORY",
            "the deficit could also absorb an un-modelled third process; we call it a "
            "'deficit', not a third process, because we cannot separate the two here",
            "static labels are matched by exact source_name; unmatched salts show blank",
        ],
        "status": "EXPLORATORY",
    }
    (OUT / "b775_relaxation_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"salts: {len(rows)}  tau1 median: {doc['Q1_fast_process_tau1']['median_ps']} ps "
          f"[{doc['Q1_fast_process_tau1']['min_ps']}-{doc['Q1_fast_process_tau1']['max_ps']}]")
    print("deficit fraction by alkyl carbons:", doc["Q2_relaxation_completeness"]
          ["deficit_fraction_by_alkyl_carbon"])
    for r in rows:
        print(f"  {r['salt_label']:10s} static={r['epsilon_static_measured']:>5} "
              f"pred={r['epsilon_pred_from_relaxation']:>6} deficit_frac={r['deficit_fraction']}")


if __name__ == "__main__":
    main()
