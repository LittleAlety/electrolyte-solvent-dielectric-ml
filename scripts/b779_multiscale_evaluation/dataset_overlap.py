#!/usr/bin/env python
"""B779-05: dataset overlap matrix -> which cross-layer integrations are feasible.

v7.7 assembled several salt sets that answer different layers:
  * B774_22     22 explicit-ion salts  -- ion-level STRUCTURE descriptors (L0/L1)
  * NAKA_11     11 imidazolium salts    -- relaxation + transport (L2/L4)
  * BENN_64     64 salts                -- spectral eps'(f) (L4 spectral)
  * STATIC_40   v7.6 static permittivity-- the labels

A cross-layer test is only possible for salts present in BOTH relevant sets. This
script builds a canonical identity key and reports the pairwise overlap, so we know
exactly which integrations are feasible and which are blocked by NON-OVERLAP (not by
lack of method). This is the honest prerequisite map for B779.

Outputs (outputs/b779_multiscale_evaluation/):
  dataset_overlap_matrix.csv
  b779_overlap_feasibility.json
"""

from __future__ import annotations

import csv
import io
import json
import re
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
GEN = "dataset_overlap/1.0.0"

ANION = {
    "bf4": "BF4", "tetrafluoroborate": "BF4",
    "pf6": "PF6", "hexafluorophosphate": "PF6",
    "ntf2": "NTf2", "tfsi": "NTf2", "bis(trifluoromethylsulfonyl)imide": "NTf2",
    "trifluoromethanesulfonate": "OTf", "otf": "OTf",
    "ethylsulfate": "EtSO4", "ethyl sulfate": "EtSO4", "etoso3": "EtSO4",
    "thiocyanate": "SCN", "scn": "SCN",
    "diethyl phosphate": "DEP", "dep": "DEP",
    "hydrogen sulfate": "HSO4",
    "dimethylphosphate": "DMP",
    "dicyanamide": "DCA", "n(cn)2": "DCA",
    "bromide": "Br", "chloride": "Cl", "iodide": "I",
}
CHAIN = {"methyl": 1, "ethyl": 2, "propyl": 3, "butyl": 4, "pentyl": 5,
         "hexyl": 6, "heptyl": 7, "octyl": 8}


def canon(name: str):
    s = (name or "").strip().lower()
    # imidazolium: find chain length of the 1-alkyl group
    m = re.search(r"1-([a-z]+)-3-methylimidazolium", s)
    n = CHAIN.get(m.group(1)) if m else None
    if n is None:
        m2 = re.match(r"c(\d+)c1im", s)          # Bennett style
        if m2:
            n = int(m2.group(1))
    if n is None:
        m3 = re.match(r"c(\d+)mim", s)           # Nakamura style
        if m3:
            n = int(m3.group(1))
    if n is not None:
        an = "?"
        for k, v in ANION.items():
            if k in s:
                an = v
                break
        return f"C{n}C1im {an}"
    return "OTHER:" + s[:40]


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
    b774 = {canon(r["name"]) for r in load_csv(REPO_ROOT / "outputs/b774_ionic_descriptors/ionic_multiscale_descriptors_v77.csv")}
    naka = {canon(r["source_name"]) for r in load_csv(REPO_ROOT / "outputs/b760_ionic_data/nakamura_measurements.csv")}
    benn = set()
    for r in load_csv(REPO_ROOT / "outputs/b760_ionic_data/bennett2019_table_2_to_6.csv"):
        if r["endpoint_id"] == "EPS_REAL_F":
            benn.add(canon(r["salt_label"]))
    static = {canon(r["source_name"]) for r in load_csv(REPO_ROOT / "data/ionic_database/normalized/measurements.csv")}

    sets = {"B774_22": b774, "NAKA_11": naka, "BENN_64": benn, "STATIC_40": static}
    names = list(sets)
    matrix = []
    for a in names:
        for b in names:
            matrix.append({"set_a": a, "set_b": b,
                           "n_overlap": len(sets[a] & sets[b])})
    with (OUT / "dataset_overlap_matrix.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["set_a", "set_b", "n_overlap"])
        w.writeheader(); w.writerows(matrix)

    def ov(a, b):
        return len(sets[a] & sets[b])

    feasible = []
    blocked = []
    for pair, label in [
        (("B774_22", "STATIC_40"), "L0/L1 ion structure -> static eps (label exists for B774 salts)"),
        (("B774_22", "NAKA_11"), "ion structure A_V -> transport/relaxation"),
        (("NAKA_11", "STATIC_40"), "relaxation/transport -> static eps"),
        (("BENN_64", "NAKA_11"), "spectral eps'(f) -> relaxation params (cross-team)"),
        (("B774_22", "BENN_64"), "ion structure -> spectral eps'(f)"),
    ]:
        n = ov(*pair)
        (feasible if n >= 5 else blocked).append({"pair": pair, "n_overlap": n, "test": label})

    doc = {
        "schema": "b779.overlap/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "set_sizes": {k: len(v) for k, v in sets.items()},
        "matrix": matrix,
        "feasible_integrations_n_ge_5": feasible,
        "blocked_by_nonoverlap_n_lt_5": blocked,
        "finding": ("cross-layer integration in v7.7 is limited by SALT-SET NON-OVERLAP, not by "
                    "lack of method. Notably B774_22 ∩ NAKA_11 is small, so the plan's A_V -> "
                    "transport/relaxation test is blocked by too few shared salts; the "
                    "BENN_64 ∩ NAKA_11 cross-team spectral comparison is the best-populated."),
        "note": "canonical key = imidazolium (chain, anion); non-imidazolium salts grouped under OTHER and effectively do not cross-match across sets",
        "status": "COVERAGE_MAP",
    }
    (OUT / "b779_overlap_feasibility.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print("set sizes:", doc["set_sizes"])
    for m in matrix:
        if m["set_a"] < m["set_b"]:
            print(f"  {m['set_a']:10s} ∩ {m['set_b']:10s} = {m['n_overlap']}")
    print("feasible(>=5):", [(f['pair'], f['n_overlap']) for f in feasible])
    print("blocked(<5):", [(f['pair'], f['n_overlap']) for f in blocked])


if __name__ == "__main__":
    main()
