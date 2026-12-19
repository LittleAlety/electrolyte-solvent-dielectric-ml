#!/usr/bin/env python3
"""U11-A03: replace the over-serialised v1.1 dependency chain with a parallel design.

Design (see review 2026-12-19):
  base (A infrastructure fixes -> B unified data & contracts)
    -> C quantum chemistry, D liquid MD, E independent data, F mathematical
       theory  (these four modules are mutually independent)
  C/D/E/F -> G cross-scale mechanism -> H audit and paper evidence.

Within C, D, E, F individual WPs are parallel where scientifically possible;
only the synthesis steps depend on their inputs.
"""
from __future__ import annotations

import csv
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WS = Path(__file__).resolve().parents[4]
DOC = REPO / "docs" / "WORK_PACKAGE_REGISTER_v1.1.csv"
EXT = WS / "00_project_management" / "work_packages" / "WORK_PACKAGE_REGISTER_v1.1.csv"
DEP_DOC = REPO / "docs" / "WP_DEPENDENCIES_v1.1.csv"
DEP_EXT = WS / "00_project_management" / "work_packages" / "WP_DEPENDENCIES_v1.1.csv"


def new_dependencies() -> dict[str, list[str]]:
    d: dict[str, list[str]] = {}

    # ---- A: infrastructure fixes (small, some parallel) ----
    d["U11-A01"] = []
    d["U11-A02"] = ["U11-A01"]
    d["U11-A03"] = ["U11-A02"]
    d["U11-A04"] = ["U11-A01"]      # force-field scope independent of A02/A03
    d["U11-A05"] = ["U11-A03", "U11-A04"]
    d["U11-A06"] = ["U11-A05"]
    d["U11-A07"] = ["U11-A01"]      # evidence reorganisation independent
    d["U11-A08"] = ["U11-A06", "U11-A07"]

    # ---- B: data assets & source recovery ----
    d["U11-B01"] = ["U11-A08"]
    d["U11-B02"] = ["U11-B01"]
    d["U11-B03"] = ["U11-B01"]      # source independence can start with inventory
    d["U11-B04"] = ["U11-B03"]
    d["U11-B05"] = ["U11-B01"]
    d["U11-B06"] = ["U11-B02", "U11-B04", "U11-B05"]

    # ---- C: quantum chemistry — 9 independent tasks then synthesis ----
    for i in range(1, 10):
        d[f"U11-C{i:02d}"] = ["U11-B06"]
    d["U11-C10"] = [f"U11-C{i:02d}" for i in range(1, 10)]

    # ---- D: liquid MD — capability first, then parallel analyses ----
    d["U11-D01"] = ["U11-B06"]
    for i in range(2, 11):
        d[f"U11-D{i:02d}"] = ["U11-D01"]
    d["U11-D11"] = [f"U11-D{i:02d}" for i in range(1, 11)]
    d["U11-D12"] = ["U11-D11"]

    # ---- E: independent data and informational value ----
    d["U11-E01"] = ["U11-B06"]
    d["U11-E02"] = ["U11-E01"]
    d["U11-E03"] = ["U11-E02"]
    d["U11-E04"] = ["U11-E03"]
    d["U11-E05"] = ["U11-B06"]
    d["U11-E06"] = ["U11-B06"]
    d["U11-E07"] = ["U11-E05", "U11-E06"]
    d["U11-E08"] = ["U11-E05", "U11-E06", "U11-E07"]
    d["U11-E09"] = ["U11-E04", "U11-E08"]
    d["U11-E10"] = ["U11-E04", "U11-E08", "U11-E09"]

    # ---- F: mathematical sufficiency theory and trustworthy decision ----
    d["U11-F01"] = ["U11-B06"]
    for i in range(2, 6):
        d[f"U11-F{i:02d}"] = ["U11-F01"]
    d["U11-F06"] = [f"U11-F{i:02d}" for i in range(2, 6)]
    d["U11-F07"] = ["U11-F06"]
    d["U11-F08"] = ["U11-F07"]

    # ---- G: cross-scale mechanisms need all four parallel modules ----
    d["U11-G01"] = ["U11-C10", "U11-D12", "U11-E10", "U11-F08"]
    for i in range(2, 6):
        d[f"U11-G{i:02d}"] = ["U11-G01"]
    d["U11-G06"] = [f"U11-G{i:02d}" for i in range(1, 6)]

    # ---- H: audit / paper evidence ----
    d["U11-H01"] = ["U11-G06", "U11-E10", "U11-F08"]
    d["U11-H02"] = ["U11-H01"]
    d["U11-H03"] = ["U11-H01"]
    d["U11-H04"] = ["U11-H02", "U11-H03"]
    return d


def main() -> int:
    deps = new_dependencies()
    rows = list(csv.DictReader(DOC.open(encoding="utf-8")))
    fields = list(rows[0].keys())
    wp_ids = [r["wp_id"] for r in rows]
    assert set(wp_ids) == set(deps), set(wp_ids) ^ set(deps)

    # verify acyclic (Kahn)
    indeg = {w: 0 for w in wp_ids}
    children = {w: [] for w in wp_ids}
    for w, ds in deps.items():
        for dep in ds:
            children[dep].append(w)
            indeg[w] += 1
    stack = [w for w in wp_ids if indeg[w] == 0]
    seen = 0
    while stack:
        w = stack.pop()
        seen += 1
        for c in children[w]:
            indeg[c] -= 1
            if indeg[c] == 0:
                stack.append(c)
    assert seen == len(wp_ids), "dependency graph has a cycle"

    for r in rows:
        r["dependencies"] = ";".join(deps[r["wp_id"]])
    for path in (DOC, EXT):
        with path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
    dep_rows = [{"wp_id": w, "depends_on": ";".join(deps[w])} for w in wp_ids]
    for path in (DEP_DOC, DEP_EXT):
        with path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["wp_id", "depends_on"])
            w.writeheader()
            w.writerows(dep_rows)

    # parallel structure flags
    def ancestors(w: str) -> set[str]:
        out = set()
        todo = list(deps[w])
        while todo:
            x = todo.pop()
            if x not in out:
                out.add(x)
                todo.extend(deps[x])
        return out

    for w in ("U11-C01", "U11-D01", "U11-E01", "U11-F01"):
        print(w, "ancestors module:", sorted({a[:6] for a in ancestors(w)}))
    print("acyclic; 64 rows rewritten; parallel graph saved")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
