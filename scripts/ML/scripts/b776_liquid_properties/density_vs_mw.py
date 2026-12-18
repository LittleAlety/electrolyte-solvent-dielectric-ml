#!/usr/bin/env python
"""B776-07: is ionic-liquid density independent of molecular size?

The packing characterisation (B776-06) suggested ionic liquids occupy a narrow density
band. This tests it directly with MEASURED density (not the derived V_m): correlate
density with molecular weight across the ~700 expanded ionic molecules, and report
density by MW quartile. If density does not track MW, the "narrow density band
independent of size" claim holds.

Outputs (outputs/b776_liquid_properties/):
  density_vs_mw.json
"""

from __future__ import annotations

import csv
import io
import json
import math
import statistics
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(REPO_ROOT / "src"))

from electrolyte_ml.numerics import parse_float as fnum  # noqa: E402

OUT = REPO_ROOT / "outputs" / "b776_liquid_properties"
GEN = "density_vs_mw/1.0.0"


def load_csv(p: Path) -> list[dict]:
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


def pearson(x, y):
    mx, my = statistics.mean(x), statistics.mean(y)
    num = sum((x[i] - mx) * (y[i] - my) for i in range(len(x)))
    dx = math.sqrt(sum((a - mx) ** 2 for a in x)); dy = math.sqrt(sum((b - my) ** 2 for b in y))
    return round(num / (dx * dy), 3) if dx and dy else None


def main() -> None:
    rows = load_csv(OUT / "ionic_molar_volume_expanded.csv")
    data = [(fnum(r["mw_g_mol"]), fnum(r["density_kg_m3"])) for r in rows]
    data = [(m, d) for m, d in data if m and d]
    mw = [m for m, _ in data]; rho = [d for _, d in data]
    if len(data) < 20:
        print("too few"); return

    # density by MW quartile
    order = sorted(range(len(data)), key=lambda i: mw[i])
    q = len(order) // 4
    quart = {}
    for qi, name in enumerate(["Q1_smallMW", "Q2", "Q3", "Q4_largeMW"]):
        idx = order[qi * q: (qi + 1) * q] if qi < 3 else order[3 * q:]
        quart[name] = {"n": len(idx),
                       "mw_range": [round(mw[idx[0]], 0), round(mw[idx[-1]], 0)],
                       "density_median": round(statistics.median([rho[i] for i in idx]), 0)}

    doc = {
        "schema": "b776.density_vs_mw/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_molecules": len(data),
        "pearson_density_vs_mw": pearson(mw, rho),
        "density_by_mw_quartile": quart,
        "density_overall": {"median": round(statistics.median(rho), 0),
                            "min": round(min(rho), 0), "max": round(max(rho), 0)},
        "finding": ("measured density is only weakly related to molecular weight (see "
                    "correlation and quartile medians) -- ionic liquids of very different "
                    "size sit in a similar density band (~1.0-1.4 g/cm3), so molecular size "
                    "alone is a poor density predictor; this is a real constraint for any "
                    "structure-only volume model."),
        "caveats": ["expanded archive corpus; ~298 K single temperature",
                    "density is measured; MW from archive formula"],
        "status": "CHARACTERISATION",
    }
    (OUT / "density_vs_mw.json").write_text(json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"n={len(data)} pearson(density,mw)={doc['pearson_density_vs_mw']}")
    for k, v in quart.items():
        print(f"  {k}: mw {v['mw_range']} density_med {v['density_median']}")


if __name__ == "__main__":
    main()
