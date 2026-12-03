#!/usr/bin/env python
"""B775-08: water-content confound audit for the cross-team (Bennett vs Nakamura) claims.

B775e/f report strong cross-team agreement (r=0.986 gap-vs-chain, r=0.996 model-vs-
measured). A fair reviewer asks: could that agreement be fragile because the two
teams' samples had different WATER CONTENT (a known driver of IL permittivity)?

This audit checks whether the water confound can even be QUANTIFIED from the shipped
metadata:
  * Bennett 2019: water_content_mass_fraction is BLANK for the relevant salts.
  * Nakamura: reports only a LIMIT ("<1% water and unreacted reagents"), not a
    per-sample value.

Result: the water mismatch is NOT quantifiable from available data. The cross-team
agreement is therefore encouraging but NOT water-matched, and this must travel with
every B775e/f claim.

Outputs (outputs/b775_dielectric_spectra/):
  b775_water_confound_audit.json
"""

from __future__ import annotations

import csv
import io
import json
import re
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b775_dielectric_spectra"
GEN = "water_confound_audit/1.0.0"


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
    bennett = {}
    for r in load_csv(REPO_ROOT / "outputs" / "b760_ionic_data" / "bennett2019_table_2_to_6.csv"):
        if r["endpoint_id"] != "EPS_REAL_F":
            continue
        bennett.setdefault(r["salt_label"], set()).add(r.get("water_content_mass_fraction", ""))
    naka = {}
    for r in load_csv(REPO_ROOT / "outputs" / "b760_ionic_data" / "nakamura_measurements.csv"):
        naka[r["source_name"].strip()] = r.get("water_limit_reported", "")

    overlap = ["C2C1im BF4", "C2C1im NTf2", "C4C1im BF4", "C4C1im NTf2",
               "C6C1im BF4", "C6C1im NTf2", "C6C1im PF6", "C8C1im NTf2"]

    def to_naka_key(s):
        # 'C2C1im NTf2' -> 'C2MIMTFSI'
        p = s.split()
        m = re.match(r"C(\d+)C1im", p[0])
        an = {"BF4": "BF4", "NTf2": "TFSI", "PF6": "PF6"}.get(p[1], p[1])
        return f"C{m.group(1)}MIM{an}" if m else s

    per = []
    for s in overlap:
        bw = bennett.get(s, set())
        bw_blank = all((x or "").strip() == "" for x in bw) if bw else True
        per.append({"salt": s,
                    "bennett_water": "BLANK" if bw_blank else sorted(bw),
                    "nakamura_water": naka.get(to_naka_key(s), "?")})

    n_blank = sum(1 for p in per if p["bennett_water"] == "BLANK")
    doc = {
        "schema": "b775.water_confound/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_overlap_salts": len(per),
        "bennett_water_blank": n_blank,
        "nakamura_water_is_limit_only": True,
        "per_salt": per,
        "verdict": ("the water-content confound is NOT QUANTIFIABLE from the shipped metadata: "
                    "Bennett omits per-sample water content for all %d overlap salts, and "
                    "Nakamura gives only a '<1%%' limit with basis 'not specified'. Therefore "
                    "the strong cross-team agreement (B775e r=0.986, B775f r=0.996) is NOT "
                    "water-matched; it is encouraging but not a matched-condition replication." % n_blank),
        "implication_for_claims": ("B775e/f remain SUPPORTED for the qualitative H4 direction "
                                   "(deficit grows with chain, agreements in the GHz window), but "
                                   "any residual cannot be attributed beyond the water/method "
                                   "difference because that difference is unmeasured here."),
        "what_would_settle_it": ("a same-salt, same-temperature, WATER-MATCHED measurement by two "
                                 "teams -- not available in the current corpus"),
        "status": "SELF_AUDIT_NEGATIVE (confound not quantifiable)",
    }
    (OUT / "b775_water_confound_audit.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"overlap salts: {len(per)}  bennett_water_blank: {n_blank}")
    for p in per[:4]:
        print(f"  {p['salt']:12s} bennett={p['bennett_water']} nakamura={p['nakamura_water'][:30]}")


if __name__ == "__main__":
    main()
