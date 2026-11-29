"""Replay the legacy phase selection and audit the common liquid panel."""

import hashlib
import json
import sys
from collections import Counter

import numpy as np
from expand_safe_liquid_panel import CORE, ROOT, SCAN, coverage, read, safe_measurements

sys.path.insert(0, str(ROOT / "scripts/b740_expansion"))
import run_safe_liquid_ablation as legacy

LEDGER = ROOT / "outputs/b740_expansion/molecule_expansion/cohort_ledger.csv"
OLD_PANEL = ROOT / "outputs/b750_completion/leakage_audit/paired_predictions.csv"


def label_audit(scan):
    old = legacy.baseline.eps_near_298(scan)
    liquid = legacy.baseline.eps_near_298([r for r in scan if r["phase"] == "Liquid"])
    representatives = {}
    for row in scan:
        if row["property"] != "dielectric_constant_static" or row["is_mixture"] != "false":
            continue
        temp = legacy.number(row["temperature_K"])
        if temp is not None:
            key = (row["inchikey"], legacy.number(row["value"]), temp, row["doi"])
            representatives.setdefault(key, row["phase"])
    keys = {r["inchikey"] for r in read(LEDGER) if r["cohort"] == "NEW_MOLECULE_VALIDATED"}
    assert len(keys) == 67
    return [
        {
            "inchikey": k,
            "old": old.get(k),
            "liquid": liquid.get(k),
            "old_phase": representatives.get((k, *old[k][1:])) if k in old else None,
        }
        for k in sorted(keys)
    ]


def source_blocks(rows):
    remaining = set(range(len(rows)))
    blocks = []
    while remaining:
        group = {min(remaining)}
        while True:
            sources = set().union(*(rows[i]["doi"] for i in group))
            extended = group | {i for i in remaining if sources & rows[i]["doi"]}
            if extended == group:
                break
            group = extended
        remaining -= group
        blocks.append(sorted(group))
    return blocks


def main():
    core, scan = read(CORE), read(SCAN)
    matches = coverage(core, safe_measurements(scan), 0.01)
    by_key = {r["inchikey"]: r for r in core}
    old_keys = {r["inchikey"] for r in read(OLD_PANEL)}
    panel = []
    for pair in matches:
        k = pair["inchikey"]
        row = by_key[k]
        predictors = {
            name: legacy.number(row.get(name)) for name in ["epsilon", *legacy.X0, *legacy.X1]
        }
        mass = legacy.number(row["mw"])
        if None in predictors.values() or not mass:
            continue
        density, nd = pair["density"], pair["nD"]
        vm = 1000 * mass / density[1]
        panel.append(
            {
                "inchikey": k,
                "doi": {density[2], nd[2]},
                **predictors,
                "n_D": nd[1],
                "molar_volume_cm3_mol": vm,
                "rho_HBD_per_cm3": predictors["hbd"] / vm,
                "rho_HBA_per_cm3": predictors["hba"] / vm,
            }
        )
    first = legacy.X0 + legacy.X1
    second = first + legacy.X3
    a, p0 = legacy.paired_loo(panel, first)
    b, p1 = legacy.paired_loo(panel, second)
    y = np.array([r["epsilon"] for r in panel])
    gains = abs(p0 - y) - abs(p1 - y)
    blocks = source_blocks(panel)
    rng = np.random.default_rng(751)
    draws = [
        gains[
            np.concatenate([blocks[i] for i in rng.integers(len(blocks), size=len(blocks))])
        ].mean()
        for _ in range(5000)
    ]
    # Keep all measurements linked by a shared feature DOI in the same held-out fold.
    held_out = []
    xa, xb = (np.asarray([[r[c] for c in features] for r in panel]) for features in (first, second))
    for block in blocks:
        mask = np.ones(len(y), dtype=bool)
        mask[block] = False
        if mask.sum() < 3:
            raise ValueError("No adequate training panel after leaving a source group out")
        p = legacy.ridge_predict(xa[mask], y[mask], xa[block])
        q = legacy.ridge_predict(xb[mask], y[mask], xb[block])
        held_out.extend(zip(block, p.tolist(), q.tolist(), strict=True))
    l0, l1 = (np.mean([abs(row[j] - y[row[0]]) for row in held_out]) for j in (1, 2))
    labels = label_audit(scan)
    out = ROOT / "outputs/b753_liquid"
    out.mkdir(exist_ok=True)
    payload = {
        "n_candidate": len(matches),
        "n_modeled": len(panel),
        "core_n": len(core),
        "overlap_with_legacy_22": len(old_keys & {r["inchikey"] for r in panel}),
        "paired_loo": {"base": a, "with_liquid": b, "mae_gain": float(gains.mean())},
        "feature_DOI_block_bootstrap_gain_95CI": np.quantile(draws, [0.025, 0.975]).tolist(),
        "feature_DOI_block_sizes": list(map(len, blocks)),
        "leave_feature_DOI_group_out": {
            "base_mae": float(l0),
            "with_liquid_mae": float(l1),
            "mae_gain": float(l0 - l1),
        },
        "prediction_rows": [
            {
                "inchikey": r["inchikey"],
                "feature_doi": sorted(r["doi"]),
                "observed": float(y[i]),
                "base": float(p0[i]),
                "with_liquid": float(p1[i]),
            }
            for i, r in enumerate(panel)
        ],
        "scope": "EXPLORATORY; uncertainty clusters feature DOIs, not unverified epsilon-label sources.",
        "input_sha256": {
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (CORE, SCAN, LEDGER, OLD_PANEL)
        },
    }
    (out / "strict_panel_ablation.json").write_text(json.dumps(payload, indent=2), encoding="utf8")
    info = {
        "expected": len(labels),
        "old_label_n": sum(r["old"] is not None for r in labels),
        "liquid_label_n": sum(r["liquid"] is not None for r in labels),
        "old_selected_phase": dict(Counter(r["old_phase"] or "NO_LABEL" for r in labels)),
        "changed": sum(r["old"] != r["liquid"] for r in labels),
        "rows": labels,
    }
    (out / "expansion_label_phase_audit.json").write_text(
        json.dumps(info, indent=2), encoding="utf8"
    )
    print(
        json.dumps(
            {k: v for k, v in payload.items() if k not in ("prediction_rows", "input_sha256")}
        )
    )
    print(json.dumps({k: v for k, v in info.items() if k != "rows"}))


if __name__ == "__main__":
    main()
