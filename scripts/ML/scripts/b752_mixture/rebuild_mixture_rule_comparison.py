"""Compare mixture rules on identical measured points, including strict references."""

import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INPUT = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
COLUMNS = ("epsilon_linear", "epsilon_lichtenecker", "epsilon_cm_corrected")


def summarize(rows):
    errors = np.array(
        [[float(r[field]) - float(r["epsilon_meas"]) for field in COLUMNS] for r in rows]
    )
    groups = {"doi": defaultdict(list), "pair": defaultdict(list)}
    for i, row in enumerate(rows):
        groups["doi"][row["doi"]].append(i)
        groups["pair"][tuple(sorted((row["ik1"], row["ik2"])))].append(i)
    absolute = np.abs(errors)
    result = {
        "n_points": len(rows),
        "n_doi": len(groups["doi"]),
        "n_pairs": len(groups["pair"]),
        "metrics": {
            col: {
                "MAE": float(absolute[:, j].mean()),
                "RMSE": float(np.mean(errors[:, j] ** 2) ** 0.5),
                "bias": float(errors[:, j].mean()),
            }
            for j, col in enumerate(COLUMNS)
        },
    }
    for unit, keys in groups.items():
        if len(keys) < 2:
            result[unit] = {
                "MAE_difference_vs_linear_95CI": None,
                "leave_one_out_difference_range": None,
            }
            continue
        rng = np.random.default_rng(751)
        blocks = list(keys.values())
        delta = absolute[:, 1:] - absolute[:, [0]]
        draws = np.array(
            [
                delta[
                    np.concatenate([blocks[i] for i in rng.integers(len(blocks), size=len(blocks))])
                ].mean(axis=0)
                for _ in range(3000)
            ]
        )
        leave_one = np.array([np.delete(delta, block, axis=0).mean(axis=0) for block in blocks])
        result[unit] = {
            "MAE_difference_vs_linear_95CI": np.quantile(draws, [0.025, 0.975], axis=0).T.tolist(),
            "leave_one_out_difference_range": np.stack(
                [leave_one.min(axis=0), leave_one.max(axis=0)], axis=1
            ).tolist(),
        }
    return result


if __name__ == "__main__":
    with INPUT.open(encoding="utf8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 2278
    subsets = {
        "same_points": rows,
        "interior_compositions": [r for r in rows if 0 < float(r["x1"]) < 1],
        "same_DOI_temperature_interior": [
            r
            for r in rows
            if 0 < float(r["x1"]) < 1
            and all(
                r[f"pure_eps_same_doi_{i}"].lower() == "true"
                and abs(float(r[f"pure_T_offset_{i}_K"])) <= 0.01
                for i in (1, 2)
            )
        ],
    }
    results = {key: summarize(subset) for key, subset in subsets.items()}
    results["source_sha256"] = hashlib.sha256(INPUT.read_bytes()).hexdigest()
    out = ROOT / "outputs/b752_mixture"
    out.mkdir(exist_ok=True)
    (out / "rule_comparison.json").write_text(json.dumps(results, indent=2), encoding="utf8")
    print(json.dumps({k: v for k, v in results.items() if k != "source_sha256"}))
