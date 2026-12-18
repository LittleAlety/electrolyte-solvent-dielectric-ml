"""Salt-cluster uncertainty and leave-group-out sensitivity for fixed spectral predictions."""

import csv
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b775_dielectric_spectra"
INPUT = BASE / "model_vs_measured_eps.csv"
MODELS = ["model_beta", "model_debye", "model_legacy_two_terms"]


def summarize_errors(errors):
    return {
        "MAE": float(np.mean(np.abs(errors))),
        "MSE": float(np.mean(errors**2)),
        "Bias": float(np.mean(errors)),
    }


def paired_interval(values, groups, rng):
    labels = sorted(set(groups))
    grouped_sums = np.array([np.sum(values[np.array(groups) == label]) for label in labels])
    grouped_counts = np.array([np.sum(np.array(groups) == label) for label in labels])
    draws = rng.integers(0, len(labels), size=(20000, len(labels)))
    replicated = grouped_sums[draws].sum(axis=1) / grouped_counts[draws].sum(axis=1)
    return np.quantile(replicated, [0.025, 0.975]).tolist()


def main():
    with INPUT.open(encoding="utf8", newline="") as stream:
        raw = list(csv.DictReader(stream))
    curves = defaultdict(list)
    for row in raw:
        curves[row["salt"]].append(row)
    per_salt = []
    for salt, points in sorted(curves.items()):
        frequencies = [float(row["freq_GHz"]) for row in points]
        if len(points) != 18 or sorted(frequencies) != list(range(1, 19)):
            raise ValueError(f"Incomplete or duplicated frequency grid for {salt}")
        chain = re.fullmatch(r"C(\d+)C1im (.+)", salt)
        if chain is None:
            raise ValueError(f"Unmapped salt {salt}")
        values = {
            "salt": salt,
            "cation_chain_carbons": int(chain[1]),
            "anion": chain[2],
            "n_frequencies": len(points),
        }
        for model in MODELS:
            errors = np.array([float(row[model]) - float(row["measured"]) for row in points])
            if not np.isfinite(errors).all():
                raise ValueError("Nonfinite prediction")
            metrics = summarize_errors(errors)
            values.update({model + "_" + key: value for key, value in metrics.items()})
        per_salt.append(values)
    fields = list(per_salt[0])
    with (BASE / "equation3_per_salt_metrics.csv").open("w", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(per_salt)
    rng = np.random.default_rng(77514)
    summary = {
        "n_salts": len(per_salt),
        "n_frequency_points": len(raw),
        "experimental_source_dois": ["10.1002/cphc.200900642", "10.1016/j.molliq.2019.111571"],
        "n_teams": 2,
        "n_cation_families": 1,
        "frequency_window_GHz": [1, 18],
        "models": {},
        "uncertainty_scope": (
            "Resample whole salts while keeping all frequencies and paired predictions. "
            "Intervals are conditional on frozen published parameters and these source teams. "
            "The cation-chain and anion group intervals have only four and three clusters."
        ),
        "input_sha256_utf8_lf": hashlib.sha256(
            INPUT.read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest(),
    }
    for model in MODELS:
        summary["models"][model] = {
            "salt_equal_MAE": float(np.mean([r[model + "_MAE"] for r in per_salt])),
            "salt_equal_RMSE": float(np.sqrt(np.mean([r[model + "_MSE"] for r in per_salt]))),
            "salt_equal_Bias": float(np.mean([r[model + "_Bias"] for r in per_salt])),
        }
    contrasts = {}
    deletions = []
    for reference in MODELS[1:]:
        delta = np.array([r[reference + "_MAE"] - r["model_beta_MAE"] for r in per_salt])
        key = reference + "_minus_published_equation3"
        contrasts[key] = {
            "delta_MAE": float(delta.mean()),
            "salt_cluster_CI95": paired_interval(delta, [r["salt"] for r in per_salt], rng),
            "cation_chain_cluster_CI95": paired_interval(
                delta, [r["cation_chain_carbons"] for r in per_salt], rng
            ),
            "anion_cluster_CI95": paired_interval(delta, [r["anion"] for r in per_salt], rng),
            "positive_delta": "Published Eq. (3) has lower error",
        }
        for field in ["salt", "cation_chain_carbons", "anion"]:
            labels = sorted({r[field] for r in per_salt})
            for label in labels:
                keep = np.array([r[field] != label for r in per_salt])
                deletions.append(
                    {
                        "contrast": key,
                        "deletion_unit": field,
                        "deleted": label,
                        "remaining_salts": int(keep.sum()),
                        "delta_MAE": float(delta[keep].mean()),
                    }
                )
    summary["paired_contrasts"] = contrasts
    with (BASE / "equation3_leave_group_out.csv").open("w", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(deletions[0]))
        writer.writeheader()
        writer.writerows(deletions)
    summary["status"] = "EXPLORATORY_FIXED_PARAMETER_REPLICATION"
    summary["mechanism_scope"] = (
        "Agreement of epsilon-prime in this window does not determine liquid association, "
        "low-frequency loss spectra, or performance on unseen experimental teams."
    )
    (BASE / "equation3_cluster_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    print(
        json.dumps(
            {
                "coverage": [len(per_salt), len(raw)],
                "models": summary["models"],
                "contrasts": contrasts,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
