"""Delete one source, team or family from scoring fixed paired predictions."""
import csv
import math
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[2]
FOLDER = ROOT / "outputs/b773_corrected_transfer/a0_a1_audited"
AXES = ("source_cluster", "team_id", "cation_family", "anion_family")


def summarize(rows):
    deltas = []
    salts = set()
    for row in rows:
        if not row["pred_A0"] or not row["pred_A1"]:
            continue
        a0, a1, y = map(float, (row["pred_A0"], row["pred_A1"], row["value"]))
        if not all(map(math.isfinite, (a0, a1, y))):
            raise ValueError(f"Nonfinite pair for {row['measurement_id']}")
        deltas.append(abs(a1 - y) - abs(a0 - y))
        salts.add(row["inchikey"])
    return dict(eligible_rows=len(rows), evaluated_pairs=len(deltas), evaluated_salts=len(salts),
                delta_mae=mean(deltas) if deltas else None)


def sensitivity(rows):
    for split in sorted({r["split"] for r in rows}):
        cohort = [r for r in rows if r["split"] == split]
        yield dict(split=split, axis="none", deleted="", **summarize(cohort))
        for axis in AXES:
            for group in sorted({r[axis] for r in cohort}):
                retained = [r for r in cohort if r[axis] != group]
                yield dict(split=split, axis=axis, deleted=group, **summarize(retained))


def main():
    with (FOLDER / "predictions.csv").open() as stream:
        result = list(sensitivity(list(csv.DictReader(stream))))
    with (FOLDER / "deletion_sensitivity.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(result[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)


if __name__ == "__main__":
    main()
