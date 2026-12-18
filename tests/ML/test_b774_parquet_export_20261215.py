"""The planned format export preserves the frozen exploratory descriptor table."""

import csv
import hashlib
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b774_ionic_descriptors"
SOURCE = BASE / "ionic_multiscale_descriptors_v77.csv"
TARGET = BASE / "ionic_multiscale_descriptors_v77.parquet"
TEXT = {"inchikey", "descriptor_schema", "name", "cation_family", "anion_family"}


def test_parquet_preserves_columns_rows_numeric_values_and_missingness():
    with SOURCE.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        fields, rows = reader.fieldnames, list(reader)
    table = pq.read_table(TARGET)
    assert table.column_names == fields
    assert table.num_rows == len(rows) == 22
    assert len(fields) - len(TEXT) == 33
    expected = [{key: value if key in TEXT else float(value) if value else None
                 for key, value in row.items()} for row in rows]
    assert table.to_pylist() == expected
    for field in table.schema:
        assert field.type == (pa.string() if field.name in TEXT else pa.float64())


def test_export_binds_original_csv_and_does_not_claim_current_admission():
    metadata = pq.read_schema(TARGET).metadata
    assert metadata[b"v77.source_csv_sha256"].decode() == hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    assert metadata[b"v77.scope"] == b"EXPLORATORY_HISTORICAL_TABLE_NOT_CURRENT_COHORT"
    assert metadata[b"v77.missingness"] == b"Empty numeric CSV cells become null; no imputation"
    assert metadata[b"v77.new_calculations"] == b"none"
