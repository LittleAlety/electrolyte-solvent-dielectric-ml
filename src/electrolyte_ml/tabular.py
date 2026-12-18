"""Readers for research tables with varying delimiters and encodings."""

from __future__ import annotations

import csv
import io
from pathlib import Path


def read_optional_delimited_rows(path: Path) -> list[dict]:
    """Read comma- or semicolon-delimited rows, returning [] if the file is absent."""
    if not path.exists():
        return []

    raw = path.read_bytes()
    for encoding in ("utf-8-sig", "utf-8", "cp1252"):
        try:
            text = raw.decode(encoding)
            break
        except UnicodeDecodeError:
            continue
    else:
        text = raw.decode("latin-1")

    lines = text.splitlines()
    header = lines[0] if lines else ""
    delimiter = ";" if header.count(";") > header.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=delimiter))
