"""Section 6: no secrets, restricted data or large raw assets are published."""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

# Patterns that must never appear in committed text files.
SECRET_PATTERNS = [
    re.compile(r"ghp_[A-Za-z0-9]{30,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"sk-[A-Za-z0-9]{20,}"),
    re.compile(r"-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----"),
    re.compile(r"(?i)(?:password|passwd|secret|api[_-]?key)\s*[:=]\s*['\"][^'\"]{8,}"),
]

# Tracked files above this size need explicit review before publication.
LARGE_LIMIT_BYTES = 50 * 1024 * 1024


def _tracked_files():
    out = subprocess.run(["git", "-C", str(ROOT), "ls-files", "-z"],
                         capture_output=True)
    names = out.stdout.decode("utf-8", errors="replace").split("\0")
    return [ROOT / p for p in names if p]


class TestNoSecretPublication:
    def test_no_secret_patterns_in_tracked_text(self):
        hits = []
        for f in _tracked_files():
            if f.suffix.lower() in (".png", ".jpg", ".pdf", ".gz", ".zip", ".bundle", ".parquet"):
                continue
            try:
                text = f.read_text(encoding="utf-8", errors="ignore")
            except OSError:
                continue
            for pat in SECRET_PATTERNS:
                if pat.search(text):
                    hits.append((str(f), pat.pattern))
        assert not hits, hits[:10]

    def test_no_oversized_tracked_binary_without_manifest(self):
        big = [p for p in _tracked_files()
               if p.exists() and p.stat().st_size > LARGE_LIMIT_BYTES]
        assert not big, [str(p) for p in big]

    def test_restricted_raw_data_not_tracked(self):
        bad = [p for p in _tracked_files()
               if "/restricted/" in p.as_posix()
               or p.suffix.lower() in (".sqlite", ".sqlite3")]
        assert not bad, bad[:10]
