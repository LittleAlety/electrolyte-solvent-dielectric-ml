"""A polluted Windows stdio environment must not break the real redox guard."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


@pytest.mark.parametrize("encoding", ["gbk", "cp1252"])
def test_real_redox_guard_forces_utf8_in_child_despite_outer_encoding(encoding):
    script = "import importlib.util; from pathlib import Path; p=Path('tests/test_repo_hygiene.py'); s=importlib.util.spec_from_file_location('actual_guard',p); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); m.test_w37_redox_admission_checker_is_green(); print('guard passed')"
    completed = subprocess.run([sys.executable, "-X", "utf8", "-c", script], cwd=ROOT,
        env={**os.environ, "PYTHONIOENCODING": encoding}, capture_output=True, check=False)
    assert completed.returncode == 0, (completed.stdout, completed.stderr)
    assert completed.stdout.strip() == b"guard passed"
