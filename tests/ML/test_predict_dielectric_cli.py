"""The callable predictor CLI runs in all three modes."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
CLI = REPO / "scripts" / "innovation" / "predict_dielectric.py"


def _run(args):
    p = subprocess.run([sys.executable, str(CLI)] + args,
                       capture_output=True, text=True, cwd=REPO)
    assert p.returncode == 0, p.stderr[-2000:]
    return p.stdout


def test_structure_mode():
    out = _run(["--smiles", "CCO", "--mode", "structure"])
    assert "epsilon_hat" in out and "loocv_MAE" in out


def test_g_predicted_mode():
    out = _run(["--smiles", "CCO", "--mode", "g-predicted", "--mu-d", "1.69",
                "--gap", "7.5", "--density", "789", "--n-d", "1.361"])
    assert "g_hat" in out and "epsilon_hat" in out


def test_conditional_mode_needs_inputs():
    p = subprocess.run([sys.executable, str(CLI), "--smiles", "CCO",
                        "--mode", "conditional"], capture_output=True, text=True,
                       cwd=REPO)
    assert p.returncode != 0
