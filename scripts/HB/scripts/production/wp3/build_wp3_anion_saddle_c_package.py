# -*- coding: utf-8 -*-
"""C 档：DME SMD M− 真鞍点的模式位移重优化（Lead 2026-11-29 预批，最多 2 次）。

依据
----
A 档诊断把 −41.02 → −43.12 cm⁻¹：漂移 2.1 cm⁻¹（<5）⇒ 不是 SCF 噪声，判为真鞍点。
按批准：沿 mode 6 位移（最大单原子位移 0.20 Å），然后 Opt + AnFreq；每次都必须重新
过五项 + 0 虚频 + 连通性；第 2 次仍不行就报 SADDLE_PERSISTS 并停（≤16 core-h）。

本包只组装 attempt 1（sign=+1）；若仍不收敛/仍有虚频，再用同样脚本以 --sign -1 组装
attempt 2（不自动提交）。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from collections import OrderedDict
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
WORK = REPO / "work" / "wp3_production_20261126"
DIAG_RESULTS = WORK / "anion_diag_a_results"
DIAG_PACKAGE = WORK / "anion_diag_a_v1"
SOURCE_LEG = "DME_smd_M_minus_diagA"
PACKAGE = WORK / "anion_saddle_c_v1"

KEYWORDS = "! wB97X-D4 def2-TZVPD Opt VeryTightOpt AnFreq SMD(acetonitrile) TightSCF SlowConv"
HEADER = "%maxcore 2000\n%pal nprocs 4 end\n%scf MaxIter 300 end\n%geom MaxIter 800 end\n"

SBATCH = """#!/bin/bash
#-------------------------------------------------------------------------------
# WP3 C 档：DME SMD M− 鞍点模式位移后重优化（Lead 2026-11-29 预批，最多 2 次）
#-------------------------------------------------------------------------------
#SBATCH --job-name=wp3_anion_saddleC
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH --output=slurm-%j.out

set -u
module load openmpi/5.0
source $HOME/project/soft/orca/env.sh
LEG=$(sed -n "1p" "${SLURM_SUBMIT_DIR}/saddle_joblist.txt")
cd "${SLURM_SUBMIT_DIR}/${LEG}" || { echo "missing leg dir: ${LEG}"; exit 4; }
echo "start=$(date -u +%FT%TZ)"
$ORCA_DIR/orca job.inp > job.out 2>&1
RC=$?
OK=$(grep -c "ORCA TERMINATED NORMALLY" job.out || true)
echo "exit=$RC normal=$OK end=$(date -u +%FT%TZ)"
[ "$OK" -ge 1 ] || exit 5
"""


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_xyz(path: Path) -> tuple[list[tuple[str, float, float, float]], int]:
    lines = path.read_text(encoding="utf-8").splitlines()
    try:
        n = int(lines[0].strip())
        body = lines[2:2 + n]
    except ValueError:
        body = [line for line in lines if line.strip()]
        n = len(body)
    atoms = []
    for line in body:
        parts = line.split()
        atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
    return atoms, n


def mode_vector(text: str, mode_index: int, n_atoms: int) -> list[tuple[float, float, float]]:
    lines = text.splitlines()
    start = max(i for i, line in enumerate(lines) if "NORMAL MODES" in line)
    header = None
    for i in range(start, min(start + 200, len(lines))):
        if re.match(r"^\s+%d\s+%d\s+%d" % (mode_index, mode_index + 1, mode_index + 2), lines[i]):
            header = i
            break
    if header is None:
        raise SystemExit("cannot find NORMAL MODES header for mode %d" % mode_index)
    column = 1  # mode_index 列在表头第一列
    values = []
    for line in lines[header + 1:header + 1 + 3 * n_atoms]:
        parts = line.split()
        values.append(float(parts[column]))
    return [tuple(values[3 * i:3 * i + 3]) for i in range(n_atoms)]


def build(sign: int, amplitude: float) -> dict:
    job_inp_src = (WORK / "anion_diag_a_v1" / "jobs" / SOURCE_LEG / "geom.xyz")
    if not job_inp_src.is_file():
        raise SystemExit("missing diag geometry: %s" % job_inp_src)
    atoms, n_atoms = parse_xyz(job_inp_src)
    text = (DIAG_RESULTS / SOURCE_LEG / "job.out").read_text(encoding="utf-8", errors="replace")
    vector = mode_vector(text, 6, n_atoms)
    peak = max(math.sqrt(sum(c * c for c in vec)) for vec in vector)
    scale = sign * amplitude / peak
    displaced = [(atoms[i][0], atoms[i][1] + scale * vector[i][0],
                  atoms[i][2] + scale * vector[i][1], atoms[i][3] + scale * vector[i][2])
                 for i in range(n_atoms)]
    peak_atom = max(range(n_atoms), key=lambda i: math.sqrt(sum(c * c for c in vector[i])))

    if PACKAGE.exists():
        for stale in sorted(PACKAGE.rglob("*"), reverse=True):
            if stale.is_file():
                stale.unlink()
            elif stale.is_dir():
                stale.rmdir()
    tag = "s1" if sign > 0 else "sm1"
    leg = PACKAGE / "jobs" / ("DME_smd_M_minus_saddleC_%s" % tag)
    leg.mkdir(parents=True)
    (leg / "geom.xyz").write_text(
        "\n".join("%s %.10f %.10f %.10f" % atom for atom in displaced) + "\n",
        encoding="utf-8", newline="\n")
    (leg / "job.inp").write_text(
        "%s\n%s* xyz -1 2\n%s\n*\n" % (KEYWORDS, HEADER,
                                       "\n".join("  %s %.10f %.10f %.10f" % atom for atom in displaced)),
        encoding="utf-8", newline="\n")
    (leg / "inputs.sha256").write_text(
        "%s  geom.xyz\n%s  job.inp\n" % (sha256_file(leg / "geom.xyz"), sha256_file(leg / "job.inp")),
        encoding="utf-8", newline="\n")
    (PACKAGE / "saddle_joblist.txt").write_text("jobs/%s\n" % leg.name, encoding="utf-8", newline="\n")
    (PACKAGE / "run_saddle_c.sbatch").write_text(SBATCH, encoding="utf-8", newline="\n")

    payload = OrderedDict([
        ("schema", "wp3.anion_saddle_c/v1"),
        ("authority", "Lead 2026-11-29：C 档最多 2 次模式位移重优化（≤16 core-h），每次重新过五项+0 虚频"),
        ("leg", "DME_smd_M_minus_saddleC_%s" % ("s1" if sign > 0 else "sm1")),
        ("molecule", "C08"), ("charge", -1), ("multiplicity", 2),
        ("mode_index", 6), ("mode_frequency_cm1_source", -43.12),
        ("amplitude_angstrom_max_atom", amplitude), ("sign", sign),
        ("peak_atom_index", peak_atom), ("n_atoms", n_atoms),
        ("source", {"leg": SOURCE_LEG,
                    "geom_sha256": sha256_file(job_inp_src),
                    "job_out_sha256": sha256_file(DIAG_RESULTS / SOURCE_LEG / "job.out")}),
        ("protocol", {"functional": "wB97X-D4", "basis": "def2-TZVPD",
                      "opt": "VeryTightOpt", "freq": "AnFreq", "scf": "TightSCF SlowConv",
                      "geom_maxiter": 800, "cores": 4}),
        ("stop_rule", "若 attempt 1 仍不收敛/仍有虚频：用 --sign -1 组装 attempt 2；仍不行即 SADDLE_PERSISTS 并停"),
        ("cost_estimate_core_hours_per_attempt", "6-8"),
        ("qc_gate", "五项 + AnFreq 3N/0 虚频 + 热化学 + 连通性；失败尝试不进成本模型"),
    ])
    (PACKAGE / "saddle_manifest.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    return payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sign", type=int, default=1)
    parser.add_argument("--amplitude", type=float, default=0.20)
    args = parser.parse_args(argv)
    payload = build(args.sign, args.amplitude)
    print("package=%s leg=%s peak_atom=%d" % (
        PACKAGE.relative_to(REPO), payload["leg"], payload["peak_atom_index"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
