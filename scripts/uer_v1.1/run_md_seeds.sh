#!/bin/bash
# U11-D03: multi-seed longer MD for acetonitrile dielectric convergence check.
PY="/e/Claude Code/electrolyte-solvent-workspace/99_local/environments/unified/Scripts/python.exe"
cd "/e/Claude Code/electrolyte-solvent-workspace/05_code/electrolyte-solvent-multiscale" || exit 1
for seed in 20261219 777001 777002; do
  "$PY" scripts/uer_v1.1/md_dielectric.py --solvent acetonitrile --n-mol 216 \
      --equil-ps 100 --prod-ps 1000 --seed $seed 2>&1 | tail -4
done
