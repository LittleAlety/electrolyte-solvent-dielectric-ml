# POLARIZABLE MD FEASIBILITY REPORT (WP0521)

- Date 2026-12-17; script `scripts/design05/wp0521_md_audit.py`; audit `outputs/design05/wp0521/md_feasibility_audit.json`.
- **Status: BLOCKED_ENVIRONMENT_INCOMPLETE**; no production MD, no dielectric/viscosity/density/mechanism claim.

## 1. Software/hardware audit

- Local conda_md env (`E:/conda_md/python.exe`, surveyed by script):
  - OpenMM available (platforms Reference/CPU/OpenCL); RDKit 2026.09.2; openff.toolkit/interchange present (prior audit versions: OpenMM 8.6.1, openff.toolkit/interchange/OpenFF).
  - **AM1-BCC charge assignment FAILS**: `Molecule.assign_partial_charges('am1bcc')` raises "No registered toolkits can provide ..."; AmberTools/sqm/NAGL absent. Gasteiger/MMFF charges are not acceptable substitutes for polar solvent dielectric modeling.
  - openmmforcefields, parmed, mdtraj missing; no AMOEBA/Drude/fluctuating-charge parameter set installed.
- HPC WHU `202.114.96.180` (SSH reachable): ORCA7, xTB 6.7.1, GROMACS 2025-cpu/gpu modules; `hpxg` (1-day limit, mix/alloc nodes) and `hpib`; existing user job 5173006 running; **no polarizable/AMOEBA/Drude parameter files found**; no MD job submitted. xTB pilot jobs 5180807/5180839 were submitted for WP0510 (not MD) and completed.
- Prior evidence: fixed-charge MD dielectric gate failed (design02/03: 1/12 pass, 11/12 underestimated; B778 BLOCKED); no validated polarizable route currently.

## 2. Pre-registered feasibility criteria (all must pass before production)

1. Complete validated force-field parameters for one neutral pure liquid (polarizable/Drude/fluctuating-charge if dielectric objective).
2. Stable energy/T/P trajectory; density within 2% of experiment.
3. Polarization stability (no charge/Drude catastrophe).
4. Appropriate dielectric definition for a neutral liquid (dipole fluctuations; conducting boundary conditions documented).
5. >=3 independent repeats and finite-size check.
6. Block bootstrap / effective sample size convergence for dielectric and viscosity separately.

## 3. Decision

- **BLOCKED** on criteria 1 and 2 (no force field / charge model), and prior fixed-charge failure. The correct action is to recover a polarizable workflow (AmberTools/NAGL for AM1-BCC; AMOEBA/Drude/fluctuating-charge parameter coverage) before any binary MD; otherwise report MD as blocked.
- Fallback work used the batch time for WP0509 descriptors, WP0510 xTB pilot, WP0513-16 thermo/transport, WP0518-19 calibration/abstention, WP0520 design program.
- No unverified force field was run to fabricate a dielectric result; future polarizable MD must record exact versions/parameters/jobs/hashes and gate on pure-liquid validation first.
