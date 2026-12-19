# U11-D — Fixed-charge MD capability restored, and what it can / cannot do

Date: 2026-12-19.

## Environment restored (historical B100 protocol)

`openff-2.1.0` + `NAGLChargesHandler(model_file="openff-gnn-am1bcc-1.0.0.pt")`,
with `ToolkitAM1BCC` de-registered. This is the same approach the historical
`scripts/ML/scripts/b100/run_b100_md.py` used, and it avoids AmberTools /
OpenEye (no Windows build here). Verified: 11/11 pure solvents build an OpenMM
System with net-neutral NAGL AM1-BCC charges
(`07_runs/07_液相MD/u11_md_capability/U11_D02_MD_CAPABILITY.json`).

Remaining MD limitation: OpenFF fixed-charge has no B–F parameters, so
BF4-/fluorinated salts stay out of scope.

## Dielectric constant pipeline (U11-D03/D04)

`scripts/uer_v1.1/md_dielectric.py` builds a periodic box at the experimental
mass density, minimises, equilibrates, then samples the total dipole
fluctuation:

    eps = 1 + (<M^2> - <M>^2) / (3 eps0 V kB T)

Acetonitrile (216 molecules, 298.15 K, CPU platform), single seed:

| production | epsilon | block SE |
|---|---:|---:|
| 15 ps | 9.25 | 0.28 |
| 500 ps | 20.94 | 1.05 |

Experimental epsilon(acetonitrile, 25 C) is about 35.9.

## Honest reading

- The pipeline runs and is reproducible (deterministic seed); it is fast
  enough on CPU (500 ps in ~7 min) to be iterated.
- The computed epsilon is **strongly unconverged and biased low** at 500 ps:
  increasing production from 15 to 500 ps moved epsilon from 9 to 21, i.e. it
  had not plateaued. It is **not** a valid comparison to experiment and is
  recorded as `NOT_CONVERGED`.
- Expected causes (all recorded, not fixed yet): (i) far too short a
  trajectory relative to the ~1.3 ps dipole correlation time and the slow
  collective mode; (ii) NVT at the nominal density instead of NPT
  equilibration; (iii) fixed-charge (non-polarisable) model underestimates
  epsilon for polar solvents; (iv) single seed only.
- Next: NPT equilibration, >=10 ns, >=5 seeds, block + seed error bars, and a
  polarisable check before any claim of agreement with experiment.

**Status: capability restored; quantitative dielectric values NOT established.**

## Update — 3 independent seeds at 1 ns (2026-12-19)

| seed | production | epsilon |
|---|---:|---:|
| 20261219 | 1000 ps | 22.16 |
| 777001 | 1000 ps | 20.73 |
| 777002 | 1000 ps | 19.59 |

Mean **20.83**, seed spread **12.3 %**, deviation vs experiment (35.9) **−42 %**.
Pre-registered verdict: **NOT_CONVERGED**.

Meanwhile the dipole autocorrelation time is stable across seeds
(1.32–1.33 ps), so that particular quantity is reproducible.

### Scientific reading

- Reproducibility is acceptable for a single seed-to-seed spread of ~12 %,
  but neither the spread nor the absolute value meets the pre-registered
  convergence bar.
- The ~40 % underestimate is **systematic and in the expected direction for a
  fixed-charge, non-polarisable model**, and is consistent with the known
  limitation that such models underestimate the dielectric constant of polar
  liquids.
- Therefore: this MD capability is fit for **relative/structural questions**
  (dipole correlation time, RDFs, diffusion) but **not** for absolute epsilon
  comparison, which would need a polarisable model and much longer NPT runs.

**Do not use these epsilon values as a prediction of the experimental
dielectric constant.**
