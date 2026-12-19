# U11-C07/C08 — DEC high-level minimum confirmation (plan)

## Background (from frozen v1.0 evidence)

`UER057_065_ENVIRONMENT_BUNDLE.json` records that a wB97X-D4/def2-TZVPD
SMD(acetonitrile) optimisation of the Li+–DEC complex (35 atoms, charge +1)
found a stationary point with exactly one imaginary mode at **−61.36 cm⁻¹**
(lowest real 40.88 cm⁻¹): a saddle, not a minimum. An r2SCAN-3c candidate lay
0.0186 eV higher in a wB97X-D4 single point and showed no imaginary frequency.
Verdict preserved: the potential-energy surface is method dependent and a
legal C2 minimum at wB97X-D4/def2-TZVPD was still required.

## What runs now (new compute, WHU HPC)

Two ORCA 7.0.0 jobs, `wB97X-D4 def2-TZVPD TightSCF SlowConv Opt AnFreq
SMD(acetonitrile)`, 16 cores, 24 h walltime, charge +1:

| job | geometry | WHU job id |
|---|---|---|
| `dec_saddle_high` | historical −61.36 cm⁻¹ saddle (`wp2446/plus`) | 5217790 |
| `dec_candidate_high` | r2SCAN-3c candidate (`wp2446/freq`) | 5217791 |

## Acceptance (pre-registered here, before results)

- A **legal minimum** requires zero imaginary frequencies at this level.
- If an imaginary mode persists, the mode and its frequency are reported and
  the result stays NEGATIVE (no minimum found at this level) — not relabelled.
- If a minimum is found, report its energy, the frequency list, and the
  displacement from the starting geometry.
- Either way the original v1.0 verdict is not overwritten; this is new
  evidence, appended.

Status: SUBMITTED (results pending).
