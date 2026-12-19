# U11-C07 — Isolated solvent electron affinity (reduction axis) — plan

## Background (frozen v1.0 evidence)

`UER059_060_ELECTRON_BINDING.json`: in a DMC-water cluster the electron affinity
is +0.741 eV and stable; AN/DME water anions have SCF convergence but fail the
wavefunction STAB test, so no legal anion state exists and the reduction axis
was recorded **NOT_ESTABLISHED**. That result was cluster-specific and did not
separate intrinsic (gas-phase-like) electron attachment from solvation.

## What runs now (WHU HPC, ORCA 7.0.0)

`wB97X-D4 def2-TZVPD TightSCF SlowConv Opt AnFreq SMD(acetonitrile)`, charge 0
(neutral) or −1 (doublet anion), 8 cores, 12 h. Neutral and anion are optimised
and frequency-checked separately at the same level, with implicit acetonitrile.

| solvent | neutral job | anion job |
|---|---|---|
| acetonitrile | 5217923 | 5217925 |
| DME | 5217926 | 5217927 |
| DMC | 5217928 | 5217929 |
| EC | 5217930 | 5217931 |

## Analysis (pre-registered here)

- `EA_adiabatic = E(anion,opt) + ZPE(anion) − [E(neutral,opt) + ZPE(neutral)]`
  converted to eV. Sign convention: EA > 0 means the anion is bound.
- A **legal bound anion** requires: normal termination AND no imaginary
  frequencies AND the anion energy below the neutral. If the anion optimisation
  collapses or has imaginary modes, that is reported as NEGATIVE evidence, not
  forced.
- Results are compared descriptively with the historical cluster numbers; the
  v1.0 "reduction axis NOT_ESTABLISHED" verdict is not overwritten, only
  extended with isolated-molecule evidence.

Status: SUBMITTED (8 jobs queued).
