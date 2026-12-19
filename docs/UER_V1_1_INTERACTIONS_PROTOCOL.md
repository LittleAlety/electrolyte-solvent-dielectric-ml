# UER v1.1 — Solvent–solvent dimer interaction energy protocol (U11-C09)

Date: 2026-12-19. Branch: `research/uer-v1.0`.

## Scientific question

Does the strength of specific solvent–solvent interactions (AA, BB, AB dimers)
explain the dielectric non-ideality of binary mixtures that single-molecule
descriptors cannot capture?

Non-ideality indicator (descriptive only, from frozen design06 mixture data):

```
dev = eps_meas - [phi_meas*eps_a + (1-phi_meas)*eps_b]
```

Ranked pairs (mean |dev| over frozen points, n>=5) with both SMILES resolved:

| pair | mean abs dev | tag |
|---|---:|---|
| formamide–DMF | 14.91 | strong |
| DMSO–water | 6.56 | strong |
| ethanolamine–formamide | 5.87 | medium |
| nitroethane–DME | 5.01 | medium |
| ethylene glycol–formamide | 3.57 | medium |
| ethanol–formamide | 2.41 | weak |
| water–DME | 0.65 | weak control |
| acetonitrile–DME | n/a | electrolyte-relevant |

Self dimers (AA) were added for water, DMSO, formamide, DMF, DME, ethanol,
ethylene glycol to estimate a symmetric cross-interaction excess.

## Level of theory

- ORCA 7.0.0 (WHU HPC, self-installed at `~/project/soft/orca7`)
- `r2SCAN-3c` composite method (r2SCAN meta-GGA + def2-mTZVPP basis, D4
  dispersion, gCP BSSE correction)
- `TightSCF Opt`, `%geom MaxIter 250`
- geometry optimization, no symmetry constraints
- Monomers and dimers optimized separately; interaction energy
  `dE = E(dimer) - E(A) - E(B)` at consistent r2SCAN-3c level

## Starting geometries

- RDKit ETKDGv3, 30 conformers, MMFF94 minimization → best monomer.
- Dimers: 120 random relative placements + MMFF94 relaxation with
  inter-fragment interactions enabled; best pose with minimum
  inter-fragment distance in [1.4, 4.0] Å.
- Manifest: `07_runs/06_分子间相互作用/u11_interaction_energies/DIMER_GEOMETRY_MANIFEST.json`
  (short label "u11_interaction_energies" is the only version label; the
  parent folder is the scientific domain).

## HPC jobs

- Path: `~/project/uer_v1_1/interactions/orca_jobs/` (WHU HPC, hpxg partition).
- 15 dimer jobs (8 cores, 08:00:00) + monomer jobs (4 cores, 02:00:00).
- Water dimer smoke test: job 5216395, completed normally.
  - E(water) = -76.418938827309 Eh
  - E(water dimer) = -152.845908886835 Eh
  - dE = -0.008031232217 Eh = -5.04 kcal/mol
- Scripts:
  - `scripts/uer_v1.1/build_solvent_dimers.py`
  - `scripts/uer_v1.1/prepare_interaction_jobs.py`
  - `scripts/uer_v1.1/analyze_interaction_energies.py`

## Status (this round)

Dimer jobs submitted 2026-12-19 (WHU job ids 5216437..5216463), first 5
monomer jobs submitted (5216543..5216547), remaining monomers pending quota.
At the time of writing: `dimer_acetonitrile__dme` and `dimer_dme__dme`
converged normally (`THE OPTIMIZATION HAS CONVERGED`).
No results are claimed until all monomer + dimer energies are downloaded and
parsed deterministically by `analyze_interaction_energies.py`.
