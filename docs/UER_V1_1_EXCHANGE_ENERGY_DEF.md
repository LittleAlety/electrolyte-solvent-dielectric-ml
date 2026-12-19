# U11-C09 — Frozen definition of the dimer exchange energy (P0, no new compute)

Status: **FROZEN** 2026-12-19. Any change to this definition must be recorded as a
new version, not silently edited.

## Symbols

- `E_A`, `E_B`, `E_AB`: total electronic energies of the *optimised* monomer A,
  monomer B and dimer AB, all at the same level `r2SCAN-3c` (ORCA 7.0.0, D4 + gCP).
- Dimer **binding** energy (negative = bound):
  `dE_AB = E_AB − E_A − E_B`

## Exchange (competition) energy — the quantity of interest

```
ΔE_ex(A,B) = dE_AB − (dE_AA + dE_BB) / 2
           = E_AB − ½(E_AA + E_BB)          (monomer terms cancel)
```

Sign reading: `ΔE_ex > 0` means the unlike contact is **less** favourable than the
average of the like contacts (anti-cooperative / "demixing-like"); `ΔE_ex < 0`
means unlike contact is preferred (cooperative).

## What it is and is NOT

- It is a **pair-scale competition indicator** from three independent dimer
  calculations.
- It is **not** the enthalpy of mixing: mixing free energy needs many-body terms,
  composition weighting and entropy.
- It is **not** a rigorous many-body synergy: that requires
  `E(3)_ABC = E_ABC − E_AB − E_AC − E_BC + E_A + E_B + E_C` from a *single*
  trimer geometry (U11-C09 3-body extension).
- Because `dE_AB` and the self terms use separately optimised geometries, part of
  the value is relaxation energy, not pure interaction. A rigid-geometry variant
  (single-point at the dimer geometry) is the next refinement.

## Reproduced check (from the earlier table)

| pair | dE_AB | dE_AA | dE_BB | ΔE_ex |
|---|---:|---:|---:|---:|
| ethylene glycol + formamide | −13.136 | −10.687 | −14.765 | **−0.410** |
| ethanol + formamide | −9.680 | −6.425 | −14.765 | **+0.914** |
| DMSO + water | −10.227 | −11.760 | −5.040 | **−1.827** |
| DMF + formamide | −7.720 | −8.665 | −14.765 | **+3.995** |

These match the values quoted in the review to rounding.

## Known limitation on the correlation test

Of the four pairs, **three contain formamide**, so the four points are not
statistically independent (shared component). Any rank correlation including
these must be read with that in mind; an exact permutation test over the pair set
is provided in `scripts/uer_v1.1/exact_permutation_test.py`, and the
independence caveat is reported next to every ρ.
