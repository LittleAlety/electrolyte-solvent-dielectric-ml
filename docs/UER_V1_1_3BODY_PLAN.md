# U11-C09 3-body — plan and acceptance (P1)

## Many-body decomposition (frozen definition)

```
E(3)_ABC = E_ABC − E_AB − E_AC − E_BC + E_A + E_B + E_C
```

**All seven energies must come from the SAME trimer geometry.** Stage 1
optimises the trimer; stage 2 cuts fragments rigidly out of the optimised trimer
and runs single points on them. This prevents relaxation energy from leaking into
the many-body term (the review's explicit requirement).

## Systems and compositions (16 trimers)

formamide–DMF, DMSO–water, ethylene glycol–formamide, ethanol–formamide;
each as AAA, AAB, ABB, BBB.

Geometries: `07_runs/06_分子间相互作用/u11_interaction_energies/trimers/`
(`TRIMER_MANIFEST.json` records fragment atom ranges so stage-2 cuts are exact).

## Additional non-additive responses

For the same trimers also report, as separate quantities:
- cluster dipole non-additivity `Δμ = μ_ABC − μ_AB − μ_AC − μ_BC + μ_A+μ_B+μ_C`
- cluster polarizability non-additivity `Δα` (needs `Polar` or finite-field)
These are reported separately and are **not** folded into E(3).

## Acceptance

- A trimer counts only if the optimisation converges and (stage 3) frequencies
  show no imaginary modes; otherwise it is reported as not-a-minimum.
- E(3) is reported per composition with the fragment energies listed, so it can
  be recomputed by hand.
- Status: stage-1 geometries and job scripts ready; submission deferred by the
  cluster 20-job QOS limit.
