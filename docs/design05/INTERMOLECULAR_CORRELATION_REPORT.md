# INTERMOLECULAR CORRELATION REPORT (WP0509-WP0512)

- Date 2026-12-17; scripts `scripts/design05/wp0509_pair_crossscale.py`, `wp0510_xtb_pilot.py`, tests `tests/design05`.
- Goal T2: determine whether molecular-scale information (cheap pair descriptors, xTB dimers, DFT/trimers) adds independent predictive value for mixture excess dielectric response beyond structure/classical features.

## 1. Low-cost pair descriptors (WP0509)

`outputs/design05/wp0509/pair_descriptors.csv` contains pair-level descriptors for all dev/test/external curve systems (366 curves):
- composition/size: MW, TPSA, HBD, HBA, RotB, rings, Fsp3, LogP, heavy atoms (mean/diff per pair);
- charge/ESP proxies: RDKit Gasteiger q_absmax, q_rms, positive/negative charge sums, charge polarity difference;
- electronic/polarization from Repo-A union (GFN2-xTB / ORCA single points): dipole, polarizability, HOMO/LUMO/gap;
- legal Li local-coordination descriptors only (156 neutral donor subset; no salt/ion use);
- pair interaction proxies: H-bond complementarity HBD_a*HBA_b + HBD_b*HBA_a, dipole product, polarizability product, size ratio, logP difference.
All descriptors are generated without any target-mixture epsilon; coverage: GFN2 dipole 84/366, polarizability 52/366, legal-Li 236/366 (missingness flagged/imputed with dev medians).

Prediction of curve amplitude A1 (dev shape mode) from pair descriptors (train dev 149, test 205):
- test Ridge R2 for A1 is negative for all information levels (L0 -0.036, L1 -0.208, L2 -0.524, L3 -0.420, L4 -1.169);
- adding pair descriptors L4 worsens MAE vs L0 by +8.00 (95% DOI-bootstrap CI [4.05, 11.60]);
- random forest test R2 also negative (-0.33 to -0.84).
**D5-G3 = FAIL; H504 FAIL.** This is consistent with DESIGN-04 D4-G5 FAIL: no stable independent gain from physical descriptors on the mixture response.

## 2. xTB dimer pilot (WP0510)

- 6 systems: nitromethane/2-butoxyethanol (strong protic), methanol/toluene, ethanol/toluene, propan-1-ol/toluene (protic external), exo-THDCPD/octane, 2,4-dimethylhexane/exo-THDCPD (aprotic).
- Geometry: RDKit ETKDGv3 5 conformers, MMFF94 optimized, rigid random rotations, minimum contact push-out >=1.4 A. GFN2-xTB single points for monomers and AA/AB/BA/BB dimers x 2 orientations (60 jobs) on WHU-HPC (`hpxg`, job 5180807/5180839; xTB 6.7.1). All 60 energies returned finite; interaction energies = E(dimer) - E(monomers) * 627.509 kcal/mol.
- Result: rigid random geometries generate strained/repulsive contacts (e.g. AB range -3.08 to +38.31 kcal/mol for nitromethane/2-butoxyethanol; positive repulsion up to +48.85 for BB). The apparent AB-vs-A1 correlation (-0.977 Pearson, n=6) is driven by this geometry artifact and is NOT interpretable as a physical mechanism.
- **Status: pilot completed but NOT usable for mechanism inference**; the xTB job ledger (HPC verbosity) is in `HPC_RESOURCE_LEDGER.csv`. No solvation, counterpoise, optimization, conformational ensemble, or liquid average.

## 3. DFT (WP0511) and many-body non-additivity (WP0512)

- **WP0511: NOT RUN / BLOCKED after pilot.** ORCA7 and r2SCAN-3c are available on HPC, but geometries/reference-state protocol need optimisation and method uncertainty; no converged DFT dimer energies, H-bond/charge-transfer/induced-dipole decomposition, or method benchmark are claimed.
- **WP0512: NOT RUN / NOT_IDENTIFIABLE.** Without reliable dimer geometries/energies, AAB/ABB trimer non-additivity cannot be separated from method/geometry error. No trimer results.
- No fabricated energies, no substituted unverified force fields, no cluster-to-macroscopic extrapolation claims.

## 4. Verdict T2

- Cheap pair descriptors: no independent gain (D5-G3 FAIL).
- xTB/DFT/trimers: pilot only / not run; T2 not established; the bridge from isolated-molecule information to liquid intermolecular correlations remains unvalidated (H511 BLOCKED/pilot only).
- If T2 is pursued, the minimum next step is optimized, conformer-averaged dimer/trimer energies with BSSE/counterpoise and method error budgets before any liquid model; otherwise report the bridge as NOT_IDENTIFIABLE rather than implying success.
