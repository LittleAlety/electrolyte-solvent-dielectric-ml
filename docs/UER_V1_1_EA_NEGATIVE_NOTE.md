# U11-C07 — negative result: DMC anion SCF divergence (recorded, not hidden)

Job `ea_dmc_anion` (WHU 5217929, wB97X-D4/def2-TZVPD Opt AnFreq SMD(acetonitrile),
DMC anion, charge −1 doublet) **failed**: the SCF diverged to dE ≈ −2.5×10⁴⁹ Eh
during TRAH micro-iterations at macro cycle 266, with ~3800 TRAH lines, and never
produced a converged energy. It was cancelled after 42 min to free the 8-core slot.

## Honest reading

- This is **negative evidence**, not a number: no legal bound anion for isolated
  DMC was obtained with this protocol.
- It does **not** prove DMC cannot bind an electron; it shows this particular
  SCF setup fails. A stabilised anion protocol (level shift / smaller initial
  basis / different guess) is required before any claim.
- The paired neutral `ea_dmc_neutral` converged normally, so the failure is
  specific to the anion SCF, which is a known-hard case.

Archived: `results/orca_jobs/ea_dmc_anion/job.out` (partial).
