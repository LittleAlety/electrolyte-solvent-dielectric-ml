# DESIGN-05 DECISION LOG

- 2026-12-17T15:41:07Z: branch `design05` created from `design04` `f0fde1d`; main `3f45f34`; design03 `0e048bc`; Repo A HEAD observed `7ec6a02` (advanced from historical 2.1 `0fcac62`; handoff files unchanged, read-only copies in `data/design04/repoA_handoff`).
- Decision: reuse design04 corrected sensitivity/audit rather than re-derive; do not modify historical files; all corrections go to design05 outputs.
- Decision: local 165 ThermoML XMLs parsed (43,758 rows, 165 DOIs); 13 binary dielectric DOIs unused by design01-04; external validation uses new DOI curves, with endpoint provenance explicitly recorded.
- Decision: pre-register D5 gates before new confirmatory computations (see master plan).
- Decision: do not force positive results; D5-G1..G9 may FAIL/NOT_IDENTIFIABLE/BLOCKED.

- 2026-12-17T15:55:48Z: DESIGN-05 analysis complete. Gates: D5-G0 PASS, G1 PARTIAL, G2 PASS_NEGATIVE_EQUIVALENT, G3 FAIL, G4 NOT_IDENTIFIABLE, G5 PARTIAL, G6 PARTIAL, G7 PASS, G8 PASS, G9 PARTIAL, G10 PASS, G11 PASS.
- Decision: amplitude-shape does not beat same-budget Redlich-Kister; fixed midpoint single point is sufficient (D5-G2 negative-equivalent). Negative results preserved; no threshold changes.
- Decision: external new-DOI validation uses 10.1016/j.tca.2013.05.022 and 10.1021/je100259j (never used in design01-04), with endpoint provenance recorded; still not prospective (D5-G9 PARTIAL).
- Decision: xTB 6-system rigid-dimer pilot completed on HPC (jobs 5180807/5180839) but is not usable for mechanism; DFT/trimer/MD not run; report BLOCKED/NOT_IDENTIFIABLE rather than fabricate.
- Decision: calibration fails (all methods); abstention criterion passes only at budget>=1 with raw model probability; probability is reported NOT_CALIBRATED in design program.
