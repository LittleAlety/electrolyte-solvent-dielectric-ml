# UER v1.1 Progress Report

Date: 2026-12-19
Branch: `research/uer-v1.0` (HEAD: `645d3747`)
Status: Active - Scientific Research Phase

## v1.0 Review Findings Addressed

### 1. Gate Definitions Restored
- Created `docs/ACCEPTANCE_GATES_v1.0_CORRECTED.csv`
- G06 restored to "Software unification" scope (not independent validation)
- G10 restored to "Trustworthy material design" scope (not just sufficiency/cost)

### 2. WP Status Accuracy
- Identified over-claimed WPs: UER055, UER056, UER057, UER113-UER118
- These marked DONE but have NOT_TESTED or NOT_ESTIMABLE scientific status
- v1.1 register created with honest status labels

### 3. Dependency Design Reassessed
- UER119 wet-lab dependency removed from UER120-U130 theory chain
- New recommendation: theory work independent of wet-lab
- MD dependency on B-F parameters limited to BF4- systems only

### 4. Evidence Organization
- Current: 32 files under `08_evidence/06_独立审计与历史复验/UER_v1/`
- Issue: mixes migration, physics, theory, validation
- Recommendation: reorganize by scientific domain in v1.1

## v1.1 64-WP Register Established

### U11-A: Infrastructure Fixes (8 WPs)
- Gate definition correction
- WP status accuracy
- Dependency redesign
- Force field verification

### U11-B: Asset/Data Recovery (6 WPs)
- Asset inventory by domain
- Historical data recovery
- Source independence verification

### U11-C: Microscopic Physics - NEW CALCULATIONS (10 WPs)
- **U11-C01**: Electronic state approximation via RDKit ✅
  - 50 molecules processed with Gasteiger charges, MMFF energies, 3D descriptors
  - Output: `U11-C01_RDKIT_ELECTRONIC_STATE_APPROXIMATION.json`
- U11-C02-C10: Quantum chemistry, environment response, Li coordination, etc.

### U11-D: Liquid MD - NEW CALCULATIONS (12 WPs)
- **U11-D01**: Force field verification ✅
  - 10+ pure solvents CAN use OpenFF 2.2.0 without B-F
  - BF4- systems remain blocked
- **U11-D02**: MD equilibration protocol ❌ BLOCKED
  - am1bcc charge assignment unavailable in environment
  - This is second MD blocker after B-F parameters

### U11-E: Independent Validation (10 WPs)
- **U11-E01**: Independent dataset analysis ✅
  - ThermoML: 187,408 rows (dielectric 2529, viscosity 2725, density 182154)
  - All source families: "unknown" - provenance tracing needed
  - Evidence register: 31 files, 29 QC-B, 4 QC-A, 143 WP coverage
- U11-E02-E10: Independence verification, model validation, sufficiency theory

### U11-F: Trustworthy Decision Theory (8 WPs)
- Mathematical sufficiency theory framework ✅
  - Theoretical thresholds established
  - Requires empirical validation

### U11-G: Cross-Scale Theory (6 WPs)
- Mechanism identification
- Theory competition framework
- Micro-macro connection

### U11-H: Audit and Completion (4 WPs)
- Independent audit
- Paper-level evidence
- Reproducibility verification
- Completion report

## New Scientific Blockers Identified

### 1. MD Charge Assignment (U11-D02+)
- **Issue**: OpenFF 2.2.0 requires `am1bcc` for partial charges
- **Environment**: am1bcc unavailable; RDKit wrapper doesn't support it
- **Impact**: ALL MD calculations blocked (not just BF4-)
- **Resolution**: Install OpenEye Toolkit or alternative charge tool

### 2. Quantum Chemistry Tools (U11-C01+)
- **Issue**: ORCA, xTB, Psi4, ASE not available
- **Workaround**: RDKit provides approximate electronic properties
- **Impact**: Cannot do true quantum chemistry
- **Resolution**: Install quantum chemistry software

## Commits Pushed

1. `d122eb10` - Add corrected gates and v1.1 WP register
2. `064f722d` - Verify MD force field applicability (B-F only blocks BF4-)
3. `329c2c3b` - Document MD environment blocker (charge assignment)
4. `3c16c697` - Update RESEARCH_STATE for v1.1 transition
5. `248df089` - Electronic state approximation and dataset analysis
6. `645d3747` - Physical information sufficiency theory framework

## Next Steps

### Immediate
1. **Install quantum chemistry tools**: Psi4, xTB, or ASE
2. **Install charge assignment tool**: OpenEye Toolkit or similar
3. **Push remaining commits** when network stable

### Scientific Priorities
1. **Priority #1**: Intermolecular interactions - needs MD (blocked) or advanced sampling
2. **Priority #2**: Liquid collective response - needs MD (blocked)
3. **Priority #3**: Independent data - needs literature search and acquisition
4. **Priority #4**: Electronic state - RDKit approximation done; needs true QC
5. **Priority #5**: Information sufficiency - framework done; needs validation

### Environment Requirements
To proceed with NEW CALCULATIONS in U11-C and U11-D:
- **Quantum chemistry**: ORCA, xTB, or Psi4
- **MD charge assignment**: OpenEye Toolkit with am1bcc
- **Alternative**: Cloud HPC access with these tools pre-installed

## Conclusion

UER v1.1 has successfully transitioned from infrastructure to scientific research phase:
- ✅ 64-WP register established with honest scientific scope
- ✅ v1.0 review findings documented and corrected
- ✅ Actual computations performed (RDKit-based)
- ✅ New blockers identified (environment/tooling, not design)
- ⏳ Waiting for quantum chemistry and MD tooling to proceed with priority research

The project is no longer just "整理过去的科学发现" - it has started generating new scientific evidence within current tool constraints.
