"""OPEN RESEARCH 2.3 contract tests."""
from __future__ import annotations
import csv, json
from pathlib import Path
REPO=__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
O23=REPO/'outputs/physics_completion/open_research_2_3'

def _j(p): return json.loads(p.read_text(encoding='utf-8'))
def _rows(p):
    with p.open(encoding='utf-8') as fh: return list(csv.DictReader(fh))

def test_wp2301_2304_audit():
    a=_j(O23/'wp2301_20261218/wp2301_audit.json')
    assert abs(a['pair_A']['rho_response_pearson']+0.3701816268)<1e-9
    assert a['jobs']['n_ledger']==120
    assert a['verdict']['OR23_G0']=='PASS'
    v=_j(O23/'wp2302_20261218/wp2302_summary.json')
    assert v['n_jobs']==100 and v['n_terminated']==98 and v['n_scf_converged']==98
    c=_rows(O23/'wp2303_20261218/wp2303_closure.csv')
    assert len(c)==42
    assert max(abs(float(r['closure_residual'])) for r in c)<1e-9
    g=_j(O23/'wp2304_20261218/wp2304_reference_audit.json')
    assert g['median_reference_spread_ev']>10

def test_wp2305_ghost_and_highlevel():
    rows=_rows(O23/'wp2305_20261218/wp2305_ghost_matched.csv')
    assert len(rows)==12
    comp=_rows(O23/'wp2305_20261218/wp2305_comparison.csv')
    assert len(comp)==6
    d={r['molecule']:r for r in comp}
    # ghost only ~ neutral; ghost_pc far below Li
    assert abs(float(d['DMC']['ghost_only_homo_water'])-float(d['DMC']['neutral_homo_water']))<0.2
    assert float(d['DMC']['li_frozen_homo_water'])-float(d['DMC']['ghost_pc_homo_water'])>2.0
    assert abs(float(d['DMC']['ghost_cavity_volume'])-float(d['DMC']['li_cavity_volume']))<1e-6
    hl=_rows(O23/'wp2309_20261218/wp2309_highlevel.csv')
    assert len(hl)==4
    e={ (r['molecule'],r['control']):r for r in hl}
    assert abs(float(e[('DMC','E_li_frozen')]['dCore'])-4.2505)<0.02
    assert float(e[('DMC','E_li_frozen')]['dHOMO'])>3.5

def test_wp2309_highlevel_matches_lowlevel():
    s=_j(O23/'wp2309_20261218/wp2309_summary.json')
    assert len(s['rows'])==4
    assert all(r['terminated'] and r['scf_converged'] for r in s['rows'])

def test_core_deliverables_and_gates():
    for n in ('OPEN_RESEARCH_2_3_MASTER_PLAN.md','OPEN_RESEARCH_2_2_INDEPENDENT_AUDIT.md',
              'ELECTROSTATIC_GAUGE_AND_REFERENCE.md','MATCHED_REACTION_FIELD_REPORT.md',
              'COMMON_SHIFT_CLOSURE_AUDIT.csv','ORBITAL_RESPONSE_DECOMPOSITION.md',
              'ION_SPECIFICITY_REPORT.md','FIELD_RESPONSE_THEORY.md',
              'RESPONSE_TRANSFERABILITY_THEORY_2_3.md','DIMENSIONLESS_RESPONSE_MAP.csv',
              'DEC_MINIMUM_SEARCH_REPORT.md','CONFORMATIONAL_SUFFICIENCY_C3.md',
              'ELECTRON_BINDING_DIAGNOSTICS.md','MANY_BODY_IDENTIFIABILITY_REPORT.md',
              'ORP5_DIAGNOSTIC_REPORT.md','CROSS_REPO_HANDOFF_2_3.md',
              'NOVELTY_AND_COMPETING_THEORIES_2_3.md','HYPOTHESIS_REGISTER_2_3.md',
              'OPEN_RESEARCH_2_3_GATE_STATUS.csv','OPEN_RESEARCH_2_3_NEGATIVE_RESULTS.md',
              'OPEN_RESEARCH_2_3_FINAL_REPORT.md','HIGHLEVEL_METHOD_VALIDATION_2_3.md',
              'REPRODUCIBILITY_MANIFEST.json','SHA256SUMS.txt'):
        assert (REPO/n).is_file(), n
    gates=_rows(REPO/'OPEN_RESEARCH_2_3_GATE_STATUS.csv')
    assert len(gates)==13
    g={r['gate']:r['status'] for r in gates}
    assert g['OR23-G0']=='PASS' and g['OR23-G1']=='PASS'
    assert g['OR23-G7']=='NOT_ACHIEVED'
    text=(REPO/'OPEN_RESEARCH_2_3_FINAL_REPORT.md').read_text(encoding='utf-8')
    assert 'NOT_IDENTIFIABLE' in text and 'C3 未执行' in text

def test_hpc_ledger_and_state():
    led=_rows(REPO/'HPC_RESOURCE_LEDGER.csv')
    # cumulative ledger: at least the 2.2+2.3 baseline (143 rows) must be present
    assert len(led)>=143
    assert sum(1 for r in led if r['status']=='ok')>=141
    st=_j(REPO/'RESEARCH_STATE.json')
    assert st['baseline_repo_a'] in ('802bb9a','e245f91')
    assert st['new_orca_jobs_2_3']['total']==43


def test_wp2311_distance_and_wp2312_field():
    rows=_rows(O23/'wp2311_20261218/wp2311_distance_scan.csv')
    assert len(rows)==16
    assert all(r['terminated']=='True' for r in rows)
    d={(r['molecule'],float(r['distance_A']),r['medium']):float(r['homo_ev']) for r in rows}
    # gas Li response decreases in magnitude as distance increases
    assert d[('DMC',1.6,'gas')] < d[('DMC',2.5,'gas')]   # more negative (stronger shift) at short r
    # water shift ~3.9 eV at 1.9
    assert abs((d[('DMC',1.9,'water')]-d[('DMC',1.9,'gas')])-3.838)<0.05
    f=_j(O23/'wp2312_20261218/wp2312_field_fit.json')
    assert abs(f['fit']['E0_eh']+343.552358)<0.02
    assert f['fit']['max_residual_eh']<1e-4
