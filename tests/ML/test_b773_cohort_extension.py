"""Admission and byte-drift regressions for the supplemental partial cohort."""
import hashlib
import json
import shutil
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / 'scripts/b773_corrected_transfer'))
SOURCE = ROOT / 'outputs/b772_multiconformer_orca/lbhl_saddle_20261206_recovery_1843'


def test_extension_keeps_frozen_cohort_and_unidentifiable_variance(tmp_path):
    from extend_admitted_cohort import build
    old = ROOT / 'outputs/b773_corrected_transfer/admitted_minima_20261206'
    before = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in old.iterdir() if p.is_file()}
    result = build(ROOT, tmp_path / 'out', SOURCE / 'supplemental_acceptance.json')
    assert (result['salt_count'], result['matched_measurements'], result['source_doi_count']) == (3, 6, 4)
    assert result['accepted_starts'] == 5
    assert {r['run'] for r in result['conformer_dispositions']} == {
        r['run'] for r in result['supplemental_selected']
    } | {r['run'] for r in json.loads((old / 'admission.json').read_bytes())['conformer_dispositions']}
    row = next(r for r in result['feature_rows'] if r['inchikey'].startswith('LBHL'))
    assert row['A3_dipole_sigma'] == row['A3_S_mu'] == row['A3_alpha_sigma'] == ''
    assert row['A2_dipole_D'] == pytest.approx(14.607)
    assert result['supplemental_selected'][0]['energy_hartree'] == pytest.approx(-649.977965835329)
    assert result['formal_evaluation'] == 'NOT_RUN_INCOMPLETE_COMMON_COHORT'
    assert len(result['supplemental_exclusions']) == 1
    assert before == {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in old.iterdir() if p.is_file()}


@pytest.mark.parametrize('defect', ['review', 'gate', 'raw', 'report', 'unaccepted'])
def test_unverified_supplement_never_produces_a_cohort(tmp_path, defect):
    from extend_admitted_cohort import build
    copy = tmp_path / 'copy'
    shutil.copytree(SOURCE, copy)
    path = copy / 'supplemental_acceptance.json'
    data = json.loads(path.read_bytes())
    if defect == 'review':
        data['independent_review'] = 'PENDING'
    elif defect == 'gate':
        data['runs'][0]['gates']['frequency'] = False
    elif defect == 'raw':
        raw = copy / 'raw' / data['runs'][0]['run'] / 'job.out'
        raw.write_bytes(raw.read_bytes() + b'drift')
    elif defect == 'report':
        (copy / 'report.json').write_bytes(b'{}')
    else:
        data['runs'][0]['status'] = 'WITHHELD_SOFT_MODE'
    if defect not in {'raw', 'report'}:
        path.write_text(json.dumps(data), encoding='utf8')
    with pytest.raises(ValueError):
        build(ROOT, tmp_path / 'out', path)
    assert not (tmp_path / 'out/admission.json').exists()
