"""The BF4 pair must enter as one minimum with its whole denominator intact."""
import hashlib
import shutil
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / 'scripts/b773_corrected_transfer'))
SOURCE = ROOT / 'outputs/b772_multiconformer_orca/followup_20261207_recovery_0304'


def test_four_salts_preserve_clustering_labels_and_blank_variance(tmp_path):
    from prepare_four_salt_cohort import build
    old = ROOT / 'outputs/b773_corrected_transfer/admitted_minima_20261207_v2'
    before = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in old.iterdir()}
    result = build(ROOT, tmp_path / 'out')
    assert (result['accepted_starts'], result['unique_minima'], result['salt_count']) == (7, 4, 4)
    assert (result['matched_measurements'], result['source_doi_count'], result['team_count']) == (9, 4, 3)
    bf4 = next(r for r in result['feature_rows'] if r['inchikey'].startswith('LSBX'))
    assert bf4['A2_selected_run'] == 'BMIM_BF4_3_mode6_2'
    assert bf4['n_accepted_starts'] == 2 and bf4['n_unique_minima'] == 1
    assert bf4['A4_trace_check'] is True
    for row in result['feature_rows']:
        assert row['A3_dipole_sigma'] == row['A3_S_mu'] == row['A3_alpha_sigma'] == ''
    assert len({r['run'] for r in result['conformer_dispositions']}) == 7
    assert len(result['frequency_batch_exclusions']) == 10
    assert result['formal_evaluation'] == 'NOT_RUN_INCOMPLETE_COMMON_COHORT'
    assert before == {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in old.iterdir()}


@pytest.mark.parametrize('defect', ['review', 'raw', 'report'])
def test_drift_never_creates_four_salt_admission(tmp_path, defect):
    from prepare_four_salt_cohort import build
    copy = tmp_path / 'copy'
    shutil.copytree(SOURCE, copy)
    if defect == 'raw':
        p = copy / 'raw/BMIM_BF4_3_mode6_1/job.xyz'
    elif defect == 'report':
        p = copy / 'report.json'
    else:
        p = copy / 'supplemental_acceptance.json'
    p.write_bytes(p.read_bytes() + b'drift')
    with pytest.raises(ValueError, match='hash'):
        build(ROOT, tmp_path / 'out', copy / 'supplemental_acceptance.json')
    assert not (tmp_path / 'out').exists()
