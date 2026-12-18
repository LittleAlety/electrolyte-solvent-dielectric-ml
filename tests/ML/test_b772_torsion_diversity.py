"""New torsion starts preserve source geometry contracts without admitting minima."""
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / 'scripts/b772_multiconformer_orca'))


def test_eight_starts_are_deterministic_distinct_and_preserve_all_source_bonds(tmp_path):
    from audit_live_recovery import PACKAGE, Chem, read_xyz
    from stage_torsion_diversity import SPEC, stage
    a, b = [stage(ROOT, tmp_path / name) for name in ('one', 'two')]
    assert a == b and len(a['jobs']) == 8
    assert set(Counter(j['inchikey'] for j in a['jobs']).values()) == {2}
    members = {j['inchikey']: j for j in json.loads((ROOT / PACKAGE / 'manifest.json').read_bytes())['jobs']}
    for job in a['jobs']:
        folder = tmp_path / 'one' / job['run']
        mol = Chem.AddHs(Chem.MolFromSmiles(members[job['inchikey']]['smiles']))
        original = read_xyz(Path(job['parent_native_path']).read_text())
        candidate = read_xyz((folder / 'geom.xyz').read_text())
        assert candidate.symbols == original.symbols
        for bond in mol.GetBonds():
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            assert np.linalg.norm(candidate.points[i] - candidate.points[j]) == pytest.approx(
                np.linalg.norm(original.points[i] - original.points[j]), abs=5e-8)
        fixed = set(range(len(original.symbols))) - {i - 1 for i in job['moving_atoms_1based']}
        assert np.allclose(original.points[sorted(fixed)], candidate.points[sorted(fixed)], rtol=0, atol=1e-9)
        assert job['parent_heavy_rmsd_A'] >= .2 and job['pair_heavy_rmsd_A'] >= .2
        assert hashlib.sha256((folder / 'geom.xyz').read_bytes()).hexdigest() == job['geometry_sha256']
        assert (folder / 'job.inp').read_bytes() == SPEC
        assert hashlib.sha256(SPEC).hexdigest() == job['input_sha256']
        assert job['scientific_admission'] == 'NOT_EVALUATED'
    assert (tmp_path / 'one/manifest.json').read_bytes() == (tmp_path / 'two/manifest.json').read_bytes()
    assert b'\r' not in (tmp_path / 'one/joblist').read_bytes()


def test_parent_byte_drift_rejects_before_staging(tmp_path, monkeypatch):
    from stage_torsion_diversity import stage
    prep = ROOT / 'outputs/b773_corrected_transfer/admitted_minima_20261207_four_salts/admission.json'
    parent = Path(next(iter(json.loads(prep.read_bytes())['representative_sources'].values()))['native_xyz']).resolve()
    original = Path.read_bytes

    def drift(path):
        return original(path) + (b'drift' if path.resolve() == parent else b'')

    monkeypatch.setattr(Path, 'read_bytes', drift)
    with pytest.raises(ValueError, match='hash'):
        stage(ROOT, tmp_path / 'out')
    assert not (tmp_path / 'out').exists()


def test_polarizability_uses_successful_orca_property_block():
    from stage_torsion_diversity import SPEC
    successful = (ROOT / 'outputs/b772_multiconformer_orca/followup_20261206_retry1_inputs'
                  / 'BMIM_BF4_3_mode6_2/job.inp').read_bytes()
    assert SPEC.splitlines()[0] == successful.splitlines()[0] == b'! r2SCAN-3c TightOpt NumFreq'
    assert b'%elprop Polar 1 end' in SPEC and b'%elprop Polar 1 end' in successful
    assert b'%pal nprocs 4 end' in SPEC and b'%maxcore 2000' in SPEC
    assert b'* xyzfile 0 1 geom.xyz' in SPEC


@pytest.mark.parametrize('batch', ['torsion_diversity_20261207_inputs',
                                 'torsion_diversity_20261207_retry1_inputs'])
def test_original_reference_copies_survive_git_checkout_filters(batch):
    directory = ROOT / 'outputs/b772_multiconformer_orca' / batch / 'original_reference'
    files = list(directory.rglob('geom.xyz'))
    assert len(files) == 4
    for path in files:
        raw = path.read_bytes()
        filtered = subprocess.check_output(['git', 'hash-object', '--stdin', '--path', path.relative_to(ROOT).as_posix()], cwd=ROOT, input=raw)
        original = subprocess.check_output(['git', 'hash-object', '--stdin', '--no-filters'], cwd=ROOT, input=raw)
        assert filtered == original, 'Raw preoptimization reference must survive checkout unchanged'
