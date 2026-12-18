"""Geometric hydrogen-bond proxies must honor topology, angle and fragment rules."""
import sys
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / 'scripts/b773_corrected_transfer'))
DEFINITION = ROOT / 'outputs/b773_corrected_transfer/a5_definition_20261207'


def pair():
    mol = Chem.AddHs(Chem.MolFromSmiles('[NH4+].O=C([O-])C'))
    points = np.array([[10. + i, 3., 2.] for i in range(mol.GetNumAtoms())])
    points[:3] = [[0, 0, 0], [3, 0, 0], [4, 0, 0]]
    hydrogens = [a.GetIdx() for a in mol.GetAtomWithIdx(0).GetNeighbors()]
    points[hydrogens] = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, 0, 1]]
    return mol, points


@pytest.mark.parametrize(('acceptor_x', 'expected'), [(3., 1), (3.5, 1), (3.50001, 0)])
def test_distance_boundary_and_witness_indices(acceptor_x, expected):
    from prepare_a5_geometry import describe
    mol, points = pair()
    points[1, 0] = acceptor_x
    result = describe(mol, points, DEFINITION)
    assert result['A5_hbond_proxy_count'] == expected
    if expected:
        witness = result['hbonds'][0]
        assert witness['donor_1based'] == 1 and witness['acceptor_1based'] == 2
        assert mol.GetBondBetweenAtoms(witness['donor_1based'] - 1, witness['hydrogen_1based'] - 1)
        assert witness['DHA_degrees'] == pytest.approx(180)


@pytest.mark.parametrize(('angle', 'expected'), [(150., 1), (149.99, 0)])
def test_angle_boundary(angle, expected):
    from prepare_a5_geometry import describe
    mol, points = pair()
    alpha = np.radians(180 - angle)
    points[1] = [1 + 2 * np.cos(alpha), 2 * np.sin(alpha), 0]
    assert describe(mol, points, DEFINITION)['A5_hbond_proxy_count'] == expected


def test_rigid_transform_preserves_descriptors():
    from prepare_a5_geometry import describe
    mol, points = pair()
    rotation, _ = np.linalg.qr(np.array([[1., 2, 3], [2, -1, 4], [3, -1, 2]]))
    a, b = [describe(mol, p, DEFINITION) for p in (points, points @ rotation + [10, -20, 3])]
    for name in ('A5_COM_A', 'A5_nearest_contact_A', 'A5_hbond_proxy_count'):
        assert a[name] == pytest.approx(b[name])


def test_close_heavy_atoms_and_carbon_hydrogen_are_not_conventional_hbonds():
    from prepare_a5_geometry import describe
    mol = Chem.AddHs(Chem.MolFromSmiles('C[N+](C)(C)C.[O-]C'))
    points = np.array([[float(i), 0., 0.] for i in range(mol.GetNumAtoms())])
    result = describe(mol, points, DEFINITION)
    assert result['heavy_contacts_lt3p5'] > 0
    assert result['A5_hbond_proxy_count'] == 0


def test_invalid_geometry_or_single_fragment_is_rejected():
    from prepare_a5_geometry import describe
    mol, points = pair()
    points[0, 0] = float('nan')
    with pytest.raises(ValueError):
        describe(mol, points, DEFINITION)
    one = Chem.AddHs(Chem.MolFromSmiles('[NH3+]CC[O-]'))
    with pytest.raises(ValueError):
        describe(one, np.ones((one.GetNumAtoms(), 3)), DEFINITION)


def test_hydrogen_acceptor_cutoff_is_separate_from_donor_acceptor_cutoff():
    from prepare_a5_geometry import describe
    mol, points = pair()
    hydrogen = next(a.GetIdx() for a in mol.GetAtomWithIdx(0).GetNeighbors())
    points[hydrogen, 0] = .8
    points[1, 0] = 3.4
    assert describe(mol, points, DEFINITION)['A5_hbond_proxy_count'] == 0


def test_intrafragment_hydrogen_bond_is_excluded():
    from prepare_a5_geometry import describe
    mol = Chem.AddHs(Chem.MolFromSmiles('[NH3+]CC=O.[Cl-]'))
    points = np.array([[10. + i, 3., 2.] for i in range(mol.GetNumAtoms())])
    points[0] = [0, 0, 0]
    points[3] = [3, 0, 0]
    for j, atom in enumerate(mol.GetAtomWithIdx(0).GetNeighbors()):
        if atom.GetAtomicNum() == 1:
            points[atom.GetIdx()] = [1, j, 0]
    assert describe(mol, points, DEFINITION)['A5_hbond_proxy_count'] == 0


def test_four_salt_pipeline_records_valid_zero_and_keeps_formal_gate_closed(tmp_path):
    from prepare_a5_geometry import build
    prep = ROOT / 'outputs/b773_corrected_transfer/admitted_minima_20261207_four_salts'
    result = build(ROOT, tmp_path / 'out', prep, DEFINITION)
    assert result['salt_count'] == 4
    assert result['constant_features'] == ['A5_hbond_proxy_count']
    assert all(r['A5_hbond_proxy_count'] == 0 and r['donor_H_pairs_1based'] == [] for r in result['rows'])
    assert result['formal_evaluation'] == 'NOT_RUN_INCOMPLETE_COMMON_COHORT'


def test_source_drift_rejects_a5_before_output(tmp_path, monkeypatch):
    import json

    from prepare_a5_geometry import build
    prep = ROOT / 'outputs/b773_corrected_transfer/admitted_minima_20261207_four_salts'
    data = json.loads((prep / 'admission.json').read_bytes())
    target = Path(next(iter(data['representative_sources'].values()))['native_xyz']).resolve()
    original = Path.read_bytes

    def changed(path):
        return original(path) + (b'drift' if path.resolve() == target else b'')

    monkeypatch.setattr(Path, 'read_bytes', changed)
    with pytest.raises(ValueError, match='hash mismatch'):
        build(ROOT, tmp_path / 'out', prep, DEFINITION)
    assert not (tmp_path / 'out').exists()
