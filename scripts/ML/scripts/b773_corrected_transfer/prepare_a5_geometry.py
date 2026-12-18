"""Prepare a versioned conventional hydrogen-bond geometry proxy, without fitting."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from assemble_corrected_features import write_csv
from extend_admitted_cohort import require
from rdkit import Chem, rdBase
from rdkit.Chem import ChemicalFeatures

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / 'scripts/b761_ionic_representation'))
from audit_pair_geometries import PACKAGE, charged_fragments, geometry_features, read_xyz


def describe(molecule, points, definition):
    definition = Path(definition)
    rules = json.loads((definition / 'protocol.json').read_bytes())
    fdef = definition / 'BaseFeatures.fdef'
    require(hashlib.sha256(fdef.read_bytes()).hexdigest() == rules['feature_definition_sha256'], 'Atom-typing definition hash mismatch')
    require(rdBase.rdkitVersion == rules['rdkit_version'], 'RDKit version changed; method review required')
    points = np.asarray(points, dtype=float)
    require(points.shape == (molecule.GetNumAtoms(), 3) and np.isfinite(points).all(), 'Invalid geometry')
    cation, anion = charged_fragments(molecule)
    fragments = {i: number for number, group in enumerate(Chem.GetMolFrags(molecule)) for i in group}
    factory = ChemicalFeatures.BuildFeatureFactoryFromString(fdef.read_text(encoding='utf8'))
    features = factory.GetFeaturesForMol(molecule)
    donors = {i for f in features if f.GetFamily() == 'Donor' for i in f.GetAtomIds()
              if molecule.GetAtomWithIdx(i).GetSymbol() in rules['donor_elements']}
    acceptors = {i for f in features if f.GetFamily() == 'Acceptor' for i in f.GetAtomIds()}
    donor_hydrogens = [(d, a.GetIdx()) for d in sorted(donors)
                       for a in molecule.GetAtomWithIdx(d).GetNeighbors() if a.GetAtomicNum() == 1]
    bonds = []
    tolerance = rules['boundary_tolerance']
    for donor, hydrogen in donor_hydrogens:
        for acceptor in sorted(acceptors):
            if fragments[donor] == fragments[acceptor]:
                continue
            dh = points[donor] - points[hydrogen]
            ah = points[acceptor] - points[hydrogen]
            rdh, rha = float(np.linalg.norm(dh)), float(np.linalg.norm(ah))
            require(rdh > 0 and rha > 0, 'Undefined donor-hydrogen-acceptor angle')
            rda = float(np.linalg.norm(points[donor] - points[acceptor]))
            angle = float(np.degrees(np.arccos(np.clip(np.dot(dh, ah) / (rdh * rha), -1, 1))))
            if (rha <= rules['max_HA_A'] + tolerance and rda <= rules['max_DA_A'] + tolerance
                    and angle + tolerance >= rules['min_DHA_degrees']):
                bonds.append({'donor_1based': donor + 1, 'hydrogen_1based': hydrogen + 1,
                              'acceptor_1based': acceptor + 1,
                              'elements': [molecule.GetAtomWithIdx(i).GetSymbol() for i in (donor, hydrogen, acceptor)],
                              'HA_A': rha, 'DA_A': rda, 'DHA_degrees': angle,
                              'reason': 'RDKit donor/acceptor; source-bonded explicit H; opposite fragments; frozen geometry cutoffs'})
    distances = np.linalg.norm(points[:, None] - points[None, :], axis=-1)
    proxy = geometry_features(molecule, points, distances, cation, anion)
    return {'A5_COM_A': proxy['m2_center_of_mass_separation_A'],
            'A5_nearest_contact_A': proxy['m2_nearest_interionic_atom_A'],
            'A5_hbond_proxy_count': len(bonds), 'hbonds': bonds,
            'donor_H_pairs_1based': [[d + 1, h + 1] for d, h in donor_hydrogens],
            'acceptors_1based': [a + 1 for a in sorted(acceptors)],
            'nearest_heavy_contact_A': proxy['m2_nearest_interionic_heavy_atom_A'],
            'heavy_contacts_lt3p5': proxy['m2_heavy_contacts_lt_3p5_A']}


def build(root, output, preparation, definition):
    root, output, preparation, definition = map(Path, (root, output, preparation, definition))
    require(not output.exists(), 'Output must be a new immutable A5 package')
    sources = {}

    def read(path, expected=None):
        payload = path.read_bytes()
        sha = hashlib.sha256(payload).hexdigest()
        require(expected is None or sha == expected, f'Source hash mismatch: {path}')
        sources[str(path.resolve())] = sha
        return payload

    proof = json.loads(read(root / 'outputs/b779_multiscale_evaluation/final/closure_20261207/round6/a5_source_proof.json'))
    for path, sha in proof.items():
        read(Path(path), sha)
    require(str((preparation / 'admission.json').resolve()) in proof
            and str((definition / 'protocol.json').resolve()) in proof
            and str((definition / 'BaseFeatures.fdef').resolve()) in proof, 'Method/preparation absent from frozen A5 proof')
    admission = json.loads(read(preparation / 'admission.json'))
    for path, sha in admission['source_hashes'].items():
        read(Path(path), sha)
    members = {m['inchikey']: m for m in json.loads(read(root / PACKAGE / 'manifest.json'))['jobs']}
    rows = []
    for key, record in admission['representative_sources'].items():
        molecule = Chem.AddHs(Chem.MolFromSmiles(members[key]['smiles']))
        require(Chem.MolToInchiKey(Chem.RemoveHs(molecule)) == key, 'Source graph identity mismatch')
        path = Path(record['native_xyz'])
        require(str(path.resolve()) in admission['source_hashes'], 'Native geometry lacks hash binding')
        xyz = read_xyz(read(path, admission['source_hashes'][str(path.resolve())]).decode())
        require(xyz.symbols == tuple(a.GetSymbol() for a in molecule.GetAtoms()), 'Native atom order mismatch')
        rows.append({'inchikey': key, **describe(molecule, xyz.points, definition)})
    require(len(rows) == admission['salt_count'] == 4, 'Representative coverage changed')
    columns = ['inchikey', 'A5_COM_A', 'A5_nearest_contact_A', 'A5_hbond_proxy_count']
    constant = [name for name in columns[1:] if len({r[name] for r in rows}) == 1]
    result = {'status': 'PREPARED_CONVENTIONAL_GEOMETRY_PROXY', 'salt_count': len(rows), 'rows': rows,
              'constant_features': constant, 'protocol': json.loads(read(definition / 'protocol.json')),
              'source_hashes': sources, 'formal_evaluation': 'NOT_RUN_INCOMPLETE_COMMON_COHORT',
              'scope': 'Conventional heteroatom-donor proxy only; no C-H weak-contact count or physical bond proof. New operationalization detail, not originally preregistered. A3/H1 still incomplete.'}
    require(all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == sha for p, sha in sources.items()), 'Source hash drift during A5 build')
    output.mkdir(parents=True)
    write_csv(output / 'features.csv', rows, columns)
    (output / 'geometry.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n', encoding='utf8', newline='\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--preparation', type=Path, default=ROOT / 'outputs/b773_corrected_transfer/admitted_minima_20261207_four_salts')
    parser.add_argument('--definition', type=Path, default=ROOT / 'outputs/b773_corrected_transfer/a5_definition_20261207')
    args = parser.parse_args()
    result = build(ROOT, args.output, args.preparation, args.definition)
    print(json.dumps({k: result[k] for k in ('status', 'salt_count', 'constant_features')}))
