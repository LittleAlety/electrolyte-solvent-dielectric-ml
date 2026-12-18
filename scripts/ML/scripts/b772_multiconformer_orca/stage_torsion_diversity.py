"""Stage two deterministic, screened torsion starts per admitted salt, never minima."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from rdkit.Chem import Lipinski, rdMolTransforms

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / 'scripts/b773_corrected_transfer'))
from audit_live_recovery import PACKAGE, Chem, aligned_rmsd, read_xyz
from audit_pair_geometries import charged_fragments
from extend_admitted_cohort import require

SPEC = b'! r2SCAN-3c TightOpt NumFreq\n\n%pal nprocs 4 end\n%maxcore 2000\n%elprop Polar 1 end\n\n* xyzfile 0 1 geom.xyz\n'
POLICY = {'offset_degrees': [-120., 120.], 'minimum_heavy_symmetry_rmsd_A': .2,
          'minimum_nonbonded_covalent_radius_ratio': .8,
          'selection': 'Sorted source-graph rotatable bonds; rotate smaller cation side (heavy count, atom-index tie-break); require both directions on same first passing bond; preserve rejected pairs.'}


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def component(molecule, start, forbidden):
    seen, pending = set(), [start]
    while pending:
        i = pending.pop()
        if i in seen or i == forbidden:
            continue
        seen.add(i)
        pending.extend(a.GetIdx() for a in molecule.GetAtomWithIdx(i).GetNeighbors() if a.GetIdx() not in seen)
    return seen


def symmetry_rmsd(molecule, a, b):
    heavy = Chem.RemoveHs(molecule)
    permutations = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=True, maxMatches=100000)
    require(len(permutations) < 100000, 'Symmetry enumeration truncated')
    indices = [i for i, atom in enumerate(molecule.GetAtoms()) if atom.GetAtomicNum() > 1]
    return aligned_rmsd(a[indices], b[indices], permutations)


def screened_pair(molecule, points):
    cation, _ = charged_fragments(molecule)
    cation = set(cation)
    topology = Chem.GetDistanceMatrix(molecule)
    radii = np.array([Chem.GetPeriodicTable().GetRcovalent(a.GetAtomicNum()) for a in molecule.GetAtoms()])
    radius_sum = radii[:, None] + radii[None, :]
    nonbonded = np.triu(topology > 2, 1)
    rejections = []
    for first, second in sorted(set(molecule.GetSubstructMatches(Lipinski.RotatableBondSmarts))):
        if first not in cation or second not in cation:
            continue
        bond = molecule.GetBondBetweenAtoms(first, second)
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        sides = [(a, b, component(molecule, b, a)) for a, b in [(first, second), (second, first)]]
        sides.sort(key=lambda v: (sum(molecule.GetAtomWithIdx(i).GetAtomicNum() > 1 for i in v[2]), sorted(v[2])))
        a, b, moving = sides[0]
        left = sorted(n.GetIdx() for n in molecule.GetAtomWithIdx(a).GetNeighbors() if n.GetIdx() != b and n.GetAtomicNum() > 1)
        right = sorted(n.GetIdx() for n in molecule.GetAtomWithIdx(b).GetNeighbors() if n.GetIdx() != a and n.GetAtomicNum() > 1)
        if not left or not right or not moving.issubset(cation):
            continue
        quartet = (left[0], a, b, right[0])
        if quartet[0] in moving or quartet[3] not in moving:
            continue
        source = Chem.Mol(molecule)
        conformer = Chem.Conformer(molecule.GetNumAtoms())
        for i, p in enumerate(points):
            conformer.SetAtomPosition(i, p.tolist())
        source.RemoveAllConformers()
        source.AddConformer(conformer)
        original_angle = rdMolTransforms.GetDihedralDeg(conformer, *quartet)
        if not np.isfinite(original_angle):
            rejections.append({'quartet_1based': [i + 1 for i in quartet], 'reason': 'UNDEFINED_TORSION'})
            continue
        pair, failures = [], []
        for offset in POLICY['offset_degrees']:
            candidate = Chem.Mol(source)
            conf = candidate.GetConformer()
            target = original_angle + offset
            try:
                rdMolTransforms.SetDihedralDeg(conf, *quartet, target)
            except ValueError as error:
                failures.append({'offset': offset, 'reason': str(error)})
                continue
            changed = np.asarray(conf.GetPositions())
            actual = rdMolTransforms.GetDihedralDeg(conf, *quartet)
            fixed = sorted(set(range(len(points))) - moving)
            ratios = np.linalg.norm(changed[:, None] - changed[None, :], axis=-1) / radius_sum
            minimum = float(ratios[nonbonded].min())
            parent_rmsd = symmetry_rmsd(molecule, points, changed)
            preserved = all(abs(np.linalg.norm(changed[x] - changed[y]) - np.linalg.norm(points[x] - points[y])) < 1e-8
                            for x, y in ((q.GetBeginAtomIdx(), q.GetEndAtomIdx()) for q in molecule.GetBonds()))
            if (not np.isfinite(changed).all() or abs((actual - target + 180) % 360 - 180) > 1e-6
                    or not np.allclose(changed[fixed], points[fixed], rtol=0, atol=1e-9) or not preserved
                    or minimum < POLICY['minimum_nonbonded_covalent_radius_ratio'] or parent_rmsd < .2):
                failures.append({'offset': offset, 'reason': 'GEOMETRY_OR_DIVERSITY_SCREEN',
                                 'minimum_nonbonded_radius_ratio': minimum, 'parent_heavy_rmsd_A': parent_rmsd})
                continue
            pair.append({'points': changed, 'torsion_atoms_1based': [i + 1 for i in quartet],
                         'moving_atoms_1based': [i + 1 for i in sorted(moving)],
                         'original_angle_degrees': original_angle, 'offset_degrees': offset,
                         'actual_angle_degrees': actual, 'target_angle_degrees': target,
                         'minimum_nonbonded_radius_ratio': minimum, 'parent_heavy_rmsd_A': parent_rmsd})
        if len(pair) == 2:
            rmsd = symmetry_rmsd(molecule, pair[0]['points'], pair[1]['points'])
            if rmsd >= .2:
                for row in pair:
                    row['pair_heavy_rmsd_A'] = rmsd
                return pair, rejections
            failures.append({'reason': 'PAIR_NOT_DISTINCT', 'pair_heavy_rmsd_A': rmsd})
        rejections.append({'quartet_1based': [i + 1 for i in quartet], 'reasons': failures})
    raise ValueError(f'No passing torsion pair; rejection evidence: {rejections}')


def stage(root, output):
    root, output = Path(root), Path(output)
    require(not output.exists(), 'Stage directory already exists')
    sources = {}

    def read(path, expected=None):
        payload = path.read_bytes()
        require(expected is None or digest(payload) == expected, f'Source hash mismatch: {path}')
        sources[str(path.resolve())] = digest(payload)
        return payload

    proof = json.loads(read(root / 'outputs/b779_multiscale_evaluation/final/closure_20261207/round6/a5_source_proof.json'))
    prep = root / 'outputs/b773_corrected_transfer/admitted_minima_20261207_four_salts/admission.json'
    admission = json.loads(read(prep, proof[str(prep.resolve())]))
    require((admission['accepted_starts'], admission['salt_count'], admission['unique_minima']) == (7, 4, 4), 'Unexpected source cohort')
    for path, sha in admission['source_hashes'].items():
        read(Path(path), sha)
    old_pins = {r['path']: r['sha256'] for r in json.loads(read(root /
        'outputs/b779_multiscale_evaluation/final/closure_20261207/round6/source_evidence_manifest.json'))['files']}
    members = {j['inchikey']: j for j in json.loads(read(root / PACKAGE / 'manifest.json'))['jobs']}
    jobs, payloads, references, rejected = [], {}, {}, {}
    for key, parent in sorted(admission['representative_sources'].items()):
        native = Path(parent['native_xyz'])
        raw = read(native, admission['source_hashes'][str(native.resolve())])
        original = read_xyz(raw.decode())
        molecule = Chem.AddHs(Chem.MolFromSmiles(members[key]['smiles']))
        require(Chem.MolToInchiKey(Chem.RemoveHs(molecule)) == key and original.symbols ==
                tuple(a.GetSymbol() for a in molecule.GetAtoms()), 'Source identity or atom order mismatch')
        pair, rejected[key] = screened_pair(molecule, original.points)
        ref = (root / 'outputs/b772_multiconformer_orca/lbhl_saddle_20261206_inputs/original_reference/geom.xyz'
               if key.startswith('LBHL') else root / PACKAGE / 'jobs' / key / 'geom.xyz')
        reference = read(ref, old_pins[ref.relative_to(root).as_posix()])
        require(read_xyz(reference.decode()).symbols == original.symbols, 'Preoptimization reference atom order changed')
        references[key] = reference
        for number, candidate in enumerate(pair, 1):
            run = f'{key}_torsion_{number}'
            lines = [str(len(original.symbols)), 'Graph-preserving torsion diversity start; not an admitted minimum']
            lines.extend(f'{s:2s} {x:17.10f} {y:17.10f} {z:17.10f}' for s, (x, y, z) in zip(original.symbols, candidate.pop('points'), strict=True))
            payload = ('\n'.join(lines) + '\n').encode()
            payloads[run] = payload
            jobs.append({'run': run, 'inchikey': key, 'geometry_sha256': digest(payload),
                         'input_sha256': digest(SPEC), 'parent_native_path': str(native),
                         'parent_native_sha256': digest(raw), 'purpose': 'A3_TORSION_DIVERSITY_START',
                         'original_chemistry_reference': {'source_path': str(ref), 'geometry_sha256': digest(reference),
                             'local_copy': f'original_reference/{key}/geom.xyz', 'smiles': members[key]['smiles']},
                         'scientific_admission': 'NOT_EVALUATED', **candidate})
    require(len(jobs) == 8 and all(digest(Path(p).read_bytes()) == sha for p, sha in sources.items()), 'Source hash drift during staging')
    manifest = {'scope': '8 new torsion starts only; no new minima/admission. Future full terminal protocol/identity/frequency/Hessian audit and symmetry deduplication required before A3.',
                'policy': POLICY, 'jobs': jobs, 'source_hashes': sources, 'rejected_pairs': rejected}
    output.mkdir(parents=True)
    for job in jobs:
        folder = output / job['run']
        folder.mkdir()
        (folder / 'geom.xyz').write_bytes(payloads[job['run']])
        (folder / 'job.inp').write_bytes(SPEC)
    for key, payload in references.items():
        folder = output / 'original_reference' / key
        folder.mkdir(parents=True)
        (folder / 'geom.xyz').write_bytes(payload)
    (output / 'joblist').write_bytes(('\n'.join(j['run'] for j in jobs) + '\n').encode())
    (output / 'manifest.json').write_bytes((json.dumps(manifest, indent=2, allow_nan=False) + '\n').encode())
    return manifest


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps({'staged_starts': len(stage(ROOT, args.output)['jobs'])}))
