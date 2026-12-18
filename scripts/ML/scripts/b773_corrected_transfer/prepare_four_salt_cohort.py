"""Bind BF4's reviewed repair pair to one representative in a new partial cohort."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

from assemble_corrected_features import IDENT, LAB, assemble, load_csv, select_labels, write_csv
from extend_admitted_cohort import require
from prepare_transfer import tensor_values

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / 'scripts/b772_multiconformer_orca'))
import audit_live_recovery as geometry

BF4 = 'outputs/b772_multiconformer_orca/followup_20261207_recovery_0304'
BASE = 'outputs/b773_corrected_transfer/admitted_minima_20261207_v2'


def build(root, output, supplement=None):
    root, output = Path(root), Path(output)
    supplement = Path(supplement) if supplement else root / BF4 / 'supplemental_acceptance.json'
    require(not output.exists(), 'Output must be a new preparation')
    sources = {}

    def read(path, expected=None):
        raw = path.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        require(expected is None or sha == expected, f'Source hash mismatch: {path}')
        sources[str(path.resolve())] = sha
        return raw

    pins = {r['path']: r['sha256'] for r in json.loads(read(root /
        'outputs/b779_multiscale_evaluation/final/closure_20261207/round6/source_evidence_manifest.json'))['files']}

    def frozen(path, canonical=None):
        key = canonical or path.relative_to(root).as_posix()
        require(key in pins, f'Missing reviewed source pin: {key}')
        return read(path, pins[key])

    base = json.loads(frozen(root / BASE / 'admission.json'))
    for path, sha in base['source_hashes'].items():
        read(Path(path), sha)
    for name in ('features.csv', 'labels.csv'):
        frozen(root / BASE / name)
    require((base['accepted_starts'], base['unique_minima'], base['salt_count']) == (5, 3, 3), 'Unexpected base cohort')
    features = base['feature_rows']
    representatives = {}
    for row in features:
        logs = [Path(p) for p in base['source_hashes'] if Path(p).name == 'job.out' and row['A2_selected_run'] in Path(p).parts]
        require(len(logs) == 1, 'Ambiguous representative log')
        tensor = tensor_values(read(logs[0]).decode(), row['alpha_iso_au'])
        require(all(tensor[k] == row[k] for k in tensor), 'Base tensor changed')
        native = logs[0].with_name('job.xyz')
        frozen(native)
        row['A4_trace_check'] = True
        representatives[row['inchikey']] = {'log': str(logs[0]), 'native_xyz': str(native)}
    review = json.loads(frozen(supplement, BF4 + '/supplemental_acceptance.json'))
    require(review['status'] == 'INDEPENDENTLY_REVIEWED_SUPPLEMENTAL_ADMISSION' and
            review['independent_review'] == 'NO_CRITICAL_OR_IMPORTANT_FINDINGS', 'Independent review missing')
    report = json.loads(read(supplement.parent / 'report.json', review['source_report_sha256']))
    receipt = json.loads(frozen(supplement.parent / 'receipt.json', BF4 + '/receipt.json'))
    manifest = json.loads(read(supplement.parent / 'input_manifest.json', receipt['manifest_sha256']))
    require(report['job_id'] == receipt['job_id'] == review['job_id'] and report['remote_manifest_verified'], 'Report binding changed')
    require(report['manifest_sha256'] == receipt['manifest_sha256'], 'Manifest binding changed')
    require(report['denominator'] == receipt['count'] == len(manifest['jobs']) == len(report['runs']) == 12, 'Lost batch denominator')
    require(receipt['array_index'] == {str(i): j['run'] for i, j in enumerate(manifest['jobs'], 1)}, 'Array mapping changed')
    records = {r['run']: r for r in report['runs']}
    for record in records.values():
        require(record['output_sha256'] == record['remote_sha256'], 'Remote hash binding changed')
        for name, sha in record['output_sha256'].items():
            read(supplement.parent / 'raw' / record['run'] / name, sha)
    require(len(review['runs']) == review['accepted_starts'] == 2 and review['unique_minima'] == 1, 'Unexpected BF4 admission')
    members = json.loads(frozen(root / geometry.PACKAGE / 'manifest.json'))['jobs']
    key = review['runs'][0]['inchikey']
    molecule = geometry.Chem.AddHs(geometry.Chem.MolFromSmiles(next(j['smiles'] for j in members if j['inchikey'] == key)))
    require(geometry.Chem.MolToInchiKey(geometry.Chem.RemoveHs(molecule)) == key, 'Source graph changed')
    require(key not in representatives, 'Implicit merging of an existing salt')
    original = geometry.read_xyz(frozen(root / geometry.PACKAGE / 'jobs' / key / 'geom.xyz').decode())
    geometries, values = [], []
    gate_names = {'scheduler', 'frequency', 'geometry', 'electronic_protocol', 'orca_version',
                  'printed_charge_spin', 'dipole_parsers', 'hessian_geometry', 'original_proton_ownership'}
    for row in review['runs']:
        record = records[row['run']]
        require(row['inchikey'] == key and row['status'] == 'ACCEPTED_GAS_PHASE_MINIMUM'
                and row['all_gates_pass'] is True and set(row['gates']) == gate_names
                and all(v is True for v in row['gates'].values()), 'Incomplete reviewed admission')
        require(record['status'] == 'NUMERICAL_MINIMUM_SCREEN_PASS' and record['scheduler_state'] == 'COMPLETED'
                and record['exit_code'] == '0:0' and record['output_sha256'] == row['raw_hashes'], 'Scheduler/frequency/raw gate changed')
        folder = supplement.parent / 'raw' / row['run']
        xyz = geometry.read_xyz((folder / 'job.xyz').read_text())
        require(xyz.symbols == original.symbols == tuple(a.GetSymbol() for a in molecule.GetAtoms()), 'Atom order changed')
        info, _ = geometry.audit_result(folder, original, molecule)
        require(info['status'] == 'ACCEPTED_GEOMETRY_PROXY' and not
                geometry.classify_proton_ownership(molecule, original.points, xyz.points), 'Geometry identity failed')
        require(geometry.hessian_geometry_check((folder / 'job.hess').read_text(), xyz), 'Hessian geometry mismatch')
        require(info['energy_hartree'] == row['geometry']['energy_hartree'], 'Stationary corrected energy changed')
        text = (folder / 'job.out').read_text()
        protocol = geometry.parse_validated(text, geometry.load_parser()(text))
        properties = geometry.parse_output(folder / 'job.out')
        require(protocol['status'] == 'ACCEPTED' and properties['dipole_unit_consistent'], 'Electronic protocol changed')
        values.append({'run': row['run'], 'inchikey': key, 'energy_hartree': info['energy_hartree'],
                       'dipole_D': properties['dipole_magnitude_D'], 'isotropic_polarizability_au': protocol['polarizability_au']})
        geometries.append(xyz.points[[i for i, s in enumerate(xyz.symbols) if s != 'H']])
    heavy = geometry.Chem.RemoveHs(molecule)
    permutations = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=True, maxMatches=100000)
    require(len(permutations) < 100000, 'Truncated symmetry enumeration')
    rmsd = geometry.aligned_rmsd(*geometries, permutations)
    require(rmsd < .05 and abs(rmsd - review['symmetry_aware_heavy_rmsd_A']) < 1e-10, 'Reviewed cluster changed')
    chosen = min(values, key=lambda r: r['energy_hartree'])
    require(chosen['run'] == review['representative'], 'Representative changed')
    folder = supplement.parent / 'raw' / chosen['run']
    tensor = tensor_values((folder / 'job.out').read_text(), chosen['isotropic_polarizability_au'])
    features.append({'inchikey': key, 'n_accepted_starts': 2, 'n_unique_minima': 1,
                     **assemble([chosen]), **tensor, 'A4_trace_check': True})
    representatives[key] = {'log': str(folder / 'job.out'), 'native_xyz': str(folder / 'job.xyz')}
    frozen(root / LAB)
    frozen(root / IDENT)
    labels, label_audit = select_labels(load_csv(root / LAB), load_csv(root / IDENT), set(representatives))
    require(all(r in labels for r in load_csv(root / BASE / 'labels.csv')), 'Old label row changed')
    result = {**base, 'accepted_starts': 7, 'unique_minima': 4, 'salt_count': 4,
              'feature_rows': features, 'matched_measurements': len(labels),
              'source_doi_count': len({r['doi'] for r in labels}), 'team_count': len({r['team_id'] for r in labels}),
              'label_admission': label_audit, 'representative_sources': representatives,
              'supplemental_selected': base['supplemental_selected'] + [chosen],
              'bf4_clustering': {'heavy_atom_rmsd_A': rmsd,
                                 'same_cluster_at_A': {str(t): rmsd < t for t in (.05, .1, .2)}},
              'conformer_dispositions': base['conformer_dispositions'] + [
                  {'run': r['run'], 'inchikey': key, 'representative': chosen['run'],
                   'disposition': 'REPRESENTATIVE' if r is chosen else 'NEAR_DUPLICATE',
                   'heavy_atom_rmsd_A': rmsd} for r in values],
              'frequency_batch_exclusions': [r for r in report['runs'] if r['status'] != 'NUMERICAL_MINIMUM_SCREEN_PASS'],
              'source_hashes': sources,
              'scope': 'Four-salt partial gas-phase cohort; A3 unidentifiable; A5 not yet assembled; formal evaluation not run.'}
    require(all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == sha for p, sha in sources.items()), 'Source hash drift during build')
    output.mkdir(parents=True)
    write_csv(output / 'features.csv', features, list(features[0]))
    write_csv(output / 'labels.csv', labels, list(labels[0]))
    (output / 'admission.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n', encoding='utf8', newline='\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps({k: v for k, v in build(ROOT, args.output).items() if k in
                     {'accepted_starts', 'unique_minima', 'salt_count', 'matched_measurements', 'source_doi_count'}}))
