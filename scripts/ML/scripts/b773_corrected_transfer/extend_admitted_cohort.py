"""Extend the frozen two-salt preparation with independently reviewed evidence."""
import argparse
import hashlib
import json
from pathlib import Path

from assemble_corrected_features import IDENT, LAB, assemble, load_csv, select_labels, write_csv
from prepare_transfer import tensor_values

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def build(root, output, supplement):
    root, output, supplement = Path(root), Path(output), Path(supplement)
    require(not output.exists(), 'Output must be a new immutable preparation')
    provenance = {}

    def read(path, expected=None):
        payload = path.read_bytes()
        sha = hashlib.sha256(payload).hexdigest()
        require(expected is None or sha == expected, f'Raw hash mismatch: {path}')
        provenance[str(path.resolve())] = sha
        return payload

    proof = root / 'outputs/b779_multiscale_evaluation/final/closure_20261207/source_evidence_manifest.json'
    pins = {r['path']: r['sha256'] for r in json.loads(read(proof))['files']}

    def frozen_read(path, canonical=None):
        name = canonical or path.relative_to(root).as_posix()
        require(name in pins, f'Source missing from reviewed snapshot: {name}')
        return read(path, pins[name])

    old = root / 'outputs/b773_corrected_transfer/admitted_minima_20261206'
    original = root / 'outputs/b772_multiconformer_orca/live_acceptance_20261206'
    frozen = json.loads(frozen_read(old / 'admission.json'))
    audit = json.loads(frozen_read(original / 'acceptance.json'))
    frozen_read(original / 'accepted_conformers.csv')
    conformers = load_csv(original / 'accepted_conformers.csv')
    admitted = {r['run'] for r in audit['runs'] if r['status'] == 'ACCEPTED_GAS_PHASE_MINIMUM'}
    require(len(admitted) == frozen['accepted_starts'] == 4, 'Unexpected base admission')
    features = []
    for key in sorted({r['inchikey'] for r in conformers if r['run'] in admitted}):
        rows = [r for r in conformers if r['inchikey'] == key and r['run'] in admitted]
        require(len(rows) == 2, 'Base near-duplicate pair changed')
        comparison = [r for r in audit['symmetry_aware_comparisons']
                      if {r['a'], r['b']} == {v['run'] for v in rows}]
        require(len(comparison) == 1 and comparison[0]['heavy_atom_rmsd_A'] < .05,
                'Base clustering evidence changed')
        chosen = min(rows, key=lambda r: float(r['energy_hartree']))
        path = root / 'outputs/b779_multiscale_evaluation/final/live_check_20261206/raw' / chosen['job_id'] / chosen['run'] / 'job.out'
        payload = read(path, chosen['log_sha256'])
        tensor = tensor_values(payload.decode(), float(chosen['isotropic_polarizability_au']))
        features.append({'inchikey': key, 'n_accepted_starts': 2, 'n_unique_minima': 1,
                         **assemble([chosen]), **tensor})
    require(features == sorted(frozen['feature_rows'], key=lambda r: r['inchikey']), 'Base features disagree with raw reconstruction')
    frozen_read(old / 'features.csv')
    table = load_csv(old / 'features.csv')
    expected = [{k: str(v) for k, v in r.items()} for r in features]
    require(sorted(table, key=lambda r: r['inchikey']) == expected, 'Base CSV changed')
    frozen_read(old / 'labels.csv')
    old_labels = load_csv(old / 'labels.csv')
    review = json.loads(frozen_read(supplement,
        'outputs/b772_multiconformer_orca/lbhl_saddle_20261206_recovery_1843/supplemental_acceptance.json'))
    require(review['status'] == 'INDEPENDENTLY_REVIEWED_SUPPLEMENTAL_ADMISSION'
            and review['independent_review'] == 'NO_CRITICAL_OR_IMPORTANT_FINDINGS', 'Independent review missing')
    report = json.loads(read(supplement.parent / 'report.json', review['source_report_sha256']))
    receipt = json.loads(read(supplement.parent / 'receipt.json'))
    manifest = json.loads(read(supplement.parent / 'input_manifest.json', receipt['manifest_sha256']))
    require(report['manifest_sha256'] == receipt['manifest_sha256'] and report['remote_manifest_verified'], 'Remote manifest unverified')
    require(report['job_id'] == receipt['job_id'] == review['job_id'], 'Job binding changed')
    require(report['denominator'] == receipt['count'] == len(manifest['jobs']) == len(report['runs']) == len(review['runs']), 'Denominator changed')
    records = {r['run']: r for r in report['runs']}
    require(set(records) == {r['run'] for r in review['runs']}, 'Review run mapping changed')
    selected, exclusions = [], []
    keys = {r['inchikey'] for r in features}
    for row in review['runs']:
        record = records[row['run']]
        hashes = record['output_sha256']
        require(hashes == record['remote_sha256'] == row['raw_hashes'], 'Raw remote binding changed')
        for name, sha in hashes.items():
            read(supplement.parent / 'raw' / row['run'] / name, sha)
        if row['status'] != 'ACCEPTED_GAS_PHASE_MINIMUM':
            exclusions.append({'run': row['run'], 'status': row['status'], 'numerical_status': record['status']})
            continue
        require(row['all_gates_pass'] is True and len(row['gates']) == 9
                and all(value is True for value in row['gates'].values()), 'Incomplete admission gates')
        require(record['status'] == 'NUMERICAL_MINIMUM_SCREEN_PASS' and record['scheduler_state'] == 'COMPLETED'
                and record['exit_code'] == '0:0', 'Frequency or scheduler gate failed')
        require(row['inchikey'] not in keys, 'Existing salt needs an explicit clustering review')
        chosen = {'run': row['run'], 'inchikey': row['inchikey'],
                  'energy_hartree': row['geometry']['energy_hartree'],
                  'dipole_D': row['properties']['dipole_magnitude_D'],
                  'isotropic_polarizability_au': row['electronic_protocol']['polarizability_au']}
        log = (supplement.parent / 'raw' / row['run'] / 'job.out').read_text()
        tensor = tensor_values(log, chosen['isotropic_polarizability_au'])
        features.append({'inchikey': row['inchikey'], 'n_accepted_starts': 1,
                         'n_unique_minima': 1, **assemble([chosen]), **tensor})
        selected.append(chosen)
        keys.add(row['inchikey'])
    require(len(selected) == review['accepted_starts'] == 1, 'Expected one reviewed supplemental minimum')
    read(root / LAB)
    read(root / IDENT)
    labels, label_audit = select_labels(load_csv(root / LAB), load_csv(root / IDENT), keys)
    require(all(r in labels for r in old_labels), 'Frozen label row changed')
    result = {**frozen, 'accepted_starts': 5, 'unique_minima': len(features), 'salt_count': len(keys),
              'matched_measurements': len(labels), 'source_doi_count': len({r['doi'] for r in labels}),
              'feature_rows': features, 'label_admission': label_audit,
              'conformer_dispositions': frozen['conformer_dispositions'] + [
                  {'run': row['run'], 'inchikey': row['inchikey'], 'representative': row['run'],
                   'disposition': 'REPRESENTATIVE', 'comparison': None,
                   'reason': 'ONLY_ONE_ACCEPTED_START_NO_PAIRWISE_CLUSTERING'} for row in selected],
              'supplemental_selected': selected, 'supplemental_exclusions': exclusions,
              'formal_evaluation': 'NOT_RUN_INCOMPLETE_COMMON_COHORT',
              'source_hashes': provenance,
              'scope': 'Extended partial gas-phase cohort; A3 remains unidentifiable, A5/A6 incomplete, no formal evaluation. Existing labels are not new experimental data.'}
    require(all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == sha for p, sha in provenance.items()),
            'Source changed during preparation')
    output.mkdir(parents=True)
    write_csv(output / 'features.csv', features, list(features[0]))
    write_csv(output / 'labels.csv', labels, list(labels[0]))
    (output / 'admission.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n', encoding='utf8', newline='\n')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--supplement', type=Path, default=ROOT / 'outputs/b772_multiconformer_orca/lbhl_saddle_20261206_recovery_1843/supplemental_acceptance.json')
    args = parser.parse_args()
    result = build(ROOT, args.output, args.supplement)
    print(json.dumps({k: result[k] for k in ('accepted_starts', 'salt_count', 'unique_minima', 'matched_measurements', 'source_doi_count')}))


if __name__ == '__main__':
    main()
