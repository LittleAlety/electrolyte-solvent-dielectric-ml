"""Bind final A00 artifacts after separate review; do not modify previous pins."""
import hashlib
import json
from pathlib import Path
import build_a00_v2_recheck as b


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def legacy_main():
    out=b.OUT;target=out/'FINAL_SHA256_MANIFEST.json'
    if target.exists():raise FileExistsError(target)
    review=json.loads((out/'INDEPENDENT_REVIEW.json').read_text(encoding='utf-8'))
    assert not review['Critical'] and not review['Important']
    for name,s in review['reviewed_QC_SHA256'].items():assert sha(b.REPO/name)==s,name
    # Original manifests stay intact. New appendices get their own final manifest.
    for row in b.rows(out/'DELIVERY_SHA256.csv'):
        assert sha(out/row['file'])==row['sha256'],row['file']
    freq=json.loads((out/'FREQUENCY_RESOLVED_RESULTS_V2.json').read_text(encoding='utf-8'))
    assert freq['printed_3N_coverage']==freq['hessian_diagnostic_pass']==24
    for path,s in freq['source_bindings'].items():assert sha(Path(path))==s,path
    baseline=json.loads((out/'BASELINE.json').read_text(encoding='utf-8'))
    for path,s in baseline['anchor_SHA_before'].items():assert sha(b.REPO/path)==s,path
    gate=json.loads((out/'A00_v2_gate_decision_FINAL.json').read_text(encoding='utf-8'))
    assert not gate['Gate_A_approved'] and not gate['A01_new_compute_released'] and not gate['A02_new_compute_released']
    artifacts={p.name:{'sha256':sha(p),'bytes':p.stat().st_size} for p in sorted(out.iterdir()) if p.is_file()}
    code=[b.REPO/'scripts/production/validation/opt_converged_qc.py',b.REPO/'scripts/production/validation/wp2_progress.py',
          b.REPO/'tests/test_opt_converged_tristate.py',b.REPO/'tests/test_wp0b2_tristate_consumers.py',
          Path(__file__),Path(__file__).with_name('build_a00_v2_recheck.py'),Path(__file__).with_name('build_a00_v2_recheck.py'),
          Path(__file__).with_name('resolve_frequency_links.py')]
    result={'artifact_rows':artifacts,'code_bindings':{str(p.relative_to(b.REPO)):sha(p) for p in code},
        'self_excluded':'FINAL_SHA256_MANIFEST.json cannot contain its own hash',
        'original_delivery_manifest_valid':True,'frequency97_source_bindings_valid':True,
        'protected_anchors_unchanged':True,'Gate_A_approved':False}
    target.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    readback=json.loads(target.read_text(encoding='utf-8'))
    assert all(sha(out/n)==v['sha256'] for n,v in readback['artifact_rows'].items())
    print(json.dumps({'final_artifacts_verified':len(artifacts),'frequency_source_files':len(freq['source_bindings']),
        'code_bindings':len(code),'Gate_A_approved':False,'manifest_sha256':sha(target)}))


def main(argv=None):
    argv = list(__import__('sys').argv[1:] if argv is None else argv)
    if '--check' in argv:
        return b.check()
    return legacy_main()


if __name__=='__main__':
    raise SystemExit(main())
