"""Append-only A00 recheck. No production table, raw file or old pin is rewritten."""
import csv
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

REPO=__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
OUT=REPO/'outputs/physics_completion_v2/a00_v2_recheck_20261128_codex_v2'
SNAP=REPO/'evidence/source_snapshots/snapshot_20261124'
HIST=SNAP/'historical_reconciliation'
OLD=REPO/'outputs/physics_completion_v2/a00_v2'
V=REPO/'scripts/production/validation'


def git(*args):
    p=subprocess.run(['git',*args],cwd=REPO,capture_output=True)
    return p.returncode,p.stdout,p.stderr


def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()


def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))


def resolve_source(row):
    # source_manifest paths already encode ../ for sources outside the repo.
    return (REPO/row['source_relative_path']).resolve()


def dump(name,obj):
    (OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')


def table(name, data, fields=None):
    data=list(data)
    if fields is None: fields=list(dict.fromkeys(k for r in data for k in r))
    with (OUT/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows(data)


def module(path,name):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m


def main():
    # Refuse replacement: original audits and each generated recheck are immutable.
    OUT.mkdir(parents=True,exist_ok=False)
    head=git('rev-parse','HEAD')[1].decode().strip()
    status=git('status','--short','--branch')
    anchors=[SNAP/'source_manifest.csv',HIST/'HISTORICAL_REWRITE_LEDGER.csv',HIST/'CLAIM_PIN_STATUS.csv',
             OLD/'A00_v2_validation.json',OLD/'state_registry_18x4.csv',
             REPO/'outputs/physics_completion/free_states/production_ledger.csv',
             REPO/'outputs/physics_completion/free_states/production_qc.csv',
             REPO/'outputs/physics_completion/ensembles/production_ensemble_labels.csv',
             REPO/'outputs/physics_completion/ensembles/production_ensemble_labels_extension_v1.csv',
             REPO/'outputs/physics_completion_v2/wp0d_hold_adjudication/c17_metadata_correction_v1.json',
             REPO/'outputs/physics_completion_v2/wp0d_hold_adjudication/extension_label_matrix_24_v2.csv']
    anchor_before={str(p.relative_to(REPO)):digest(p) for p in anchors}
    baseline={'HEAD':head,'status':status[1].decode('utf-8','replace'),'status_warnings':status[2].decode('utf-8','replace'),
              'git_log':git('log','-12','--oneline')[1].decode('utf-8','replace'),
              'asof_utc':datetime.now(timezone.utc).isoformat(), 'anchor_SHA_before':anchor_before,
              'authoring_scope':'new isolated A00 outputs; explicitly reviewed QC source/test fixes only; no new compute'}
    dump('BASELINE.json',baseline)
    # Include every git-enumerable file, including ignored files. Git warnings are retained;
    # unreadable pytest directories are a coverage limitation, never counted as empty evidence.
    categories={}; inventory=[]; enumeration_errors={}
    for kind,args in [('tracked',('ls-files','-z')),('untracked',('ls-files','--others','--exclude-standard','-z')),
                      ('ignored',('ls-files','--others','--ignored','--exclude-standard','-z'))]:
        rc,data,err=git(*args);paths=[p.decode('utf-8') for p in data.split(b'\0') if p]
        enumeration_errors[kind]={'returncode':rc,'stderr':err.decode('utf-8','replace')}
        categories[kind]=len(paths)
        for rel in paths:
            if rel.startswith(str(OUT.relative_to(REPO)).replace('\\','/')+'/'):continue
            p=REPO/rel
            try:st=p.stat();size=st.st_size;mtime=st.st_mtime_ns;read_status='METADATA_READ'
            except OSError as e:size='';mtime='';read_status=type(e).__name__
            inventory.append({'relative_path':rel,'git_class':kind,'file_size':size,'mtime_ns':mtime,'status':read_status})
    table('A00_v2_file_inventory.csv',inventory)
    dump('INVENTORY_SCOPE.json',{'git_categories':categories,'rows_written':len(inventory),'enumeration':enumeration_errors,
        'excluded':'.git object internals and this new output directory','not_full_content_hashing':'environment/cache/scratch files inventoried as metadata, not blanket hashed; source manifest below defines content-hash scope'})

    qc=module(V/'opt_converged_qc.py','a00_current_qc')
    verify=module(V/'verify_a00_v2_snapshot.py','a00_existing_verifier')
    check_funcs={'source_hashes':verify.check_sums,'manifest':verify.check_manifest,'committed_blobs':verify.check_committed_blobs,
                 'historical_ledger':verify.check_ledger,'old_claim_pins':verify.check_pins,'post_drift':verify.check_post_drift_reference}
    checks={k:f() for k,f in check_funcs.items()};dump('EXISTING_VERIFIER_REPLAY.json',checks)
    manifest=rows(SNAP/'source_manifest.csv'); registry={r['position_id']:r for r in rows(OLD/'state_registry_18x4.csv')}
    sha_rows=[]; reconcile=[]; freq=[]
    for r in manifest:
        pos=r['position_id'];old=registry[pos];p=REPO/r['snapshot_relative_path'];text=p.read_text(encoding='utf-8',errors='replace')
        current=resolve_source(r)
        log_status=qc.classify(text)
        identities={}
        for label in ('Total Charge','Multiplicity','Number of Electrons'):
            vals=re.findall(re.escape(label)+r'\s+\S+\s+\.{2,}\s+(-?\d+)',text)
            identities[label]=','.join(sorted(set(vals))) if vals else 'UNKNOWN'
        nvals=re.findall(r'Number of atoms\s+\.{2,}\s*(\d+)',text)
        n=int(nvals[-1]) if nvals else None
        start=text.rfind('VIBRATIONAL FREQUENCIES');end=text.find('NORMAL MODES',start)
        modes=re.findall(r'^\s*(\d+):\s+(-?\d+\.\d+)\s+cm\*\*-1',text[start:end],re.M) if start>=0 and end>start else []
        values=[float(x[1]) for x in modes]
        original_sha=digest(current) if current.is_file() else ''
        rc,blob,_=git('cat-file','-p','HEAD:'+r['snapshot_relative_path'])
        log_history=git('log','--all','--format=%H','--',str(current.relative_to(REPO)))[1].decode().splitlines() if current.is_relative_to(REPO) else []
        sha_rows.append({'molecule_id':r['mol_id'],'state_id':r['state'],'charge':identities['Total Charge'],
            'multiplicity':identities['Multiplicity'],'original_path':str(current),'file_size':p.stat().st_size,
            'SHA256':digest(p),'source_commit':log_history[0] if log_history else 'NOT_IN_GIT_HISTORY_OR_PARENT_ROOT',
            'snapshot_path':str(p.relative_to(REPO)),'snapshot_in_HEAD':rc==0,
            'HEAD_blob_SHA256':hashlib.sha256(blob).hexdigest() if rc==0 else '',
            'original_current_SHA256':original_sha,'freeze_status':'SOURCE_PIN_MATCH' if digest(p)==r['source_sha256_pinned'] else 'MISMATCH',
            'modification_status':'UNCHANGED_CURRENT_SOURCE' if original_sha==r['source_sha256_pinned'] else 'CURRENT_MISSING_OR_DRIFTED',
            'QC_status':log_status['status'],'associated_job_output':r['source_relative_path'],
            'associated_geometry':'SEE_JOB_SOURCE_DIRECTORY; no fabricated geometry identity'})
        reconcile.append({'position_id':pos,'molecule':r['name'],'state':r['state'],'log_Opt_status':log_status['status'],
            'log_Opt_reason':log_status['reason'],'charge_observed':identities['Total Charge'],'mult_observed':identities['Multiplicity'],
            'NEL_observed':identities['Number of Electrons'],'normal_termination':bool('ORCA TERMINATED NORMALLY' in text),
            'legacy_registry_Opt_status_raw':old['opt_converged_status'],'legacy_a5_raw':old['a5_sampling_ensemble'],
            'source_SHA256':digest(p),'current_strict_admission':'NOT_INFERRED_FROM_LEGACY_OR_FREQUENCY'})
        if r['set']=='extension6':
            # Same-source file discovery only; no fabricated parent Hessian pointer.
            hess=current.parent/'job.hess';geometry=current.parent/'geom.xyz'
            freq.append({'position_id':pos,'molecule':r['name'],'atoms_printed':n,'modes_printed':len(values),
                'expected_3N':3*n if n else '', 'mode_indices_complete':bool(modes) and [int(x[0]) for x in modes]==list(range(3*n)) if n else False,
                'negative_printed_modes':sum(v<0 for v in values),'zero_printed_modes':sum(v==0 for v in values),
                'positive_printed_modes':sum(v>0 for v in values),'source_output_SHA256':digest(p),
                'hess_adjacent_found':hess.is_file(),'hess_path':str(hess) if hess.is_file() else 'NOT_LOCATED_BY_ADJACENCY',
                'hess_SHA256':digest(hess) if hess.is_file() else '',
                'geometry_adjacent_found':geometry.is_file(),'geometry_path':str(geometry) if geometry.is_file() else '',
                'frequency_evidence_level':'PRINTED_SPECTRUM_REPLAY_NOT_NEW_HESSIAN_OR_SPECIES_ACCEPTANCE',
                'accepted_from_frequency':False,'imaginary_mode_nature':'NOT_RECLASSIFIED; raw/review source required'})
    table('A00_v2_sha256_manifest.csv',sha_rows);table('A00_v2_qc_reconciliation.csv',reconcile);table('A00_v2_frequency_24.csv',freq)
    table('A00_v2_protocol_deviation.csv',rows(REPO/'outputs/physics_completion_v2/wp0b_opt_qc/opt_converged_tristate_audit.csv'))
    table('A00_v2_extension_reconciliation.csv',rows(REPO/'outputs/physics_completion_v2/wp0d_hold_adjudication/extension_label_matrix_24_v2.csv'))
    history=[]
    for r in rows(HIST/'HISTORICAL_REWRITE_LEDGER.csv'):
        old=dict(r);code,data,_=git('log','--all','--format=%H','--',r['rel_path'])
        old['git_history_commits_checked']=len(data.decode().splitlines());old['git_history_query_rc']=code
        old['current_observed_SHA256']=digest(REPO/r['rel_path']) if (REPO/r['rel_path']).is_file() else ''
        history.append(old)
    table('A00_v2_history_per_file.csv',history)
    # Acknowledge controlled migration, do NOT re-pin old immutable artifacts.
    correction_path=REPO/'outputs/physics_completion_v2/wp0d_hold_adjudication/c17_metadata_correction_v1.json'
    corr=json.loads(correction_path.read_text(encoding='utf-8'));migration=corr.get('migration',{})
    migration_checks=[]
    for name,info in migration.get('snapshot_files',{}).items():
        oldp=REPO/migration['snapshot_dir']/name
        sub='state_identity' if name=='state_identity_qc.csv' else 'free_states'
        newp=REPO/'outputs/physics_completion'/sub/name
        migration_checks.append({'file':name,'old_sha_match':digest(oldp)==info['head_sha256'],
            'new_sha_match':digest(newp)==info['live_sha256'],'old_SHA':digest(oldp),'new_SHA':digest(newp)})
    dump('AUTHORIZED_MIGRATION_AMENDMENT.json',{'reason':'Three old claim-pin references to production_ledger drifted due versioned C17 metadata migration; originals remain unchanged',
        'authority_record':str(correction_path.relative_to(REPO)),'record_SHA256':digest(correction_path),
        'migration_checks':migration_checks,'old_verifier_raw_FAIL_preserved':not checks['old_claim_pins']['pass'],
        'not_automatic_claim_semantics_approval':True})
    circular=subprocess.run([sys.executable,'-B',str(REPO/'scripts/audit_estimator_circularity.py'),'--check'],cwd=REPO,capture_output=True)
    dump('CIRCULARITY_CHECK_REPLAY.json',{'returncode':circular.returncode,'stdout':circular.stdout.decode('utf-8','replace'),'stderr':circular.stderr.decode('utf-8','replace')})
    anchor_after={str(p.relative_to(REPO)):digest(p) for p in anchors}
    unchanged=anchor_before==anchor_after
    summary={'snapshot_sources':len(manifest),'hash_matches':sum(r['freeze_status']=='SOURCE_PIN_MATCH' for r in sha_rows),
        'frequency_objects':len(freq),'frequency_3N_covered':sum(r['mode_indices_complete'] for r in freq),
        'frequency_negative_counts':Counter(str(r['negative_printed_modes']) for r in freq),
        'Opt_source_statuses':Counter(r['log_Opt_status'] for r in reconcile),'historical_records':len(history),
        'historical_class_counts':Counter(r['class'] for r in history),'protected_anchors_unchanged':unchanged,
        'extension_adjudication_counts':Counter(r['verdict'] for r in rows(REPO/'outputs/physics_completion_v2/wp0d_hold_adjudication/extension_label_matrix_24_v2.csv'))}
    dump('CURRENT_FACTS.json',summary)
    gate={'task':'A00-v2 staged recheck, not wholesale re-freeze','Gate_A':'HOLD_PENDING_INDEPENDENT_REVIEW_AND_OWNER_ACCEPTANCE',
        'A00_complete':False,'Gate_1':'NOT_RELEASED','A01_compute_released':False,'A02_compute_released':False,
        'reasons':['Existing source snapshot integrity is independently replayable; do not equate it with all strict scientific acceptance',
                   'Whole workspace inventory is metadata; not every archive/cache raw file was content-hashed',
                   'Frequency replay covers printed 24-object spectra, not fresh 24-object Hessian/parent optimization certification',
                   'Latest migration/navigation and QC repairs require exact non-author review and owner confirmation before this gate can advance'],
        'facts':summary,'raw_checks':checks,'anchor_SHA_after':anchor_after,
        'no_quantum_compute':True,'no_formal_table_changes':unchanged,'no_Git_commit_push':True}
    dump('A00_v2_gate_decision.json',gate)
    (OUT/'A00_v2_historical_recovery.md').write_text('# 历史版本复核\n\n逐文件见 A00_v2_history_per_file.csv。20项包含原18项mtime集合及2项额外新建；不能把18一律叫字节改写。原20项参考副本与ledger稳定。逐项Git历史查询已落表；没有冻结前字节的对象保持不可恢复/无此前版本，不用摘要重建。C17三份生产表的迁移前副本是另一个可核验对象，不能混作scratch历史恢复。\n',encoding='utf-8')
    (OUT/'A00_v2_special_cases.md').write_text('# 特殊案例：命名空间与最新裁定\n\n- position C04|LiM_2plus = EC；按既有正式口径保持sampling-limited、不作accepted系综。claim C04不能直接当此位置ID。\n- position C17|LiM_plus = TMP；已有授权metadata迁移，从失败旧腿1.769更正为主几何1.988，三表迁移SHA复核见amendment。不能继承旧报告的“仍待7点核验”，也不能由此证明所有电子定域化结论。\n- claim C17另属协议/cohort声明，不能和TMP位置混同。\n- claim C26仅关闭幻影删除，不代表全部来源或科学缺口关闭。\n- 扩展正式裁定目前SN|M一项confirmed、三项limited、20项无行；数值证据或频率覆盖不能升级为accepted。\n- DEC|M的adiabatic声明已由WP0C撤回；不自动改称vertical。\n',encoding='utf-8')
    (OUT/'A00_v2_estimator_circularity_audit.md').write_text('# 估计量循环性\n\n已存在独立脚本 scripts/audit_estimator_circularity.py；本轮仅--check只读重放，实际结果见 CIRCULARITY_CHECK_REPLAY.json。两臂sigma来自正在比较的A/B差异，robust inversion=0在冻结z下是构造性质，不是独立统计证据。保留旧结果，不据此宣布“数据真的无法排序”。后续方案须预先指定独立功能泛函/基组重复、构象或motif扰动来源，验证与待检pair差值分离；R>=3本身也不是独立性的证明。没有外部锚点只能说敏感性，不能说准确性。\n',encoding='utf-8')
    (OUT/'A00_v2_evidence_recovery_report.md').write_text('# A00-v2 2026-11-28 增量审计\n\n本次保留全部旧产物，仅建立当前导航与可复核增量。核心计数见CURRENT_FACTS.json；范围见INVENTORY_SCOPE.json。Gate A保持HOLD，不能把此报告当A01/A02计算放行。\n\n已复用72份入库源快照；旧pin验证的3引用漂移原样保留，另以C17授权迁移amendment解释，未修改旧pin。历史逐文件Git查询、24频率打印谱和协议偏差逐行登记，不冒称新全套Hessian/物种验收。旧A00的扩展0/24及C17待核验是历史状态，当前导航转向v2裁定。QC修复及定向测试/非作者重核记录另行绑定，未回写正式标签。\n\n保护并行未提交WP1工作；没有新ORCA/xTB、Git提交或发布。后续先补清本报告明确列出的证据范围/验收缺口，再由用户确认数据冻结，禁止一次性宣布三个阶段全部完成。\n',encoding='utf-8')
    table('DELIVERY_SHA256.csv',[{'file':p.name,'sha256':digest(p),'bytes':p.stat().st_size} for p in sorted(OUT.iterdir()) if p.is_file()])
    print(json.dumps(summary,ensure_ascii=True))


def check():
    """Read-only: verify the existing recheck artefacts against their pinned hashes."""
    out=OUT
    problems=[];verified=0;skipped=0
    final_path=out/'FINAL_SHA256_MANIFEST.json'
    if not final_path.is_file():
        print(json.dumps({'check':'FAIL','reason':'FINAL_SHA256_MANIFEST.json missing','path':str(final_path)}));return 1
    final=json.loads(final_path.read_text(encoding='utf-8'))
    for name,info in sorted(final['artifact_rows'].items()):
        p=out/name
        if not p.is_file():problems.append('missing:'+name);continue
        if digest(p)!=info['sha256']:problems.append('sha_mismatch:'+name);continue
        verified+=1
    delivery=[r for r in csv.DictReader((out/'DELIVERY_SHA256.csv').open(encoding='utf-8-sig'))]
    for r in delivery:
        p=out/r['file']
        if not p.is_file():problems.append('delivery_missing:'+r['file']);continue
        if digest(p)!=r['sha256']:problems.append('delivery_sha_mismatch:'+r['file'])
    drifted=[]
    for path,sha in sorted(final.get('code_bindings',{}).items()):
        p=REPO/path
        if not p.is_file():skipped+=1;continue
        if digest(p)!=sha:drifted.append(path)
    summary={'check':'OK' if not problems else 'FAIL','final_manifest':str(final_path.relative_to(REPO)),
        'artifacts_pinned':len(final['artifact_rows']),'artifacts_verified':verified,
        'delivery_rows':len(delivery),'code_bindings_skipped_missing':skipped,
        'code_bindings_drifted':drifted,'problems':problems}
    print(json.dumps(summary,ensure_ascii=False))
    return 0 if not problems else 1


if __name__=='__main__':
    if '--check' in sys.argv:
        raise SystemExit(check())
    main()
